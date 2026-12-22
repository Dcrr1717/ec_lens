"""Study of error levels: from what size of the manufacturing errors does it pay to optimise with them?

Pre-registration: prereg/2026-12-22_error_levels.md. Strategies: src/eclens/levels.py.
Every strategy spends at most 1 000 000 units per replicate and level.

    S   nominal runs + selection by P90
    L   5 nominal runs + local search on the nominal spot + selection by P90
    R   as L, but its last units go to a local search on the P90

Stages (finished tasks are kept in results_raw/levels, so an interrupted run continues):
  1. nominal runs, 2. local searches on the nominal spot, 3. strategies at every level,
  4. score on 10 000 samples that no strategy has seen.

    python scripts/run_levels.py             # 25 replicates, 8 processes
    python scripts/run_levels.py --quick     # smoke test into results_pilot/levels_quick
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import gzip
import json
import platform
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NAMES = ("S", "L", "R")
LEVELS = (1.0, 2.0, 4.0)
MAIN = "60"
SETTINGS = json.loads((ROOT / "prereg" / "error_levels_settings.json").read_text())


def pool_task(folder, base, rep, units):
    from eclens.levels import searched_pool
    t0 = time.perf_counter()
    searched_pool(folder, "levels", base, rep, 5, units)
    return rep, units, time.perf_counter() - t0


def strategy_task(folder, base, rep, name, level, total, restart):
    """Runs one strategy at one level and stores its designs and every P90 it measured."""
    from eclens.levels import front, solve

    f = Path(folder) / f"out_r{rep:02d}_{name}_{level:g}.json"
    if f.exists():
        return rep, name, level, 0.0
    t0 = time.perf_counter()
    r, scored = solve(folder, "levels", base, rep, level, total, restart, **SETTINGS[f"{level:g}"][name])
    r.update(strategy=name, seconds=time.perf_counter() - t0)
    ok = np.flatnonzero(np.array(scored.track) <= float(MAIN))
    rms, value = np.array(scored.rms)[ok], np.array(scored.value)[ok]
    r["front"] = [[float(rms[i]), float(value[i])] for i in front(rms, value)]      # P90 of the 64 samples
    np.savez_compressed(f.with_suffix(".npz"), rms=np.float32(scored.rms), track=np.float32(scored.track),
                        value=np.float32(scored.value), glass=np.int16(scored.glass))
    f.with_suffix(".tmp").write_text(json.dumps(r))
    f.with_suffix(".tmp").replace(f)
    return rep, name, level, r["seconds"]


def score_task(folder, base, rep, name, level, n_test):
    """Unseen risk: every limit at its own level; at 60 mm also the other levels and compensators."""
    from eclens.levels import score
    from eclens.robust import draw
    from eclens.variants import VARIANTS

    f = Path(folder) / f"score_r{rep:02d}_{name}_{level:g}.json"
    if f.exists():
        return rep, name, level, 0.0
    t0 = time.perf_counter()
    space = VARIANTS["levels"].space()
    r = json.loads((Path(folder) / f"out_r{rep:02d}_{name}_{level:g}.json").read_text())
    d = draw(np.random.default_rng([base, 999_999]), n_test, space)
    few = {k: v[:n_test // 5] for k, v in d.items()}
    for cap, o in r["designs"].items():
        if o is None:
            continue
        o["test"] = {"own": score(space, o, d, level)}
        if cap == MAIN:
            for k in LEVELS:
                if k != level:
                    o["test"][f"x{k:g}"] = score(space, o, d, k)
            o["test"]["focus"] = score(space, o, d, level, image_tilt=False)
            o["test"]["own_few"] = score(space, o, few, level)
            o["test"]["last_lens"] = score(space, o, few, level, last_lens=True)
    if r["before"] and r["before"][MAIN]:
        r["before"][MAIN]["test"] = {"own": score(space, r["before"][MAIN], d, level)}
    f.with_suffix(".tmp").write_text(json.dumps(r))
    f.with_suffix(".tmp").replace(f)
    return rep, name, level, time.perf_counter() - t0


def stage(pool, title, fn, tasks):
    t0 = time.perf_counter()
    futs = [pool.submit(fn, *t) for t in tasks]
    for i, f in enumerate(as_completed(futs), 1):
        r = f.result()
        if i % 25 == 0 or i == len(futs):
            print(f"{title}: {i}/{len(futs)} done, {time.perf_counter() - t0:.0f} s (last: {r})", flush=True)
    return time.perf_counter() - t0


def main():
    from eclens.robust_runs import nominal_run
    from eclens.variants import VARIANTS

    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=25)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    v = VARIANTS["levels"]
    base, restart, total, n_test = v.base_seed, 100_000, 1_000_000, 10_000
    raw, out_dir = ROOT / v.raw, ROOT / v.results
    if a.quick:
        a.reps, base, restart, total, n_test = 2, 9202, 20_000, 200_000, 500
        raw = out_dir = ROOT / "results_pilot" / "levels_quick"
    raw.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    reps = range(a.reps)
    runs = max(s["runs"] for k in SETTINGS.values() for s in k.values())
    parts = sorted({s["search"] * (total - s["runs"] * restart) for k in SETTINGS.values() for s in k.values()
                    if s["search"] > 0}, reverse=True)
    assert all(s["runs"] == 5 for k in SETTINGS.values() for s in k.values() if s["search"] > 0)
    jobs = [(str(raw), base, r, n, k) for n in NAMES[::-1] for k in LEVELS for r in reps]
    seconds = {}
    with ProcessPoolExecutor(a.workers) as ex:
        seconds["nominal"] = stage(ex, "nominal runs", nominal_run,
                                   [(str(raw), base, r, j, restart, "levels") for r in reps for j in range(runs)])
        seconds["searches"] = stage(ex, "nominal searches", pool_task, [(str(raw), base, r, u) for u in parts for r in reps])
        seconds["strategies"] = stage(ex, "strategies", strategy_task, [(*j, total, restart) for j in jobs])
        seconds["score"] = stage(ex, "scores", score_task, [(*j, n_test) for j in jobs])
    res = [json.loads((raw / f"score_r{r:02d}_{n}_{k:g}.json").read_text()) for k in LEVELS for n in NAMES for r in reps]
    (out_dir / "levels_runs.json.gz").write_bytes(gzip.compress(json.dumps(res).encode(), 9, mtime=0))
    ver = __import__("importlib.metadata").metadata.version
    env = {"python": platform.python_version(), "platform": platform.platform(), "processor": platform.processor(),
           **{p: ver(p) for p in ("numpy", "scipy", "numba", "cmaes")}, "workers": a.workers,
           "stage_seconds": seconds, "base_seed": base, "replicates": a.reps, "nominal_run": restart,
           "units": total, "test_samples": n_test, "settings": SETTINGS}
    (out_dir / "levels_environment.json").write_text(json.dumps(env, indent=2) + "\n")
    print(json.dumps(env, indent=2))


if __name__ == "__main__":
    main()
