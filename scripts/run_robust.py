"""Robustness study: is it worth optimising with the manufacturing errors inside the loop?

Pre-registration: prereg/2026-12-22_robustness.md. Strategies and accounting:
src/eclens/strategies.py. Every strategy spends 1 000 000 units per replicate.

    N       10 nominal runs, best nominal spot
    S        9 nominal runs + selection by P90
    R        5 nominal runs + local search on the nominal spot + selection by P90 + local search
             on P90                                    (R_mean, R_cvar: on the mean, the CVaR90)
    R_all    5 nominal runs + selection by P90 + local search on P90 with all the other units
    L        R without its last step, whose units go to the search on the nominal spot

Stages (finished tasks are kept in results_raw/robust, so an interrupted run continues):
  1. nominal runs, 2. strategies, 3. score on 10 000 samples that no strategy has seen,
  with the tolerances of the model and with half and twice those limits.

    python scripts/run_robust.py             # 25 replicates, 8 processes
    python scripts/run_robust.py --quick     # smoke test into results_pilot/robust_quick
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
NAMES = ("N", "S", "R", "L", "R_mean", "R_cvar", "R_all")
KIND = {"R_mean": "mean", "R_cvar": "cvar90"}
SCALES = (1.0, 0.5, 2.0)
N_RUNS = {"N": 10, "S": 9}                 # the others start from 5 nominal runs


def strategy_task(folder, base, rep, name, restart, total):
    """Runs one strategy of one replicate and stores the designs it delivers."""
    from eclens.robust_runs import load_pool, seed_of, train_draws
    from eclens.strategies import SETTINGS_R, SETTINGS_R_ALL, SETTINGS_S, strategy_L, strategy_N, strategy_R, strategy_S
    from eclens.variants import VARIANTS

    f = Path(folder) / f"out_r{rep:02d}_{name}.json"
    if f.exists():
        return rep, name, 0.0
    t0 = time.perf_counter()
    space = VARIANTS["robust"].space()
    runs = N_RUNS.get(name, 5)
    pool = load_pool(folder, rep, runs)
    units = total - runs * restart
    d = train_draws(space, base, rep)
    n, before = 0, {}
    if name == "N":
        out, spent = strategy_N(pool)
    elif name == "S":
        out, spent, n = strategy_S(space, pool, d, units, **SETTINGS_S)
    elif name == "L":
        out, spent, n = strategy_L(space, pool, d, units, seed=seed_of(base, rep, 2), **SETTINGS_R)
    else:
        out, spent, before, n = strategy_R(space, pool, d, units, seed=seed_of(base, rep, 2),
                                           kind=KIND.get(name, "p90"),
                                           **(SETTINGS_R_ALL if name == "R_all" else SETTINGS_R))
    sec = time.perf_counter() - t0
    res = {"rep": rep, "strategy": name, "units": runs * restart + spent, "risk_evaluations": n, "seconds": sec,
           "designs": {f"{cap:g}": out[cap] for cap in out},
           "before": {f"{cap:g}": before[cap] for cap in before}}
    f.with_suffix(".tmp").write_text(json.dumps(res))
    f.with_suffix(".tmp").replace(f)
    return rep, name, sec


def score_task(folder, base, rep, name, n_test):
    """Out-of-sample risk of the delivered designs."""
    from eclens.robust import MonteCarlo, ToleranceModel, draw, risk
    from eclens.variants import VARIANTS

    f = Path(folder) / f"score_r{rep:02d}_{name}.json"
    if f.exists():
        return rep, name, 0.0
    t0 = time.perf_counter()
    space = VARIANTS["robust"].space()
    res = json.loads((Path(folder) / f"out_r{rep:02d}_{name}.json").read_text())
    draws = draw(np.random.default_rng([base, 999_999]), n_test, space)
    chunks = [{k: v[i:i + 500] for k, v in draws.items()} for i in range(0, n_test, 500)]
    jobs = [(o, SCALES) for o in res["designs"].values()] + [(o, (1.0,)) for o in res["before"].values()]
    for o, scales in jobs:
        if o is None:
            continue
        xc, g = space.from_unit(np.array(o["u"])[None]), np.array(o["glass"])[None]
        o["test"] = {}
        for k in scales:
            tol = ToleranceModel().scaled(k)
            s = np.concatenate([MonteCarlo(space, c, tol)(xc, g)[0] for c in chunks])
            o["test"][f"{k:g}"] = {"p90": float(risk(s, "p90")), "mean": float(risk(s, "mean")),
                                   "cvar90": float(risk(s, "cvar90")), "failed": int((~np.isfinite(s)).sum())}
    f.with_suffix(".tmp").write_text(json.dumps(res))
    f.with_suffix(".tmp").replace(f)
    return rep, name, time.perf_counter() - t0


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
    v = VARIANTS["robust"]
    base, restart, total, n_test = v.base_seed, 100_000, 1_000_000, 10_000
    raw, out_dir = ROOT / v.raw, ROOT / v.results
    if a.quick:
        a.reps, base, restart, total, n_test = 2, 9102, 20_000, 200_000, 500
        raw = out_dir = ROOT / "results_pilot" / "robust_quick"
    raw.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    seconds = {}
    with ProcessPoolExecutor(a.workers) as ex:
        seconds["nominal"] = stage(ex, "nominal runs", nominal_run,
                                   [(str(raw), base, r, j, restart) for r in range(a.reps) for j in range(10)])
        order = ("L", "R", "R_mean", "R_cvar", "R_all", "S", "N")
        seconds["strategies"] = stage(ex, "strategies", strategy_task,
                                      [(str(raw), base, r, n, restart, total) for n in order for r in range(a.reps)])
        seconds["score"] = stage(ex, "scores", score_task,
                                 [(str(raw), base, r, n, n_test) for n in NAMES for r in range(a.reps)])
    runs = [json.loads((raw / f"score_r{r:02d}_{n}.json").read_text()) for n in NAMES for r in range(a.reps)]
    (out_dir / "robust_runs.json.gz").write_bytes(gzip.compress(json.dumps(runs).encode(), 9))
    ver = __import__("importlib.metadata").metadata.version
    env = {"python": platform.python_version(), "platform": platform.platform(), "processor": platform.processor(),
           **{p: ver(p) for p in ("numpy", "scipy", "numba", "cmaes")}, "workers": a.workers,
           "stage_seconds": seconds, "base_seed": base, "replicates": a.reps, "nominal_run": restart,
           "units": total, "test_samples": n_test}
    (out_dir / "robust_environment.json").write_text(json.dumps(env, indent=2) + "\n")
    print(json.dumps(env, indent=2))


if __name__ == "__main__":
    main()
