"""Pilot of the study of error levels: how S, L and R should share their units at each level.

Base seed 9201, never used in the reported runs. Writes only to results_pilot/ (not
versioned); the numbers used in the pre-registration are copied there.

    python scripts/pilot_levels.py             # 5 replicates, 8 processes, about half an hour
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "results_pilot" / "levels"
BASE, REPS, K_TEST = 9201, 5, 2000
TOTAL, RESTART = 1_000_000, 100_000
LEVELS = (1.0, 2.0, 4.0)
SETTINGS = {}
for n in (9, 7, 5):
    for s in (0.03, 0.1):
        SETTINGS[f"S runs={n} spacing={s}"] = dict(runs=n, search=0.0, screen=1.0, spacing=s)
for q in (0.1, 0.3, 0.5):
    for s in (0.01, 0.05):
        SETTINGS[f"L screen={q} spacing={s}"] = dict(runs=5, search=1.0 - q, screen=q, spacing=s)
for p, q in ((0.7, 0.1), (0.5, 0.1), (0.5, 0.3), (0.3, 0.2), (0.0, 0.2), (0.0, 0.5)):
    SETTINGS[f"R search={p} screen={q}"] = dict(runs=5, search=p, screen=q, spacing=0.01)
for p, q in ((0.7, 0.1), (0.5, 0.1), (0.3, 0.2)):
    SETTINGS[f"R search={p} screen={q} sens"] = dict(runs=5, search=p, screen=q, spacing=0.01, k_search="sens")

# second round: at x4 the first one gave L a clear gain from a wider spacing of the shortlist,
# which R had not been offered
for s in (0.05, 0.1):
    for p, q in ((0.7, 0.1), (0.5, 0.3), (0.3, 0.2)):
        SETTINGS[f"R search={p} screen={q} spacing={s}"] = dict(runs=5, search=p, screen=q, spacing=s)
    SETTINGS[f"R search=0.7 screen=0.1 spacing={s} sens"] = dict(runs=5, search=0.7, screen=0.1, spacing=s, k_search="sens")
for q in (0.1, 0.3):
    SETTINGS[f"L screen={q} spacing=0.1"] = dict(runs=5, search=1.0 - q, screen=q, spacing=0.1)


def nominal_task(rep, j):
    from eclens.robust_runs import nominal_run
    return nominal_run(RAW, BASE, rep, j, RESTART, "levels")


def pool_task(rep, search):
    from eclens.levels import searched_pool
    t0 = time.perf_counter()
    searched_pool(RAW, "levels", BASE, rep, 5, search * (TOTAL - 5 * RESTART))
    return rep, search, time.perf_counter() - t0


def setting_task(rep, name, level):
    from eclens.levels import score, solve
    from eclens.robust import draw
    from eclens.variants import VARIANTS
    f = RAW / f"setting_r{rep}_{level:g}_{name.replace(' ', '_').replace('=', '')}.json"
    if f.exists():
        return json.loads(f.read_text())
    t0 = time.perf_counter()
    r, _ = solve(RAW, "levels", BASE, rep, level, TOTAL, RESTART, **SETTINGS[name])
    r.update(name=name, seconds=time.perf_counter() - t0)
    space = VARIANTS["levels"].space()
    d = draw(np.random.default_rng([BASE, 777]), K_TEST, space)
    for o in r["designs"].values():
        o["p90"] = score(space, o, d, level)["p90"]
    f.with_suffix(".tmp").write_text(json.dumps(r))
    f.with_suffix(".tmp").replace(f)
    return r


def stage(ex, title, fn, tasks):
    t0, out = time.perf_counter(), []
    for f in as_completed([ex.submit(fn, *t) for t in tasks]):
        out.append(f.result())
        if len(out) % 20 == 0 or len(out) == len(tasks):
            print(f"{title}: {len(out)}/{len(tasks)}, {time.perf_counter() - t0:.0f} s", flush=True)
    return out


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(8) as ex:
        stage(ex, "nominal runs", nominal_task, [(r, j) for j in range(9) for r in range(REPS)])
        parts = sorted({s["search"] for s in SETTINGS.values()} - {0.0}, reverse=True)
        stage(ex, "nominal searches", pool_task, [(r, p) for p in parts for r in range(REPS)])
        done = stage(ex, "settings", setting_task, [(r, n, k) for n in SETTINGS for k in LEVELS for r in range(REPS)])
    lines = []
    ref = "S runs=9 spacing=0.03"
    for k in LEVELS:
        P = {n: np.array([[o["p90"] for o in next(d for d in done if (d["rep"], d["name"], d["level"]) == (r, n, k))
                           ["designs"].values()] for r in range(REPS)]) for n in SETTINGS}
        lines += [f"\nlevel x{k:g}: mean ln(P90 / {ref}) over the limits | at 60 mm | P90 at 60 mm | units | measured | s"]
        for n in SETTINGS:
            L = np.log(P[n] / P[ref])
            sel = [d for d in done if d["name"] == n and d["level"] == k]
            lines.append(f"{n:42s} {L.mean():+.4f} | {L[:, 3].mean():+.4f} | " + " ".join(f"{x:6.3f}" for x in P[n][:, 3])
                         + f" | {np.mean([d['units'] for d in sel]):.0f} | {np.mean([d['measured'] for d in sel]):.0f} | "
                         f"{np.mean([d['seconds'] for d in sel]):.0f}")
    (RAW / "table.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
