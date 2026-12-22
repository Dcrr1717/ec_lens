"""Pilot of the robustness study: chooses the settings of S and R with separate seeds.

Base seed 9101, never used in the reported runs. Writes only to results_pilot/ (not
versioned); the numbers used in the pre-registration are copied there.

    python scripts/pilot_robust.py nominal     # 5 replicates x 9 nominal runs
    python scripts/pilot_robust.py settings    # S and R settings on those runs
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "results_pilot" / "robust"
BASE = 9101
REPS = 5
K_TEST = 2000

S_SETTINGS = {f"S spacing={sp} balanced={b}": dict(spacing=sp, balanced=b)
              for sp in (0.0, 0.01, 0.03) for b in (False, True)}
R_SETTINGS = {f"R prelude={p} scale={sc}": dict(prelude=p, scale=sc)
              for p in (0.0, 0.2) for sc in (0.1, 0.25, 0.5)}
R_SETTINGS["R prelude=0.2 scale=0.25 starts=2"] = dict(scale=0.25, max_starts=2)
L_SETTINGS = {f"L scale={sc}": dict(scale=sc) for sc in (0.1, 0.25, 0.5)}
# second round: the first one showed that the nominal search pays better per unit
for p, q, k in ((0.4, 0.2, 64), (0.6, 0.2, 64), (0.6, 0.1, 64), (0.7, 0.1, 64), (0.4, 0.2, 16), (0.6, 0.2, 16)):
    R_SETTINGS[f"R prelude={p} screen={q} K={k}"] = dict(prelude=p, screen=q, scale=0.1, k_search=k)


def nominal_task(rep, j):
    from eclens.robust_runs import nominal_run
    return nominal_run(RAW, BASE, rep, j)


def setting_task(rep, name):
    from eclens.robust import MonteCarlo, draw, risk
    from eclens.robust_runs import load_pool, train_draws
    from eclens.strategies import CAPS, strategy_L, strategy_N, strategy_R, strategy_S
    from eclens.variants import VARIANTS
    f = RAW / f"setting_r{rep}_{name.replace(' ', '_').replace('=', '')}.json"
    if f.exists():
        return tuple(json.loads(f.read_text()))
    sp = VARIANTS["robust"].space()
    d = train_draws(sp, BASE, rep)
    t0 = time.perf_counter()
    if name == "N":
        out, spent, n = *strategy_N(load_pool(RAW, rep, 9)), 0
    elif name in S_SETTINGS:
        out, spent, n = strategy_S(sp, load_pool(RAW, rep, 9), d, 100_000, **S_SETTINGS[name])
    elif name in L_SETTINGS:
        out, spent, n = strategy_L(sp, load_pool(RAW, rep, 5), d, 500_000, seed=BASE + rep, **L_SETTINGS[name])
    else:
        out, spent, _, n = strategy_R(sp, load_pool(RAW, rep, 5), d, 500_000, seed=BASE + rep, **R_SETTINGS[name])
    sec = time.perf_counter() - t0
    mc = MonteCarlo(sp, draw(np.random.default_rng([BASE, 777]), K_TEST, sp))
    res = {}
    for cap in CAPS:
        o = out[cap]
        s = mc(sp.from_unit(np.array(o["u"])[None]), np.array(o["glass"])[None])[0]
        res[f"{cap:g}"] = dict(o, p90=float(risk(s, "p90")))
    f.with_suffix(".tmp").write_text(json.dumps([rep, name, res, spent, n, sec]))
    f.with_suffix(".tmp").replace(f)
    return rep, name, res, spent, n, sec


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    mode = sys.argv[1]
    t0 = time.perf_counter()
    if mode == "nominal":
        tasks, fn = [(r, j) for j in range(9) for r in range(REPS)], nominal_task
    else:
        names = ["N", *S_SETTINGS, *L_SETTINGS, *R_SETTINGS]
        tasks, fn = [(r, n) for n in reversed(names) for r in range(REPS)], setting_task
    done = []
    with ProcessPoolExecutor(8) as ex:
        for f in as_completed([ex.submit(fn, *t) for t in tasks]):
            done.append(f.result())
            print(done[-1][:2], f"{time.perf_counter() - t0:.0f} s", flush=True)
    print(f"{time.perf_counter() - t0:.0f} s", flush=True)
    if mode == "nominal":
        return
    caps = list(done[0][2])
    P = {n: np.array([[next(d[2][c]["p90"] for d in done if d[0] == r and d[1] == n) for c in caps]
                      for r in range(REPS)]) for n in names}
    print(f"{'setting':34s} mean ln(P90 / N) over limits | at 60 mm | P90 at 60 mm per replicate | units | designs | s")
    for n in names:
        L = np.log(P[n] / P["N"])
        sel = [d for d in done if d[1] == n]
        print(f"{n:34s} {L.mean():+.4f} | {L[:, 3].mean():+.4f} | " + " ".join(f"{x:6.3f}" for x in P[n][:, 3]) +
              f" | {np.mean([d[3] for d in sel]):.0f} | {np.mean([d[4] for d in sel]):.0f} | "
              f"{np.mean([d[5] for d in sel]):.0f}")


if __name__ == "__main__":
    main()
