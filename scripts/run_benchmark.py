"""Fixed-budget benchmark on the Cooke triplet.

Two variants (``eclens.variants``), each with its own pre-registration:
  free_stop   prereg/2026-12-20_benchmark.md       -> results/
  clear_stop  prereg/2026-12-21_stop_clearance.md  -> results/clear_stop/

Each (algorithm, run) pair is one task. A task spends exactly ``budget``
evaluations, then stores:
  * the hypervolume of the feasible archive at log-spaced checkpoints,
  * the best RMS among feasible designs with track <= 60 mm at the checkpoints,
  * the first evaluation at which a design dominating the reference triplet appeared,
  * the feasible non-dominated set at 1k, 5k, 20k and the full budget,
  * the complete archive (results_raw/, not versioned: regenerate with this script).

Usage:
    python scripts/run_benchmark.py                  # 6 algorithms x 25 runs x 100 000
    python scripts/run_benchmark.py --variant clear_stop
    python scripts/run_benchmark.py --quick          # smoke test into results_pilot/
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

ALG_ORDER = ["random", "nsga2", "nsga2_rel", "smsemoa", "comocma", "comocatcma"]
ROOT = Path(__file__).resolve().parents[1]
TRACK_CAP = 60.0
REPORT_BUDGETS = (1000, 5000, 20000, 100000)


def run_seed(alg, run, base_seed=20261221):
    return int(np.random.SeedSequence([base_seed, ALG_ORDER.index(alg), run]).generate_state(1)[0])


def checkpoints(budget):
    cps = set(np.unique(np.round(np.logspace(2, np.log10(budget), 60)).astype(int)).tolist())
    cps |= {b for b in REPORT_BUDGETS if b <= budget}
    cps.add(budget)
    return sorted(cps)


def reference_design(variant, space):
    ev, _ = space.evaluate(*variant.reference(space))
    assert ev.feasible[0]
    return float(ev.rms[0]), float(ev.track[0])


def task(alg, run, budget, raw_dir, variant_name="free_stop", base_seed=None):
    from eclens.algorithms import ALGORITHMS
    from eclens.objspace import ObjectiveSpace, hv_trajectory, nondominated
    from eclens.problems import LensEvaluator
    from eclens.variants import VARIANTS

    variant = VARIANTS[variant_name]
    space = variant.space()
    objspace = ObjectiveSpace()
    ref_rms, ref_track = reference_design(variant, space)
    ev = LensEvaluator(space, budget=budget)
    seed = run_seed(alg, run, variant.base_seed if base_seed is None else base_seed)
    t0 = time.perf_counter()
    ALGORITHMS[alg](ev, seed=seed, objspace=objspace)
    elapsed = time.perf_counter() - t0
    A = ev.archive
    if A.n != budget:
        raise RuntimeError(f"{alg} run {run}: {A.n} evaluations instead of {budget}")
    cps = checkpoints(budget)
    hv = hv_trajectory(A.F, A.cv, objspace, cps)
    feas = A.cv <= 0
    rms_capped = np.where(feas & (A.F[:, 1] <= TRACK_CAP), A.F[:, 0], np.inf)
    best_capped = np.minimum.accumulate(rms_capped)
    dom = feas & (A.F[:, 0] <= ref_rms) & (A.F[:, 1] <= ref_track) & (
        (A.F[:, 0] < ref_rms) | (A.F[:, 1] < ref_track))
    first_dom = int(np.argmax(dom)) + 1 if dom.any() else None
    nd_sets = {}
    for b in sorted({b for b in REPORT_BUDGETS if b <= budget} | {budget}):
        idx = np.flatnonzero(feas[:b])
        nd = idx[nondominated(A.F[idx])] if len(idx) else idx
        nd_sets[str(b)] = nd.tolist()
    if raw_dir is not None:
        np.savez_compressed(Path(raw_dir) / f"{alg}_r{run:02d}.npz", F=A.F, cv=A.cv, xc=A.xc,
                            glass=A.glass.astype(np.int8))
    final_nd = np.array(nd_sets[str(budget)], dtype=int)
    return {
        "variant": variant_name,
        "algorithm": alg,
        "run": run,
        "seed": seed,
        "budget": budget,
        "seconds": elapsed,
        "feasible_fraction": float(feas.mean()),
        "checkpoints": cps,
        "hv": hv.tolist(),
        "best_rms_track_le_60": [None if not np.isfinite(best_capped[k - 1]) else float(best_capped[k - 1]) for k in cps],
        "first_dominating_reference": first_dom,
        "nd_index": nd_sets,
        "final_nd": {
            "F": A.F[final_nd].tolist(),
            "xc": A.xc[final_nd].tolist(),
            "glass": A.glass[final_nd].tolist(),
        },
        "reference": {"rms": ref_rms, "track": ref_track},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", type=int, default=25)
    ap.add_argument("--budget", type=int, default=100000)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--algorithms", nargs="*", default=ALG_ORDER)
    ap.add_argument("--variant", default="free_stop", choices=["free_stop", "clear_stop"])
    ap.add_argument("--quick", action="store_true", help="2 runs x 3000 evaluations into results_pilot/")
    args = ap.parse_args()
    from eclens.variants import VARIANTS
    variant = VARIANTS[args.variant]
    base_seed = variant.base_seed
    if args.quick:
        args.runs, args.budget = 2, 3000
        base_seed = 9003              # the smoke test never touches the seeds of the reported runs
        out_dir = ROOT / "results_pilot" / args.variant
        raw_dir = out_dir / "archives"
    else:
        out_dir = ROOT / variant.results
        raw_dir = ROOT / variant.raw
        if (out_dir / "benchmark_runs.json.gz").exists():
            raise SystemExit(f"{out_dir / 'benchmark_runs.json.gz'} exists; move it away to run again")
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)
    # longest tasks first for load balance
    weight = {"smsemoa": 4, "comocma": 2, "comocatcma": 2, "nsga2": 2, "nsga2_rel": 1, "random": 1}
    tasks = sorted(((a, r) for a in args.algorithms for r in range(args.runs)),
                   key=lambda ar: -weight.get(ar[0], 1))
    t0 = time.perf_counter()
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(task, a, r, args.budget, str(raw_dir), args.variant, base_seed): (a, r) for a, r in tasks}
        for i, f in enumerate(as_completed(futs), 1):
            res = f.result()
            results.append(res)
            print(f"[{i}/{len(tasks)}] {res['algorithm']:9s} run {res['run']:2d}  "
                  f"HV={res['hv'][-1]:.4f}  {res['seconds']:.0f}s", flush=True)
    results.sort(key=lambda r: (ALG_ORDER.index(r["algorithm"]), r["run"]))
    (out_dir / "benchmark_runs.json.gz").write_bytes(gzip.compress(json.dumps(results).encode(), 9))
    import cma, comocma, pymoo, scipy  # noqa: E401
    env = {
        "python": platform.python_version(), "platform": platform.platform(),
        "processor": platform.processor(), "numpy": np.__version__, "scipy": scipy.__version__,
        "pymoo": pymoo.__version__, "cma": cma.__version__,
        "comocma": __import__("importlib.metadata").metadata.version("comocma"),
        "workers": args.workers, "wall_seconds": time.perf_counter() - t0,
        "cmaes": __import__("importlib.metadata").metadata.version("cmaes"),
        "variant": args.variant, "base_seed": base_seed, "runs": args.runs, "budget": args.budget,
    }
    (out_dir / "benchmark_environment.json").write_text(json.dumps(env, indent=2))
    print(json.dumps(env, indent=2))


if __name__ == "__main__":
    main()
