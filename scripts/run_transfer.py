"""Reuse study: 1 000 simulations of a new specification, with and without an earlier optimisation.

Pre-registration: prereg/2026-12-27_transfer.md. Strategies: src/eclens/transfer.py.
Settings chosen by the pilot: prereg/transfer_settings.json.

Stages (finished tasks are kept in results_raw/transfer, so an interrupted run continues):
  1. front and training designs of the 25 stored source runs, 2. the five strategies on both
  targets, 3. the reference, COMO-CatCMAwM from scratch with 100 000 evaluations.

    python scripts/run_transfer.py             # 25 replicates, 8 processes
    python scripts/run_transfer.py --quick     # smoke test into results_pilot/transfer_quick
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
BASE = 20261227
PILOT_BASE = 9301
TARGET_NAMES = ("F4", "25deg")
STRATEGY_NAMES = ("A", "B", "C", "D", "E")
CONTROLS = {"A0": ("A", "C"), "B0": ("B", "D")}      # without the model, population and batch of the one with it
SETTINGS_FILE = ROOT / "prereg" / "transfer_settings.json"
TRACK_CAP = 60.0


def write(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data))
    tmp.replace(path)


def pilot_source_run(folder, base, rep, budget=100_000):
    """A source run of the pilot: the method, problem and budget of the stored ones, other seeds."""
    from eclens.algorithms import run_comocatcma
    from eclens.problems import LensEvaluator
    from eclens.variants import VARIANTS

    f = Path(folder) / f"comocatcma_r{rep:02d}.npz"
    t0 = time.perf_counter()
    if not f.exists():
        ev = LensEvaluator(VARIANTS["clear_stop"].space(), budget)
        run_comocatcma(ev, int(np.random.SeedSequence([base, 7, rep]).generate_state(1)[0]))
        a = ev.archive
        np.savez_compressed(f, F=a.F, cv=a.cv, xc=a.xc, glass=a.glass.astype(np.int8))
    return rep, time.perf_counter() - t0


def source_task(archives, folder, base, rep):
    from eclens.objspace import ObjectiveSpace
    from eclens.transfer import make_source

    f = Path(folder) / f"source_r{rep:02d}.npz"
    t0 = time.perf_counter()
    if not f.exists():
        z = np.load(Path(archives) / f"comocatcma_r{rep:02d}.npz")
        F, cv = z["F"], z["cv"]
        s = make_source(z["xc"].astype(float), z["glass"].astype(int), F, cv, [base, 5, rep])
        s["hv"] = ObjectiveSpace().hypervolume(F[cv <= 0])
        s["evaluations"] = len(F)
        np.savez_compressed(f, **s)
    return rep, time.perf_counter() - t0


def load_source(folder, rep):
    with np.load(Path(folder) / f"source_r{rep:02d}.npz") as z:
        return {k: z[k] for k in z.files}


def hv_curve(F, cv, checkpoints):
    """HV after each checkpoint, updating the front with the new designs only."""
    from eclens.objspace import ObjectiveSpace, hv2d, nondominated
    space = ObjectiveSpace()
    Z = space.normalise(F)
    good = (cv <= 0) & np.isfinite(Z).all(axis=1) & np.all(Z < np.asarray(space.ref), axis=1)
    front, last, out = np.empty((0, 2)), 0, []
    for n in checkpoints:
        new = Z[last:n][good[last:n]]
        if len(new):
            front = np.concatenate([front, new])
            front = front[nondominated(front)]
        out.append(hv2d(front, space.ref))
        last = n
    return np.array(out)


def steps(curve):
    """[(simulations, value)] where a curve known at every simulation changes."""
    i = np.flatnonzero(np.diff(np.append(0.0, curve)) > 0)
    return [[int(k) + 1, float(curve[k])] for k in i]


def model_record(rec, predicted):
    """Predictions against simulations, for the designs the model chose and for the free ones."""
    from scipy.stats import spearmanr

    from eclens.transfer import outputs
    n = rec.archive.n
    truth = outputs(rec.archive.F, rec.G)
    idx = np.concatenate([np.arange(a, a + len(m)) for a, m, _ in predicted])
    model = np.concatenate([m for _, m, _ in predicted])
    P = np.concatenate([Y for *_, Y in predicted])
    keep = idx < n
    idx, model, P = idx[keep], model[keep], P[keep]
    T = truth[idx]
    out = {}
    for name, m in (("chosen", model), ("free", ~model)):
        pf, tf = (P[m][:, 2:] <= 0).all(axis=1), (T[m][:, 2:] <= 0).all(axis=1)
        out[name] = {"n": int(m.sum()), "rho_rms": float(spearmanr(P[m][:, 0], T[m][:, 0]).statistic),
                     "rho_track": float(spearmanr(P[m][:, 1], T[m][:, 1]).statistic),
                     "feasible": int(tf.sum()), "predicted_feasible": int(pf.sum()), "both": int((pf & tf).sum()),
                     "right": int((pf == tf).sum())}
    return out


def strategy_task(folder, sources, base, target, rep, name, setting, budget, tag=""):
    from eclens.lens import Triplet
    from eclens.objspace import ObjectiveSpace, nondominated
    from eclens.transfer import STRATEGIES, TARGETS, solve

    f = Path(folder) / f"run_{target}_{name}{tag}_r{rep:02d}.json"
    if f.exists():
        return f.stem, 0.0
    source = load_source(sources, rep) if STRATEGIES[name[0]][0] else None
    rec, info = solve(target, name[0], [base, TARGET_NAMES.index(target), rep], source, budget=budget, **setting)
    a = rec.archive
    feas = np.flatnonzero(a.cv <= 0)
    front = feas[nondominated(ObjectiveSpace().normalise(a.F[feas]))] if len(feas) else feas
    short = np.where((a.cv <= 0) & (a.F[:, 1] <= TRACK_CAP), a.F[:, 0], np.inf)
    names = Triplet(TARGETS[target]).evaluate(a.xc[:1], a.glass[:1])[0].names
    out = {"target": target, "strategy": name, "rep": rep, "budget": a.n, "seconds": info["seconds"],
           "hv": steps(hv_curve(a.F, a.cv, range(1, a.n + 1))),
           "best_rms": steps_down(np.minimum.accumulate(short)), "feasible": int(len(feas)),
           "copied": info["copied"], "copied_feasible": int((a.cv[:info["copied"]] <= 0).sum()),
           "copied_broken": dict(zip(names, (rec.G[:info["copied"]] > 0).sum(axis=0).tolist())),
           "overhead": [[c[0], float(info["overhead"][c[0]])] for c in rec.calls],
           "front": [{"xc": a.xc[i].tolist(), "glass": a.glass[i].tolist(), "rms": a.F[i, 0], "track": a.F[i, 1]}
                     for i in front]}
    if "predicted" in info:
        out["model"] = model_record(rec, info["predicted"])
    np.savez_compressed(f.with_suffix(".npz"), F=a.F, cv=a.cv, xc=a.xc, glass=a.glass.astype(np.int8), G=rec.G)
    write(f, out)
    return f.stem, info["seconds"]


def steps_down(curve):
    c = np.append(np.inf, curve)
    i = np.flatnonzero(c[1:] < c[:-1])
    return [[int(k) + 1, float(curve[k])] for k in i]


def reference_task(folder, base, target, rep, budget):
    from eclens.algorithms import run_comocatcma
    from eclens.lens import Triplet
    from eclens.problems import LensEvaluator
    from eclens.transfer import TARGETS

    f = Path(folder) / f"reference_{target}_r{rep:02d}.json"
    if f.exists():
        return f.stem, 0.0
    t0 = time.perf_counter()
    ev = LensEvaluator(Triplet(TARGETS[target]), budget)
    seed = int(np.random.SeedSequence([base, TARGET_NAMES.index(target), rep, 9]).generate_state(1)[0])
    run_comocatcma(ev, seed)
    a = ev.archive
    ck = np.unique(np.geomspace(100, budget, 700).round().astype(int))
    short = np.where((a.cv <= 0) & (a.F[:, 1] <= TRACK_CAP), a.F[:, 0], np.inf)
    np.savez_compressed(f.with_suffix(".npz"), F=a.F, cv=a.cv)
    write(f, {"target": target, "rep": rep, "budget": a.n, "checkpoints": ck.tolist(),
              "hv": hv_curve(a.F, a.cv, ck).tolist(), "best_rms": float(short.min()),
              "seconds": time.perf_counter() - t0})
    return f.stem, time.perf_counter() - t0


def with_controls(settings):
    """The settings of the pilot plus those of the two controls."""
    out = dict(settings)
    for name, (_, like) in CONTROLS.items():
        s = settings[like]
        out[name] = {"pop": s["pop"], "offspring": s["batch"], **({"share": s["share"]} if "share" in s else {})}
    return out


def stage(pool, title, fn, tasks, every=25):
    t0 = time.perf_counter()
    futs = [pool.submit(fn, *t) for t in tasks]
    for i, f in enumerate(as_completed(futs), 1):
        r = f.result()
        if i % every == 0 or i == len(futs):
            print(f"{title}: {i}/{len(futs)} done, {time.perf_counter() - t0:.0f} s (last: {r})", flush=True)
    return time.perf_counter() - t0


def main():
    from eclens.variants import VARIANTS

    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=25)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    settings = with_controls(json.loads(SETTINGS_FILE.read_text()))
    names = STRATEGY_NAMES + tuple(CONTROLS)
    base, budget, ref_budget = BASE, 1000, 100_000
    archives, raw, out_dir = ROOT / VARIANTS["clear_stop"].raw, ROOT / "results_raw" / "transfer", ROOT / "results" / "transfer"
    if a.quick:
        a.reps, base, budget, ref_budget = 2, 9302, 200, 3000
        archives = ROOT / "results_pilot" / "transfer" / "archives"
        raw = out_dir = ROOT / "results_pilot" / "transfer_quick"
    for d in (raw, out_dir):
        d.mkdir(parents=True, exist_ok=True)
    reps, seconds = range(a.reps), {}
    with ProcessPoolExecutor(a.workers) as ex:
        seconds["sources"] = stage(ex, "sources", source_task, [(str(archives), str(raw), base, r) for r in reps])
        jobs = [(str(raw), str(raw), base, t, r, n, settings[n], budget) for n in names[::-1]
                for t in TARGET_NAMES for r in reps]
        seconds["strategies"] = stage(ex, "strategies", strategy_task, jobs)
        seconds["reference"] = stage(ex, "reference", reference_task,
                                     [(str(raw), base, t, r, ref_budget) for t in TARGET_NAMES for r in reps])
    runs = [json.loads((raw / f"run_{t}_{n}_r{r:02d}.json").read_text()) for t in TARGET_NAMES for n in names for r in reps]
    refs = [json.loads((raw / f"reference_{t}_r{r:02d}.json").read_text()) for t in TARGET_NAMES for r in reps]
    src = []
    for r in reps:
        s = load_source(raw, r)
        src.append({"rep": r, "front": len(s["front_xc"]), "hv": float(s["hv"]), "evaluations": int(s["evaluations"])})
    data = {"runs": runs, "reference": refs, "sources": src}
    (out_dir / "transfer_runs.json.gz").write_bytes(gzip.compress(json.dumps(data).encode(), 9, mtime=0))
    ver = __import__("importlib.metadata").metadata.version
    env = {"python": platform.python_version(), "platform": platform.platform(), "processor": platform.processor(),
           **{p: ver(p) for p in ("numpy", "scipy", "numba", "pymoo", "cmaes")}, "workers": a.workers,
           "stage_seconds": seconds, "base_seed": base, "replicates": a.reps, "budget": budget,
           "reference_budget": ref_budget, "settings": settings}
    (out_dir / "transfer_environment.json").write_text(json.dumps(env, indent=2) + "\n")
    print(json.dumps(env, indent=2))


if __name__ == "__main__":
    main()
