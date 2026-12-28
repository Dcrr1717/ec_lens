"""Second reuse study: D again, and three changes to it (F, G and K) on 75 new source runs.

Pre-registration: prereg/2026-12-28_better_models.md. Strategies: src/eclens/better.py.
Settings: prereg/better_settings.json, written by --pilot.

    python scripts/run_better.py --pilot       # G with 1 or 10 generations on the model
    python scripts/run_better.py               # 75 replicates, 8 processes; resumes where it stopped
    python scripts/run_better.py --quick       # smoke test into results_pilot/better_quick
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import gzip
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from run_transfer import (PILOT_BASE, ROOT, TARGET_NAMES, TRACK_CAP, hv_curve, load_source, model_record, pilot_source_run,
                          source_task, stage, steps, steps_down, write)

BASE = 20261228
STRATEGY_NAMES = ("D", "F", "G", "K")
SETTINGS_FILE = ROOT / "prereg" / "better_settings.json"
DEPTHS = (1, 10)


def record(rec, predicted):
    """``model_record`` plus the distortion limit and the error of the RMS spot, before simulating."""
    from eclens.transfer import outputs
    out = model_record(rec, predicted)
    n = rec.archive.n
    truth = outputs(rec.archive.F, rec.G)
    idx = np.concatenate([np.arange(a, a + len(m)) for a, m, _ in predicted])
    model = np.concatenate([m for _, m, _ in predicted])[idx < n]
    P = np.concatenate([Y for *_, Y in predicted])[idx < n]
    T = truth[idx[idx < n]]
    for name, m in (("chosen", model), ("free", ~model)):
        out[name]["distortion_right"] = int(((P[m, -1] <= 0) == (T[m, -1] <= 0)).sum())
        out[name]["distortion_ok"] = int((T[m, -1] <= 0).sum())
        out[name]["rms_error"] = float(np.median(np.abs(P[m, 0] - T[m, 0])))
    return out


def better_task(folder, sources, base, target, rep, name, setting, budget, tag=""):
    from eclens.better import solve
    from eclens.objspace import ObjectiveSpace, nondominated

    f = Path(folder) / f"run_{target}_{name}{tag}_r{rep:02d}.json"
    if f.exists():
        return f.stem, 0.0
    rec, info = solve(target, name, [base, TARGET_NAMES.index(target), rep], load_source(sources, rep), budget=budget, **setting)
    a = rec.archive
    feas = np.flatnonzero(a.cv <= 0)
    front = feas[nondominated(ObjectiveSpace().normalise(a.F[feas]))] if len(feas) else feas
    short = np.where((a.cv <= 0) & (a.F[:, 1] <= TRACK_CAP), a.F[:, 0], np.inf)
    out = {"target": target, "strategy": name, "rep": rep, "budget": a.n, "seconds": info["seconds"],
           "hv": steps(hv_curve(a.F, a.cv, range(1, a.n + 1))), "best_rms": steps_down(np.minimum.accumulate(short)),
           "feasible": int(len(feas)), "copied": info["copied"], "copied_feasible": int((a.cv[:info["copied"]] <= 0).sum()),
           "front": [{"xc": a.xc[i].tolist(), "glass": a.glass[i].tolist(), "rms": a.F[i, 0], "track": a.F[i, 1]} for i in front],
           "model": record(rec, info["predicted"])}
    np.savez_compressed(f.with_suffix(".npz"), F=a.F, cv=a.cv, xc=a.xc, glass=a.glass.astype(np.int8), G=rec.G)
    write(f, out)
    return f.stem, info["seconds"]


def pilot(workers):
    base = json.loads((ROOT / "prereg" / "transfer_settings.json").read_text())["D"]
    src, raw = ROOT / "results_pilot" / "transfer", ROOT / "results_pilot" / "better"
    raw.mkdir(parents=True, exist_ok=True)
    reps = range(5)
    with ProcessPoolExecutor(workers) as ex:
        stage(ex, "pilot of G", better_task, [(str(raw), str(src), PILOT_BASE, t, r, "G", dict(base, depth=d), 1000, f"_{d:02d}")
                                              for d in DEPTHS for t in TARGET_NAMES for r in reps], 5)
    H = {}
    for d in DEPTHS:
        for t in TARGET_NAMES:
            runs = [json.loads((raw / f"run_{t}_G_{d:02d}_r{r:02d}.json").read_text()) for r in reps]
            H[d, t] = np.mean([r["hv"][-1][1] if r["hv"] else 0.0 for r in runs]), np.median([r["seconds"] for r in runs])
    mean = {d: np.mean([H[d, t][0] for t in TARGET_NAMES]) for d in DEPTHS}
    best = max(DEPTHS, key=mean.get)
    settings = {s: dict(base) for s in STRATEGY_NAMES}
    settings["G"]["depth"] = best
    SETTINGS_FILE.write_text(json.dumps(settings, indent=2) + "\n", newline="\n")
    L = ["# Pilot of the second reuse study: generations on the model in G", "",
         f"Base seed {PILOT_BASE}, 5 replicates per target, the pilot sources of the first study. Mean HV at 1 000 simulations. Not a "
         "result: it only chooses the setting (in bold). Written by `scripts/run_better.py --pilot`.", "",
         "| Generations | " + " | ".join(TARGET_NAMES) + " | both | median seconds per run |", "|---|---|---|---|---|"]
    for d in DEPTHS:
        b = "**" if d == best else ""
        L.append(f"| {b}{d}{b} | " + " | ".join(f"{H[d, t][0]:.4f}" for t in TARGET_NAMES)
                 + f" | {mean[d]:.4f} | {np.mean([H[d, t][1] for t in TARGET_NAMES]):.1f} |")
    (ROOT / "prereg" / "better_pilot.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=75)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    if a.pilot:
        return pilot(a.workers)
    settings = json.loads(SETTINGS_FILE.read_text()) if SETTINGS_FILE.exists() else {}
    base, budget, source_budget = BASE, 1000, 100_000
    raw, out_dir = ROOT / "results_raw" / "better", ROOT / "results" / "better"
    if a.quick:
        a.reps, base, budget, source_budget = 2, 9302, 150, 6000
        settings = {s: dict(pop=60, depth=10 if s == "G" else 1, share=1.0, batch=10) for s in STRATEGY_NAMES}
        raw = out_dir = ROOT / "results_pilot" / "better_quick"
    archives = raw / "archives"
    for d in (archives, out_dir):
        d.mkdir(parents=True, exist_ok=True)
    reps, seconds = range(a.reps), {}
    with ProcessPoolExecutor(a.workers) as ex:
        seconds["source runs"] = stage(ex, "source runs", pilot_source_run, [(str(archives), base, r, source_budget) for r in reps])
        seconds["sources"] = stage(ex, "sources", source_task, [(str(archives), str(raw), base, r) for r in reps])
        for t in TARGET_NAMES:
            seconds[t] = stage(ex, t, better_task, [(str(raw), str(raw), base, t, r, n, settings[n], budget)
                                                    for n in STRATEGY_NAMES[::-1] for r in reps])
    runs = [json.loads((raw / f"run_{t}_{n}_r{r:02d}.json").read_text()) for t in TARGET_NAMES for n in STRATEGY_NAMES for r in reps]
    src = []
    for r in reps:
        s = load_source(raw, r)
        src.append({"rep": r, "front": len(s["front_xc"]), "hv": float(s["hv"]), "evaluations": int(s["evaluations"])})
    (out_dir / "better_runs.json.gz").write_bytes(gzip.compress(json.dumps({"runs": runs, "sources": src}).encode(), 9, mtime=0))
    ver = __import__("importlib.metadata").metadata.version
    env = {"python": platform.python_version(), "platform": platform.platform(), "processor": platform.processor(),
           **{p: ver(p) for p in ("numpy", "scipy", "numba", "pymoo", "cmaes")}, "workers": a.workers, "stage_seconds": seconds,
           "base_seed": base, "replicates": a.reps, "budget": budget, "source_budget": source_budget, "settings": settings}
    (out_dir / "better_environment.json").write_text(json.dumps(env, indent=2) + "\n", newline="\n")
    print(json.dumps(env, indent=2))


if __name__ == "__main__":
    main()
