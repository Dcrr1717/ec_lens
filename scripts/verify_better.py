"""Independent checks of the second reuse study. Writes results/better/verification.txt."""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path

import numpy as np

from analyse_better import HYPOTHESES, NAMES, load
from analyse_transfer import ROOT, TARGETS, TITLE, compare, decide, hv, outcome
from run_transfer import TARGET_NAMES, load_source
from verify_clear_stop import best_with_optiland
from verify_transfer import pymoo_hv

from eclens.better import solve
from eclens.lens import Triplet
from eclens.transfer import SOURCE_SPEC
from eclens.transfer import TARGETS as SPECS


def again(raw, t, s, r, seed, budget, setting):
    rec, _ = solve(t, s, seed, load_source(raw, r), budget=budget, **setting)
    z = np.load(Path(raw) / f"run_{t}_{s}_r{r:02d}.npz")
    return bool(np.array_equal(rec.archive.F, z["F"]) and np.array_equal(rec.archive.xc, z["xc"])
                and np.array_equal(rec.archive.glass, z["glass"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "better"))
    ap.add_argument("--raw", default=str(ROOT / "results_raw" / "better"))
    a = ap.parse_args()
    folder, raw = Path(a.folder), Path(a.raw)
    D, _, reps = load(folder)
    env = json.loads((folder / "better_environment.json").read_text())
    N = env["budget"]
    L = ["Verification of the second reuse study (scripts/verify_better.py)", ""]

    def say(s):
        print(s, flush=True)
        L.append(s)

    n = bad = ok = same_start = copies = foreign = infeasible = 0
    dF = worst = 0.0
    source_space = Triplet(SOURCE_SPEC)
    for (t, s, r), run in D.items():
        z = np.load(raw / f"run_{t}_{s}_r{r:02d}.npz")
        ok += int(len(z["F"]) == N and np.isfinite(z["cv"]).all() and np.isfinite(z["G"]).all())
        worst = max(worst, abs(pymoo_hv(z["F"], z["cv"]) - (run["hv"][-1][1] if run["hv"] else 0.0)))
        if run["front"]:
            ev, _ = Triplet(SPECS[t]).evaluate(np.array([o["xc"] for o in run["front"]]), np.array([o["glass"] for o in run["front"]]))
            n += len(run["front"])
            bad += int((~ev.feasible).sum())
            dF = max(dF, np.abs(ev.rms / np.array([o["rms"] for o in run["front"]]) - 1).max(),
                     np.abs(ev.track / np.array([o["track"] for o in run["front"]]) - 1).max())
        k = run["copied"]
        if s == "D":
            src = load_source(raw, r)
            known = {bytes(x) for x in np.column_stack([src["front_xc"], src["front_glass"].astype(float)])}
            copies += k
            foreign += sum(bytes(x) not in known for x in np.column_stack([z["xc"][:k], z["glass"][:k].astype(float)]))
            infeasible += int((~source_space.evaluate(z["xc"][:k], z["glass"][:k].astype(int))[0].feasible).sum())
        else:
            d = np.load(raw / f"run_{t}_D_r{r:02d}.npz")
            same_start += int(np.array_equal(z["xc"][:k], d["xc"][:k]) and np.array_equal(z["glass"][:k], d["glass"][:k]))
    say(f"1. {n} designs on the final fronts evaluated again: {bad} infeasible; objectives within {dF:.1e} (relative)")
    say(f"2. hypervolume recomputed with pymoo: largest difference {worst:.1e} in {len(D)} runs; runs with exactly {N} simulations and no "
        f"missing value: {ok} of {len(D)}")
    for t in TARGETS:
        sp = Triplet(SPECS[t])
        for s in NAMES:
            o = min((dict(o, rep=r) for r in reps for o in D[t, s, r]["front"] if o["track"] <= 60), key=lambda o: o["rms"], default=None)
            if o is None:
                say(f"3. {TITLE[t]}, {s}: no design with track <= 60 mm")
                continue
            o["glass_names"] = [sp.catalog.names[g] for g in o["glass"]]
            ev, efl, rms, track, clear = best_with_optiland(sp, dict(o, xc=np.array([o["xc"]]), glass=np.array([o["glass"]])))
            say(f"3. {TITLE[t]}, best of {s} (replicate {o['rep']}, {' / '.join(o['glass_names'])}): RMS spot {ev.rms[0]:.6f} um here, "
                f"{rms:.6f} um in optiland; track {ev.track[0]:.6f} and {track:.6f} mm; focal length {efl:.6f} mm")
    say(f"4. F, G and K start from the copies of D in {same_start} of {len(TARGETS) * len(reps) * (len(NAMES) - 1)} runs; of {copies} copies, "
        f"{foreign} are not on the front of their source run and {infeasible} are not feasible for the source")
    r = reps[-1]
    with ProcessPoolExecutor(env["workers"]) as ex:
        f = [ex.submit(again, str(raw), t, s, r, [env["base_seed"], TARGET_NAMES.index(t), r], N, env["settings"][s]) for t in TARGETS for s in NAMES]
        say(f"5. replicate {r} run again: {sum(x.result() for x in f)} of {len(f)} runs are the same, bit by bit")
    V = {(t, s): hv(D, reps, t, s, N) for t in TARGETS for s in NAMES}

    def outcomes(keep):
        T = decide({f"{h} {t}": compare((V[t, x] - V[t, y])[keep]) for h, (x, y) in HYPOTHESES.items() for t in TARGETS})
        return {k: outcome(v) for k, v in T.items()}

    everything = np.arange(len(reps))
    full = outcomes(everything)
    out = [outcomes(np.delete(everything, i)) for i in everything]
    for k, v in full.items():
        say(f"6. {k}: {v}; without one replicate the outcome changes in {sum(o[k] != v for o in out)} of {len(reps)} cases")
    first = min((raw / f"run_{t}_{s}_r{r:02d}.npz").stat().st_mtime for t in TARGETS for s in NAMES for r in reps)
    for p in ("prereg/better_settings.json", "scripts/analyse_better.py"):
        c = subprocess.run(["git", "log", "-1", "--format=%h %ct", "--", p], cwd=ROOT, capture_output=True, text=True).stdout.split()
        if c:
            say(f"7. {p} committed ({c[0]}) at {datetime.fromtimestamp(int(c[1])):%Y-%m-%d %H:%M:%S}, first main run finished at "
                f"{datetime.fromtimestamp(first):%Y-%m-%d %H:%M:%S}: {'before' if int(c[1]) < first else 'AFTER'}")
    (folder / "verification.txt").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
