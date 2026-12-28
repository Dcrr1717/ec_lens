"""Independent checks of the reuse study. Writes results/transfer/verification.txt.

1. Every design on the final front of every run is evaluated again: feasible, same objectives.
2. The final hypervolume of every run and of every reference is recomputed with pymoo from the stored evaluations.
3. The best short design of B, D and E on each target is rebuilt in optiland.
4. The copies of B, D and E are designs of the front of their own source run, feasible for the source.
5. One replicate of every strategy is run again: same evaluations, bit by bit.
6. Stability of the eight comparisons: replicates whose removal changes their outcome.
7. The settings were committed before the first main run.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from pymoo.indicators.hv import HV

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from analyse_transfer import HYPOTHESES, NAMES, TARGETS, TITLE, compare, decide, hv, load, outcome  # noqa: E402
from run_transfer import TARGET_NAMES, load_source  # noqa: E402
from verify_clear_stop import best_with_optiland  # noqa: E402

from eclens.lens import Triplet  # noqa: E402
from eclens.transfer import SOURCE_SPEC, STRATEGIES, solve  # noqa: E402
from eclens.transfer import TARGETS as SPECS  # noqa: E402


def pymoo_hv(F, cv):
    F = F[cv <= 0]
    Z = np.stack([np.log10(F[:, 0]) / 2.0, (F[:, 1] - 30.0) / 60.0], axis=1)
    return float(HV(ref_point=np.array([1.0, 1.0]))(Z[np.all(Z < 1, axis=1)])) if np.any(np.all(Z < 1, axis=1)) else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "transfer"))
    ap.add_argument("--raw", default=str(ROOT / "results_raw" / "transfer"))
    a = ap.parse_args()
    folder, raw = Path(a.folder), Path(a.raw)
    D, refs, _, reps = load(folder)
    env = json.loads((folder / "transfer_environment.json").read_text())
    N = env["budget"]
    L = ["Verification of the reuse study (scripts/verify_transfer.py)", ""]

    def say(s):
        print(s, flush=True)
        L.append(s)

    n = bad = 0
    dF = worst = worst_ref = 0.0
    short = budget_ok = 0
    for (t, s, r), run in D.items():
        sp = Triplet(SPECS[t])
        z = np.load(raw / f"run_{t}_{s}_r{r:02d}.npz")
        budget_ok += int(len(z["F"]) == N and np.isfinite(z["cv"]).all() and np.isfinite(z["G"]).all())
        worst = max(worst, abs(pymoo_hv(z["F"], z["cv"]) - (run["hv"][-1][1] if run["hv"] else 0.0)))
        if run["front"]:
            ev, _ = sp.evaluate(np.array([o["xc"] for o in run["front"]]), np.array([o["glass"] for o in run["front"]]))
            n += len(run["front"])
            bad += int((~ev.feasible).sum())
            dF = max(dF, np.abs(ev.rms / np.array([o["rms"] for o in run["front"]]) - 1).max(),
                     np.abs(ev.track / np.array([o["track"] for o in run["front"]]) - 1).max())
            short += int((ev.track <= 60).sum())
    for (t, r), ref in refs.items():
        z = np.load(raw / f"reference_{t}_r{r:02d}.npz")
        worst_ref = max(worst_ref, abs(pymoo_hv(z["F"], z["cv"]) - ref["hv"][-1]))
    say(f"1. {n} designs on the final fronts evaluated again: {bad} infeasible; objectives within {dF:.1e} (relative)")
    say(f"2. hypervolume recomputed with pymoo: largest difference {worst:.1e} in {len(D)} runs and {worst_ref:.1e} in "
        f"{len(refs)} references; runs with exactly {N} simulations and no missing value: {budget_ok} of {len(D)}")
    for t in TARGETS:
        sp = Triplet(SPECS[t])
        for s in ("B", "D", "E"):
            o = min((dict(o, rep=r) for r in reps for o in D[t, s, r]["front"] if o["track"] <= 60), key=lambda o: o["rms"], default=None)
            if o is None:
                say(f"3. {TITLE[t]}, {s}: no design with track <= 60 mm")
                continue
            o["glass_names"] = [sp.catalog.names[g] for g in o["glass"]]
            ev, efl, rms, track, clear = best_with_optiland(sp, dict(o, xc=np.array([o["xc"]]), glass=np.array([o["glass"]])))
            say(f"3. {TITLE[t]}, best of {s} (replicate {o['rep']}, {' / '.join(o['glass_names'])}): RMS spot {ev.rms[0]:.6f} um here, "
                f"{rms:.6f} um in optiland; track {ev.track[0]:.6f} and {track:.6f} mm; focal length {efl:.6f} mm; "
                f"clearance to the stop {ev.extra['stop_clearance'].min():.4f} and {clear:.4f} mm")
    wrong = total = infeasible = 0
    source_space = Triplet(SOURCE_SPEC)
    for r in reps:
        src = load_source(raw, r)
        known = {bytes(x) for x in np.column_stack([src["front_xc"], src["front_glass"].astype(float)])}
        for t in TARGETS:
            for s in ("B", "D", "E"):
                z, k = np.load(raw / f"run_{t}_{s}_r{r:02d}.npz"), D[t, s, r]["copied"]
                X = np.column_stack([z["xc"][:k], z["glass"][:k].astype(float)])
                total += k
                wrong += sum(bytes(x) not in known for x in X)
                infeasible += int((~source_space.evaluate(z["xc"][:k], z["glass"][:k].astype(int))[0].feasible).sum())
    say(f"4. {total} copies in the runs of B, D and E: {wrong} are not on the front of their source run, {infeasible} are not feasible for the source")
    r, same = reps[-1], 0
    for t in TARGETS:
        for s in NAMES:
            rec, _ = solve(t, s, [env["base_seed"], TARGET_NAMES.index(t), r], load_source(raw, r) if STRATEGIES[s][0] else None,
                           budget=N, **env["settings"][s])
            z = np.load(raw / f"run_{t}_{s}_r{r:02d}.npz")
            same += int(np.array_equal(rec.archive.F, z["F"]) and np.array_equal(rec.archive.xc, z["xc"])
                        and np.array_equal(rec.archive.glass, z["glass"]))
    say(f"5. replicate {r} run again: {same} of {len(TARGETS) * len(NAMES)} runs are the same, bit by bit")
    V = {(t, s): hv(D, reps, t, s, N) for t in TARGETS for s in NAMES}

    def outcomes(keep):
        T = decide({f"{h} {t}": compare((V[t, x] - V[t, y])[keep]) for h, (x, y) in HYPOTHESES.items() for t in TARGETS})
        return {k: outcome(v) for k, v in T.items()}

    full = outcomes(np.arange(len(reps)))
    out = [outcomes(np.delete(np.arange(len(reps)), i)) for i in range(len(reps))]
    for k, v in full.items():
        say(f"6. {k}: {v}; without one replicate the outcome changes in {sum(o[k] != v for o in out)} of {len(reps)} cases")
    first = min((raw / f"run_{t}_{s}_r{r:02d}.npz").stat().st_mtime for t in TARGETS for s in NAMES for r in reps)
    commit = subprocess.run(["git", "log", "-1", "--format=%h %ct", "--", "prereg/transfer_settings.json"], cwd=ROOT,
                            capture_output=True, text=True).stdout.split()
    say(f"7. settings committed ({commit[0]}) at {datetime.fromtimestamp(int(commit[1])):%Y-%m-%d %H:%M:%S}, first main run finished at "
        f"{datetime.fromtimestamp(first):%Y-%m-%d %H:%M:%S}: {'before' if int(commit[1]) < first else 'AFTER'}")
    (folder / "verification.txt").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
