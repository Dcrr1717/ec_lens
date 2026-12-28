"""Pilot of the reuse study: twelve settings per strategy, five replicates, both targets.

Follows prereg/2026-12-27_transfer.md. Writes prereg/transfer_settings.json and
prereg/transfer_pilot.md. Raw results stay in results_pilot/transfer (not versioned).
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from run_transfer import (PILOT_BASE, ROOT, SETTINGS_FILE, STRATEGY_NAMES, TARGET_NAMES, pilot_source_run, source_task,
                          stage, strategy_task)

REUSE = [dict(pop=p, depth=g, share=s, batch=10) for p, g, s in product((20, 50, 100), (1, 10), (0.5, 1.0))]
GRID = {
    "A": [dict(pop=p, offspring=o or p) for p, o in product((20, 30, 50, 100), (5, 10, None))],
    "B": [dict(pop=p, share=s, offspring=o or p) for p, s, o in product((20, 50, 100), (0.5, 1.0), (10, None))],
    "C": [dict(pop=p, depth=g, batch=b) for p, g, b in product((20, 50, 100), (1, 10), (10, 20))],
    "D": REUSE,
    "E": REUSE,
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--reps", type=int, default=5)
    a = ap.parse_args()
    assert all(len(g) == 12 for g in GRID.values())
    raw = ROOT / "results_pilot" / "transfer"
    (raw / "archives").mkdir(parents=True, exist_ok=True)
    reps = range(a.reps)
    with ProcessPoolExecutor(a.workers) as ex:
        stage(ex, "pilot source runs", pilot_source_run, [(str(raw / "archives"), PILOT_BASE, r) for r in reps], 1)
        stage(ex, "sources", source_task, [(str(raw / "archives"), str(raw), PILOT_BASE, r) for r in reps], 5)
        stage(ex, "settings", strategy_task,
              [(str(raw), str(raw), PILOT_BASE, t, r, n, s, 1000, f"_{k:02d}") for n in STRATEGY_NAMES[::-1]
               for k, s in enumerate(GRID[n]) for t in TARGET_NAMES for r in reps], 60)
    H = {}
    for n in STRATEGY_NAMES:
        for k in range(12):
            for t in TARGET_NAMES:
                runs = [json.loads((raw / f"run_{t}_{n}_{k:02d}_r{r:02d}.json").read_text()) for r in reps]
                H[n, k, t] = np.array([r["hv"][-1][1] if r["hv"] else 0.0 for r in runs])
    best, L = {}, ["# Pilot of the reuse study: settings compared", "",
                   f"Base seed {PILOT_BASE}, {a.reps} replicates per target. Mean HV at 1 000 simulations. Not a result: it only "
                   "chooses the settings (the highest mean over both targets, in bold). Written by `scripts/pilot_transfer.py`.", ""]
    for n in STRATEGY_NAMES:
        mean = [np.mean([H[n, k, t].mean() for t in TARGET_NAMES]) for k in range(12)]
        b = int(np.argmax(mean))
        best[n] = GRID[n][b]
        L += [f"## {n}", "", "| Setting | " + " | ".join(TARGET_NAMES) + " | both |", "|---|---|---|---|"]
        for k, s in enumerate(GRID[n]):
            row = "| " + ", ".join(f"{q} {v}" for q, v in s.items()) + " | " + " | ".join(
                f"{H[n, k, t].mean():.4f}" for t in TARGET_NAMES) + f" | {mean[k]:.4f} |"
            L.append(row if k != b else "| " + " | ".join(f"**{c.strip()}**" for c in row.strip("| ").split("|")) + " |")
        L.append("")
    SETTINGS_FILE.write_text(json.dumps(best, indent=2) + "\n")
    (ROOT / "prereg" / "transfer_pilot.md").write_text("\n".join(L), encoding="utf-8", newline="\n")
    print("\n".join(L))
    print(json.dumps(best, indent=2))


if __name__ == "__main__":
    main()
