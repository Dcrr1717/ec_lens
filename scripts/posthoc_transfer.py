"""Checks of the reuse study decided after seeing its results. Writes results/transfer/posthoc.md and .json.

1. Why some runs end with a hypervolume of zero: the box of the hypervolume starts at 100 um.
2. The same comparisons with a measure that has no such floor: best RMS spot with track <= 60 mm.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from analyse_levels import show, sign_flip
from analyse_robust import log_ratio, paired
from analyse_transfer import HYPOTHESES, NAMES, ROOT, TARGETS, TITLE, at, hv, load


def main():
    folder = ROOT / "results" / "transfer"
    D, _, _, reps = load(folder)
    out = {"zero": {}, "rms": {}}
    L = ["# Reuse study: checks decided after the results", "", "Not pre-registered. All numbers come from "
         "`scripts/posthoc_transfer.py`.", "", "## Runs that end with a hypervolume of zero", "",
         "The hypervolume only counts feasible designs with RMS below 100 um and track below 90 mm. Replicates (of "
         f"{len(reps)}) that end at zero, and how many of them do have feasible designs.", "",
         "| New problem | Strategy | HV = 0 | of these, with feasible designs | median of their best feasible RMS (um) |", "|---|---|---|---|---|"]
    for t in TARGETS:
        for s in NAMES:
            z = [r for r, h in zip(reps, hv(D, reps, t, s, 1000)) if h == 0]
            f = [min(o["rms"] for o in D[t, s, r]["front"]) for r in z if D[t, s, r]["front"]]
            out["zero"][f"{t} {s}"] = [len(z), len(f), float(np.median(f)) if f else None]
            L.append(f"| {TITLE[t]} | {s} | {len(z)} | {len(f)} | {f'{np.median(f):.0f}' if f else '-'} |")
    L += ["", "## Best RMS spot with track <= 60 mm, paired", "",
          "Median change of the RMS spot at 1 000 simulations [95 % bootstrap interval]; lower is better. This measure also "
          "counts the designs above 100 um. The p values are not corrected for several tests.", "",
          "| Comparison | New problem | Change | lower / equal / higher | p Wilcoxon | p permutation |", "|---|---|---|---|---|---|"]
    v = {(t, s): np.array([at(D[t, s, r]["best_rms"], 1000, np.inf) for r in reps]) for t in TARGETS for s in NAMES}
    for a, b in list(HYPOTHESES.values()) + [("D", "A")]:
        for t in TARGETS:
            d = log_ratio(v[t, a], v[t, b])
            x = paired(d)
            finite = d[np.isfinite(d)]
            x["p_perm"], x["without"] = sign_flip(finite), int(len(d) - len(finite))
            out["rms"][f"{a}/{b} {t}"] = x
            L.append(f"| {a} / {b} | {TITLE[t]} | {show(x)} | {x['lower']} / {x['equal']} / {x['higher']} | {x['p']:.2g} | {x['p_perm']:.2g} |")
    L += ["", "A replicate in which only one of the two strategies has such a design counts as an infinite ratio: it enters the median, "
          "the counts and the Wilcoxon test, but not the permutation test of the mean."]
    (folder / "posthoc.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    (folder / "posthoc.json").write_text(json.dumps(out, indent=1) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
