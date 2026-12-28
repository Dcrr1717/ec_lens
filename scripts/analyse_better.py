"""Statistics of the second reuse study (prereg/2026-12-28_better_models.md).

Reads results/better/better_runs.json.gz, writes results/better/summary.md and summary.json.
Same measure, tests and decision rule as ``analyse_transfer``; Holm over the six comparisons.
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from analyse_levels import show
from analyse_robust import log_ratio, paired
from analyse_transfer import ROOT, TARGETS, TITLE, at, compare, decide, hv, outcome, quart

NAMES = ("D", "F", "G", "K")
WHAT = {"D": "copy + Kriging, as in the first study", "F": "D that learns the distortion with its sign",
        "G": "F with Bayesian optimisation", "K": "F with own lengths for the RMS spot, the track and the distortion"}
HYPOTHESES = {"H5": ("F", "D"), "H6": ("G", "F"), "H7": ("K", "F")}
WHOLE = (("G", "D"), ("K", "D"))


def load(folder):
    d = json.loads(gzip.decompress((folder / "better_runs.json.gz").read_bytes()))
    return {(r["target"], r["strategy"], r["rep"]): r for r in d["runs"]}, d["sources"], sorted({r["rep"] for r in d["runs"]})


def interval(x):
    return f"{x['median']:+.4f} [{x['lo']:+.4f}, {x['hi']:+.4f}]"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "better"))
    folder = Path(ap.parse_args().folder)
    D, sources, reps = load(folder)
    env = json.loads((folder / "better_environment.json").read_text())
    N = env["budget"]
    H = {(t, s, n): hv(D, reps, t, s, n) for t in TARGETS for s in NAMES for n in (N // 4, N // 2, N)}
    diff = lambda t, a, b, n=N: compare(H[t, a, n] - H[t, b, n])  # noqa: E731
    tests = decide({f"{h} {t}": diff(t, a, b) for h, (a, b) in HYPOTHESES.items() for t in TARGETS})
    out = {"tests": tests, "whole": {}, "hv": {}, "early": {}, "rms": {}, "best_rms": {}, "model": {}}
    L = ["# Second reuse study: results", "",
         f"{len(reps)} replicates with new source runs, {N} simulations of the new problem per strategy and replicate. Hypervolume (HV): "
         "higher is better. All numbers come from `scripts/analyse_better.py`.", "",
         "Strategies: " + "; ".join(f"**{s}** {WHAT[s]}" for s in NAMES) + ".", "", f"## Pre-registered tests: HV at {N} simulations", "",
         "Median paired difference [95 % bootstrap interval]; replicates higher / equal / lower; p after Holm over the six comparisons, "
         "with the Wilcoxon test and with the permutation test of the mean. Supported: both p below 0.05 and median gain of 0.01 or more.", "",
         "| Hypothesis | New problem | Median difference | Mean | Counts | p Wilcoxon | p permutation | Outcome |", "|---|---|---|---|---|---|---|---|"]
    for h, (a, b) in HYPOTHESES.items():
        for t in TARGETS:
            x = tests[f"{h} {t}"]
            L.append(f"| {h}: {a} higher than {b} | {TITLE[t]} | {interval(x)} | {x['mean']:+.4f} | {x['higher']} / {x['equal']} / {x['lower']} | "
                     f"{x['p_holm']:.2g} | {x['p_perm_holm']:.2g} | {outcome(x)} |")
    L += ["", "## The whole change against D (descriptive, without tests)", "",
          "| Comparison | New problem | Median difference | Mean | Counts |", "|---|---|---|---|---|"]
    for a, b in WHOLE:
        for t in TARGETS:
            x = out["whole"][f"{a}-{b} {t}"] = diff(t, a, b)
            L.append(f"| {a} - {b} | {TITLE[t]} | {interval(x)} | {x['mean']:+.4f} | {x['higher']} / {x['equal']} / {x['lower']} |")
    cols = (N // 4, N // 2, N)
    L += ["", "## HV during the run, median [quartiles]", "", "| New problem | Strategy | " + " | ".join(f"{n} simulations" for n in cols)
          + " | runs with HV = 0 at the end |", "|---|---|---|---|---|---|"]
    for t in TARGETS:
        for s in NAMES:
            q = [quart(H[t, s, n]) for n in cols]
            zero = int((H[t, s, N] == 0).sum())
            out["hv"][f"{t} {s}"] = {"quartiles": [x.tolist() for x in q], "zero": zero}
            L.append(f"| {TITLE[t]} | {s} | " + " | ".join(f"{x[1]:.4f} [{x[0]:.4f}, {x[2]:.4f}]" for x in q) + f" | {zero} |")
    pairs = list(HYPOTHESES.values()) + list(WHOLE)
    L += ["", "Median paired differences at fewer simulations, without tests:", "",
          "| Comparison | New problem | " + " | ".join(f"{n} simulations" for n in cols[:2]) + " |", "|---|---|---|---|"]
    for a, b in pairs:
        for t in TARGETS:
            row = out["early"][f"{a}-{b} {t}"] = [diff(t, a, b, n) for n in cols[:2]]
            L.append(f"| {a} - {b} | {TITLE[t]} | " + " | ".join(interval(x) for x in row) + " |")
    v = {(t, s): np.array([at(D[t, s, r]["best_rms"], N, np.inf) for r in reps]) for t in TARGETS for s in NAMES}
    L += ["", f"## Best RMS spot with track <= 60 mm at {N} simulations (descriptive)", "", "Lower is better.", "",
          "| New problem | Strategy | median (um) | quartiles | replicates without such a design |", "|---|---|---|---|---|"]
    f = lambda x: "none" if np.isinf(x) else f"{x:.2f}"  # noqa: E731
    for t in TARGETS:
        for s in NAMES:
            q, none = quart(v[t, s]), int(np.isinf(v[t, s]).sum())
            out["best_rms"][f"{t} {s}"] = {"quartiles": [None if np.isinf(x) else x for x in q], "none": none}
            L.append(f"| {TITLE[t]} | {s} | {f(q[1])} | {f(q[0])} to {f(q[2])} | {none} |")
    L += ["", "| Comparison | New problem | median change of the RMS | lower / equal / higher |", "|---|---|---|---|"]
    for a, b in pairs:
        for t in TARGETS:
            x = out["rms"][f"{a}/{b} {t}"] = paired(log_ratio(v[t, a], v[t, b]))
            L.append(f"| {a} / {b} | {TITLE[t]} | {show(x)} | {x['lower']} / {x['equal']} / {x['higher']} |")
    L += ["", "## How well the model predicts during the run (medians over the replicates)", "",
          "Every design was predicted before being simulated. Chosen: by the model. Free: taken at random from the proposals. Error of the "
          "RMS spot: median of |log10 predicted - log10 simulated|.", "",
          "| New problem | Strategy | designs | feasible | distortion limit met | that limit predicted right | rank correlation of the RMS | error of the RMS |",
          "|---|---|---|---|---|---|---|---|"]
    for t in TARGETS:
        for s in NAMES:
            for k in ("chosen", "free"):
                m = [D[t, s, r]["model"][k] for r in reps]
                share = lambda q: float(np.median([x[q] / x["n"] for x in m]))  # noqa: E731
                row = [share("feasible"), share("distortion_ok"), share("distortion_right"),
                       float(np.nanmedian([x["rho_rms"] for x in m])), float(np.median([x["rms_error"] for x in m]))]
                out["model"][f"{t} {s} {k}"] = row
                L.append(f"| {TITLE[t]} | {s} | {k} | " + " | ".join(f"{100 * x:.0f} %" for x in row[:3]) + f" | {row[3]:.2f} | {row[4]:.3f} |")
    secs = out["seconds"] = {s: float(np.median([D[t, s, r]["seconds"] for t in TARGETS for r in reps])) for s in NAMES}
    L += ["", "## Checks", "",
          f"- Simulations per run: {min(r['budget'] for r in D.values())} to {max(r['budget'] for r in D.values())}; runs: {len(D)}.",
          f"- Median seconds per run, {env['workers']} runs at once: " + ", ".join(f"{k} {x:.1f}" for k, x in secs.items()) + ".",
          f"- Standard deviation of the paired differences: " + ", ".join(f"{k} {x['sd']:.3f}" for k, x in tests.items()) + ".",
          f"- Source runs: {len(sources)}; median HV {np.median([s['hv'] for s in sources]):.4f}; fronts of {min(s['front'] for s in sources)} to "
          f"{max(s['front'] for s in sources)} designs."]
    (folder / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    (folder / "summary.json").write_text(json.dumps(out, indent=1) + "\n", newline="\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
