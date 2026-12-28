"""Statistics of the reuse study (prereg/2026-12-27_transfer.md).

Reads results/transfer/transfer_runs.json.gz, writes results/transfer/summary.md and summary.json.
Main measure: hypervolume (HV) at 1 000 simulations of the new problem.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from analyse_levels import sign_flip  # noqa: E402
from analyse_robust import holm  # noqa: E402

TARGETS = ("F4", "25deg")
TITLE = {"F4": "F/4, 20 deg", "25deg": "F/5, 25 deg"}
NAMES = ("A", "B", "C", "D", "E")
WHAT = {"A": "from scratch", "B": "copy", "C": "from scratch + Kriging", "D": "copy + Kriging",
        "E": "copy + Kriging that learns from the source"}
HYPOTHESES = {"H1": ("B", "A"), "H2": ("C", "A"), "H3": ("D", "B"), "H4": ("E", "D")}
CONTROLS = {"D": "B0", "C": "A0"}         # the same without the model, same population and batch
USEFUL = 0.01                              # smallest median gain of HV called useful
ALPHA = 0.05
SOURCE_COST = 100_000


def load(folder):
    d = json.loads(gzip.decompress((folder / "transfer_runs.json.gz").read_bytes()))
    runs = {(r["target"], r["strategy"], r["rep"]): r for r in d["runs"]}
    refs = {(r["target"], r["rep"]): r for r in d["reference"]}
    return runs, refs, d["sources"], sorted({r["rep"] for r in d["runs"]})


def at(steps, n, empty):
    """Value of a curve stored by its changes after n simulations."""
    v = empty
    for k, x in steps:
        if k > n:
            break
        v = x
    return v


def hv(D, reps, t, s, n):
    return np.array([at(D[t, s, r]["hv"], n, 0.0) for r in reps])


def quart(x):
    return np.quantile(np.asarray(x, dtype=float), [0.25, 0.5, 0.75], method="inverted_cdf")


def compare(d):
    """Both paired tests of a difference, its median with a bootstrap interval, and the counts."""
    p = 1.0 if np.all(d == 0) else float(wilcoxon(d, zero_method="pratt", method="approx").pvalue)
    rng = np.random.default_rng(1)
    boot = np.median(d[rng.integers(0, len(d), (10_000, len(d)))], axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975], method="inverted_cdf")
    return {"p": p, "p_perm": sign_flip(d), "median": float(np.median(d)), "lo": float(lo), "hi": float(hi),
            "mean": float(d.mean()), "sd": float(d.std(ddof=1)), "higher": int((d > 0).sum()), "equal": int((d == 0).sum()),
            "lower": int((d < 0).sum()), "n": len(d)}


def decide(tests):
    for p in ("p", "p_perm"):
        for t, q in zip(tests.values(), holm([t[p] for t in tests.values()])):
            t[p + "_holm"] = q
    for t in tests.values():
        t["significant"] = bool(t["p_holm"] < ALPHA and t["p_perm_holm"] < ALPHA)
        t["supported"] = bool(t["significant"] and t["median"] >= USEFUL)
    return tests


def outcome(t):
    if t["supported"]:
        return "supported"
    if t["significant"]:
        return "significant, but the median gain is below 0.01" if t["median"] > 0 else "significant in the other direction"
    return "no difference detected"


def needed(ref, h):
    """First stored checkpoint at which the reference reaches the hypervolume h (inf if it never does, 0 if h is 0)."""
    if h <= 0:
        return 0.0
    k = np.flatnonzero(np.array(ref["hv"]) >= h)
    return float(ref["checkpoints"][k[0]]) if len(k) else np.inf


def first_reach(steps, h):
    return next((k for k, x in steps if x >= h), np.inf)


def break_even(fast, slow, budget):
    """Cost per simulation (s) from which ``fast`` (with the model) beats ``slow`` (without) to its final HV."""
    n = first_reach(fast["hv"], at(slow["hv"], budget, 0.0))
    if n >= budget:
        return n, np.inf
    return n, max(at([[k + 1, x] for k, x in fast["overhead"]], n, 0.0) - slow["overhead"][-1][1], 0.0) / (budget - n)


def num(x, f="{:.0f}"):
    return "never" if np.isinf(x) else f.format(x).replace(",", " ")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "transfer"))
    folder = Path(ap.parse_args().folder)
    D, refs, sources, reps = load(folder)
    env = json.loads((folder / "transfer_environment.json").read_text())
    N = env["budget"]
    H = {(t, s, n): hv(D, reps, t, s, n) for t in TARGETS for s in NAMES for n in (N // 4, N // 2, N)}
    tests = decide({f"{h} {t}": compare(H[t, a, N] - H[t, b, N]) for h, (a, b) in HYPOTHESES.items() for t in TARGETS})
    out = {"tests": tests}
    L = ["# Reuse study: results", "",
         f"{len(reps)} replicates, {N} simulations of the new problem per strategy and replicate. Hypervolume (HV): higher is "
         "better. All numbers come from `scripts/analyse_transfer.py`.", "",
         "Strategies: " + "; ".join(f"**{s}** {WHAT[s]}" for s in NAMES) + ".", "",
         f"## Pre-registered tests: HV at {N} simulations", "",
         "Median paired difference [95 % bootstrap interval]; replicates higher / equal / lower; p after Holm over the eight "
         "comparisons, with the Wilcoxon test and with the permutation test of the mean. Supported: both p below 0.05 and "
         "median gain of 0.01 or more.", "",
         "| Hypothesis | New problem | Median difference | Counts | p Wilcoxon | p permutation | Outcome |",
         "|---|---|---|---|---|---|---|"]
    for h, (a, b) in HYPOTHESES.items():
        for t in TARGETS:
            x = tests[f"{h} {t}"]
            L.append(f"| {h}: {a} higher than {b} | {TITLE[t]} | {x['median']:+.4f} [{x['lo']:+.4f}, {x['hi']:+.4f}] | "
                     f"{x['higher']} / {x['equal']} / {x['lower']} | {x['p_holm']:.2g} | {x['p_perm_holm']:.2g} | {outcome(x)} |")
    L += ["", "## HV during the run, median [quartiles]", "",
          "| New problem | Strategy | " + " | ".join(f"{n} simulations" for n in (N // 4, N // 2, N)) + " |", "|---|---|---|---|---|"]
    out["hv"] = {}
    for t in TARGETS:
        for s in NAMES:
            q = [quart(H[t, s, n]) for n in (N // 4, N // 2, N)]
            out["hv"][f"{t} {s}"] = [x.tolist() for x in q]
            L.append(f"| {TITLE[t]} | {s} | " + " | ".join(f"{x[1]:.4f} [{x[0]:.4f}, {x[2]:.4f}]" for x in q) + " |")
    L += ["", "Median paired differences at fewer simulations, without tests:", "",
          "| Comparison | New problem | " + " | ".join(f"{n} simulations" for n in (N // 4, N // 2)) + " |", "|---|---|---|---|"]
    out["early"] = {}
    for h, (a, b) in HYPOTHESES.items():
        for t in TARGETS:
            row = [compare(H[t, a, n] - H[t, b, n]) for n in (N // 4, N // 2)]
            out["early"][f"{h} {t}"] = row
            L.append(f"| {a} - {b} | {TITLE[t]} | " + " | ".join(
                f"{x['median']:+.4f} [{x['lo']:+.4f}, {x['hi']:+.4f}]" for x in row) + " |")
    L += ["", "## Is it the model or the settings? (descriptive, without tests)", "",
          "The pilot gave the strategies with and without the model different populations. A0 and B0 are A and B with the "
          "population, copies and simulations per iteration of C and D. Median HV and median paired difference.", "",
          "| New problem | Comparison | HV of the control | Difference | Counts |", "|---|---|---|---|---|"]
    out["controls"] = {}
    for a, b in CONTROLS.items():
        for t in TARGETS:
            h0 = hv(D, reps, t, b, N)
            x = compare(H[t, a, N] - h0)
            out["controls"][f"{a}-{b} {t}"] = dict(x, control_hv=quart(h0).tolist())
            L.append(f"| {TITLE[t]} | {a} - {b} | {quart(h0)[1]:.4f} | {x['median']:+.4f} [{x['lo']:+.4f}, {x['hi']:+.4f}] | "
                     f"{x['higher']} / {x['equal']} / {x['lower']} |")
    L += ["", f"## Best RMS spot with track <= 60 mm at {N} simulations", "",
          "| New problem | Strategy | median (um) | quartiles | replicates without such a design |", "|---|---|---|---|---|"]
    out["best_rms"] = {}
    for t in TARGETS:
        for s in NAMES:
            v = np.array([at(D[t, s, r]["best_rms"], N, np.inf) for r in reps])
            q = quart(v)
            out["best_rms"][f"{t} {s}"] = {"quartiles": [None if np.isinf(x) else x for x in q], "none": int(np.isinf(v).sum())}
            f = lambda x: "none" if np.isinf(x) else f"{x:.2f}"  # noqa: E731
            L.append(f"| {TITLE[t]} | {s} | {f(q[1])} | {f(q[0])} to {f(q[2])} | {np.isinf(v).sum()} |")
    R = env["reference_budget"]
    L += ["", f"## Against the reference: COMO-CatCMAwM from scratch, {R} evaluations", "",
          "Evaluations that the reference of the same replicate needs to reach the final HV of each strategy, median [quartiles]. "
          "The last column charges the source run: new problems of this kind needed before the "
          f"{SOURCE_COST} evaluations of the source are recovered, with the median saving.", "",
          "| New problem | Strategy | evaluations of the reference | never reached | new problems to recover the source |",
          "|---|---|---|---|---|"]
    out["reference"] = {}
    for t in TARGETS:
        final = quart([refs[t, r]["hv"][-1] for r in reps])
        out["reference"][t] = {"final_hv": final.tolist(), "best_rms": quart([refs[t, r]["best_rms"] for r in reps]).tolist()}
        for s in NAMES:
            v = np.array([needed(refs[t, r], h) for r, h in zip(reps, H[t, s, N])])
            q = quart(v)
            saved = q[1] - N
            back = ("nothing to recover" if s in "AC" else "never" if saved <= 0 else "cannot be measured" if np.isinf(saved)
                    else f"{int(np.ceil(SOURCE_COST / saved))}")
            out["reference"][f"{t} {s}"] = {"quartiles": [None if np.isinf(x) else x for x in q], "never": int(np.isinf(v).sum()),
                                            "problems": None if s in "AC" or saved <= 0 or np.isinf(saved) else SOURCE_COST / saved}
            L.append(f"| {TITLE[t]} | {s} | {num(q[1])} [{num(q[0])}, {num(q[2])}] | {np.isinf(v).sum()} | {back} |")
    L += [""] + [f"- Final HV of the reference, {TITLE[t]}: median {out['reference'][t]['final_hv'][1]:.4f}; best RMS with track <= "
                 f"60 mm: {out['reference'][t]['best_rms'][1]:.2f} um." for t in TARGETS]
    L += ["", "## From what cost per simulation Kriging pays off", "",
          "Simulations with which the strategy with Kriging reaches the final HV of the one without it, and cost per simulation "
          "from which that saves time. Medians [quartiles]. Computing time measured with "
          f"{env['workers']} runs at once, so it is an upper estimate.", "",
          "| Comparison | New problem | simulations needed | cost per simulation (s) | replicates that never reach it |", "|---|---|---|---|---|"]
    out["break_even"] = {}
    for a, b in (("D", "B"), ("E", "B"), ("C", "A")):
        for t in TARGETS:
            v = np.array([break_even(D[t, a, r], D[t, b, r], N) for r in reps], dtype=float)
            n, c = quart(v[:, 0]), quart(v[:, 1])
            out["break_even"][f"{a}/{b} {t}"] = {"simulations": [None if np.isinf(x) else x for x in n],
                                                 "seconds": [None if np.isinf(x) else x for x in c], "never": int(np.isinf(v[:, 1]).sum())}
            L.append(f"| {a} against {b} | {TITLE[t]} | {num(n[1])} [{num(n[0])}, {num(n[2])}] | {num(c[1], '{:.3f}')} "
                     f"[{num(c[0], '{:.3f}')}, {num(c[2], '{:.3f}')}] | {np.isinf(v[:, 1]).sum()} |")
    L += ["", "## How well the model predicts during the run (medians over the replicates)", "",
          "Every design was predicted before being simulated. Chosen: by the model. Free: taken at random from the proposals. "
          "Rank correlation between predicted and simulated values; share of designs whose feasibility was predicted right; "
          "share that is feasible.", "",
          "| New problem | Strategy | RMS, chosen | RMS, free | track, free | feasibility right, chosen | free | feasible, chosen | free |",
          "|---|---|---|---|---|---|---|---|---|"]
    out["model"] = {}
    for t in TARGETS:
        for s in ("C", "D", "E"):
            m = [D[t, s, r]["model"] for r in reps]
            g = lambda k, q: float(np.nanmedian([x[k][q] for x in m]))  # noqa: E731
            share = lambda k, q: float(np.median([x[k][q] / x[k]["n"] for x in m]))  # noqa: E731
            row = [g("chosen", "rho_rms"), g("free", "rho_rms"), g("free", "rho_track"), share("chosen", "right"),
                   share("free", "right"), share("chosen", "feasible"), share("free", "feasible")]
            out["model"][f"{t} {s}"] = row
            L.append(f"| {TITLE[t]} | {s} | " + " | ".join(f"{x:.2f}" for x in row[:3]) + " | "
                     + " | ".join(f"{100 * x:.0f} %" for x in row[3:]) + " |")
    L += ["", "## What happens to the copied designs", ""]
    out["copies"] = {}
    for t in TARGETS:
        b = [D[t, "B", r] for r in reps]
        share = quart([x["copied_feasible"] / x["copied"] for x in b])
        broken = {k: float(np.median([x["copied_broken"][k] / x["copied"] for x in b])) for k in b[0]["copied_broken"]}
        broken = {k: v for k, v in sorted(broken.items(), key=lambda q: -q[1]) if v > 0}
        out["copies"][t] = {"copied": int(np.median([x["copied"] for x in b])), "feasible": share.tolist(), "broken": broken}
        L.append(f"- {TITLE[t]}: {out['copies'][t]['copied']} copies per run of B; feasible in the new problem: median "
                 f"{100 * share[1]:.1f} % [{100 * share[0]:.1f}, {100 * share[2]:.1f}]. Constraints broken (median share of the "
                 "copies): " + ", ".join(f"{k} {100 * v:.0f} %" for k, v in broken.items()) + ".")
    feas = {f"{t} {s}": float(np.median([D[t, s, r]["feasible"] / N for r in reps])) for t in TARGETS for s in NAMES}
    secs = {s: float(np.median([D[t, s, r]["seconds"] for t in TARGETS for r in reps])) for s in NAMES}
    out.update(feasible=feas, seconds=secs, front_sizes=[s["front"] for s in sources])
    zero = {f"{t} {s}": int((H[t, s, N] == 0).sum()) for t in TARGETS for s in NAMES}
    out["zero_hv"] = zero
    L += ["", "## Checks", "",
          f"- Simulations per run: {min(r['budget'] for r in D.values())} to {max(r['budget'] for r in D.values())}; runs: {len(D)}.",
          "- Feasible designs, median share of the run: " + "; ".join(f"{k} {100 * v:.0f} %" for k, v in feas.items()) + ".",
          "- Runs that end with HV = 0: " + ("; ".join(f"{k} {v}" for k, v in zero.items() if v) or "none") + ".",
          "- Median seconds per run: " + ", ".join(f"{k} {v:.1f}" for k, v in secs.items()) + ".",
          f"- Size of the source fronts: {min(out['front_sizes'])} to {max(out['front_sizes'])} designs; HV of the source runs: median "
          f"{np.median([s['hv'] for s in sources]):.4f}."]
    (folder / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    (folder / "summary.json").write_text(json.dumps(out, indent=1) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
