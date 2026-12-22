"""Statistics of the robustness study (prereg/2026-12-22_robustness.md).

Reads results/robust/robust_runs.json.gz, writes results/robust/summary.md and summary.json.
Main measure: P90 of the RMS spot over 10 000 unseen samples, track <= 60 mm.
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
CAPS = ("45", "50", "55", "60", "70")
MAIN = "60"
NAMES = ("N", "S", "R", "L", "R_mean", "R_cvar", "R_all")
USEFUL = 0.05                              # smallest reduction of P90 called useful


def load(folder):
    runs = json.loads(gzip.decompress((folder / "robust_runs.json.gz").read_bytes()))
    reps = sorted({r["rep"] for r in runs})
    return {(r["strategy"], r["rep"]): r for r in runs}, reps


def values(D, reps, name, cap, what="p90", scale="1", key="designs"):
    """One value per replicate; inf where the strategy has no design for this limit."""
    out = []
    for r in reps:
        o = D[name, r][key][cap]
        if o is None:
            out.append(np.inf)
        elif what in ("rms", "track", "train"):
            out.append(o[what])
        else:
            out.append(o["test"][scale][what])
    return np.array(out, dtype=float)


def log_ratio(a, b):
    """ln(a / b) per replicate; 0 when neither strategy delivered a design."""
    with np.errstate(invalid="ignore", divide="ignore"):
        d = np.log(a) - np.log(b)
    return np.where(np.isinf(a) & np.isinf(b), 0.0, d)


def paired(d, seed=1):
    """Two-sided Wilcoxon signed-rank test (Pratt zeros), median ratio and its bootstrap interval."""
    p = 1.0 if np.all(d == 0) else float(wilcoxon(d, zero_method="pratt", method="approx").pvalue)
    rng = np.random.default_rng(seed)
    boot = np.median(d[rng.integers(0, len(d), (10000, len(d)))], axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975], method="inverted_cdf")
    return {"p": p, "ratio": float(np.exp(np.median(d))), "lo": float(np.exp(lo)), "hi": float(np.exp(hi)),
            "lower": int((d < 0).sum()), "equal": int((d == 0).sum()), "higher": int((d > 0).sum()), "n": len(d)}


def holm(ps):
    order = np.argsort(ps)
    adj = np.empty(len(ps))
    run = 0.0
    for k, i in enumerate(order):
        run = max(run, (len(ps) - k) * ps[i])
        adj[i] = min(run, 1.0)
    return adj.tolist()


def pct(x):
    return f"{100 * (x - 1):+.1f} %"


def show(t):
    return (f"{pct(t['ratio'])} [{pct(t['lo'])}, {pct(t['hi'])}] | {t['lower']} / {t['equal']} / {t['higher']}")


def verdict(t, padj, want_lower=True):
    if padj >= 0.05:
        return "not supported (no significant difference)"
    ok = t["ratio"] < 1 if want_lower else t["ratio"] > 1
    if not ok:
        return "not supported (significant in the other direction)"
    if want_lower and t["ratio"] > 1 - USEFUL:
        return "supported, but the reduction is below 5 % (small)"
    return "supported"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "robust"))
    folder = Path(ap.parse_args().folder)
    D, reps = load(folder)
    v = {n: values(D, reps, n, MAIN) for n in NAMES}
    tests = {
        "T1": paired(log_ratio(v["S"], v["N"])),
        "T2": paired(log_ratio(v["R"], v["S"])),
        "T2c": paired(log_ratio(v["R"], v["L"])),
        "T2b": paired(log_ratio(v["L"], v["S"])),
        "T3S": paired(log_ratio(v["S"], values(D, reps, "S", MAIN, "train"))),
        "T3R": paired(log_ratio(v["R"], values(D, reps, "R", MAIN, "train"))),
    }
    for t, q in zip(tests.values(), holm([t["p"] for t in tests.values()])):
        t["p_holm"] = q
    L = ["# Robustness study: results", "",
         f"{len(reps)} replicates, 1 000 000 units per strategy and replicate, tolerances of `ToleranceModel`, "
         "score on 10 000 unseen samples. All numbers come from `scripts/analyse_robust.py`.", "",
         "## P90 of the RMS spot (um), median [quartiles] over the replicates", "",
         "| Strategy | " + " | ".join(f"track <= {c} mm" for c in CAPS) + " |", "|---|" + "---|" * len(CAPS)]
    table = {}
    for n in NAMES:
        row = []
        for c in CAPS:
            q = np.quantile(values(D, reps, n, c), [0.25, 0.5, 0.75], method="inverted_cdf")
            table[f"{n}_{c}"] = q.tolist()
            row.append(f"{q[1]:.3f} [{q[0]:.3f}, {q[2]:.3f}]")
        L.append(f"| {n} | " + " | ".join(row) + " |")
    L += ["", "## Pre-registered tests at track <= 60 mm", "",
          "Ratio of P90 values per replicate: median change [95 % bootstrap interval]. Counts: replicates in which "
          "the first strategy is lower / equal / higher.", "",
          "| Test | Comparison | Change | Counts | p | p (Holm) | Outcome |", "|---|---|---|---|---|---|---|"]
    desc = {"T1": "S against N", "T2": "R against S", "T2c": "R against L (same search, without the errors)",
            "T2b": "L against S",
            "T3S": "S: unseen P90 against the P90 seen while choosing",
            "T3R": "R: unseen P90 against the P90 seen while optimising"}
    for k, t in tests.items():
        t["outcome"] = verdict(t, t["p_holm"], want_lower=not k.startswith("T3"))
        L.append(f"| {k} | {desc[k]} | {show(t)} | {t['p']:.2g} | {t['p_holm']:.2g} | {t['outcome']} |")
    both = all(tests[k]["outcome"].startswith("supported") for k in ("T2", "T2c"))
    L += ["", "Optimising with the errors inside the loop is called worth it only if T2 and T2c are both supported: "
          + ("they are." if both else "they are not.")]
    pairs = (("S", "N"), ("R", "S"), ("L", "S"), ("R", "L"), ("R_all", "S"), ("R_all", "L"))
    L += ["", "## Descriptive: the same ratios for every track limit", "",
          "| Comparison | " + " | ".join(f"{c} mm" for c in CAPS) + " |", "|---|" + "---|" * len(CAPS)]
    by_cap, by_scale = {}, {}
    for a, b in pairs:
        r = [paired(log_ratio(values(D, reps, a, c), values(D, reps, b, c))) for c in CAPS]
        by_cap[f"{a}/{b}"] = r
        L.append(f"| {a} / {b} | " + " | ".join(f"{pct(t['ratio'])} [{pct(t['lo'])}, {pct(t['hi'])}]" for t in r) + " |")
    step = [paired(log_ratio(values(D, reps, "R", c), values(D, reps, "R", c, key="before"))) for c in CAPS]
    by_cap["R/before"] = step
    L.append("| R / R before its last step | " +
             " | ".join(f"{pct(t['ratio'])} [{pct(t['lo'])}, {pct(t['hi'])}]" for t in step) + " |")
    L += ["", "## Descriptive: other tolerances, same designs, track <= 60 mm", "",
          "| Comparison | half the limits | the model | twice the limits |", "|---|---|---|---|"]
    for a, b in pairs:
        r = [paired(log_ratio(values(D, reps, a, MAIN, scale=s), values(D, reps, b, MAIN, scale=s)))
             for s in ("0.5", "1", "2")]
        by_scale[f"{a}/{b}"] = r
        L.append(f"| {a} / {b} | " + " | ".join(f"{pct(t['ratio'])} [{pct(t['lo'])}, {pct(t['hi'])}]" for t in r) + " |")
    L += ["", "## Descriptive: nominal spot and spread, track <= 60 mm (medians)", "",
          "| Strategy | nominal RMS (um) | mean | P90 | CVaR90 | P90 / nominal | track (mm) | designs scored |",
          "|---|---|---|---|---|---|---|---|"]
    med = lambda x: float(np.quantile(x, 0.5, method="inverted_cdf"))  # noqa: E731
    spread = {}
    for n in NAMES:
        nom = values(D, reps, n, MAIN, "rms")
        row = [med(nom), med(values(D, reps, n, MAIN, "mean")), med(v[n]), med(values(D, reps, n, MAIN, "cvar90")),
               med(v[n] / nom), med(values(D, reps, n, MAIN, "track")),
               med([D[n, r]["risk_evaluations"] for r in reps])]
        spread[n] = row
        L.append(f"| {n} | " + " | ".join(f"{x:.3f}" for x in row[:6]) + f" | {row[6]:.0f} |")
    L += ["", "## T4 (exploratory): does the risk measure change the design? Track <= 60 mm", "",
          "Rows: measure used while optimising. Columns: median ratio to the strategy that optimised the measure "
          "of the column.", "", "| Optimised | mean | P90 | CVaR90 | same glasses as R |", "|---|---|---|---|---|"]
    own = {"mean": "R_mean", "p90": "R", "cvar90": "R_cvar"}
    t4 = {}
    for n in ("R_mean", "R", "R_cvar"):
        row = [paired(log_ratio(values(D, reps, n, MAIN, w), values(D, reps, own[w], MAIN, w))) for w in own]
        same = sum(D[n, r]["designs"][MAIN]["glass"] == D["R", r]["designs"][MAIN]["glass"] for r in reps)
        t4[n] = {"ratios": row, "same_glass": same}
        L.append(f"| {n} | " + " | ".join(pct(t["ratio"]) for t in row) + f" | {same}/{len(reps)} |")
    fails = sum(o["test"][s]["failed"] for r in D.values() for o in r["designs"].values() if o for s in o["test"])
    missing = {n: sum(D[n, r]["designs"][c] is None for r in reps for c in CAPS) for n in NAMES}
    units = {n: [min(D[n, r]["units"] for r in reps), max(D[n, r]["units"] for r in reps)] for n in NAMES}
    L += ["", "## Checks", "", f"- Samples with a failed ray in all the final scores: {fails}.",
          f"- Track limits without a design: {missing}.",
          "- Units spent, smallest and largest: " + "; ".join(f"{n} {a:.0f} to {b:.0f}" for n, (a, b) in units.items()) + "."]
    best = {}
    for n in ("N", "S", "R", "L"):
        i = int(np.argmin(v[n]))
        best[n] = dict(D[n, reps[i]]["designs"][MAIN], rep=reps[i])
    (folder / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    (folder / "summary.json").write_text(json.dumps(
        {"tests": tests, "worth_it": both, "quartiles": table, "by_cap": by_cap, "by_scale": by_scale,
         "medians_60": spread, "t4": t4, "best_60": best, "missing": missing, "units": units}, indent=1) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
