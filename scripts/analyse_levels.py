"""Statistics of the study of error levels (prereg/2026-12-22_error_levels.md).

Reads results/levels/levels_runs.json.gz, writes results/levels/summary.md and summary.json.
Main measure: P90 of the RMS spot over 10 000 unseen samples, at the level the strategy
worked for, refocused and with the image plane turned, track <= 60 mm.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from analyse_robust import holm, log_ratio, paired, pct  # noqa: E402

CAPS = ("45", "50", "55", "60", "70")
MAIN = "60"
NAMES = ("S", "L", "R")
LEVELS = (1.0, 2.0, 4.0)
USEFUL = 0.05                              # smallest reduction of P90 called useful
ALPHA = 0.05


def load(folder):
    runs = json.loads(gzip.decompress((folder / "levels_runs.json.gz").read_bytes()))
    return {(r["strategy"], r["level"], r["rep"]): r for r in runs}, sorted({r["rep"] for r in runs})


def values(D, reps, name, level, cap=MAIN, what="p90", test="own", key="designs"):
    """One value per replicate; inf where the strategy has no design for this limit."""
    out = []
    for r in reps:
        o = D[name, level, r][key][cap]
        out.append(np.inf if o is None else o[what] if what in ("rms", "track", "train") else o["test"][test][what])
    return np.array(out, dtype=float)


def sign_flip(d, n=200_000, seed=2):
    """Two-sided permutation test of a zero mean: random signs, n draws plus the observed one."""
    if np.all(d == 0):
        return 1.0
    rng = np.random.default_rng(seed)
    obs = abs(d.sum()) * (1 - 1e-12)
    hits = 0
    for _ in range(n // 10_000):
        s = rng.integers(0, 2, (10_000, len(d)), dtype=np.int8) * 2 - 1
        hits += int((np.abs(s @ d) >= obs).sum())
    return (hits + 1) / (n + 1)


def test(d):
    return dict(paired(d), p_perm=sign_flip(d))


def med(x):
    return float(np.quantile(x, 0.5, method="inverted_cdf"))


def show(t):
    return f"{pct(t['ratio'])} [{pct(t['lo'])}, {pct(t['hi'])}]"


def counts(t):
    return f"{t['lower']} / {t['equal']} / {t['higher']}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "levels"))
    folder = Path(ap.parse_args().folder)
    D, reps = load(folder)
    v = {(n, k): values(D, reps, n, k) for n in NAMES for k in LEVELS}
    lr = {(a, b, k): log_ratio(v[a, k], v[b, k]) for a, b in (("R", "L"), ("R", "S"), ("L", "S")) for k in LEVELS}
    tests = {f"R/{b} x{k:g}": test(lr["R", b, k]) for k in LEVELS for b in ("L", "S")}
    tests["H3"] = test(lr["R", "L", 4.0] - lr["R", "L", 1.0])
    for p in ("p", "p_perm"):
        for t, q in zip(tests.values(), holm([t[p] for t in tests.values()])):
            t[p + "_holm"] = q
    for t in tests.values():
        t["significant"] = t["p_holm"] < ALPHA and t["p_perm_holm"] < ALPHA
        t["lower_and_useful"] = bool(t["significant"] and t["ratio"] <= 1 - USEFUL)
    worth = {f"x{k:g}": tests[f"R/L x{k:g}"]["lower_and_useful"] and tests[f"R/S x{k:g}"]["lower_and_useful"]
             for k in LEVELS}
    t1 = tests["R/L x1"]
    H = {"H1": t1["lo"] > 1 - USEFUL and t1["hi"] < 1 + USEFUL, "H2": tests["R/L x4"]["lower_and_useful"],
         "H3": bool(tests["H3"]["significant"] and tests["H3"]["ratio"] < 1)}
    L = ["# Study of error levels: results", "",
         f"{len(reps)} replicates, at most 1 000 000 units per strategy, replicate and level. P90 of the RMS spot over "
         "10 000 unseen samples at the level each strategy worked for, refocused and with the image plane turned. "
         "All numbers come from `scripts/analyse_levels.py`.", "",
         "## Pre-registered tests, track <= 60 mm", "",
         "Median change of the P90 [95 % bootstrap interval]; replicates lower / equal / higher; p after Holm over the "
         "seven tests, with the Wilcoxon test and with the permutation test of the mean.", "",
         "| Comparison | Change | Counts | p Wilcoxon | p permutation | both < 0.05 | lower by 5 % or more |",
         "|---|---|---|---|---|---|---|"]
    for n, t in tests.items():
        name = "H3: R/L at x4 divided by R/L at x1" if n == "H3" else n
        L.append(f"| {name} | {show(t)} | {counts(t)} | {t['p_holm']:.2g} | {t['p_perm_holm']:.2g} | "
                 f"{'yes' if t['significant'] else 'no'} | {'yes' if t['lower_and_useful'] else 'no'} |")
    say = {True: "supported", False: "not supported"}
    L += ["", f"- H1 (at x1, R and L differ by less than 5 %: the interval lies inside +-5 %): {say[H['H1']]}.",
          f"- H2 (at x4, R is lower than L by 5 % or more, both tests significant): {say[H['H2']]}.",
          f"- H3 (the advantage of R over L grows from x1 to x4, both tests significant): {say[H['H3']]}.",
          "- Decision rule, optimising with the errors is worth it: "
          + "; ".join(f"{k}: {'yes' if w else 'no'}" for k, w in worth.items()) + "."]
    L += ["", "## P90 (um), median [quartiles] over the replicates", "",
          "| Level | Strategy | " + " | ".join(f"track <= {c} mm" for c in CAPS) + " |", "|---|---|" + "---|" * len(CAPS)]
    table = {}
    for k in LEVELS:
        for n in NAMES:
            q = [np.quantile(values(D, reps, n, k, c), [0.25, 0.5, 0.75], method="inverted_cdf") for c in CAPS]
            table[f"{n} x{k:g}"] = [x.tolist() for x in q]
            L.append(f"| x{k:g} | {n} | " + " | ".join(f"{x[1]:.3f} [{x[0]:.3f}, {x[2]:.3f}]" for x in q) + " |")
    L += ["", "## Descriptive: every track limit", "", "| Level | Comparison | " + " | ".join(f"{c} mm" for c in CAPS) + " |",
          "|---|---|" + "---|" * len(CAPS)]
    by_cap = {}
    for k in LEVELS:
        for a, b in (("R", "L"), ("R", "S"), ("L", "S")):
            r = [paired(log_ratio(values(D, reps, a, k, c), values(D, reps, b, k, c))) for c in CAPS]
            by_cap[f"{a}/{b} x{k:g}"] = r
            L.append(f"| x{k:g} | {a} / {b} | " + " | ".join(show(t) for t in r) + " |")
    L += ["", "## Descriptive: other compensators, track <= 60 mm", "",
          "Same designs. The last column also moves the last lens sideways (2 000 samples).", "",
          "| Level | Comparison | refocus only | + turn of the image plane (main) | + last lens |", "|---|---|---|---|---|"]
    comp = {}
    for k in LEVELS:
        for a, b in (("R", "L"), ("R", "S")):
            r = [paired(log_ratio(values(D, reps, a, k, test=c), values(D, reps, b, k, test=c)))
                 for c in ("focus", "own", "last_lens")]
            comp[f"{a}/{b} x{k:g}"] = r
            L.append(f"| x{k:g} | {a} / {b} | " + " | ".join(show(t) for t in r) + " |")
    L += ["", "Median P90 (um) with each set of compensators:", "",
          "| Level | Strategy | refocus only | + turn of the image plane | the same, 2 000 samples | + last lens |",
          "|---|---|---|---|---|---|"]
    for k in LEVELS:
        for n in NAMES:
            row = [med(values(D, reps, n, k, test=c)) for c in ("focus", "own", "own_few", "last_lens")]
            comp[f"{n} x{k:g}"] = row
            L.append(f"| x{k:g} | {n} | " + " | ".join(f"{x:.3f}" for x in row) + " |")
    L += ["", "## Descriptive: the design made for one level, measured at another (track <= 60 mm)", "",
          "Median P90 (um). Rows: level the strategy worked for.", "",
          "| Strategy | made for | at x1 | at x2 | at x4 |", "|---|---|---|---|---|"]
    cross = {}
    for n in NAMES:
        for k in LEVELS:
            row = [med(values(D, reps, n, k, test="own" if j == k else f"x{j:g}")) for j in LEVELS]
            cross[f"{n} x{k:g}"] = row
            L.append(f"| {n} | x{k:g} | " + " | ".join(f"{x:.3f}" for x in row) + " |")
    L += ["", "## Descriptive: what the designs look like, track <= 60 mm (medians)", "",
          "| Level | Strategy | nominal spot (um) | P90 / nominal | P90 seen while choosing | unseen / seen | designs measured "
          "| same glasses as L |", "|---|---|---|---|---|---|---|---|"]
    look = {}
    for k in LEVELS:
        for n in NAMES:
            nom, tr = values(D, reps, n, k, what="rms"), values(D, reps, n, k, what="train")
            same = sum(D[n, k, r]["designs"][MAIN]["glass"] == D["L", k, r]["designs"][MAIN]["glass"] for r in reps
                       if D[n, k, r]["designs"][MAIN] and D["L", k, r]["designs"][MAIN])
            row = [med(nom), med(v[n, k] / nom), med(tr), med(v[n, k] / tr), med([D[n, k, r]["measured"] for r in reps]), same]
            look[f"{n} x{k:g}"] = row
            L.append(f"| x{k:g} | {n} | {row[0]:.3f} | {row[1]:.3f} | {row[2]:.3f} | {row[3]:.3f} | {row[4]:.0f} | {same}/{len(reps)} |")
    L += ["", "R against its own design before the last step (unseen P90, track <= 60 mm):", ""]
    last = {}
    for k in LEVELS:
        if D["R", k, reps[0]]["before"]:
            t = paired(log_ratio(v["R", k], values(D, reps, "R", k, key="before")))
            last[f"x{k:g}"] = t
            L.append(f"- x{k:g}: {show(t)}, replicates {counts(t)}.")
    L += ["", "## Descriptive: nominal quality against built quality, track <= 60 mm", "",
          "Among the designs whose P90 each run of L measured (64 samples): the one with the best nominal spot and the "
          "one with the best P90. Medians (um).", "",
          "| Level | best nominal: spot | its P90 | best P90: spot | its P90 | designs on the front |", "|---|---|---|---|---|---|"]
    price = {}
    for k in LEVELS:
        F = [np.array(D["L", k, r]["front"]) for r in reps]
        row = [med([f[0, 0] for f in F]), med([f[0, 1] for f in F]), med([f[-1, 0] for f in F]), med([f[-1, 1] for f in F]),
               med([len(f) for f in F])]
        price[f"x{k:g}"] = row
        L.append(f"| x{k:g} | " + " | ".join(f"{x:.3f}" for x in row[:4]) + f" | {row[4]:.0f} |")
    fails = sum(t["failed"] for r in D.values() for o in r["designs"].values() if o for t in o["test"].values())
    missing = {f"{n} x{k:g}": sum(D[n, k, r]["designs"][c] is None for r in reps for c in CAPS) for n in NAMES for k in LEVELS}
    units = {f"{n} x{k:g}": [min(D[n, k, r]["units"] for r in reps), max(D[n, k, r]["units"] for r in reps)]
             for n in NAMES for k in LEVELS}
    L += ["", "## Checks", "", f"- Samples with a failed ray in all the final scores: {fails}.",
          f"- Track limits without a design: {sum(missing.values())}.",
          "- Units spent, smallest and largest: " + "; ".join(f"{n} {a:.0f} to {b:.0f}" for n, (a, b) in units.items()) + "."]
    best = {}
    for (n, k), x in v.items():
        i = int(np.argmin(x))
        best[f"{n} x{k:g}"] = dict(D[n, k, reps[i]]["designs"][MAIN], rep=reps[i])
    (folder / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    (folder / "summary.json").write_text(json.dumps(
        {"tests": tests, "hypotheses": H, "worth_it": worth, "quartiles": table, "by_cap": by_cap, "compensators": comp,
         "cross": cross, "look": look, "last_step": last, "price": price, "best_60": best, "missing": missing, "units": units}, indent=1) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
