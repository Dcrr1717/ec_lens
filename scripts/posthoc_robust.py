"""Checks of the robustness study decided AFTER seeing its results (not pre-registered).

They do not change any outcome of scripts/analyse_robust.py. They ask whether the borderline
test depends on the approximation or on one replicate, what the last step of R did, and which
strategies left units unspent. Writes results/robust/posthoc.md and posthoc.json.
"""
from __future__ import annotations

import json

import numpy as np
from scipy.stats import PermutationMethod, wilcoxon

from analyse_robust import CAPS, MAIN, NAMES, ROOT, holm, load, log_ratio, paired, pct, values

FOLDER = ROOT / "results" / "robust"


def exact_p(d):
    """Exact Wilcoxon p; with zeros, random sign flips (99 999)."""
    if (d != 0).all():
        return float(wilcoxon(d, method="exact").pvalue)
    m = PermutationMethod(n_resamples=99_999, rng=np.random.default_rng(1))
    return float(wilcoxon(d, zero_method="pratt", method=m).pvalue)


def main():
    D, reps = load(FOLDER)
    v = {n: values(D, reps, n, MAIN) for n in NAMES}
    diff = {"T1": log_ratio(v["S"], v["N"]), "T2": log_ratio(v["R"], v["S"]),
            "T2c": log_ratio(v["R"], v["L"]), "T2b": log_ratio(v["L"], v["S"]),
            "T3S": log_ratio(v["S"], values(D, reps, "S", MAIN, "train")),
            "T3R": log_ratio(v["R"], values(D, reps, "R", MAIN, "train"))}
    names = list(diff)
    ex = [exact_p(d) for d in diff.values()]
    ex_holm = dict(zip(names, holm(ex)))
    loo = {k: [] for k in names}
    for i in range(len(reps)):
        for k, q in zip(names, holm([paired(np.delete(d, i))["p"] for d in diff.values()])):
            loo[k].append(q)
    out = {"exact": dict(zip(names, ex)), "exact_holm": ex_holm,
           "leave_one_out_holm": {k: [min(q), max(q)] for k, q in loo.items()},
           "leave_one_out_not_significant": {k: int(sum(p >= 0.05 for p in q)) for k, q in loo.items()}}
    L = ["# Robustness study: checks decided after seeing the results", "",
         "Not pre-registered. They do not change the outcomes of `summary.md`. "
         "All numbers come from `scripts/posthoc_robust.py`.", "",
         "## Are the tests stable? (track <= 60 mm)", "",
         "| Test | p, exact | Holm, exact | Holm leaving one replicate out: smallest to largest | "
         "times not significant |", "|---|---|---|---|---|"]
    for k, p in zip(names, ex):
        lo, hi = out["leave_one_out_holm"][k]
        L.append(f"| {k} | {p:.2g} | {ex_holm[k]:.2g} | {lo:.2g} to {hi:.2g} | "
                 f"{out['leave_one_out_not_significant'][k]} of {len(reps)} |")

    L += ["", "## R against L, replicate by replicate (track <= 60 mm)", ""]
    d = diff["T2c"]
    same = sum(D["R", r]["designs"][MAIN]["glass"] == D["L", r]["designs"][MAIN]["glass"] for r in reps)
    near = int((np.abs(np.exp(d) - 1) < 0.05).sum())
    out["R_L"] = {"same_glasses": same, "within_5_percent": near,
                  "min": float(np.exp(d.min())), "max": float(np.exp(d.max()))}
    L += [f"- Same three glasses in {same} of {len(reps)} replicates.",
          f"- P90 less than 5 % apart in {near} of {len(reps)}; the whole range is {pct(np.exp(d.min()))} to "
          f"{pct(np.exp(d.max()))}."]

    L += ["", "## What the last step of R did (the search on the P90 itself)", "",
          "Unseen P90 after the step against the design chosen before it. Seen: the same with the 64 samples "
          "used while optimising.", "",
          "| Track limit | unseen: lower / equal / higher | seen: lower / equal / higher |", "|---|---|---|"]
    out["last_step"] = {}
    for c in CAPS:
        a = log_ratio(values(D, reps, "R", c), values(D, reps, "R", c, key="before"))
        b = log_ratio(values(D, reps, "R", c, "train"), values(D, reps, "R", c, "train", key="before"))
        n = [[int((x < 0).sum()), int((x == 0).sum()), int((x > 0).sum())] for x in (a, b)]
        out["last_step"][c] = {"unseen": n[0], "seen": n[1]}
        L.append(f"| {c} mm | " + " | ".join(" / ".join(map(str, x)) for x in n) + " |")

    L += ["", "## Mean of ln(P90 / P90 of N), the measure of the pilot", "",
          "| Strategy | mean over the five limits | track <= 60 mm |", "|---|---|---|"]
    out["mean_ln"] = {}
    for n in NAMES[1:]:
        m = [float(log_ratio(values(D, reps, n, c), values(D, reps, "N", c)).mean()) for c in CAPS]
        out["mean_ln"][n] = {"all": float(np.mean(m)), "main": m[CAPS.index(MAIN)]}
        L.append(f"| {n} | {np.mean(m):+.4f} | {m[CAPS.index(MAIN)]:+.4f} |")

    L += ["", "## Units not spent", "",
          "A local search stops when it no longer improves, so a strategy can finish below 1 000 000 units.", "",
          "| Strategy | replicates below 99 % of the budget | smallest |", "|---|---|---|"]
    out["units"] = {}
    for n in NAMES:
        u = np.array([D[n, r]["units"] for r in reps])
        out["units"][n] = [int((u < 990_000).sum()), float(u.min())]
        L.append(f"| {n} | {out['units'][n][0]} of {len(reps)} | {u.min():.0f} |")
    (FOLDER / "posthoc.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    (FOLDER / "posthoc.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
