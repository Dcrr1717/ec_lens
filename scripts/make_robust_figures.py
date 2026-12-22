"""Figures of the robustness study (PNG and PDF, figures/robust/).

fig1_final_p90      final P90 of every replicate at track <= 60 mm, by strategy
fig2_by_track       change of the P90 against S for every track limit
fig3_sensitivity    total Sobol index of each group of errors for four designs
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analyse_robust import CAPS, MAIN, load, log_ratio, paired, values
from make_figures import INK, INK2, save
from sensitivity_robust import LABEL
from eclens.robust import GROUPS

ROOT = Path(__file__).resolve().parents[1]
NAME = {"N": "Nominal runs, best nominal\ndesign (N)", "S": "Nominal runs, choose\nat the end (S)", "R_all": "Search on the risk only (R_all)",
        "R": "Nominal search, then\nsearch on the risk (R)", "L": "Nominal search, then\nchoose at the end (L)"}
COLOR = {"N": "#8a8a8a", "R_all": "#00b894", "R": "#f47230", "L": "#257de0"}
MARK = {"N": "s", "R_all": "^", "R": "D", "L": "o"}


def fig_final(D, reps, out):
    order = ["N", "S", "R_all", "R", "L"]
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    rng = np.random.default_rng(0)
    for y, n in enumerate(order):
        v = values(D, reps, n, MAIN)
        ax.scatter(v, y + rng.uniform(-0.17, 0.17, len(v)), s=26, color="#257de0", alpha=0.45, linewidths=0, zorder=2)
        m = float(np.quantile(v, 0.5, method="inverted_cdf"))
        ax.plot([m, m], [y - 0.3, y + 0.3], color=INK, lw=2, zorder=3)
        ax.annotate(f"{m:.2f}", (m, y - 0.33), ha="center", va="bottom", fontsize=9, color=INK)
    ax.set_yticks(range(len(order)), [NAME[n] for n in order])
    ax.set_ylim(len(order) - 0.5, -0.65)
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("P90 of the RMS spot over 10 000 unseen samples (µm), lower is better")
    ax.set_title(f"Final result of {len(reps)} replicates, track ≤ 60 mm\n(one dot per replicate, line at the median)",
                 loc="left", fontsize=10.5, color=INK)
    save(fig, "fig1_final_p90", out)


def fig_track(D, reps, out):
    order = ["N", "R_all", "R", "L"]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for k, n in enumerate(order):
        T = [paired(log_ratio(values(D, reps, n, c), values(D, reps, "S", c))) for c in CAPS]
        x = np.arange(len(CAPS)) + 0.17 * (k - 1.5)
        y, lo, hi = (100 * (np.array([t[q] for t in T]) - 1) for q in ("ratio", "lo", "hi"))
        ax.vlines(x, lo, hi, color=COLOR[n], lw=2)
        ax.scatter(x, y, s=48, marker=MARK[n], color=COLOR[n], edgecolors="white", linewidths=1, zorder=3,
                   label=NAME[n].replace("\n", " "))
    ax.axhline(0, color=INK2, lw=1)
    ax.set_xticks(range(len(CAPS)), [f"≤ {c} mm" for c in CAPS])
    ax.grid(axis="x", visible=False)
    ax.set_xlabel("Track limit")
    ax.set_ylabel("Change of the final P90 against S (%)")
    ax.set_title("Median change against choosing at the end (S), 95 % bootstrap interval", loc="left", fontsize=10.5,
                 color=INK)
    fig.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=9)
    save(fig, "fig2_by_track", out)


def fig_sensitivity(folder, out):
    S = json.loads((folder / "sensitivity.json").read_text())
    names = list(S)
    order = sorted(GROUPS, key=lambda g: -np.mean([S[n]["ST"][g] for n in names]))
    fig, axs = plt.subplots(1, len(names), figsize=(10.4, 3.5), sharey=True, sharex=True)
    for ax, n in zip(axs, names):
        y = np.arange(len(order))
        v = np.array([S[n]["ST"][g] for g in order])
        ax.barh(y, v, height=0.62, color="#257de0", zorder=2)
        for i, x in enumerate(v):
            ax.annotate(f"{x:.2f}", (x, i), xytext=(4, 0), textcoords="offset points", va="center", fontsize=8.5,
                        color=INK)
        ax.set_title(f"{n[0].upper() + n[1:]}\n{S[n]['nominal']:.2f} µm nominal, sd {S[n]['std']:.2f} µm", loc="left",
                     fontsize=9, color=INK)
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="y", length=0, labelcolor=INK)
        ax.set_xlim(0, 1.12 * max(max(S[m]["ST"].values()) for m in names) + 0.04)
    axs[0].set_yticks(range(len(order)), [LABEL[g].capitalize() for g in order])
    axs[0].invert_yaxis()
    fig.supxlabel("Total Sobol index of the RMS spot (share of its variance, interactions included)", fontsize=10,
                  color=INK)
    fig.tight_layout()
    save(fig, "fig3_sensitivity", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "robust"))
    ap.add_argument("--out", default=str(ROOT / "figures" / "robust"))
    a = ap.parse_args()
    folder, out = Path(a.folder), Path(a.out)
    D, reps = load(folder)
    fig_final(D, reps, out)
    fig_track(D, reps, out)
    fig_sensitivity(folder, out)


if __name__ == "__main__":
    main()
