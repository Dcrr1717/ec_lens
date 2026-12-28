"""Figures of the second reuse study (PNG and PDF, figures/better/).

fig1_differences   paired differences of the hypervolume for H5, H6 and H7
fig2_hv_by_sims    median hypervolume against simulations of the new problem
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analyse_better import HYPOTHESES, NAMES, load
from analyse_transfer import ROOT, TARGETS, USEFUL, hv
from make_figures import INK, INK2, save
from make_transfer_figures import PANEL

COLOR = {"D": "#f47230", "F": "#257de0", "G": "#00b894", "K": "#8a5cd6"}
STYLE = {"D": "-", "F": "--", "G": "-", "K": ":"}
LABEL = {"D": "D: copy + Kriging", "F": "F: D with signed distortion", "G": "G: F with Bayesian optimisation", "K": "K: F with own lengths"}
SHORT = {"H5": "Signed distortion\nF − D", "H6": "Bayesian optimisation\nG − F", "H7": "Own lengths\nK − F"}


def fig_differences(D, reps, S, out):
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.2), sharey=True)
    rng = np.random.default_rng(0)
    for ax, t in zip(axs, TARGETS):
        ax.axhspan(-USEFUL, USEFUL, color="#ececec", zorder=0, linewidth=0)
        ax.axhline(0, color=INK2, lw=1, zorder=1)
        for i, (h, (a, b)) in enumerate(HYPOTHESES.items()):
            d = hv(D, reps, t, a, 1000) - hv(D, reps, t, b, 1000)
            x = S["tests"][f"{h} {t}"]
            ax.scatter(i - 0.16 + rng.uniform(-0.11, 0.11, len(d)), d, s=18, color="#257de0", alpha=0.35, linewidths=0, zorder=2)
            ax.vlines(i + 0.1, x["lo"], x["hi"], color=INK, lw=2, zorder=3)
            ax.scatter([i + 0.1], [x["median"]], s=46, color=INK, edgecolors="white", linewidths=1, zorder=4)
            ax.annotate(f"{x['median']:+.3f}".replace("-", "−"), (i + 0.1, x["median"]), xytext=(7, 0),
                        textcoords="offset points", va="center", fontsize=9, color=INK)
        ax.set_xticks(range(len(HYPOTHESES)), [f"{h}\n{SHORT[h]}" for h in HYPOTHESES], fontsize=8.5)
        ax.set_xlim(-0.5, len(HYPOTHESES) - 0.4)
        ax.grid(axis="x", visible=False)
        ax.set_title(PANEL[t], loc="left", fontsize=10, color=INK)
    axs[0].set_ylabel("Difference of hypervolume at 1 000 simulations")
    fig.suptitle(f"{len(reps)} replicates (blue), median and 95 % interval (black); above zero is better; the grey band is ±{USEFUL}",
                 x=0.01, ha="left", fontsize=9.5, color=INK2)
    fig.tight_layout()
    save(fig, "fig1_differences", out)


def fig_by_sims(D, reps, out):
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.3), sharey=True)
    x = np.arange(10, 1001, 10)
    for ax, t in zip(axs, TARGETS):
        for s in NAMES:
            ax.plot(x, np.median([hv(D, reps, t, s, n) for n in x], axis=1), STYLE[s], color=COLOR[s], lw=2, label=LABEL[s])
        ax.set_title(PANEL[t], loc="left", fontsize=10, color=INK)
        ax.set_xlabel("Simulations of the new problem")
        ax.set_xlim(0, 1010)
    axs[0].set_ylim(bottom=0)
    axs[0].set_ylabel(f"Hypervolume, median of {len(reps)} replicates")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=4, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    save(fig, "fig2_hv_by_sims", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "better"))
    ap.add_argument("--out", default=str(ROOT / "figures" / "better"))
    a = ap.parse_args()
    D, _, reps = load(Path(a.folder))
    S = json.loads((Path(a.folder) / "summary.json").read_text())
    fig_differences(D, reps, S, Path(a.out))
    fig_by_sims(D, reps, Path(a.out))


if __name__ == "__main__":
    main()
