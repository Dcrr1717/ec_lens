"""Figures of the study of error levels (PNG and PDF, figures/levels/).

fig1_change_by_level   change of the P90 of R against L and against S, by level
fig2_final_p90         final P90 of every replicate, by strategy and level
fig3_nominal_vs_built  nominal spot against P90 for the stored designs of the first study
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analyse_levels import LEVELS, NAMES, load, log_ratio, paired, values
from make_figures import INK, INK2, save

ROOT = Path(__file__).resolve().parents[1]
BLUE = "#257de0"
NAME = {"S": "Choose at\nthe end (S)", "L": "Nominal search,\nthen choose (L)", "R": "Nominal search,\nthen risk (R)"}


def fig_change(D, reps, out):
    fig, axs = plt.subplots(1, 2, figsize=(8.6, 4.0), sharey=True)
    rng = np.random.default_rng(0)
    for ax, b, title in zip(axs, "LS", ("R against L (the same search, without the errors)", "R against S (choose at the end)")):
        ax.axhspan(-5, 5, color="#ececec", zorder=0, linewidth=0)
        ax.axhline(0, color=INK2, lw=1, zorder=1)
        for i, k in enumerate(LEVELS):
            d = log_ratio(values(D, reps, "R", k), values(D, reps, b, k))
            t = paired(d)
            ax.scatter(i - 0.12 + rng.uniform(-0.09, 0.09, len(d)), 100 * np.expm1(d), s=24, color=BLUE, alpha=0.4, linewidths=0, zorder=2)
            m, lo, hi = (100 * (t[q] - 1) for q in ("ratio", "lo", "hi"))
            ax.vlines(i + 0.16, lo, hi, color=INK, lw=2, zorder=3)
            ax.scatter([i + 0.16], [m], s=46, color=INK, edgecolors="white", linewidths=1, zorder=4)
            ax.annotate(f"{m:+.1f} %", (i + 0.16, m), xytext=(8, 0), textcoords="offset points", va="center", fontsize=9, color=INK)
        ax.set_xticks(range(len(LEVELS)), [f"×{k:g}" for k in LEVELS])
        ax.set_xlim(-0.45, len(LEVELS) - 0.35)
        ax.grid(axis="x", visible=False)
        ax.set_title(title, loc="left", fontsize=10, color=INK)
        ax.set_xlabel("Size of the manufacturing errors")
    axs[0].set_ylabel("Change of the final P90 (%), lower is better")
    fig.suptitle(f"{len(reps)} replicates (blue), median and 95 % interval (black); the grey band is ±5 %, too small to call useful",
                 x=0.01, ha="left", fontsize=9.5, color=INK2)
    fig.tight_layout()
    save(fig, "fig1_change_by_level", out)


def fig_final(D, reps, out):
    fig, axs = plt.subplots(1, len(LEVELS), figsize=(9.6, 3.4), sharey=True)
    rng = np.random.default_rng(0)
    for ax, k in zip(axs, LEVELS):
        for y, n in enumerate(NAMES):
            v = values(D, reps, n, k)
            ax.scatter(v, y + rng.uniform(-0.15, 0.15, len(v)), s=24, color=BLUE, alpha=0.45, linewidths=0, zorder=2)
            m = float(np.quantile(v, 0.5, method="inverted_cdf"))
            ax.plot([m, m], [y - 0.27, y + 0.27], color=INK, lw=2, zorder=3)
            ax.annotate(f"{m:.2f}", (m, y - 0.3), ha="center", va="bottom", fontsize=9, color=INK)
        ax.set_yticks(range(len(NAMES)), [NAME[n] for n in NAMES])
        ax.set_ylim(len(NAMES) - 0.6, -0.7)
        ax.tick_params(axis="y", length=0, labelcolor=INK)
        ax.grid(axis="y", visible=False)
        ax.set_title(f"Errors ×{k:g}", loc="left", fontsize=10, color=INK)
    fig.supxlabel("P90 of the RMS spot over 10 000 unseen samples (µm), track ≤ 60 mm. The scales differ.", fontsize=9.5, color=INK)
    fig.tight_layout()
    save(fig, "fig2_final_p90", out)


def fig_scatter(out):
    E = json.loads((ROOT / "results" / "robust" / "exploration.json").read_text())
    x = np.array(E["nominal"])
    fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.5), sharex=True)
    for ax, k in zip(axs, ("x1", "x2", "x4")):
        ax.scatter(x, E["p90"][k], s=20, color=BLUE, alpha=0.5, linewidths=0, zorder=2)
        r = E["levels"][k]["+ turn of the image plane"][1]
        ax.set_title(f"Errors ×{k[1:]}: rank correlation {r:+.2f}".replace("-", "−"), loc="left", fontsize=10, color=INK)
    axs[0].set_ylabel("P90 of the built lens (µm)")
    fig.supxlabel(f"Nominal RMS spot (µm), {len(x)} designs of the first study. The vertical scales differ.", fontsize=9.5, color=INK)
    fig.tight_layout()
    save(fig, "fig3_nominal_vs_built", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "levels"))
    ap.add_argument("--out", default=str(ROOT / "figures" / "levels"))
    a = ap.parse_args()
    D, reps = load(Path(a.folder))
    out = Path(a.out)
    fig_change(D, reps, out)
    fig_final(D, reps, out)
    fig_scatter(out)


if __name__ == "__main__":
    main()
