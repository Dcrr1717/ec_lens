"""Figures of the reuse study (PNG and PDF, figures/transfer/).

fig1_differences   paired differences of the hypervolume for the four hypotheses
fig2_hv_by_sims    median hypervolume against simulations of the new problem
fig3_fronts        50 % attainment surfaces after 1 000 simulations, and that of the reference
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from analyse_transfer import HYPOTHESES, NAMES, TARGETS, TITLE, USEFUL, hv, load
from make_figures import INK, INK2, save

ROOT = Path(__file__).resolve().parents[1]
COLOR = {"A": "#8a8a8a", "B": "#257de0", "C": "#8a8a8a", "D": "#f47230", "E": "#00b894"}
STYLE = {"A": "-", "B": "-", "C": "--", "D": "-", "E": "-"}
LABEL = {"A": "A: from scratch", "B": "B: copy", "C": "C: from scratch + Kriging", "D": "D: copy + Kriging",
         "E": "E: copy + Kriging that also learns from the source"}
SHORT = {"H1": "Copying\n\nB − A", "H2": "Kriging\nfrom scratch\nC − A", "H3": "Kriging\nafter copying\nD − B",
         "H4": "Learning from\nthe source\nE − D"}
PANEL = {"F4": "New problem: F/4, ±20°", "25deg": "New problem: F/5, ±25°"}


def fig_differences(D, reps, S, out):
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.2), sharey=True)
    rng = np.random.default_rng(0)
    for ax, t in zip(axs, TARGETS):
        ax.axhspan(-USEFUL, USEFUL, color="#ececec", zorder=0, linewidth=0)
        ax.axhline(0, color=INK2, lw=1, zorder=1)
        for i, (h, (a, b)) in enumerate(HYPOTHESES.items()):
            d = hv(D, reps, t, a, 1000) - hv(D, reps, t, b, 1000)
            x = S["tests"][f"{h} {t}"]
            ax.scatter(i - 0.14 + rng.uniform(-0.09, 0.09, len(d)), d, s=24, color=COLOR["B"], alpha=0.4, linewidths=0, zorder=2)
            ax.vlines(i + 0.12, x["lo"], x["hi"], color=INK, lw=2, zorder=3)
            ax.scatter([i + 0.12], [x["median"]], s=46, color=INK, edgecolors="white", linewidths=1, zorder=4)
            ax.annotate(f"{x['median']:+.3f}".replace("-", "−"), (i + 0.12, x["median"]), xytext=(7, 0),
                        textcoords="offset points", va="center", fontsize=9, color=INK)
        ax.set_xticks(range(len(HYPOTHESES)), [f"{h}\n{SHORT[h]}" for h in HYPOTHESES], fontsize=8.5)
        ax.set_xlim(-0.5, len(HYPOTHESES) - 0.25)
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
            m = np.median([hv(D, reps, t, s, n) for n in x], axis=1)
            ax.plot(x, m, STYLE[s], color=COLOR[s], lw=2, label=LABEL[s])
            ax.annotate(s, (x[-1], m[-1]), xytext=(5, 0), textcoords="offset points", va="center", fontsize=9.5, color=INK)
        ax.set_title(PANEL[t], loc="left", fontsize=10, color=INK)
        ax.set_xlabel("Simulations of the new problem")
        ax.set_xlim(0, 1050)
    axs[0].set_ylim(bottom=0)
    axs[0].set_ylabel(f"Hypervolume, median of {len(reps)} replicates")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=3, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    save(fig, "fig2_hv_by_sims", out)


def attainment(fronts, grid):
    best = np.full((len(fronts), grid.size), np.inf)
    for i, F in enumerate(fronts):
        if len(F):
            best[i] = np.where(F[:, 1][None] <= grid[:, None], F[:, 0][None], np.inf).min(axis=1)
    return np.quantile(best, 0.5, axis=0, method="inverted_cdf")


def fig_fronts(D, reps, raw, out):
    from eclens.objspace import nondominated
    grid = np.linspace(30, 90, 601)
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.4), sharey=True)
    for ax, t in zip(axs, TARGETS):
        for s in NAMES:
            m = attainment([np.array([[o["rms"], o["track"]] for o in D[t, s, r]["front"]]) for r in reps], grid)
            ok = np.isfinite(m)
            ax.step(grid[ok], m[ok], where="post", ls=STYLE[s], color=COLOR[s], lw=2, label=LABEL[s])
        ref = []
        for r in reps:
            z = np.load(raw / f"reference_{t}_r{r:02d}.npz")
            F = z["F"][z["cv"] <= 0]
            ref.append(F[nondominated(F)])
        m = attainment(ref, grid)
        ok = np.isfinite(m)
        ax.step(grid[ok], m[ok], where="post", ls=":", color=INK, lw=2, label="Reference: from scratch, 100 000 evaluations")
        ax.set_yscale("log")
        ax.set_yticks([10, 20, 50, 100, 200, 500, 1000], ["10", "20", "50", "100", "200", "500", "1000"])
        ax.minorticks_off()
        ax.set_ylim(10, 1500)
        ax.set_xlim(30, 90)
        ax.set_title(PANEL[t], loc="left", fontsize=10, color=INK)
        ax.set_xlabel("Total track (mm)")
    axs[0].set_ylabel("RMS spot (µm), median front")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=3, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    save(fig, "fig3_fronts", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "transfer"))
    ap.add_argument("--raw", default=str(ROOT / "results_raw" / "transfer"))
    ap.add_argument("--out", default=str(ROOT / "figures" / "transfer"))
    a = ap.parse_args()
    D, _, _, reps = load(Path(a.folder))
    S = json.loads((Path(a.folder) / "summary.json").read_text())
    out = Path(a.out)
    fig_differences(D, reps, S, out)
    fig_by_sims(D, reps, out)
    fig_fronts(D, reps, Path(a.raw), out)


if __name__ == "__main__":
    main()
