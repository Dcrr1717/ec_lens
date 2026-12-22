"""Figures for the benchmarks (PNG and PDF).

    python scripts/make_figures.py                        # figures/
    python scripts/make_figures.py --variant clear_stop   # figures/clear_stop/

fig1_hv_vs_evaluations   median HV (and IQR band) against evaluations
fig2_median_attainment   50 % attainment surfaces of the final archives
fig3_layouts             reference triplet and the best design with track <= 60 mm
fig4_spot_diagrams       spot diagrams of the same two designs
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from eclens.lens import media_indices
from eclens.trace import first_order, launch_rays, trace_real
from eclens.variants import REFERENCE_GLASSES, VARIANTS

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
ALG_ORDER = ["random", "nsga2", "nsga2_rel", "smsemoa", "comocma", "comocatcma"]
LABELS = {
    "random": "Random search",
    "nsga2": "NSGA-II (mixed)",
    "nsga2_rel": "NSGA-II (relaxed glass)",
    "smsemoa": "SMS-EMOA (mixed)",
    "comocma": "COMO-CMA-ES (relaxed glass)",
    "comocatcma": "COMO-CatCMAwM (categorical glass)",
}
COLORS = {"nsga2": "#257de0", "nsga2_rel": "#f47230", "smsemoa": "#00b894",
          "comocma": "#f2a600", "comocatcma": "#ee7fac", "random": "#8a8a8a"}
STYLES = {"nsga2": "-", "nsga2_rel": "--", "smsemoa": "-", "comocma": "--", "comocatcma": "-", "random": ":"}
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
WL_COLORS = ["#257de0", "#00b894", "#ec4647"]  # F, d, C
FIELD_COLORS = ["#84b9f3", "#257de0", "#0e3d7e"]  # 0, 14, 20 deg (ordinal blue ramp)

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": AXIS, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "savefig.dpi": 200, "figure.dpi": 100,
})


def save(fig, name, out):
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{name}.png", bbox_inches="tight")
    fig.savefig(out / f"{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None})  # same bytes every time
    plt.close(fig)


def load(variant):
    d = ROOT / variant.results
    runs = json.loads(gzip.decompress((d / "benchmark_runs.json.gz").read_bytes()))
    summary = json.loads((d / "summary.json").read_text())
    algs = [a for a in ALG_ORDER if any(r["algorithm"] == a for r in runs)]
    return runs, summary, algs


def fig_hv(runs, algs, out):
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for a in algs:
        rr = [r for r in runs if r["algorithm"] == a]
        x = np.array(rr[0]["checkpoints"])
        H = np.array([r["hv"] for r in rr])
        q1, med, q3 = np.percentile(H, [25, 50, 75], axis=0)
        ax.fill_between(x, q1, q3, color=COLORS[a], alpha=0.15, linewidth=0)
        ax.plot(x, med, STYLES[a], color=COLORS[a], lw=2, label=LABELS[a])
    ax.set_xscale("log")
    ax.set_xlabel("Evaluations (ray-traced designs)")
    ax.set_ylabel("Hypervolume of feasible archive")
    ax.set_title("Cooke triplet, 25 runs per method: median and interquartile range", color=INK, fontsize=10)
    ax.legend(loc="upper left", fontsize=8.5)
    save(fig, "fig1_hv_vs_evaluations", out)


def fig_attainment(runs, algs, ref, out):
    t_grid = np.linspace(30, 90, 601)
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for a in algs:
        rr = [r for r in runs if r["algorithm"] == a]
        best = np.full((len(rr), t_grid.size), np.inf)
        for i, r in enumerate(rr):
            F = np.array(r["final_nd"]["F"])
            if len(F) == 0:
                continue
            for j, t in enumerate(t_grid):
                m = F[:, 1] <= t
                if m.any():
                    best[i, j] = F[m, 0].min()
        med = np.median(best, axis=0)
        ok = np.isfinite(med)
        ax.step(t_grid[ok], med[ok], where="post", ls=STYLES[a], color=COLORS[a], lw=2, label=LABELS[a])
    ax.plot([ref["track"]], [ref["rms"]], marker="*", ms=12, color=INK, ls="none",
            label="Reference Cooke triplet")
    ax.set_yscale("log")
    ax.set_xlabel("Total track (mm)")
    ax.set_ylabel("Polychromatic RMS spot radius (µm)")
    ax.set_title("50 % attainment surface after 100,000 evaluations (25 runs)", color=INK, fontsize=10)
    ax.set_xlim(30, 90)
    ax.legend(loc="upper right", fontsize=8.5)
    save(fig, "fig2_median_attainment", out)


def system(space, xc, glass):
    ev, (c, t, gid) = space.evaluate(np.atleast_2d(xc), np.atleast_2d(glass))
    return ev, c, t, gid


def ray_paths(space, c, t, gid, field_deg, n_rays=7):
    """Meridional fan at the d line: points on every surface and on the image plane."""
    n = media_indices(gid, space.n_table)[:, :, [space.spec.primary]]
    fo = first_order(c, t, n[:, :, 0], space.topo.stop)
    py = np.linspace(-1, 1, n_rays)
    P0, D0 = launch_rays(fo["z_ep"], space.spec.epd, np.full(n_rays, field_deg), np.stack([0 * py, py], 1))
    S = c.shape[1]
    pts = [P0[0] - D0[0] * 8.0]
    for k in range(1, S + 1):
        Pk, Dk, _, ok = trace_real(c[:, :k], t[:, :k], np.repeat(n[:, :k + 1], n_rays, 2), P0, D0)
        pts.append(Pk[0])
    return pts, Pk[0], Dk[0]


def draw_layout(ax, space, ev, c, t, gid, title):
    from eclens.lens import sag
    from eclens.trace import vertex_positions
    zv = vertex_positions(t)[0]
    sd = ev.extra["sd"][0]
    for (s1, s2) in space.topo.elements:
        h = max(sd[s1], sd[s2]) + space.spec.margin
        y = np.linspace(-h, h, 101)
        z1 = zv[s1] + sag(c[0, s1], y)
        z2 = zv[s2] + sag(c[0, s2], y)
        ax.fill(np.concatenate([z1, z2[::-1]]), np.concatenate([y, y[::-1]]), color="#cce3fd",
                edgecolor="#1b64be", lw=1.2)
    zs = zv[space.topo.stop]
    hs = sd[space.topo.stop]
    ax.plot([zs, zs], [hs, hs + 2.5], color=INK, lw=2)
    ax.plot([zs, zs], [-hs, -hs - 2.5], color=INK, lw=2)
    z_img = ev.track[0]
    for f_i, (fd, col) in enumerate(zip(space.spec.fields_deg, FIELD_COLORS)):
        pts, Pl, Dl = ray_paths(space, c, t, gid, fd)
        s = (z_img - Pl[:, 2]) / Dl[:, 2]
        img = Pl + s[:, None] * Dl
        pts = pts + [img]
        for r in range(Pl.shape[0]):
            ax.plot([p[r, 2] for p in pts], [p[r, 1] for p in pts], color=col, lw=0.7, alpha=0.9)
    ax.axvline(z_img, color=INK2, lw=1)
    ax.set_aspect("equal")
    ax.set_title(title, color=INK, fontsize=9.5)
    ax.set_xlabel("z (mm)")
    ax.grid(False)


def fig_layouts_and_spots(summary, variant, out):
    space = variant.space()
    ref_xc, ref_g = variant.reference(space)
    bd = summary["best_design"]
    designs = [
        (f"Reference triplet ({' / '.join(REFERENCE_GLASSES)})", ref_xc, ref_g),
        (f"Best design with track ≤ 60 mm ({' / '.join(bd['glass_names'])})", bd["xc"], bd["glass"]),
    ]
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 6.4))
    evs = []
    for ax, (name, xc, g) in zip(axes, designs):
        ev, c, t, gid = system(space, xc, g)
        evs.append((ev, c, t, gid))
        draw_layout(ax, space, ev, c, t, gid,
                    f"{name}\nRMS {ev.rms[0]:.2f} µm, track {ev.track[0]:.1f} mm")
        ax.set_ylabel("y (mm)")
    for col, fd in zip(FIELD_COLORS, space.spec.fields_deg):
        axes[0].plot([], [], color=col, label=f"field {fd:.0f}° (d line)")
    axes[0].legend(loc="upper left", fontsize=7.5)
    axes[0].set_xlabel("")
    fig.subplots_adjust(hspace=0.35)
    save(fig, "fig3_layouts", out)

    fig, axes = plt.subplots(2, 3, figsize=(7.2, 5.0), sharex=True, sharey=True)
    for row, ((name, xc, g), (ev0, c, t, gid)) in enumerate(zip(designs, evs)):
        ev = space.evaluate(np.atleast_2d(xc), np.atleast_2d(g), keep_rays=True)[0]
        e = ev.extra
        z = e["z_img"][0]
        Pq, Dq = e["Pq"][0], e["Dq"][0]
        s = (z - Pq[:, 2]) / Dq[:, 2]
        x = Pq[:, 0] + s * Dq[:, 0]
        y = Pq[:, 1] + s * Dq[:, 1]
        for f_i, fd in enumerate(space.spec.fields_deg):
            ax = axes[row, f_i]
            sel_f = e["fld"] == fd
            pts = sel_f & (np.abs(e["pxy"]).sum(1) > 0)
            cx, cy = x[pts].mean(), y[pts].mean()
            for w_i, col in enumerate(WL_COLORS):
                m = pts & (e["wl_idx"] == w_i)
                ax.plot(1e3 * (x[m] - cx), 1e3 * (y[m] - cy), ".", ms=3, color=col)
            ax.set_title(f"{fd:.0f}°: RMS {ev.rms_field[0, f_i]:.1f} µm", fontsize=8.5, color=INK)
            ax.set_aspect("equal")
        axes[row, 0].set_ylabel(("Reference" if row == 0 else "Best, track ≤ 60 mm") + "\ny (µm)")
    for ax in axes[1]:
        ax.set_xlabel("x (µm)")
    for col, lab in zip(WL_COLORS, ["F 486 nm", "d 588 nm", "C 656 nm"]):
        axes[0, 0].plot([], [], ".", color=col, label=lab)
    axes[0, 0].legend(loc="lower left", fontsize=7, markerscale=2)
    save(fig, "fig4_spot_diagrams", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="free_stop", choices=["free_stop", "clear_stop"])
    variant = VARIANTS[ap.parse_args().variant]
    out = FIG if variant.name == "free_stop" else FIG / variant.name
    runs, summary, algs = load(variant)
    fig_hv(runs, algs, out)
    fig_attainment(runs, algs, summary["reference"], out)
    fig_layouts_and_spots(summary, variant, out)
    print("figures written to", out)


if __name__ == "__main__":
    main()
