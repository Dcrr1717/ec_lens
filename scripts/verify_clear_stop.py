"""Independent checks of the stop-clearance benchmark. Writes results/clear_stop/verification.txt.

1. The best design is rebuilt in optiland: refractive indices, focal length, ray heights
   (hence the lens edges and their clearance to the stop) and RMS spot come from optiland.
2. Every design in the final non-dominated sets is evaluated again: objectives, constraints
   and clearance, the latter with a separate scalar formula.
3. The hypervolume of every run at the full budget is recomputed with pymoo.
"""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import numpy as np
import optiland.backend as be
from optiland import optic as oo
from pymoo.indicators.hv import HV
from scipy.optimize import minimize_scalar

from eclens.trace import pupil_grid
from eclens.variants import VARIANTS

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "clear_stop"


def edge_clearance(c, z, sd, margin):
    """Smallest signed clearance to the stop plane (surface 4), one lens at a time."""
    out = math.inf
    for s1, s2, facing, sign in ((0, 1, 1, 1), (2, 3, 3, 1), (5, 6, 5, -1)):
        h = max(sd[s1], sd[s2]) + margin
        if h <= sd[4]:
            continue
        r = math.inf if c[facing] == 0 else 1.0 / c[facing]
        s = 0.0 if math.isinf(r) else r - math.copysign(math.sqrt(r * r - h * h), r)
        out = min(out, sign * (z[4] - (z[facing] + s)))
    return out


def best_with_optiland(space, design):
    sp = space.spec
    ev, (c, t, _) = space.evaluate(design["xc"], design["glass"])
    c, t = c[0], t[0]
    op = oo.Optic()
    op.surfaces.add(index=0, radius=be.inf, thickness=be.inf)
    mat = {1: 0, 3: 1, 6: 2}
    for i in range(7):
        kw = dict(index=i + 1, radius=be.inf if c[i] == 0 else 1.0 / c[i],
                  thickness=float(t[i]) if i < 6 else float(ev.bfd[0]))
        if i + 1 in mat:
            kw["material"] = (design["glass_names"][mat[i + 1]], "schott")
        if i == 4:
            kw["is_stop"] = True
        op.surfaces.add(**kw)
    op.surfaces.add(index=8)
    op.set_aperture(aperture_type="EPD", value=sp.epd)
    op.fields.set_type(field_type="angle")
    for f in sp.fields_deg:
        op.fields.add(y=f)
    for i, w in enumerate(sp.wavelengths):
        op.wavelengths.add(value=w, is_primary=(i == sp.primary))
    op.ray_tracer.set_aiming("paraxial")
    pts = pupil_grid(sp.n_rings, sp.n_arms)
    rays, sd = [], np.zeros(7)
    for f in sp.field_fractions:
        X, Y, L, M, N = [], [], [], [], []
        for w in sp.wavelengths:
            op.trace_generic(np.zeros(len(pts)), np.full(len(pts), f), pts[:, 0], pts[:, 1], w)
            g = op.surfaces
            x, y = be.to_numpy(g.x), be.to_numpy(g.y)
            sd = np.maximum(sd, np.hypot(x[1:8], y[1:8]).max(axis=1))
            for a, v in ((X, x), (Y, y), (L, be.to_numpy(g.L)), (M, be.to_numpy(g.M)), (N, be.to_numpy(g.N))):
                a.append(v[-1])
        rays.append([np.concatenate(a) for a in (X, Y, L, M, N)])

    def rms(dz):
        ms = 0.0
        for (x, y, lx, my, nz), w in zip(rays, sp.field_weights):
            px, py = x + lx / nz * dz, y + my / nz * dz
            ms += w * np.mean((px - px.mean()) ** 2 + (py - py.mean()) ** 2)
        return 1e3 * math.sqrt(ms)

    m = minimize_scalar(rms, bounds=(-0.5, 0.5), method="bounded", options={"xatol": 1e-10})
    z = np.concatenate([[0.0], np.cumsum(t[:6])])
    return ev, float(op.paraxial.f2()), m.fun, z[-1] + float(ev.bfd[0]) + m.x, edge_clearance(c, z, sd, sp.margin)


def main():
    space = VARIANTS["clear_stop"].space()
    summary = json.loads((OUT / "summary.json").read_text())
    runs = json.loads(gzip.decompress((OUT / "benchmark_runs.json.gz").read_bytes()))
    L = ["Verification of the stop-clearance benchmark (scripts/verify_clear_stop.py)", ""]
    ev, efl, rms, track, clear = best_with_optiland(space, summary["best_design"])
    L += ["Best design with track <= 60 mm, rebuilt in optiland:",
          f"  focal length  optiland {efl:.8f} mm   target {space.spec.efl:.8f} mm",
          f"  RMS spot      optiland {rms:.8f} um   eclens {ev.rms[0]:.8f} um",
          f"  track         optiland {track:.8f} mm   eclens {ev.track[0]:.8f} mm",
          f"  clearance     optiland {clear:.8f} mm   eclens {ev.extra['stop_clearance'].min():.8f} mm", ""]

    X = np.array([x for r in runs for x in r["final_nd"]["xc"]])
    G = np.array([g for r in runs for g in r["final_nd"]["glass"]])
    F = np.array([f for r in runs for f in r["final_nd"]["F"]])
    dF, feas, cl, dc = 0.0, 0, [], 0.0
    for i in range(0, len(X), 256):
        e, (c, t, _) = space.evaluate(X[i:i + 256], G[i:i + 256])
        dF = max(dF, np.abs(np.stack([e.rms, e.track], 1) - F[i:i + 256]).max())
        feas += int(e.feasible.sum())
        z = np.concatenate([np.zeros((len(c), 1)), np.cumsum(t[:, :6], axis=1)], axis=1)
        mine = np.array([edge_clearance(*a, space.spec.margin) for a in zip(c, z, e.extra["sd"])])
        theirs = e.extra["stop_clearance"].min(axis=1)
        k = np.isfinite(mine) & (theirs != 0.0)      # skip lenses smaller than the stop opening
        dc = max(dc, np.abs(mine[k] - theirs[k]).max(initial=0.0))
        cl.append(theirs)
    cl = np.concatenate(cl)
    L += [f"Final non-dominated designs of the {len(runs)} runs: {len(X)}",
          f"  feasible when evaluated again: {feas}",
          f"  largest difference from the stored objectives: {dF:.2e}",
          f"  largest difference between the two clearance formulas: {dc:.2e} mm",
          f"  smallest clearance: {cl.min():.2e} mm",
          f"  share with a clearance below 0.1 mm: {np.mean(cl < 0.1) * 100:.1f} %",
          f"  share with a clearance below 0.5 mm: {np.mean(cl < 0.5) * 100:.1f} %", ""]

    last, worst = "100000", 0.0
    hv = HV(ref_point=np.array([1.0, 1.0]))
    seen = {}
    for r in runs:
        f = np.array(r["final_nd"]["F"], dtype=float).reshape(-1, 2)
        zed = np.stack([np.log10(f[:, 0]) / 2.0, (f[:, 1] - 30.0) / 60.0], axis=1)
        k = seen.get(r["algorithm"], 0)
        seen[r["algorithm"]] = k + 1
        worst = max(worst, abs(float(hv(zed)) - summary["hv"][r["algorithm"]][last][k]))
    L += [f"Hypervolume at 100,000 evaluations recomputed with pymoo, {len(runs)} runs:",
          f"  largest difference: {worst:.2e}", ""]
    (OUT / "verification.txt").write_text("\n".join(L), encoding="utf-8", newline="\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
