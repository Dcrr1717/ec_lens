"""Perturbed systems against optiland: tilted, decentred and hot lenses.

For three designs (the reference triplet and two optimised ones) every sample of
``eclens.robust`` (errors at twice the limits of the model, temperature -10..50 C) is
rebuilt surface by surface in optiland, with its own coordinate breaks, its own paraxial
entrance pupil and its own ray tracing. The rays start on the same lines in both programs:
optiland's own ray generator moves the incoming beam with the first lens when that lens is
decentred or tilted, while here the beam stays on the axis of the housing. Compared:
  * the entrance-pupil position,
  * the point where every ray meets the image plane,
  * the polychromatic RMS spot of the robust merit (five fields, three wavelengths).
The last part measures an approximation of the model: the beam is aimed at the paraxial
entrance pupil of the centred system, although decentred lenses move the image of the stop.
The indices are passed to optiland as numbers, so this checks the geometry. The index
model with temperature is checked separately in tests/test_robust.py.

Writes results/robust/validation_optiland_perturbed.txt.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import optiland.backend as be
from optiland import optic as oo
from optiland.materials import IdealMaterial
from optiland.rays import RealRays

from eclens.robust import MonteCarlo, ToleranceModel, draw, perturbed_batch, rms_reference, robust_spec
from eclens.lens import evaluate
from eclens.trace import first_order, launch_rays, pupil_grid, trace_real
from eclens.variants import VARIANTS

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "robust" / "validation_optiland_perturbed.txt"
K = 12


def euler(ax, ay):
    """Rotation angles (rx, ry) of an optiland surface whose axis is (ax, ay, sqrt(1 - ax^2 - ay^2))."""
    rx = -np.arcsin(ay)
    ry = np.arcsin(ax / np.cos(rx))
    return rx, ry


def build(c, t, n_w, dec, tilt, stop, z_img, spec, image_rx=0.0):
    """optiland model of one perturbed system for one wavelength (indices n_w of the media)."""
    op = oo.Optic()
    op.surfaces.add(index=0, radius=be.inf, thickness=be.inf)
    S = len(c)
    zv = np.concatenate([[0.0], np.cumsum(t[:-1])])
    for j in range(S):
        rx, ry = euler(*tilt[j])
        op.surfaces.add(index=j + 1, radius=(1.0 / c[j] if c[j] != 0 else be.inf),
                        thickness=(t[j] if j < S - 1 else z_img - zv[-1]),
                        material=IdealMaterial(n=float(n_w[j + 1])), is_stop=(j == stop),
                        dx=float(dec[j, 0]), dy=float(dec[j, 1]), rx=float(rx), ry=float(ry))
    op.surfaces.add(index=S + 1, rx=float(image_rx))
    op.set_aperture(aperture_type="EPD", value=spec.epd)
    op.fields.set_type(field_type="angle")
    op.fields.add(y=0)
    op.fields.add(y=spec.hfov)
    op.wavelengths.add(value=spec.wavelengths[spec.primary], is_primary=True)
    op.ray_tracer.set_aiming("paraxial")
    # the axis of every surface must be the one asked for
    for j in range(S):
        r = RealRays(0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.5)
        op.surfaces[j + 1].geometry.cs.globalize(r)
        axis = np.array([float(be.to_numpy(r.L)[0]), float(be.to_numpy(r.M)[0])])
        assert np.allclose(axis, tilt[j], atol=1e-14), (axis, tilt[j])
    return op


def designs():
    v = VARIANTS["clear_stop"]
    sp = v.space()
    xc, g = v.reference(sp)
    out = [("reference triplet", xc[0], g[0])]
    runs = json.loads(gzip.decompress((ROOT / v.results / "benchmark_runs.json.gz").read_bytes()))
    best = []
    for r in runs:
        F = np.array(r["final_nd"]["F"])
        ok = np.flatnonzero(F[:, 1] <= 60.0) if len(F) else []
        if len(ok):
            i = ok[np.argmin(F[ok, 0])]
            best.append((F[i, 0], r["algorithm"], r["run"], r["final_nd"]["xc"][i], r["final_nd"]["glass"][i]))
    best.sort(key=lambda b: b[0])
    for b in (best[0], best[len(best) // 4]):
        out.append((f"{b[1]} run {b[2]}, {b[0]:.3f} um", np.array(b[3]), np.array(b[4])))
    return sp, out


def chief_shift(c, t, n, dec, tilt, z_ep, spec, stop):
    """(F, 2) shift of the beam in the entrance-pupil plane that puts the chief ray of every
    field through the centre of the stop (secant steps on a linear map)."""
    fld = np.asarray(spec.fields_deg)
    F = len(fld)
    a = 0.5 * spec.epd
    q = np.zeros((F, 2))

    def at_stop(q):
        P0, D0 = launch_rays(np.array([z_ep]), spec.epd, fld, q / a)
        nr = np.repeat(n[None, :stop + 2, spec.primary, None], F, axis=2)
        P, *_ = trace_real(c[None, :stop + 1], t[None, :stop + 1], nr, P0, D0,
                           dec[None, :stop + 1], tilt[None, :stop + 1])
        return P[0, :, :2]

    e = 1e-3
    for _ in range(6):
        r = at_stop(q)
        jx = (at_stop(q + [e, 0]) - r) / e
        jy = (at_stop(q + [0, e]) - r) / e
        J = np.stack([jx, jy], axis=2)
        q = q - np.linalg.solve(J, r[:, :, None])[:, :, 0]
    assert np.abs(at_stop(q)).max() < 1e-9
    return q


def rms_shifted(c, t, n, dec, tilt, z_ep, spec, q):
    """Robust merit of one system with the beam of field f moved by q[f] in the pupil plane."""
    pup = pupil_grid(spec.n_rings, spec.n_arms)
    a = 0.5 * spec.epd
    ax, bx = [], []
    W = len(spec.wavelengths)
    for f, th in enumerate(spec.fields_deg):
        P0, D0 = launch_rays(np.array([z_ep]), spec.epd, np.full(W * len(pup), th),
                             np.tile(pup + q[f] / a, (W, 1)))
        nr = np.repeat(n[None], len(pup), axis=2)
        P, D, _, ok = trace_real(c[None], t[None], nr, P0, D0, dec[None], tilt[None])
        assert ok.all()
        P, D = P[0], D[0]
        b = D[:, :2] / D[:, 2:]
        o = P[:, :2] - P[:, 2:] * b
        ax.append(o - o.mean(axis=0))
        bx.append(b - b.mean(axis=0))
    w = np.asarray(spec.field_weights)
    A = sum(w[f] * (bx[f] ** 2).sum(1).mean() for f in range(len(w)))
    B = sum(w[f] * (bx[f] * ax[f]).sum(1).mean() for f in range(len(w)))
    C = sum(w[f] * (ax[f] ** 2).sum(1).mean() for f in range(len(w)))
    return 1e3 * np.sqrt(C - B * B / A)


def main():
    sp, des = designs()
    spec = robust_spec(sp.spec)
    tol = ToleranceModel().scaled(2.0)
    pup = pupil_grid(spec.n_rings, spec.n_arms)
    lines = [f"errors at twice the limits of the model, {K} samples per design, "
             f"{len(spec.field_fractions) * 3 * len(pup)} rays per sample"]
    for d_i, (name, xc, g) in enumerate(des):
        draws = draw(np.random.default_rng(810000 + d_i), K, sp)
        _, (c, t, _) = sp.evaluate(xc[None], g[None])
        ck, tk, nm, dec, tilt = perturbed_batch(sp, c[0], t[0], g, draws, tol)
        ours = rms_reference(sp, c[0], t[0], g, draws, tol)
        fast = MonteCarlo(sp, draws, tol).system(c[0], t[0], g)
        ev = evaluate(ck, tk, nm, sp.topo, spec, dec=dec, tilt=tilt, keep_rays=True)
        ex = ev.extra
        zep = first_order(ck, tk, nm[:, :, 1], sp.topo.stop)["z_ep"]
        d_ray = d_ep = 0.0
        rms_o = np.empty(K)
        for k in range(K):
            pts = {}
            for w, wl in enumerate(spec.wavelengths):
                op = build(ck[k], tk[k], nm[k, :, w], dec[k], tilt[k], sp.topo.stop, ex["z_img"][k], spec)
                if w == spec.primary:
                    epl = float(be.to_numpy(op.paraxial.EPL()).ravel()[0])
                    d_ep = max(d_ep, abs(epl - zep[k]))
                for f, fr in enumerate(spec.field_fractions):
                    P0, D0 = launch_rays(zep[k:k + 1], spec.epd, np.full(len(pup), spec.hfov * fr), pup, z_start=-10.0)
                    one = np.ones(len(pup))
                    op.surfaces.trace(RealRays(*P0[0].T, *D0[0].T, one, one * wl))
                    xo = be.to_numpy(op.surfaces.x[-1]).ravel()
                    yo = be.to_numpy(op.surfaces.y[-1]).ravel()
                    pts[f, w] = np.stack([xo, yo], axis=1)
                    sel = (np.abs(ex["fld"] - spec.hfov * fr) < 1e-12) & (ex["wl_idx"] == w)
                    sel[-len(spec.field_fractions):] = False
                    P, D = ex["Pq"][k, sel], ex["Dq"][k, sel]
                    s = (ex["z_img"][k] - P[:, 2]) / D[:, 2]
                    mine = P[:, :2] + s[:, None] * D[:, :2]
                    d_ray = max(d_ray, np.abs(mine - pts[f, w]).max())
            ms = 0.0
            for f, wf in enumerate(spec.field_weights):
                q = np.concatenate([pts[f, w] for w in range(3)])
                ms += wf * ((q - q.mean(axis=0)) ** 2).sum(axis=1).mean()
            rms_o[k] = 1e3 * np.sqrt(ms)
        nominal = sp.evaluate(xc[None], g[None])[0].rms[0]
        # effect of the moving pupil: the extra beam shift of the perturbed system
        S = sp.topo.n_surfaces
        zero = np.zeros((S, 2))
        n0 = np.ones((S + 1, 3))
        n0[[1, 3, 6]] = sp.n_table[g]
        z0 = first_order(c, t, n0[None, :, 1], sp.topo.stop)["z_ep"][0]
        q0 = chief_shift(c[0], t[0], n0, zero, zero, z0, spec, sp.topo.stop)
        eff, big = [], 0.0
        for k in range(K):
            q = chief_shift(ck[k], tk[k], nm[k], dec[k], tilt[k], zep[k], spec, sp.topo.stop) - q0
            base = rms_shifted(ck[k], tk[k], nm[k], dec[k], tilt[k], zep[k], spec, 0 * q)
            assert abs(base / ours[k] - 1) < 1e-9
            eff.append(rms_shifted(ck[k], tk[k], nm[k], dec[k], tilt[k], zep[k], spec, q) / base - 1)
            big = max(big, np.abs(q).max())
        lines += [f"{name}",
                  f"  nominal RMS {nominal:.4f} um; perturbed RMS from {ours.min():.4f} to {ours.max():.4f} um",
                  f"  max |entrance pupil position difference|   {d_ep:.2e} mm",
                  f"  max |image intercept difference|           {d_ray:.2e} mm",
                  f"  max |RMS optiland - eclens|                {np.abs(rms_o - ours).max():.2e} um",
                  f"  max |RMS compiled - vectorised| (relative) {np.abs(fast / ours - 1).max():.2e}",
                  f"  pupil moved by the errors: up to {big:.4f} mm; following it changes the RMS by "
                  f"{100 * np.min(eff):+.2f} % to {100 * np.max(eff):+.2f} %"]
    text = "\n".join(lines)
    print(text)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
