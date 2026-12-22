"""The tilted image plane against optiland, with errors at four times the limits.

For three designs, every perturbed copy is rebuilt in optiland with a last surface that is
really turned about the x axis, and the spot is measured inside that surface. The merit of
``fast.rms_kernel`` moves the focus of a whole field at once (dz + theta h), so a small
difference is expected; it is reported here.

Writes results/levels/validation_optiland_image_tilt.txt.
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import numpy as np
import optiland.backend as be
from optiland.rays import RealRays

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from validate_optiland_perturbed import build  # noqa: E402

from eclens.lens import evaluate  # noqa: E402
from eclens.robust import MonteCarlo, ToleranceModel, draw, perturbed_batch, robust_spec  # noqa: E402
from eclens.trace import first_order, launch_rays, pupil_grid  # noqa: E402
from eclens.variants import VARIANTS  # noqa: E402

K = 12


def planes(ev, w):
    """(z on the axis, theta, merit) of every copy with plain numpy, by the formula of the kernel."""
    F = len(w)
    P, D = ev.extra["Pq"][:, :-F], ev.extra["Dq"][:, :-F]
    b = D[..., :2] / D[..., 2:]
    a = P[..., :2] + b * (ev.extra["z_img"][:, None, None] - P[..., 2:])
    a, b = (v.reshape(len(P), F, -1, 2) for v in (a, b))
    h = a[..., 1].mean(axis=2)
    a, b = (v - v.mean(axis=2, keepdims=True) for v in (a, b))
    A, B = w * (b**2).sum(-1).mean(-1), w * (a * b).sum(-1).mean(-1)
    M = np.stack([np.stack([A.sum(1), (A * h).sum(1)], -1), np.stack([(A * h).sum(1), (A * h * h).sum(1)], -1)], -2)
    x = np.linalg.solve(M, -np.stack([B.sum(1), (B * h).sum(1)], -1)[..., None])[..., 0]
    dz = x[:, :1] + x[:, 1:] * h
    C = w * (a**2).sum(-1).mean(-1)
    merit = 1e3 * np.sqrt((C + 2 * B * dz + A * dz**2).sum(1))
    return ev.extra["z_img"] + x[:, 0], x[:, 1], merit


def tilted_spots(sp, c, t, gl, d, tol, optiland=True):
    """(spot measured by optiland, spot of the merit with plain numpy, turn) of every copy, um and rad."""
    spec = robust_spec(sp.spec)
    w = np.asarray(spec.field_weights)
    pup = pupil_grid(spec.n_rings, spec.n_arms)
    one = np.ones(len(pup))
    ck, tk, nm, dec, tilt = perturbed_batch(sp, c, t, gl, d, tol)
    ev = evaluate(ck, tk, nm, sp.topo, spec, dec=dec, tilt=tilt, keep_rays=True)
    z, th, merit = planes(ev, w)
    if not optiland:
        return None, merit, th
    zep = first_order(ck, tk, nm[:, :, spec.primary], sp.topo.stop)["z_ep"]
    theirs = np.empty(len(ck))
    for k in range(len(ck)):
        pts = [[] for _ in w]
        for i, wl in enumerate(spec.wavelengths):
            op = build(ck[k], tk[k], nm[k, :, i], dec[k], tilt[k], sp.topo.stop, z[k], spec, image_rx=np.arctan(th[k]))
            for f, ang in enumerate(spec.fields_deg):
                P, D = launch_rays(zep[k:k + 1], spec.epd, np.full(len(pup), ang), pup, z_start=-10.0)
                op.surfaces.trace(RealRays(*P[0].T, *D[0].T, one, one * wl))
                s = op.surfaces
                pts[f].append(np.stack([be.to_numpy(q[-1]).ravel() for q in (s.x, s.y, s.z)], 1))
        q = np.stack([np.concatenate(p) for p in pts])
        # every point lies on the plane that was asked for (global coordinates)
        assert np.abs(q[..., 2] - q[..., 2].mean() - th[k] * (q[..., 1] - q[..., 1].mean())).max() < 1e-9
        assert np.ptp(q[..., 2]) > 0
        q = q - q.mean(axis=1, keepdims=True)
        theirs[k] = 1e3 * np.sqrt((w * (q**2).sum(-1).mean(-1)).sum())
    return theirs, merit, th


def main():
    sp = VARIANTS["levels"].space()
    tol = ToleranceModel().scaled(4.0)
    xc, g = VARIANTS["levels"].reference(sp)
    sel = [("reference triplet", xc[0], g[0])]
    best = json.loads((ROOT / "results" / "robust" / "summary.json").read_text())["best_60"]
    for n in ("N", "R"):
        sel.append((f"best {n} of the first study", sp.from_unit(np.array(best[n]["u"])[None])[0], np.array(best[n]["glass"])))
    lines = [f"Tilted image plane against optiland: {K} copies per design, errors at 4 times the limits.", ""]
    for name, x, gl in sel:
        _, (c, t, _) = sp.evaluate(x[None], gl[None])
        d = draw(np.random.default_rng(4242), K, sp)
        ours = MonteCarlo(sp, d, tol, image_tilt=True).system(c[0], t[0], gl)
        flat = MonteCarlo(sp, d, tol).system(c[0], t[0], gl)
        theirs, _, th = tilted_spots(sp, c[0], t[0], gl, d, tol)
        e = np.abs(ours / theirs - 1)
        lines += [name, f"  turn of the image plane: up to {np.rad2deg(np.abs(th)).max():.2f} degrees",
                  f"  spot refocused only {np.median(flat):.3f} um, with the turn {np.median(ours):.3f} um (medians)",
                  f"  our merit against optiland: largest relative difference {e.max():.1e}, median {np.median(e):.1e}", ""]
        assert e.max() < 0.01
    out = ROOT / "results" / "levels" / "validation_optiland_image_tilt.txt"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
