"""Sequential ray tracing through spherical surfaces, vectorised over systems.

Conventions
-----------
* A system has ``S`` surfaces, numbered 0..S-1 from the object side. Surface j
  separates medium j (before) from medium j+1 (after); medium 0 is object space
  and medium S is image space.
* ``c``  : (B, S) curvatures 1/R in 1/mm (0 for a plane).
* ``t``  : (B, S) axial distance from surface j to surface j+1 in mm; the last
  entry is ignored by the tracer (the image plane is found by the caller).
* ``n``  : (B, S+1) refractive indices of the media at one wavelength (paraxial),
  or (B, S+1, R) for real rays, so that every ray may carry its own wavelength.
* ``dec``: optional (B, S, 2) lateral decentres (x, y) of the surface vertices in mm.
* ``tilt``: optional (B, S, 2) x and y components of the unit axis vector a of each
  surface (the direction from its vertex to its centre of curvature for c > 0), so
  a = (0, 0, 1) for an untilted surface and |(a_x, a_y)| = sin(tilt angle).
* z is measured along the axis from the vertex of surface 0. Directions are unit
  vectors (L, M, N). The y-z plane is the meridional plane.

Real rays use the exact sphere intersection in the numerically stable form

    t = C / (B + sqrt(B^2 - c C)),  B = a . D - c (P . D),  C = c |P|^2 - 2 a . P,

(P measured from the surface vertex), which also covers c = 0 and tilted planes, and
Snell's law in vector form, n' D' = n D + (n' cos I' - n cos I) nhat, with the unit
normal nhat = a - c P. For an untilted surface B = N - c (P . D), C = c |P|^2 - 2 z and
nhat = (-c x, -c y, 1 - c z). A ray fails when it misses a sphere, meets it beyond the
hemisphere, or is totally internally reflected.
"""
from __future__ import annotations

import numpy as np


def vertex_positions(t):
    """(B, S) axial position of each surface vertex, surface 0 at z = 0."""
    t = np.asarray(t, dtype=float)
    zv = np.zeros_like(t)
    zv[:, 1:] = np.cumsum(t[:, :-1], axis=1)
    return zv


def paraxial_trace(c, t, n, y0, u0):
    """Paraxial y-nu trace.

    Returns heights ``y`` (B, S) at every surface and reduced angles ``nu``
    (B, S+1) in every medium (nu[:, 0] is the object-space value).
    """
    c = np.asarray(c, dtype=float)
    B, S = c.shape
    y = np.empty((B, S))
    nu = np.empty((B, S + 1))
    nu[:, 0] = n[:, 0] * u0
    yj = np.broadcast_to(np.asarray(y0, dtype=float), (B,)).copy()
    for j in range(S):
        y[:, j] = yj
        nu[:, j + 1] = nu[:, j] - yj * c[:, j] * (n[:, j + 1] - n[:, j])
        if j < S - 1:
            yj = yj + t[:, j] * nu[:, j + 1] / n[:, j + 1]
    return y, nu


def first_order(c, t, n, stop):
    """First-order data for an object at infinity.

    Returns a dict with the effective focal length ``efl``, the paraxial back
    focal length ``bfl`` (from the last vertex), and the entrance-pupil position
    ``z_ep`` (from the first vertex) for an aperture stop at surface ``stop``.
    """
    B, S = np.shape(c)
    ym, num = paraxial_trace(c, t, n, 1.0, 0.0)     # marginal-type ray
    ya, _ = paraxial_trace(c, t, n, 0.0, 1.0)       # ray through the first vertex
    u_img = num[:, S] / n[:, S]
    with np.errstate(divide="ignore", invalid="ignore"):
        efl = -1.0 / u_img
        bfl = -ym[:, S - 1] / u_img
        z_ep = ya[:, stop] / ym[:, stop]
    return {"efl": efl, "bfl": bfl, "z_ep": z_ep}


def solve_last_curvature(c, t, n, efl_target):
    """Curvature of the last surface that gives the requested focal length.

    The last curvature does not change the paraxial ray before it refracts at
    the last surface, so the angle solve is exact:
        c_L = (nu_L - nu_img) / (y_L (n_S - n_{S-1})),  nu_img = -n_S / f.
    """
    c = np.array(c, dtype=float)
    B, S = c.shape
    c[:, S - 1] = 0.0
    y, nu = paraxial_trace(c, t, n, 1.0, 0.0)
    nu_img = -n[:, S] / efl_target
    with np.errstate(divide="ignore", invalid="ignore"):
        cl = (nu[:, S - 1] - nu_img) / (y[:, S - 1] * (n[:, S] - n[:, S - 1]))
    return cl


def trace_real(c, t, n, P, D, dec=None, tilt=None):
    """Trace real rays through all surfaces.

    Parameters
    ----------
    c, t : (B, S)
    n    : (B, S+1, R) index seen by each ray in each medium.
    P, D : (B, R, 3) start points (object side of surface 0) and unit directions.
    dec  : (B, S, 2) or None.
    tilt : (B, S, 2) or None.

    Returns
    -------
    P_out, D_out : (B, R, 3) point on the last surface and image-space direction.
    h            : (B, S, R) radial height of each ray in each surface's frame.
    ok           : (B, R) True where the ray passed every surface.
    """
    c = np.asarray(c, dtype=float)
    B, S = c.shape
    zv = vertex_positions(t)
    x, y, z = (np.array(P[..., k], dtype=float) for k in range(3))
    L, M, N = (np.array(D[..., k], dtype=float) for k in range(3))
    R = x.shape[1]
    ok = np.ones((B, R), dtype=bool)
    h = np.empty((B, S, R))
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        _loop(S, c, zv, dec, tilt, n, x, y, z, L, M, N, ok, h)
    return _pack(x, y, z, L, M, N, h, ok)


def _pack(x, y, z, L, M, N, h, ok):
    return np.stack([x, y, z], axis=-1), np.stack([L, M, N], axis=-1), h, ok


def _loop(S, c, zv, dec, tilt, n, x, y, z, L, M, N, ok, h):
    """Surface loop of ``trace_real``; updates the ray arrays in place."""
    for j in range(S):
        cj = c[:, j, None]
        dx = dec[:, j, 0, None] if dec is not None else 0.0
        dy = dec[:, j, 1, None] if dec is not None else 0.0
        xl = x - dx
        yl = y - dy
        zl = z - zv[:, j, None]
        if tilt is None:
            bq = N - cj * (xl * L + yl * M + zl * N)
            cq = cj * (xl * xl + yl * yl + zl * zl) - 2.0 * zl
        else:
            ax = tilt[:, j, 0, None]
            ay = tilt[:, j, 1, None]
            az = np.sqrt(1.0 - ax * ax - ay * ay)
            bq = ax * L + ay * M + az * N - cj * (xl * L + yl * M + zl * N)
            cq = cj * (xl * xl + yl * yl + zl * zl) - 2.0 * (ax * xl + ay * yl + az * zl)
        disc = bq * bq - cj * cq
        miss = disc < 0.0
        den = bq + np.sqrt(np.where(miss, 0.0, disc))
        bad_den = den <= 0.0
        s = cq / np.where(bad_den, 1.0, den)
        xl = xl + s * L
        yl = yl + s * M
        zl = zl + s * N
        nx = -cj * xl
        ny = -cj * yl
        if tilt is None:
            nz = 1.0 - cj * zl
            front = nz
            r2 = xl * xl + yl * yl
        else:
            along = ax * xl + ay * yl + az * zl       # height above the tangent plane
            nx = ax + nx
            ny = ay + ny
            nz = az - cj * zl
            front = 1.0 - cj * along
            r2 = np.maximum(xl * xl + yl * yl + zl * zl - along * along, 0.0)
        cos_i = L * nx + M * ny + N * nz
        n1 = n[:, j, :]
        n2 = n[:, j + 1, :]
        rad = n2 * n2 - n1 * n1 * (1.0 - cos_i * cos_i)
        tir = rad < 0.0
        g = np.copysign(np.sqrt(np.where(tir, 0.0, rad)), cos_i) - n1 * cos_i
        L[...] = (n1 * L + g * nx) / n2
        M[...] = (n1 * M + g * ny) / n2
        N[...] = (n1 * N + g * nz) / n2
        ok &= ~(miss | bad_den | tir | (front <= 0.0))
        h[:, j, :] = np.sqrt(r2)
        x[...] = xl + dx
        y[...] = yl + dy
        z[...] = zl + zv[:, j, None]


def pupil_grid(n_rings=4, n_arms=12):
    """Equal-area polar sampling of the unit disc (no centre point).

    Ring i (1..n_rings) has radius sqrt((i - 1/2) / n_rings) and n_arms points,
    staggered on alternate rings, so every point represents the same area.
    """
    pts = []
    for i in range(1, n_rings + 1):
        r = np.sqrt((i - 0.5) / n_rings)
        off = 0.5 if i % 2 == 0 else 0.0
        ang = 2.0 * np.pi * (np.arange(n_arms) + off) / n_arms
        pts.append(np.stack([r * np.cos(ang), r * np.sin(ang)], axis=1))
    return np.concatenate(pts, axis=0)


def launch_rays(z_ep, epd, field_deg, pupil_xy, z_start=0.0):
    """Rays from an object at infinity aimed at the paraxial entrance pupil.

    Each ray crosses the entrance-pupil plane z = z_ep at (px, py) * epd / 2 and
    travels at angle ``field_deg`` in the y-z plane. It is returned on the
    plane z = z_start (any plane on the object side of surface 0 works, because
    the intersection formula takes the root next to the vertex).

    z_ep : (B,); field_deg : (R,); pupil_xy : (R, 2). Returns P, D of shape (B, R, 3).
    """
    z_ep = np.asarray(z_ep, dtype=float)[:, None]
    th = np.deg2rad(np.asarray(field_deg, dtype=float))[None, :]
    a = 0.5 * float(epd)
    Lr = np.zeros_like(th)
    Mr = np.sin(th)
    Nr = np.cos(th)
    x_ep = a * pupil_xy[None, :, 0]
    y_ep = a * pupil_xy[None, :, 1]
    s = (z_start - z_ep) / Nr
    B = z_ep.shape[0]
    P = np.stack(np.broadcast_arrays(x_ep + s * Lr, y_ep + s * Mr, z_start + 0.0 * s), axis=-1)
    D = np.stack(np.broadcast_arrays(Lr, Mr, Nr), axis=-1)
    return np.broadcast_to(P, (B,) + P.shape[1:]).copy(), np.broadcast_to(D, (B,) + D.shape[1:]).copy()


def intercept(P, D, z_plane):
    """(x, y) where rays (B, R, 3) cross the plane(s) z = z_plane (B,)."""
    zp = np.asarray(z_plane, dtype=float)[:, None]
    s = (zp - P[..., 2]) / D[..., 2]
    return P[..., 0] + s * D[..., 0], P[..., 1] + s * D[..., 1]
