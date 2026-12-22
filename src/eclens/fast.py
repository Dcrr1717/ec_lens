"""Compiled Monte Carlo kernel: RMS spot of many perturbed systems, one at a time.

Same formulas as ``trace.trace_real`` and the merit of ``lens.evaluate`` (polychromatic
RMS spot about each field's centroid, at the best common focus), written as plain loops
for numba. The arrays of one system fit in the processor cache, which is what makes it
faster than the vectorised code when several processes run at once. It returns only the
RMS: no constraints, no clear apertures. ``tests/test_robust.py`` checks it against the
vectorised code.
"""
from __future__ import annotations

import numba as nb
import numpy as np


@nb.njit(cache=True, fastmath=False)
def rms_kernel(c, t, n, dec, tilt, z_ep, a, sinf, cosf, wf, pup, image_tilt=False):
    """RMS spot (um) of K systems; inf where any ray fails.

    c, t (K, S); n (K, S+1, W); dec, tilt (K, S, 2); z_ep (K,); a = half entrance pupil;
    sinf, cosf, wf (F,) fields and weights; pup (P, 2) unit pupil points.

    With ``image_tilt`` the image plane may also turn about the x axis. The focus of field f
    is then dz + theta * h_f, with h_f the height of its centroid on the best untilted plane;
    dz and theta minimise the merit (a 2 x 2 linear system). All the fields lie on the y axis,
    so a turn about the y axis would change nothing.
    """
    K, S = c.shape
    W = n.shape[2]
    F = sinf.size
    P = pup.shape[0]
    m = W * P
    out = np.empty(K)
    X = np.empty(m)
    Y = np.empty(m)
    BX = np.empty(m)
    BY = np.empty(m)
    zv = np.empty(S)
    az = np.empty(S)
    fa = np.empty(F)
    fb = np.empty(F)
    fc = np.empty(F)
    hy = np.empty(F)
    hb = np.empty(F)
    for k in range(K):
        zv[0] = 0.0
        for j in range(1, S):
            zv[j] = zv[j - 1] + t[k, j - 1]
        for j in range(S):
            az[j] = np.sqrt(1.0 - tilt[k, j, 0] ** 2 - tilt[k, j, 1] ** 2)
        qa = qb = qc = 0.0
        good = np.isfinite(z_ep[k])
        for f in range(F):
            if not good:
                break
            s0 = -z_ep[k] / cosf[f]
            q = 0
            for w in range(W):
                if not good:
                    break
                for p in range(P):
                    x = a * pup[p, 0]
                    y = a * pup[p, 1] + s0 * sinf[f]
                    z = 0.0
                    L = 0.0
                    M = sinf[f]
                    N = cosf[f]
                    for j in range(S):
                        cj = c[k, j]
                        ax = tilt[k, j, 0]
                        ay = tilt[k, j, 1]
                        xl = x - dec[k, j, 0]
                        yl = y - dec[k, j, 1]
                        zl = z - zv[j]
                        bq = ax * L + ay * M + az[j] * N - cj * (xl * L + yl * M + zl * N)
                        cq = cj * (xl * xl + yl * yl + zl * zl) - 2.0 * (ax * xl + ay * yl + az[j] * zl)
                        disc = bq * bq - cj * cq
                        if disc < 0.0:
                            good = False
                            break
                        den = bq + np.sqrt(disc)
                        if den <= 0.0:
                            good = False
                            break
                        s = cq / den
                        xl += s * L
                        yl += s * M
                        zl += s * N
                        nx = ax - cj * xl
                        ny = ay - cj * yl
                        nz = az[j] - cj * zl
                        ci = L * nx + M * ny + N * nz
                        n1 = n[k, j, w]
                        n2 = n[k, j + 1, w]
                        rad = n2 * n2 - n1 * n1 * (1.0 - ci * ci)
                        if rad < 0.0 or 1.0 - cj * (ax * xl + ay * yl + az[j] * zl) <= 0.0:
                            good = False
                            break
                        g = np.copysign(np.sqrt(rad), ci) - n1 * ci
                        L = (n1 * L + g * nx) / n2
                        M = (n1 * M + g * ny) / n2
                        N = (n1 * N + g * nz) / n2
                        x = xl + dec[k, j, 0]
                        y = yl + dec[k, j, 1]
                        z = zl + zv[j]
                    if not good:
                        break
                    BX[q] = L / N
                    BY[q] = M / N
                    X[q] = x - z * BX[q]
                    Y[q] = y - z * BY[q]
                    q += 1
            if not good:
                break
            mx = my = mbx = mby = 0.0
            for q in range(m):
                mx += X[q]
                my += Y[q]
                mbx += BX[q]
                mby += BY[q]
            mx /= m
            my /= m
            mbx /= m
            mby /= m
            sa = sb = sc = 0.0
            for q in range(m):
                u = X[q] - mx
                v = Y[q] - my
                p1 = BX[q] - mbx
                p2 = BY[q] - mby
                sa += p1 * p1 + p2 * p2
                sb += u * p1 + v * p2
                sc += u * u + v * v
            fa[f], fb[f], fc[f], hy[f], hb[f] = sa / m, sb / m, sc / m, my, mby
            qa += wf[f] * sa / m
            qb += wf[f] * sb / m
            qc += wf[f] * sc / m
        if good and qa > 0.0:
            zi = -qb / qa
            ms = qc + zi * (2.0 * qb + zi * qa)
            if image_tilt:
                s0 = s1 = s2 = r0 = r1 = 0.0
                for f in range(F):
                    h = hy[f] + zi * hb[f]
                    wa = wf[f] * fa[f]
                    wb = wf[f] * (fb[f] + zi * fa[f])
                    s0 += wa
                    s1 += wa * h
                    s2 += wa * h * h
                    r0 += wb
                    r1 += wb * h
                det = s0 * s2 - s1 * s1
                if det > 1e-9 * s0 * s2:
                    ms += -(s2 * r0 - s1 * r1) / det * r0 - (s0 * r1 - s1 * r0) / det * r1
            out[k] = 1e3 * np.sqrt(max(ms, 0.0))
        else:
            out[k] = np.inf
    return out
