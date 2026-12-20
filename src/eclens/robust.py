"""Manufacturing tolerances and temperature: Monte Carlo evaluation of a design.

Every sample perturbs the nominal system (the solved last curvature included)
and is scored with the same merit as the nominal design, with a refocus
compensator (the best common image plane is found again for every sample).

Error model (Gaussian errors are given by their standard deviation; 2 sigma is
the usual "commercial" tolerance):
  * radius of every lens surface: relative error, sigma 0.1 %
  * centre thickness of every lens: sigma 0.025 mm
  * every air space between elements: sigma 0.025 mm (shared in proportion
    between the parts of a space that contains the stop)
  * refractive index of every lens: sigma 0.00025, the same shift at all wavelengths
  * Abbe number of every lens: relative sigma 0.25 %, applied by scaling the
    dispersion n(lambda) - n_d
  * lateral decentre of every element (both surfaces together): sigma 0.0125 mm in x and y
  * temperature: uniform on [-10, 50] C. Glass indices follow the Schott model of
    each glass (``eclens.glass``); lens radii and thicknesses scale with the glass
    expansion coefficient; air spaces scale with an aluminium housing (23.6e-6 / K).

Decentred systems are no longer rotationally symmetric, so the robust merit uses
the fields 0, +-0.7 and +-1.0 of the half field, with weights 1/3, 1/6, 1/6,
1/6, 1/6. For a centred system this equals the nominal merit (fields 0, 0.7, 1
with weights 1/3), which a test checks.

Common random numbers: the standard-normal and uniform draws are generated once
(``draw``) and reused for every design, so that designs are compared on the same
samples, and an independent, larger set is used for out-of-sample evaluation.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .glass import T_REF
from .lens import DesignSpace, evaluate, media_indices


@dataclass(frozen=True)
class ToleranceModel:
    radius_rel: float = 0.001
    thickness: float = 0.025
    air: float = 0.025
    index: float = 0.00025
    abbe_rel: float = 0.0025
    decentre: float = 0.0125
    temp_lo: float = -10.0
    temp_hi: float = 50.0
    housing_alpha: float = 23.6e-6

    def scaled(self, k):
        """All manufacturing sigmas multiplied by k (temperature unchanged)."""
        return ToleranceModel(self.radius_rel * k, self.thickness * k, self.air * k, self.index * k,
                              self.abbe_rel * k, self.decentre * k, self.temp_lo, self.temp_hi,
                              self.housing_alpha)


ROBUST_FIELDS = (0.0, 0.7, -0.7, 1.0, -1.0)
ROBUST_WEIGHTS = (1 / 3, 1 / 6, 1 / 6, 1 / 6, 1 / 6)


def draw(rng, K, space: DesignSpace):
    """Standardised random draws for K samples (common random numbers)."""
    S = space.topo.n_surfaces
    E = len(space.topo.elements)
    A = len(space.topo.air_gaps)
    return {
        "radius": rng.standard_normal((K, S)),
        "thickness": rng.standard_normal((K, E)),
        "air": rng.standard_normal((K, A)),
        "index": rng.standard_normal((K, E)),
        "abbe": rng.standard_normal((K, E)),
        "decentre": rng.standard_normal((K, E, 2)),
        "temp": rng.random(K),
    }


def perturbed_batch(space: DesignSpace, c, t, glass, draws, tol: ToleranceModel):
    """Perturbed copies of ONE nominal system (c, t: (S,), glass: element glass ids).

    Returns c_k, t_k (K, S), n_media (K, S+1, W) and dec (K, S, 2).
    """
    topo = space.topo
    spec = space.spec
    cat = space.catalog
    K = draws["temp"].shape[0]
    S = topo.n_surfaces
    temp = tol.temp_lo + (tol.temp_hi - tol.temp_lo) * draws["temp"]
    dT = temp - T_REF
    ck = np.repeat(np.asarray(c, dtype=float)[None, :], K, axis=0)
    tk = np.repeat(np.asarray(t, dtype=float)[None, :], K, axis=0)
    dec = np.zeros((K, S, 2))
    W = len(spec.wavelengths)
    gid = -np.ones(S + 1, dtype=int)
    n_media = np.ones((K, S + 1, W))
    wl = np.asarray(spec.wavelengths)
    for e, (s1, s2) in enumerate(topo.elements):
        g = glass[e]
        gl = cat.glasses[g]
        alpha = gl.alpha
        # radii: manufacturing error, then thermal scaling of the glass
        for s in (s1, s2):
            ck[:, s] = ck[:, s] / (1.0 + tol.radius_rel * draws["radius"][:, s])
            ck[:, s] = ck[:, s] / (1.0 + alpha * dT)
        # centre thickness: the glass between s1 and s2
        tc = tk[:, s1:s2].sum(axis=1)
        new_tc = (tc + tol.thickness * draws["thickness"][:, e]) * (1.0 + alpha * dT)
        tk[:, s1:s2] *= (new_tc / tc)[:, None]
        # index with temperature, then index and Abbe errors
        n_T = np.broadcast_to(gl.n(wl[None, :], temp[:, None]), (K, W))   # (K, W)
        nd_T = n_T[:, spec.primary:spec.primary + 1]
        disp = (n_T - nd_T) / (1.0 + tol.abbe_rel * draws["abbe"][:, e])[:, None]
        n_el = nd_T + tol.index * draws["index"][:, e][:, None] + disp
        for k in range(s1 + 1, s2 + 1):
            n_media[:, k, :] = n_el
            gid[k] = g
        dec[:, s1:s2 + 1, :] = tol.decentre * draws["decentre"][:, e, None, :]
    for a, (sb, sf) in enumerate(topo.air_gaps):
        seg = tk[:, sb:sf]
        total = seg.sum(axis=1)
        new_total = (total + tol.air * draws["air"][:, a]) * (1.0 + tol.housing_alpha * dT)
        tk[:, sb:sf] = seg * (new_total / total)[:, None]
    return ck, tk, n_media, dec


def monte_carlo(space: DesignSpace, xc, glass, draws, tol: ToleranceModel = ToleranceModel()):
    """RMS spot (um) of every perturbed sample of every design: array (B, K)."""
    xc = np.atleast_2d(np.asarray(xc, dtype=float))
    glass = np.atleast_2d(np.asarray(glass, dtype=int))
    _, (c, t, gid) = space.evaluate(xc, glass)
    rspec = space.spec.with_(field_fractions=ROBUST_FIELDS, field_weights=ROBUST_WEIGHTS)
    out = np.empty((len(xc), draws["temp"].shape[0]))
    for b in range(len(xc)):
        ck, tk, n_media, dec = perturbed_batch(space, c[b], t[b], space.element_glass(glass[b:b + 1])[0],
                                               draws, tol)
        ev = evaluate(ck, tk, n_media, space.topo, rspec, dec=dec)
        r = np.where(np.isfinite(ev.rms) & (ev.G[:, 0] <= 0), ev.rms, np.inf)
        out[b] = r
    return out


def risk(samples, kind):
    """Risk measure of RMS samples along the last axis: 'mean', 'p90' or 'cvar90'."""
    s = np.asarray(samples, dtype=float)
    if kind == "mean":
        return s.mean(axis=-1)
    if kind == "p90":
        return np.quantile(s, 0.9, axis=-1, method="inverted_cdf")
    if kind == "cvar90":
        k = max(1, int(np.ceil(0.1 * s.shape[-1])))
        return np.sort(s, axis=-1)[..., -k:].mean(axis=-1)
    raise ValueError(kind)
