"""Manufacturing tolerances and temperature: Monte Carlo evaluation of a design.

Every sample perturbs the nominal system (the solved last curvature included)
and is scored with the same merit as the nominal design, with a refocus
compensator (the best common image plane is found again for every sample).

Error model
-----------
Every manufacturing error has a limit T. The error is normal with standard deviation
T/2, truncated at +-T: a part outside its tolerance is rejected.
  * radius of every lens surface: +-0.2 %
  * centre thickness of every lens: +-0.05 mm
  * every air space between elements: +-0.05 mm (shared in proportion between the
    parts of a space that contains the stop)
  * refractive index of every lens: +-0.0005, the same shift at all wavelengths
  * Abbe number of every lens: +-0.5 %, applied by scaling the dispersion n(lambda) - n_d
  * lateral decentre of every element (both surfaces together): +-0.025 mm in x and in y
  * tilt of every element as a rigid body about its middle point on the axis:
    +-1 arcmin about x and about y
  * temperature: uniform on [-10, 50] C. Glass indices follow the Schott model of
    each glass (``eclens.glass``); lens radii and thicknesses scale with the glass
    expansion coefficient; air spaces scale with an aluminium housing (23.6e-6 / K).
Not modelled: wedge between the two surfaces of a lens, surface irregularity, decentre of
the stop, temperature gradients. A tilt moves the vertices of its element along the axis
by less than 2e-7 mm (second order in the angle); that shift is neglected.

Perturbed systems are no longer rotationally symmetric, so the robust merit uses
the fields 0, +-0.7 and +-1.0 of the half field, with weights 1/3, 1/6, 1/6,
1/6, 1/6. For a centred system this equals the nominal merit (fields 0, 0.7, 1
with weights 1/3), which a test checks.

Common random numbers: the standardised draws are generated once (``draw``) and reused
for every design, so that designs are compared on the same samples, and an independent,
larger set is used for out-of-sample evaluation.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.special import ndtr, ndtri

from .fast import rms_kernel
from .glass import T_REF
from .lens import DesignSpace, evaluate
from .trace import first_order, pupil_grid


@dataclass(frozen=True)
class ToleranceModel:
    """Limits of the errors (see the module text); temperatures in Celsius."""
    radius_rel: float = 0.002
    thickness: float = 0.05
    air: float = 0.05
    index: float = 0.0005
    abbe_rel: float = 0.005
    decentre: float = 0.025
    tilt_arcmin: float = 1.0
    temp_lo: float = -10.0
    temp_hi: float = 50.0
    housing_alpha: float = 23.6e-6

    def scaled(self, k):
        """All manufacturing limits multiplied by k (temperature unchanged)."""
        names = ("radius_rel", "thickness", "air", "index", "abbe_rel", "decentre", "tilt_arcmin")
        return replace(self, **{f: getattr(self, f) * k for f in names})


NO_ERRORS = ToleranceModel(0, 0, 0, 0, 0, 0, 0, T_REF, T_REF)
ROBUST_FIELDS = (0.0, 0.7, -0.7, 1.0, -1.0)
ROBUST_WEIGHTS = (1 / 3, 1 / 6, 1 / 6, 1 / 6, 1 / 6)
GROUPS = ("radius", "thickness", "air", "index", "abbe", "decentre", "tilt", "temp")


def draw_shapes(space: DesignSpace):
    """Shape of one sample of every group of errors."""
    S = space.topo.n_surfaces
    E = len(space.topo.elements)
    A = len(space.topo.air_gaps)
    return {"radius": (S,), "thickness": (E,), "air": (A,), "index": (E,), "abbe": (E,),
            "decentre": (E, 2), "tilt": (E, 2), "temp": ()}


def standardise(u):
    """Uniform (0, 1) numbers -> error / limit: normal with sigma 1/2 truncated at +-1."""
    lo, hi = ndtr(-2.0), ndtr(2.0)
    return 0.5 * ndtri(lo + np.asarray(u) * (hi - lo))


def draw(rng, K, space: DesignSpace):
    """Standardised draws for K samples: errors in units of their limit, temperature in [0, 1]."""
    return {k: (rng.random((K,) + sh) if k == "temp" else standardise(rng.random((K,) + sh)))
            for k, sh in draw_shapes(space).items()}


def perturbed_batch(space: DesignSpace, c, t, glass, draws, tol: ToleranceModel):
    """Perturbed copies of ONE nominal system (c, t: (S,), glass: element glass ids).

    Returns c_k, t_k (K, S), n_media (K, S+1, W), dec (K, S, 2) and tilt (K, S, 2).
    """
    topo = space.topo
    spec = space.spec
    K = draws["temp"].shape[0]
    S = topo.n_surfaces
    W = len(spec.wavelengths)
    temp = tol.temp_lo + (tol.temp_hi - tol.temp_lo) * draws["temp"]
    dT = temp - T_REF
    ck = np.repeat(np.asarray(c, dtype=float)[None, :], K, axis=0)
    tk = np.repeat(np.asarray(t, dtype=float)[None, :], K, axis=0)
    dec = np.zeros((K, S, 2))
    tilt = np.zeros((K, S, 2))
    n_media = np.ones((K, S + 1, W))
    wl = np.asarray(spec.wavelengths)
    for e, (s1, s2) in enumerate(topo.elements):
        gl = space.catalog.glasses[glass[e]]
        grow = 1.0 + gl.alpha * dT
        for s in (s1, s2):
            ck[:, s] = ck[:, s] / ((1.0 + tol.radius_rel * draws["radius"][:, s]) * grow)
        # centre thickness: the glass between s1 and s2
        tc = tk[:, s1:s2].sum(axis=1)
        new_tc = (tc + tol.thickness * draws["thickness"][:, e]) * grow
        tk[:, s1:s2] *= (new_tc / tc)[:, None]
        # index at the sample temperature, then index and Abbe errors
        n_T = np.broadcast_to(gl.n(wl[None, :], temp[:, None]), (K, W))
        nd_T = n_T[:, spec.primary:spec.primary + 1]
        disp = (n_T - nd_T) / (1.0 + tol.abbe_rel * draws["abbe"][:, e])[:, None]
        n_media[:, s1 + 1:s2 + 1, :] = (nd_T + tol.index * draws["index"][:, e][:, None] + disp)[:, None, :]
        # rigid tilt about the middle of the element: both axes point along a, and the
        # vertices move sideways by their distance to the pivot
        a = np.sin(np.deg2rad(tol.tilt_arcmin / 60.0) * draws["tilt"][:, e, :])
        shift = tol.decentre * draws["decentre"][:, e, :]
        zs = np.concatenate([np.zeros((K, 1)), np.cumsum(tk[:, s1:s2], axis=1)], axis=1)
        arm = zs - 0.5 * new_tc[:, None]
        tilt[:, s1:s2 + 1, :] = a[:, None, :]
        dec[:, s1:s2 + 1, :] = shift[:, None, :] + arm[:, :, None] * a[:, None, :]
    for g, (sb, sf) in enumerate(topo.air_gaps):
        seg = tk[:, sb:sf]
        total = seg.sum(axis=1)
        new_total = (total + tol.air * draws["air"][:, g]) * (1.0 + tol.housing_alpha * dT)
        tk[:, sb:sf] = seg * (new_total / total)[:, None]
    return ck, tk, n_media, dec, tilt


def robust_spec(spec):
    """The same specification with the fields of the robust merit."""
    return spec.with_(field_fractions=ROBUST_FIELDS, field_weights=ROBUST_WEIGHTS)


def rms_reference(space: DesignSpace, c, t, element_glass, draws, tol):
    """RMS (um) of the perturbed copies of one system with the vectorised code of ``lens``."""
    ck, tk, n_media, dec, tilt = perturbed_batch(space, c, t, element_glass, draws, tol)
    ev = evaluate(ck, tk, n_media, space.topo, robust_spec(space.spec), dec=dec, tilt=tilt)
    return np.where(np.isfinite(ev.rms) & (ev.G[:, 0] <= 0), ev.rms, np.inf)


def one_at_a_time(space: DesignSpace):
    """Samples with one error at a time, for a sensitivity estimate without random numbers.

    The first sample has no error; then every decentre and tilt at + one standard deviation and
    every lens thickness at +- one, all at 20 C. Returns the draws and the weight of each sample
    (1/2 for the pairs). See ``spot_from_sensitivities``.
    """
    sd = 0.8796 / 2                    # of the truncated normal, in units of the limit
    rows = [(None, 0, 0.0, 0.0)]
    for g in ("decentre", "tilt", "thickness"):
        for j in range(int(np.prod(draw_shapes(space)[g]))):
            rows += [(g, j, sd, 0.5), (g, j, -sd, 0.5)] if g == "thickness" else [(g, j, sd, 1.0)]
    K = len(rows)
    dr = {g: np.zeros((K,) + s) for g, s in draw_shapes(space).items()}
    dr["temp"][:] = 0.5
    for k, (g, j, s, _) in enumerate(rows):
        if g is not None:
            dr[g].reshape(K, -1)[k, j] = s
    return dr, np.array([r[3] for r in rows])


def spot_from_sensitivities(rms, weight):
    """RMS of the spot over the errors, if their effects on its square just add up."""
    ms = np.square(rms)
    return float(np.sqrt(max(ms[0] + (weight[1:] * (ms[1:] - ms[0])).sum(), 0.0)))


class MonteCarlo:
    """Perturbed RMS of any design on one fixed set of samples (compiled kernel).

    Every sample is refocused; with ``image_tilt`` its image plane is also turned.
    """

    def __init__(self, space: DesignSpace, draws, tol: ToleranceModel = ToleranceModel(), image_tilt=False):
        self.space = space
        self.draws = draws
        self.tol = tol
        self.image_tilt = bool(image_tilt)
        rs = robust_spec(space.spec)
        th = np.deg2rad(np.asarray(rs.fields_deg))
        self._optics = (0.5 * float(rs.epd), np.sin(th), np.cos(th), np.asarray(rs.field_weights),
                        pupil_grid(rs.n_rings, rs.n_arms))

    def system(self, c, t, element_glass):
        """(K,) RMS of the perturbed copies of one system (c with the solved curvature)."""
        ck, tk, n_media, dec, tilt = perturbed_batch(self.space, c, t, element_glass, self.draws, self.tol)
        z_ep = first_order(ck, tk, n_media[:, :, self.space.spec.primary], self.space.topo.stop)["z_ep"]
        return rms_kernel(ck, tk, n_media, dec, tilt, z_ep, *self._optics, self.image_tilt)

    def system_last_lens(self, c, t, element_glass, step=0.02, limit=0.5):
        """As ``system``, after moving the last lens sideways to improve every sample.

        The mean square spot is fitted by a quadratic function of the shift (dx, dy) from six
        traces, and the system is traced again at its minimum (at most ``limit`` mm per axis).
        The shift is kept only where it helps. Costs 7 traces per sample.
        """
        ck, tk, n_media, dec, tilt = perturbed_batch(self.space, c, t, element_glass, self.draws, self.tol)
        z_ep = first_order(ck, tk, n_media[:, :, self.space.spec.primary], self.space.topo.stop)["z_ep"]
        s1, s2 = self.space.topo.elements[-1]

        def rms(shift):
            d = dec.copy()
            d[:, s1:s2 + 1, :] += np.asarray(shift)[..., None, :]
            return rms_kernel(ck, tk, n_media, d, tilt, z_ep, *self._optics, self.image_tilt)

        pts = step * np.array([[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, 1]], dtype=float)
        base = [rms(p[None]) for p in pts]
        x, y = pts.T
        w = np.linalg.solve(np.stack([np.ones(6), x, y, x * x, y * y, x * y], axis=1), np.square(base))
        H = np.stack([np.stack([2 * w[3], w[5]], -1), np.stack([w[5], 2 * w[4]], -1)], -2)
        best = np.linalg.solve(H, -np.stack([w[1], w[2]], -1)[..., None])[..., 0]
        return np.minimum(rms(np.clip(best, -limit, limit)), base[0])

    def __call__(self, xc, glass):
        """(B, K) RMS of every perturbed sample of every design."""
        xc = np.atleast_2d(np.asarray(xc, dtype=float))
        glass = np.atleast_2d(np.asarray(glass, dtype=int))
        _, (c, t, _) = self.space.evaluate(xc, glass)
        eg = self.space.element_glass(glass)
        return np.stack([self.system(c[b], t[b], eg[b]) for b in range(len(xc))])


def monte_carlo(space: DesignSpace, xc, glass, draws, tol: ToleranceModel = ToleranceModel()):
    """RMS spot (um) of every perturbed sample of every design: array (B, K)."""
    return MonteCarlo(space, draws, tol)(xc, glass)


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
