"""Lens systems, their image-quality merit and their mechanical constraints.

A ``Topology`` says which media are glass, which surfaces bound each element
and where the aperture stop is. ``evaluate`` traces a batch of systems with that
topology and returns the polychromatic RMS spot radius at the best common focus,
the total track, the distortion, the glass mass and the constraint values.

Merit
-----
For every field f, rays of all wavelengths (equal weight) fill the entrance
pupil on an equal-area grid. Ray intercepts on a plane z are linear in z, so the
weighted mean square spot radius about each field's polychromatic centroid,

    M(z) = sum_f w_f mean_rays |r - r_centroid_f|^2,

is a quadratic in z. Its minimiser z* is the best common image plane (a focus
compensator) and RMS = sqrt(M(z*)). This is exact, not an approximation.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .glass import LINE_C, LINE_D, LINE_F, T_REF, Catalog
from .trace import first_order, intercept, launch_rays, pupil_grid, trace_real, vertex_positions


@dataclass(frozen=True)
class Spec:
    efl: float = 50.0                 # mm
    epd: float = 10.0                 # mm (F/5 with efl = 50)
    hfov: float = 20.0                # degrees, half field of view
    field_fractions: tuple = (0.0, 0.7, 1.0)
    field_weights: tuple = (1 / 3, 1 / 3, 1 / 3)
    wavelengths: tuple = (LINE_F, LINE_D, LINE_C)
    primary: int = 1                  # index of the d line in ``wavelengths``
    n_rings: int = 4
    n_arms: int = 12
    edge_min: float = 1.0             # minimum edge thickness of a lens, mm
    gap_edge_min: float = 0.5         # minimum axial clearance at the lens edges, mm
    bfd_min: float = 10.0             # minimum back focal distance, mm
    dist_max: float = 0.03            # maximum |distortion| at full field
    c_max: float = 0.08               # maximum |curvature| of the solved surface, 1/mm
    margin: float = 0.5               # added to the clear semi-diameter, mm
    stop_clear_min: float | None = None   # minimum axial clearance between the stop plane and
                                          # the edges of the neighbouring lenses, mm (None = not
                                          # constrained, as in the first benchmark)

    @property
    def fields_deg(self):
        return tuple(self.hfov * f for f in self.field_fractions)

    def with_(self, **kw):
        d = dict(self.__dict__)
        d.update(kw)
        return Spec(**d)


@dataclass(frozen=True)
class Topology:
    n_surfaces: int
    glass_media: tuple                # medium indices (1..S-1) that are glass
    elements: tuple                   # (front surface, back surface) of each element
    air_gaps: tuple                   # (back surface of one element, front surface of the next)
    stop: int                         # index of the (flat) stop surface
    solved: int = -1                  # surface whose curvature is solved for the focal length


def sag(c, h):
    """Sag of a sphere of curvature c at radial height h (nan beyond the hemisphere)."""
    ch2 = 1.0 - (c * h) ** 2
    with np.errstate(invalid="ignore"):
        return c * h * h / (1.0 + np.sqrt(ch2))


def cap_integral(c, h):
    """Integral of 2 pi r sag(r) dr from 0 to h: pi a (3 h^2 - a^2) / 6, a = sag(h)."""
    a = sag(c, h)
    return np.pi * a * (3.0 * h * h - a * a) / 6.0


def stop_clearance(c, zv, sd, topo, spec):
    """Axial clearance (mm) between the stop plane and the lens edges on each side of it.

    Measured at the mechanical semi-diameter h of every lens: how far the edge of its
    surface facing the stop stays from the stop plane (negative = the edge crosses the
    plane). The smallest value over the lenses before the stop, and over those after
    it, is returned. A lens smaller than the stop opening cannot touch the stop blade,
    so its clearance is never reported as negative.
    """
    st = topo.stop
    before = [e for e in topo.elements if e[1] < st]
    after = [e for e in topo.elements if e[0] > st]
    out = {}
    for name, elems, sign in (("stop_clear_before", before, 1.0), ("stop_clear_after", after, -1.0)):
        vals = []
        for s1, s2 in elems:
            s = s2 if sign > 0 else s1
            h = np.maximum(sd[:, s1], sd[:, s2]) + spec.margin
            h_safe = np.where(np.abs(c[:, s]) * h < 0.999, h, 0.0)
            clear = sign * (zv[:, st] - (zv[:, s] + sag(c[:, s], h_safe)))
            vals.append(np.where(h > sd[:, st], clear, np.maximum(clear, 0.0)))
        if vals:
            out[name] = np.min(vals, axis=0)
    return out


@dataclass
class Evaluation:
    rms: np.ndarray                   # (B,) polychromatic RMS spot radius, micrometres
    rms_field: np.ndarray             # (B, F)
    track: np.ndarray                 # (B,) first vertex to image plane, mm
    bfd: np.ndarray                   # (B,) last vertex to image plane, mm
    distortion: np.ndarray            # (B,) at full field (fraction)
    mass: np.ndarray                  # (B,) glass mass, g
    efl: np.ndarray                   # (B,) paraxial focal length at the primary wavelength
    G: np.ndarray                     # (B, m) constraints, feasible where all <= 0
    names: tuple = field(default=())  # constraint names
    extra: dict = field(default_factory=dict)

    @property
    def feasible(self):
        return np.all(self.G <= 0.0, axis=1)


def media_indices(glass_ids, n_table):
    """(B, S+1, W) indices from glass ids (-1 = air) and a (G, W) index table."""
    gid = np.asarray(glass_ids)
    n = np.ones(gid.shape + (n_table.shape[1],))
    g = gid >= 0
    n[g] = n_table[gid[g]]
    return n


def evaluate(c, t, n_media, topo: Topology, spec: Spec, density=None, dec=None, tilt=None,
             z_image=None, keep_rays=False):
    """Trace and score a batch of systems.

    c, t      : (B, S); t[:, -1] is ignored (the image plane is the best focus,
                or ``z_image`` if given).
    n_media   : (B, S+1, W) indices at the spec wavelengths.
    density   : (B, n_elements) in kg/m^3, for the mass (optional).
    dec, tilt : (B, S, 2) decentres and axis tilts of the surfaces (optional, see ``trace``).
    """
    c = np.asarray(c, dtype=float)
    t = np.asarray(t, dtype=float)
    B, S = c.shape
    W = len(spec.wavelengths)
    p = spec.primary
    fo = first_order(c, t, n_media[:, :, p], topo.stop)
    pupil = pupil_grid(spec.n_rings, spec.n_arms)
    F = len(spec.field_fractions)
    P_ = len(pupil)
    # ray layout: field-major, then wavelength, then pupil point; plus one chief
    # ray (pupil centre, primary wavelength) per field at the end.
    fld = np.repeat(np.asarray(spec.fields_deg), W * P_)
    wl_idx = np.tile(np.repeat(np.arange(W), P_), F)
    pxy = np.tile(pupil, (F * W, 1))
    fld = np.concatenate([fld, np.asarray(spec.fields_deg)])
    wl_idx = np.concatenate([wl_idx, np.full(F, p)])
    pxy = np.concatenate([pxy, np.zeros((F, 2))])
    R = len(fld)
    z_ep = np.where(np.isfinite(fo["z_ep"]), fo["z_ep"], 0.0)
    P0, D0 = launch_rays(z_ep, spec.epd, fld, pxy)
    n_rays = n_media[:, :, wl_idx]                       # (B, S+1, R)
    Pq, Dq, h, ok = trace_real(c, t, n_rays, P0, D0, dec, tilt)
    ok &= np.isfinite(Pq).all(axis=-1) & np.isfinite(Dq).all(axis=-1)
    n_main = F * W * P_
    main = slice(0, n_main)

    # intercepts x = a + b z on a plane z
    with np.errstate(divide="ignore", invalid="ignore"):
        bx = Dq[..., 0] / Dq[..., 2]
        by = Dq[..., 1] / Dq[..., 2]
    ax = Pq[..., 0] - Pq[..., 2] * bx
    ay = Pq[..., 1] - Pq[..., 2] * by
    okm = ok[:, main]
    for arr in (ax, ay, bx, by):
        arr[~ok] = 0.0
    shape = (B, F, W * P_)
    w_f = np.asarray(spec.field_weights)[None, :]

    def centred(a):
        a = a[:, main].reshape(shape)
        return a - a.mean(axis=2, keepdims=True)

    axc, ayc, bxc, byc = (centred(a) for a in (ax, ay, bx, by))
    A = (w_f * (bxc**2 + byc**2).mean(axis=2)).sum(axis=1)
    Bq = (w_f * (axc * bxc + ayc * byc).mean(axis=2)).sum(axis=1)
    zv = vertex_positions(t)
    if z_image is None:
        with np.errstate(divide="ignore", invalid="ignore"):
            z_img = np.where(A > 0, -Bq / A, zv[:, -1])
    else:
        z_img = np.broadcast_to(np.asarray(z_image, dtype=float), (B,)).copy()
    ex = axc + bxc * z_img[:, None, None]
    ey = ayc + byc * z_img[:, None, None]
    ms_field = (ex**2 + ey**2).mean(axis=2)
    rms_field = 1e3 * np.sqrt(ms_field)
    rms = 1e3 * np.sqrt((w_f * ms_field).sum(axis=1))
    bfd = z_img - zv[:, -1]
    track = z_img.copy()

    # distortion of the chief ray at full field (last chief ray)
    y_chief = ay[:, -1] + by[:, -1] * z_img
    y_ideal = spec.efl * np.tan(np.deg2rad(spec.hfov))
    distortion = (y_chief - y_ideal) / y_ideal

    # mechanics: clear semi-diameters from the traced rays
    h_ok = np.where(ok[:, None, :], h, 0.0)
    sd = h_ok.max(axis=2)                                 # (B, S)
    names = ["ray_failures", "solved_curvature"]
    G = [10.0 * (1.0 - ok.mean(axis=1)), np.abs(c[:, topo.solved]) - spec.c_max]
    mech_sd = {}
    edge = []
    mass = np.zeros(B)
    for k, (s1, s2) in enumerate(topo.elements):
        hm = np.maximum(sd[:, s1], sd[:, s2]) + spec.margin
        mech_sd[k] = hm
        dom = np.maximum(np.abs(c[:, s1]), np.abs(c[:, s2])) * hm
        G.append(dom - 0.999)
        names.append(f"sag_domain_{k}")
        hm_safe = np.where(dom < 0.999, hm, 0.0)
        tc = zv[:, s2] - zv[:, s1]
        te = tc - sag(c[:, s1], hm_safe) + sag(c[:, s2], hm_safe)
        edge.append(te)
        G.append(spec.edge_min - te)
        names.append(f"edge_{k}")
        if density is not None:
            vol = np.pi * hm_safe**2 * tc + cap_integral(c[:, s2], hm_safe) - cap_integral(c[:, s1], hm_safe)
            mass += density[:, k] * vol * 1e-6        # kg/m^3 * mm^3 -> g
    elem_of_surface = {}
    for k, (s1, s2) in enumerate(topo.elements):
        elem_of_surface[s1] = k
        elem_of_surface[s2] = k
    for g_i, (sb, sf) in enumerate(topo.air_gaps):
        hb = mech_sd[elem_of_surface[sb]]
        hf = mech_sd[elem_of_surface[sf]]
        hh = np.minimum(hb, hf)
        dom = np.maximum(np.abs(c[:, sb]), np.abs(c[:, sf])) * hh
        hh = np.where(dom < 0.999, hh, 0.0)
        clear = (zv[:, sf] - zv[:, sb]) + sag(c[:, sf], hh) - sag(c[:, sb], hh)
        G.append(spec.gap_edge_min - clear)
        names.append(f"gap_edge_{g_i}")
    clearance = stop_clearance(c, zv, sd, topo, spec)
    if spec.stop_clear_min is not None:
        for name, clear in clearance.items():
            G.append(spec.stop_clear_min - clear)
            names.append(name)
    G.append(spec.bfd_min - bfd)
    names.append("bfd")
    G.append(100.0 * (np.abs(distortion) - spec.dist_max))
    names.append("distortion")
    G = np.stack(G, axis=1)
    G = np.where(np.isfinite(G), G, 1e6)
    bad = ~np.isfinite(rms) | ~np.isfinite(track)
    G[bad, 0] = np.maximum(G[bad, 0], 10.0)
    extra = {"sd": sd, "edge": np.stack(edge, axis=1), "z_ep": fo["z_ep"], "bfl_paraxial": fo["bfl"],
             "stop_clearance": np.stack(list(clearance.values()), axis=1)}
    if keep_rays:
        extra.update({"Pq": Pq, "Dq": Dq, "ok": ok, "fld": fld, "wl_idx": wl_idx, "pxy": pxy, "z_img": z_img})
    return Evaluation(rms=rms, rms_field=rms_field, track=track, bfd=bfd, distortion=distortion,
                      mass=mass, efl=fo["efl"], G=G, names=tuple(names), extra=extra)


# ---------------------------------------------------------------------------
# Design spaces
# ---------------------------------------------------------------------------

class DesignSpace:
    """Maps a mixed vector (continuous part, glass part) to lens systems."""

    topo: Topology
    cont_names: tuple
    cont_lower: np.ndarray
    cont_upper: np.ndarray
    n_glass: int

    def __init__(self, spec: Spec | None = None, catalog: Catalog | None = None):
        self.spec = spec or Spec()
        self.catalog = catalog or Catalog()
        self.n_table = self.catalog.n_table(self.spec.wavelengths)

    @property
    def n_cont(self):
        return len(self.cont_names)

    def to_unit(self, xc):
        return (np.asarray(xc) - self.cont_lower) / (self.cont_upper - self.cont_lower)

    def from_unit(self, u):
        return self.cont_lower + np.clip(u, 0.0, 1.0) * (self.cont_upper - self.cont_lower)

    def build(self, xc, glass, n_table=None):
        raise NotImplementedError

    def evaluate(self, xc, glass, **kw):
        """xc: (B, n_cont) physical units; glass: (B, n_glass) catalogue indices."""
        xc = np.atleast_2d(np.asarray(xc, dtype=float))
        glass = np.atleast_2d(np.asarray(glass, dtype=int))
        c, t, gid = self.build(xc, glass)
        n_media = media_indices(gid, self.n_table)
        c[:, self.topo.solved] = solve_focal(c, t, n_media[:, :, self.spec.primary], self.spec.efl)
        density = self.catalog.density[self.element_glass(glass)]
        return evaluate(c, t, n_media, self.topo, self.spec, density=density, **kw), (c, t, gid)

    def element_glass(self, glass):
        """(B, n_elements) glass index of every element."""
        return glass


def solve_focal(c, t, n_primary, efl):
    from .trace import solve_last_curvature
    return solve_last_curvature(c, t, n_primary, efl)


class Triplet(DesignSpace):
    """Cooke triplet: three singlets, aperture stop in the second air space.

    Surfaces: 0,1 lens 1 | 2,3 lens 2 | 4 stop (flat) | 5,6 lens 3.
    Continuous variables (11): c1..c5 (c6 is solved for the focal length), the
    three centre thicknesses, the two air spaces and the stop position as a
    fraction of the second air space. Categorical variables (3): the glasses.
    """

    topo = Topology(n_surfaces=7, glass_media=(1, 3, 6), elements=((0, 1), (2, 3), (5, 6)),
                    air_gaps=((1, 2), (3, 5)), stop=4, solved=6)
    cont_names = ("c1", "c2", "c3", "c4", "c5", "t1", "t2", "t3", "g1", "g2", "stop_frac")
    cont_lower = np.array([-0.08] * 5 + [1.0, 1.0, 1.0, 0.5, 0.5, 0.0])
    cont_upper = np.array([0.08] * 5 + [8.0, 8.0, 8.0, 15.0, 15.0, 1.0])
    n_glass = 3

    def build(self, xc, glass):
        B = xc.shape[0]
        c1, c2, c3, c4, c5, t1, t2, t3, g1, g2, fr = xc.T
        z = np.zeros(B)
        c = np.stack([c1, c2, c3, c4, z, c5, z], axis=1)
        t = np.stack([t1, g1, t2, fr * g2, (1.0 - fr) * g2, t3, z], axis=1)
        gid = -np.ones((B, 8), dtype=int)
        gid[:, 1] = glass[:, 0]
        gid[:, 3] = glass[:, 1]
        gid[:, 6] = glass[:, 2]
        return c, t, gid
