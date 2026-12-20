import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from eclens.glass import LINE_C, LINE_D, LINE_F, Catalog, air_index
from eclens.lens import Spec, Triplet, cap_integral, evaluate, media_indices, sag
from eclens.objspace import ObjectiveSpace, hv2d, nondominated
from eclens.trace import (first_order, intercept, launch_rays, paraxial_trace, pupil_grid,
                          solve_last_curvature, trace_real)

CAT = Catalog()
REF_R = [22.01359, -435.76044, -22.21328, 20.29192, 79.68360, -18.39533]
REF_T = [3.25896, 6.00755, 0.99997, 4.75041, 2.95208, 42.20778]


def reference_system():
    c = np.array([[1 / REF_R[0], 1 / REF_R[1], 1 / REF_R[2], 1 / REF_R[3], 0.0, 1 / REF_R[4], 1 / REF_R[5]]])
    t = np.array([[REF_T[0], REF_T[1], REF_T[2], 0.0, REF_T[3], REF_T[4], REF_T[5]]])
    gid = np.array([[-1, CAT.index("N-SK16"), -1, CAT.index("F2"), -1, -1, CAT.index("N-SK16"), -1]])
    n = media_indices(gid, CAT.n_table([LINE_F, LINE_D, LINE_C]))
    return c, t, n


def test_catalogue_matches_published_nd_vd():
    nd = np.array([g.n_catalog(LINE_D) for g in CAT.glasses])
    nf = np.array([g.n_catalog(LINE_F) for g in CAT.glasses])
    nc = np.array([g.n_catalog(LINE_C) for g in CAT.glasses])
    assert np.abs(nd - CAT.nd).max() < 5e-6           # catalogue rounds to 5 decimals
    assert np.abs((nd - 1) / (nf - nc) - CAT.vd).max() < 0.01


def test_temperature_model_reduces_to_catalogue_at_20C():
    g = CAT.glasses[CAT.index("N-BK7")]
    assert g.n(LINE_D, 20.0) == pytest.approx(g.n_catalog(LINE_D), abs=1e-15)
    assert air_index(LINE_D, 15.0) == pytest.approx(1.000276, abs=2e-6)   # Edlen, 15 C, 1 atm
    dn = (g.n(LINE_D, 40.0) - g.n(LINE_D, 20.0)) / 20.0
    assert 1e-6 < dn < 5e-6                            # N-BK7: a few 1e-6 per K, positive


def test_snell_at_a_plane():
    n1, n2, th = 1.0, 1.5, np.deg2rad(30)
    c = np.zeros((1, 1))
    t = np.zeros((1, 1))
    n = np.array([[[n1], [n2]]])
    P = np.array([[[0.0, 0.0, -1.0]]])
    D = np.array([[[0.0, np.sin(th), np.cos(th)]]])
    _, Dq, _, ok = trace_real(c, t, n, P, D)
    assert ok.all()
    assert n2 * Dq[0, 0, 1] == pytest.approx(n1 * np.sin(th), abs=1e-15)
    assert np.linalg.norm(Dq[0, 0]) == pytest.approx(1.0, abs=1e-15)


def test_total_internal_reflection_fails():
    c = np.zeros((1, 1))
    t = np.zeros((1, 1))
    n = np.array([[[1.5], [1.0]]])
    th = np.deg2rad(60)                                # beyond the 41.8 deg critical angle
    _, _, _, ok = trace_real(c, t, n, np.zeros((1, 1, 3)), np.array([[[0, np.sin(th), np.cos(th)]]]))
    assert not ok.any()


def test_plane_parallel_plate_focus_shift():
    """A plate of thickness d and index n moves the paraxial focus by d (1 - 1/n)."""
    f, d, nn = 100.0, 10.0, 1.5
    # thin lens of focal length f made as a single surface into air would need a medium;
    # use a paraxial check: marginal ray converging to a point, then a plate.
    c = np.zeros((1, 2))
    t = np.array([[d, 0.0]])
    n = np.array([[1.0, nn, 1.0]])
    y, nu = paraxial_trace(c, t, n, 1.0, -1.0 / f)
    z_focus = d + (-y[0, 1] / (nu[0, 2] / n[0, 2]))
    assert z_focus - f == pytest.approx(d * (1 - 1 / nn), abs=1e-12)


def test_focal_length_solve_is_exact():
    c, t, n = reference_system()
    cl = solve_last_curvature(c, t, n[:, :, 1], 50.0)
    c2 = c.copy()
    c2[:, -1] = cl
    assert first_order(c2, t, n[:, :, 1], stop=4)["efl"][0] == pytest.approx(50.0, abs=1e-12)


def test_paraxial_limit_of_real_rays():
    """Very small aperture and field: real-ray image height -> paraxial f tan(theta)."""
    c, t, n = reference_system()
    fo = first_order(c, t, n[:, :, 1], stop=4)
    P, D = launch_rays(fo["z_ep"], 1e-4, np.array([1e-3]), np.zeros((1, 2)))
    Pq, Dq, _, ok = trace_real(c, t, n[:, :, [1]], P, D)
    z_parax = t[0, :-1].sum() + fo["bfl"][0]
    _, y = intercept(Pq, Dq, np.array([z_parax]))
    assert y[0, 0] == pytest.approx(fo["efl"][0] * np.tan(np.deg2rad(1e-3)), rel=1e-6)


def test_matches_optiland_ray_by_ray():
    optiland = pytest.importorskip("optiland")
    import optiland.backend as be
    from optiland import optic as oo

    op = oo.Optic()
    op.surfaces.add(index=0, radius=be.inf, thickness=be.inf)
    mats = {1: "N-SK16", 3: "F2", 5: "N-SK16"}
    for i in range(6):
        kw = dict(index=i + 1, radius=REF_R[i], thickness=REF_T[i])
        if i + 1 in mats:
            kw["material"] = (mats[i + 1], "schott")
        if i + 1 == 4:
            kw["is_stop"] = True
        op.surfaces.add(**kw)
    op.surfaces.add(index=7)
    op.set_aperture(aperture_type="EPD", value=10)
    op.fields.set_type(field_type="angle")
    for fdeg in (0, 14, 20):
        op.fields.add(y=fdeg)
    for i, w in enumerate((LINE_F, LINE_D, LINE_C)):
        op.wavelengths.add(value=w, is_primary=(i == 1))
    op.ray_tracer.set_aiming("paraxial")

    c, t, n = reference_system()
    fo = first_order(c, t, n[:, :, 1], stop=4)
    assert fo["efl"][0] == pytest.approx(float(op.paraxial.f2()), abs=1e-9)
    assert fo["z_ep"][0] == pytest.approx(float(op.paraxial.EPL()), abs=1e-9)
    rng = np.random.default_rng(0)
    for w_i, w in enumerate((LINE_F, LINE_D, LINE_C)):
        for hy in (0.0, 0.7, 1.0):
            px, py = rng.uniform(-0.7, 0.7, (2, 25))
            op.trace_generic(np.zeros_like(px), np.full_like(px, hy), px, py, w)
            xo = be.to_numpy(op.surfaces.x[-1])
            yo = be.to_numpy(op.surfaces.y[-1])
            P, D = launch_rays(fo["z_ep"], 10.0, np.full(px.size, 20.0 * hy), np.stack([px, py], 1))
            Pq, Dq, _, ok = trace_real(c, t, np.repeat(n[:, :, w_i:w_i + 1], px.size, 2), P, D)
            xe, ye = intercept(Pq, Dq, np.array([t[0].sum()]))
            assert ok.all()
            assert np.abs(xe[0] - xo).max() < 1e-9 and np.abs(ye[0] - yo).max() < 1e-9


def test_best_focus_is_the_minimum_of_the_rms():
    ds = Triplet()
    R = REF_R
    xc = np.array([[1 / R[0], 1 / R[1], 1 / R[2], 1 / R[3], 1 / R[4], 3.25896, 0.99997, 2.95208, 6.00755, 4.75041, 0.0]])
    gl = np.array([[CAT.index("N-SK16"), CAT.index("F2"), CAT.index("N-SK16")]])
    ev, (c, t, gid) = ds.evaluate(xc, gl)
    n = media_indices(gid, ds.n_table)

    def rms_at(z):
        return evaluate(c, t, n, ds.topo, ds.spec, z_image=np.array([z])).rms[0]

    res = minimize_scalar(rms_at, bracket=(ev.track[0] - 1, ev.track[0] + 1), tol=1e-10)
    assert res.x == pytest.approx(ev.track[0], abs=1e-6)
    assert rms_at(ev.track[0]) == pytest.approx(ev.rms[0], rel=1e-12)
    assert ev.feasible[0]


def test_translation_of_everything_shifts_the_image():
    c, t, n = reference_system()
    fo = first_order(c, t, n[:, :, 1], stop=4)
    pupil = pupil_grid(3, 8)
    P, D = launch_rays(fo["z_ep"], 10.0, np.full(len(pupil), 14.0), pupil)
    nr = np.repeat(n[:, :, 1:2], len(pupil), 2)
    Pq, Dq, _, _ = trace_real(c, t, nr, P, D)
    x0, y0 = intercept(Pq, Dq, np.array([60.0]))
    shift = np.array([0.3, -0.2])
    dec = np.broadcast_to(shift, (1, 7, 2)).copy()
    P2 = P.copy()
    P2[..., :2] += shift
    Pq2, Dq2, _, _ = trace_real(c, t, nr, P2, D, dec=dec)
    x1, y1 = intercept(Pq2, Dq2, np.array([60.0]))
    assert np.abs(x1 - x0 - shift[0]).max() < 1e-12 and np.abs(y1 - y0 - shift[1]).max() < 1e-12


def test_symmetric_fields_give_the_same_spot():
    ds = Triplet()
    R = REF_R
    xc = np.array([[1 / R[0], 1 / R[1], 1 / R[2], 1 / R[3], 1 / R[4], 3.25896, 0.99997, 2.95208, 6.00755, 4.75041, 0.0]])
    gl = np.array([[CAT.index("N-SK16"), CAT.index("F2"), CAT.index("N-SK16")]])
    _, (c, t, gid) = ds.evaluate(xc, gl)
    n = media_indices(gid, ds.n_table)
    a = evaluate(c, t, n, ds.topo, ds.spec.with_(field_fractions=(0.7,), field_weights=(1.0,)))
    b = evaluate(c, t, n, ds.topo, ds.spec.with_(field_fractions=(-0.7,), field_weights=(1.0,)))
    assert a.rms[0] == pytest.approx(b.rms[0], rel=1e-12)


def test_sag_and_volume_formulas():
    c, h = 1 / 30.0, 8.0
    assert sag(c, h) == pytest.approx(30 - np.sqrt(30**2 - h**2), rel=1e-14)
    r = np.linspace(0, h, 200001)
    num = np.trapezoid(2 * np.pi * r * sag(c, r), r)
    assert cap_integral(c, h) == pytest.approx(num, rel=1e-8)


def test_pupil_grid_is_equal_area():
    p = pupil_grid(4, 12)
    assert p.shape == (48, 2)
    assert np.allclose((p**2).sum(1).mean(), 0.5)   # mean r^2 over a uniform disc is 1/2


def test_hypervolume_2d():
    Z = np.array([[0.2, 0.8], [0.5, 0.5], [0.8, 0.2], [0.6, 0.6], [1.2, 0.1]])
    assert hv2d(Z, (1, 1)) == pytest.approx(0.8 * 0.2 + 0.5 * 0.3 + 0.2 * 0.3, abs=1e-15)
    assert sorted(nondominated(Z[:4]).tolist()) == [0, 1, 2]
    os_ = ObjectiveSpace()
    assert os_.hypervolume(np.empty((0, 2))) == 0.0
