import dataclasses

import numpy as np

from eclens.glass import LINE_D, LINE_F, Catalog
from eclens.lens import Triplet, evaluate
from eclens.robust import (NO_ERRORS, MonteCarlo, ToleranceModel, draw, monte_carlo, perturbed_batch, risk,
                           rms_reference, standardise)
from eclens.trace import launch_rays, pupil_grid, trace_real

SPACE = Triplet()
CAT = SPACE.catalog
R = [22.01359, -435.76044, -22.21328, 20.29192, 79.68360]
XC = np.array([[1 / R[0], 1 / R[1], 1 / R[2], 1 / R[3], 1 / R[4], 3.25896, 0.99997, 2.95208, 6.00755, 4.75041, 0.0]])
GL = np.array([[CAT.index("N-SK16"), CAT.index("F2"), CAT.index("N-SK16")]])


def nominal():
    ev, (c, t, _) = SPACE.evaluate(XC, GL)
    return ev.rms[0], c[0], t[0]


def test_no_errors_at_20C_reproduce_the_nominal_merit():
    d = draw(np.random.default_rng(0), 4, SPACE)
    assert np.allclose(monte_carlo(SPACE, XC, GL, d, NO_ERRORS), nominal()[0], rtol=1e-10)


def test_errors_degrade_on_average_and_draws_are_reproducible():
    a = monte_carlo(SPACE, XC, GL, draw(np.random.default_rng(1), 64, SPACE))
    b = monte_carlo(SPACE, XC, GL, draw(np.random.default_rng(1), 64, SPACE))
    assert np.array_equal(a, b)
    assert risk(a, "mean")[0] > nominal()[0]
    assert risk(a, "p90")[0] >= np.median(a)
    assert risk(a, "cvar90")[0] >= risk(a, "p90")[0]


def test_temperature_alone_changes_the_spot_slightly():
    tol = dataclasses.replace(NO_ERRORS, temp_lo=50.0, temp_hi=50.0)
    mc = monte_carlo(SPACE, XC, GL, draw(np.random.default_rng(2), 2, SPACE), tol)
    r = nominal()[0]
    assert 0 < abs(mc[0, 0] - r) < 0.5 * r


def test_errors_stay_inside_their_limits_and_have_the_truncated_normal_spread():
    d = draw(np.random.default_rng(3), 20000, SPACE)
    for k in ("radius", "thickness", "air", "index", "abbe", "decentre", "tilt"):
        assert np.abs(d[k]).max() <= 1.0
        # sigma = 1/2 truncated at two sigma: standard deviation 0.8796 * 1/2
        assert abs(d[k].std() - 0.4398) < 0.006
        assert abs(d[k].mean()) < 0.01
    assert 0 <= d["temp"].min() and d["temp"].max() <= 1
    assert np.isclose(standardise(0.5), 0.0, atol=1e-15)


def test_compiled_kernel_agrees_with_the_vectorised_code():
    d = draw(np.random.default_rng(4), 128, SPACE)
    tol = ToleranceModel().scaled(2.0)
    _, c, t = nominal()
    fast = MonteCarlo(SPACE, d, tol).system(c, t, GL[0])
    ref = rms_reference(SPACE, c, t, GL[0], d, tol)
    assert np.allclose(fast, ref, rtol=1e-9)


def test_compiled_kernel_flags_failed_rays_like_the_vectorised_code():
    rng = np.random.default_rng(5)
    xc = SPACE.from_unit(rng.random((60, SPACE.n_cont)))
    g = rng.integers(0, len(CAT), size=(60, 3))
    _, (c, t, _) = SPACE.evaluate(xc, g)
    d = draw(rng, 8, SPACE)
    mc = MonteCarlo(SPACE, d)
    n_fail = 0
    for b in range(60):
        with np.errstate(all="ignore"):
            fast = mc.system(c[b], t[b], g[b])
            ref = rms_reference(SPACE, c[b], t[b], g[b], d, ToleranceModel())
        assert np.array_equal(np.isfinite(fast), np.isfinite(ref))
        m = np.isfinite(ref)
        assert np.allclose(fast[m], ref[m], rtol=1e-6)
        n_fail += int((~m).sum())
    assert 0 < n_fail < 60 * 8             # both cases are exercised


def _trace(c, t, n, dec, tilt, pup, field=15.0):
    P, D = launch_rays(np.array([5.0]), 8.0, np.full(len(pup), field), pup)
    nr = np.repeat(np.asarray(n, float)[None, :, None], len(pup), axis=2)
    return trace_real(np.array([c]), np.array([t]), nr, P, D, dec, tilt)


def test_tilting_a_sphere_about_its_vertex_equals_moving_its_centre():
    c = 0.03
    ang = np.deg2rad(0.5)
    a = np.array([np.sin(ang) * 0.6, np.sin(ang) * 0.8])
    pup = pupil_grid(2, 8)
    n = [1.0, 1.6]
    P1, D1, _, ok1 = _trace([c], [0.0], n, np.zeros((1, 1, 2)), a[None, None], pup)
    # the tilted sphere has its centre at a / c: the same sphere, untilted, has its vertex there
    # sideways and (1 - cos) / c nearer to the object
    dz = (np.cos(ang) - 1.0) / c
    P, D = launch_rays(np.array([5.0 - dz]), 8.0, np.full(len(pup), 15.0), pup)
    nr = np.repeat(np.asarray(n)[None, :, None], len(pup), axis=2)
    P2, D2, _, ok2 = trace_real(np.array([[c]]), np.zeros((1, 1)), nr, P, D, (a / c)[None, None])
    assert ok1.all() and ok2.all()
    P2 = P2 + [0, 0, dz]
    assert np.allclose(P1, P2, atol=1e-12) and np.allclose(D1, D2, atol=1e-13)


def test_tilted_plate_shifts_a_ray_by_the_textbook_amount():
    th, d, n = np.deg2rad(10.0), 5.0, 1.5
    tilt = np.zeros((1, 2, 2))
    tilt[..., 1] = np.sin(th)                      # both faces tilted, plate rigid
    dec = np.zeros((1, 2, 2))
    dec[0, 1, 1] = d * np.sin(th)                  # the second face lies along the tilted axis
    P, D, _, _ = _trace([0.0, 0.0], [d * np.cos(th), 0.0], [1.0, n, 1.0], dec, tilt, np.zeros((1, 2)), field=0.0)
    assert np.allclose(D[0, 0], [0, 0, 1], atol=1e-15)
    shift = d * np.sin(th) * (1 - np.cos(th) / np.sqrt(n**2 - np.sin(th) ** 2))
    assert np.isclose(abs(P[0, 0, 1]), shift, rtol=1e-12)


def test_zero_tilt_gives_exactly_the_untilted_trace():
    pup = pupil_grid(2, 8)
    z = np.zeros((1, 2, 2))
    a = _trace([0.03, -0.02], [4.0, 0.0], [1.0, 1.6, 1.0], z, None, pup)
    b = _trace([0.03, -0.02], [4.0, 0.0], [1.0, 1.6, 1.0], z, z, pup)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def test_element_moves_as_a_rigid_body():
    tol = dataclasses.replace(NO_ERRORS, tilt_arcmin=60.0, decentre=0.1)
    d = draw(np.random.default_rng(6), 5, SPACE)
    _, c, t = nominal()
    _, tk, _, dec, tilt = perturbed_batch(SPACE, c, t, GL[0], d, tol)
    for e, (s1, s2) in enumerate(SPACE.topo.elements):
        assert np.array_equal(tilt[:, s1], tilt[:, s2])
        # vertices lie on the tilted axis, half a thickness on each side of the pivot
        assert np.allclose(dec[:, s2] - dec[:, s1], tk[:, s1, None] * tilt[:, s1], atol=1e-14)
        assert np.allclose(0.5 * (dec[:, s1] + dec[:, s2]), tol.decentre * d["decentre"][:, e], atol=1e-14)
    assert np.all(dec[:, SPACE.topo.stop] == 0) and np.all(tilt[:, SPACE.topo.stop] == 0)


def test_the_robust_fields_give_the_nominal_merit_of_a_centred_system():
    from eclens.robust import robust_spec
    r, c, t = nominal()
    n = np.ones((1, 8, 3))
    n[0, [1, 3, 6]] = SPACE.n_table[GL[0]]
    ev = evaluate(c[None], t[None], n, SPACE.topo, robust_spec(SPACE.spec))
    assert np.isclose(ev.rms[0], r, rtol=1e-12)


def test_sellmeier_and_thermal_model_are_smooth_through_20C():
    g = Catalog().glasses[CAT.index("N-SK16")]
    lo, mid, hi = (g.n(np.array([LINE_F, LINE_D]), T) for T in (19.999, 20.0, 20.001))
    assert np.allclose(0.5 * (lo + hi), mid, atol=1e-10)


def test_index_change_with_temperature_matches_the_schott_datasheet_of_n_bk7():
    # "Datasheet SCHOTT N-BK7", as of 01-Dec-2023: dn_rel/dT and dn_abs/dT in 1e-6 / K
    # at 1060.0 nm, the e line and the g line (values printed with one decimal)
    from eclens.glass import air_index
    table = {(-40, -20): ((2.4, 2.9, 3.3), (0.3, 0.8, 1.2)),
             (20, 40): ((2.4, 3.0, 3.5), (1.1, 1.6, 2.1)),
             (60, 80): ((2.5, 3.1, 3.7), (1.5, 2.1, 2.7))}
    g = CAT.glasses[CAT.index("N-BK7")]
    wl = np.array([1.0600, 0.5460740, 0.4358343])
    for (lo, hi), (rel, ab) in table.items():
        n1, n2 = g.n(wl, float(lo)), g.n(wl, float(hi))
        assert np.allclose((n2 - n1) / (hi - lo) * 1e6, rel, atol=0.055)
        assert np.allclose((n2 * air_index(wl, hi) - n1 * air_index(wl, lo)) / (hi - lo) * 1e6, ab, atol=0.055)
