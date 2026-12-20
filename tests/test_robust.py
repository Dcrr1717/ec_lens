import numpy as np

from eclens.glass import T_REF
from eclens.lens import Triplet
from eclens.robust import ToleranceModel, draw, monte_carlo, risk

SPACE = Triplet()
CAT = SPACE.catalog
R = [22.01359, -435.76044, -22.21328, 20.29192, 79.68360]
XC = np.array([[1 / R[0], 1 / R[1], 1 / R[2], 1 / R[3], 1 / R[4], 3.25896, 0.99997, 2.95208, 6.00755, 4.75041, 0.0]])
GL = np.array([[CAT.index("N-SK16"), CAT.index("F2"), CAT.index("N-SK16")]])


def test_zero_tolerance_at_20C_reproduces_the_nominal_merit():
    tol = ToleranceModel(0, 0, 0, 0, 0, 0, T_REF, T_REF)
    d = draw(np.random.default_rng(0), 4, SPACE)
    mc = monte_carlo(SPACE, XC, GL, d, tol)
    ev, _ = SPACE.evaluate(XC, GL)
    assert np.allclose(mc, ev.rms[0], rtol=1e-10)


def test_tolerances_degrade_on_average_and_draws_are_reproducible():
    d1 = draw(np.random.default_rng(1), 64, SPACE)
    d2 = draw(np.random.default_rng(1), 64, SPACE)
    a = monte_carlo(SPACE, XC, GL, d1)
    b = monte_carlo(SPACE, XC, GL, d2)
    assert np.array_equal(a, b)
    ev, _ = SPACE.evaluate(XC, GL)
    assert risk(a, "mean")[0] > ev.rms[0]
    assert risk(a, "p90")[0] >= np.median(a)
    assert risk(a, "cvar90")[0] >= risk(a, "p90")[0]


def test_temperature_alone_changes_the_spot_slightly():
    tol = ToleranceModel(0, 0, 0, 0, 0, 0, 50.0, 50.0)
    d = draw(np.random.default_rng(2), 2, SPACE)
    mc = monte_carlo(SPACE, XC, GL, d, tol)
    ev, _ = SPACE.evaluate(XC, GL)
    assert 0 < abs(mc[0, 0] - ev.rms[0]) < 0.5 * ev.rms[0]
