import numpy as np
import pytest

from eclens.lens import Spec, Triplet, sag
from eclens.trace import vertex_positions
from eclens.variants import VARIANTS

FREE, CLEAR = VARIANTS["free_stop"], VARIANTS["clear_stop"]


def random_designs(space, n=400, seed=0):
    rng = np.random.default_rng(seed)
    return space.from_unit(rng.random((n, space.n_cont))), rng.integers(0, len(space.catalog), (n, 3))


def test_the_option_only_adds_two_constraints():
    a, b = FREE.space(), CLEAR.space()
    X, G = random_designs(a)
    ea, _ = a.evaluate(X, G)
    eb, _ = b.evaluate(X, G)
    assert "stop_clear_before" not in ea.names
    assert set(eb.names) - set(ea.names) == {"stop_clear_before", "stop_clear_after"}
    keep = [i for i, n in enumerate(eb.names) if n in ea.names]
    assert np.array_equal(ea.G, eb.G[:, keep])
    assert np.array_equal(ea.rms, eb.rms, equal_nan=True) and np.array_equal(ea.track, eb.track, equal_nan=True)


def test_clearance_matches_a_direct_computation_for_the_reference():
    sp = FREE.space()
    ev, (c, t, _) = sp.evaluate(*FREE.reference(sp))
    zv, sd = vertex_positions(t)[0], ev.extra["sd"][0]
    h = max(sd[2], sd[3]) + sp.spec.margin
    direct = zv[4] - (zv[3] + sag(c[0, 3], h))
    assert ev.extra["stop_clearance"][0, 0] == pytest.approx(direct, abs=1e-12)
    assert direct < 0


def test_references_are_feasible_only_where_expected():
    a, b = FREE.space(), CLEAR.space()
    assert a.evaluate(*FREE.reference(a))[0].feasible[0]
    assert not b.evaluate(*FREE.reference(b))[0].feasible[0]
    assert b.evaluate(*CLEAR.reference(b))[0].feasible[0]
    xc, g = CLEAR.reference(b)
    xc[0, -1] -= 0.005
    assert not b.evaluate(xc, g)[0].feasible[0]


def test_lenses_smaller_than_the_opening_are_not_penalised():
    from eclens.lens import stop_clearance
    sp = Triplet(Spec(stop_clear_min=0.0))
    c = np.zeros((1, 7)); c[0, 3] = 0.05
    zv = np.array([[0.0, 3, 6, 8, 8.1, 12, 14]])
    sd = np.full((1, 7), 3.0); sd[0, 4] = 5.0
    assert stop_clearance(c, zv, sd, sp.topo, sp.spec)["stop_clear_before"][0] >= 0
    sd[0, 4] = 3.0
    assert stop_clearance(c, zv, sd, sp.topo, sp.spec)["stop_clear_before"][0] < 0
