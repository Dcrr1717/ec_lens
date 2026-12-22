import numpy as np
import pytest

from eclens.problems import LensEvaluator
from eclens.robust import MonteCarlo, draw, risk
from eclens.strategies import (CAPS, Pool, Scored, Spender, local_search, select, shortlist, strategy_L, strategy_N,
                               strategy_R, strategy_S)
from eclens.variants import VARIANTS

SPACE = VARIANTS["robust"].space()


@pytest.fixture(scope="module")
def pool():
    """Feasible designs around the reference triplet (no optimiser needed)."""
    xc, g = VARIANTS["robust"].reference(SPACE)
    rng = np.random.default_rng(0)
    ev = LensEvaluator(SPACE, budget=6000)
    u = np.clip(SPACE.to_unit(xc) + rng.normal(0, 0.04, (6000, SPACE.n_cont)), 0, 1)
    gl = np.repeat(g, 6000, axis=0)
    gl[::2, 1] = SPACE.catalog.index("N-SF5")
    ev(SPACE.from_unit(u), gl)
    p = Pool.from_archive(SPACE, ev.archive, 0)
    assert len(p) > 200 and (p.track <= 60).sum() > 50
    return p


@pytest.fixture(scope="module")
def draws():
    return draw(np.random.default_rng(1), 16, SPACE)


def test_the_reference_of_the_robust_variant_is_feasible_and_just_clears_the_stop():
    xc, g = VARIANTS["robust"].reference(SPACE)
    assert SPACE.evaluate(xc, g)[0].feasible[0]
    xc[0, -1] -= 0.005
    assert not SPACE.evaluate(xc, g)[0].feasible[0]


def test_shortlist_is_sorted_spaced_and_within_the_limit(pool):
    i = shortlist(pool, 60.0, 40, spacing=0.05)
    assert np.all(pool.track[i] <= 60) and np.all(np.diff(pool.rms[i]) >= 0)
    for a in range(len(i)):
        for b in range(a):
            if np.array_equal(pool.glass[i[a]], pool.glass[i[b]]):
                assert np.abs(pool.u[i[a]] - pool.u[i[b]]).max() > 0.05
    j = shortlist(pool, 60.0, 1)
    assert pool.rms[j[0]] == pool.rms[pool.track <= 60].min()
    two = Pool(pool.u, pool.glass, pool.rms, pool.track, np.arange(len(pool)) % 2)
    k = shortlist(two, 70.0, 20, balanced=True)
    assert len(k) == 20 and np.bincount(two.source[k]).tolist() == [10, 10]
    assert two.rms[k[0]] == two.rms.min()


def test_selection_spends_what_it_says_and_scores_with_the_training_samples(pool, draws):
    sp = Spender(SPACE, draws)
    units = 60 * sp.risk_cost
    s = select(sp, pool, units, Scored(), 0.0, False)
    assert sp.spent <= units + 1e-6 and np.isclose(sp.spent, len(s.value) * sp.risk_cost)
    assert len(s.value) == 60 and len({tuple(u) for u in s.u}) == 60
    b = s.best(60.0)
    mc = MonteCarlo(SPACE, draws)(SPACE.from_unit(np.array(b["u"])[None]), np.array(b["glass"])[None])
    assert np.isclose(risk(mc, "p90")[0], b["train"], rtol=1e-12)
    assert b["train"] == min(v for v, t in zip(s.value, s.track) if t <= 60)


def test_local_search_improves_the_risk_and_stays_feasible_within_the_units(pool, draws):
    sp = Spender(SPACE, draws)
    first = select(sp, pool, 50 * sp.risk_cost, Scored(), 0.0, False)
    b = first.best(60.0)
    before = sp.spent
    found = Scored()
    v = local_search(sp, pool, (b["u"], b["glass"], b["train"]), 60.0, 10000, 3, found)
    assert sp.spent - before <= 10000
    assert v < b["train"] and np.isclose(v, min(found.value))
    U, G = np.array(found.u), np.array(found.glass)
    ev, _ = SPACE.evaluate(SPACE.from_unit(U), G)
    assert ev.feasible.all() and np.all(ev.track <= 60.0) and np.allclose(ev.rms, found.rms, rtol=1e-12)


def test_every_strategy_stays_within_its_units_and_its_track_limits(pool, draws):
    units = 20000
    for out, spent in ((*strategy_N(pool),), strategy_S(SPACE, pool, draws, units)[:2],
                       strategy_R(SPACE, pool, draws, units, seed=1)[:2],
                       strategy_L(SPACE, pool, draws, units, seed=1)[:2]):
        assert spent <= units + 1e-6
        for cap in CAPS:
            if out[cap] is not None:
                assert out[cap]["track"] <= cap


def test_strategies_are_reproducible(pool, draws):
    a = strategy_R(SPACE, pool, draws, 15000, seed=5)
    b = strategy_R(SPACE, pool, draws, 15000, seed=5)
    assert a == b


def test_search_with_fewer_samples_reports_only_full_measurements(pool, draws):
    sp = Spender(SPACE, draws)
    first = select(sp, pool, 20 * sp.risk_cost, Scored(), 0.0, False)
    b = first.best(60.0)
    before = sp.spent
    found = Scored()
    v = local_search(sp, pool, (b["u"], b["glass"], b["train"]), 60.0, 5000, 3, found, k_search=4, recheck=10)
    assert sp.spent - before <= 5000 and 0 < len(found.value) <= 10
    mc = MonteCarlo(SPACE, draws)(SPACE.from_unit(np.array(found.u)), np.array(found.glass))
    assert np.allclose(risk(mc, "p90"), found.value, rtol=1e-12)
    assert v == min([b["train"], *found.value])
