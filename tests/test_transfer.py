"""Kriging, its transfer and the five strategies of the reuse study."""
import numpy as np
import pytest
from scipy.optimize import approx_fprime

from eclens.kriging import Kriging, Transferred, matern52, objective, standardise
from eclens.lens import Triplet
from eclens.objspace import ObjectiveSpace, nondominated
from eclens.transfer import (FREE_SHARE, SOURCE_SPEC, STRATEGIES, TARGETS, Recorder, first_population, inverse,
                             make_source, outputs, solve, spread)


def smooth(X):
    return np.column_stack([np.sin(3 * X[:, 0]) + X[:, 1] ** 2, 5 + 2 * np.cos(2 * X[:, 1] + X[:, 0])])


@pytest.fixture(scope="module")
def source():
    """A small stand-in for a stored source run: random designs, a tenth of them near a known triplet."""
    from eclens.variants import VARIANTS
    v = VARIANTS["clear_stop"]
    sp = v.space()
    rng = np.random.default_rng(5)
    xr, gr = v.reference(sp)
    xc = sp.from_unit(rng.random((3000, sp.n_cont)))
    gl = rng.integers(0, len(sp.catalog), (3000, 3))
    xc[:300] = sp.from_unit(sp.to_unit(xr) + rng.normal(0, 0.01, (300, sp.n_cont)))
    gl[:300] = gr
    ev, _ = sp.evaluate(xc, gl)
    F = np.nan_to_num(np.column_stack([ev.rms, ev.track]), nan=1e9, posinf=1e9)
    return make_source(xc, gl, F, np.maximum(ev.G, 0).sum(axis=1), 3)


def test_gradient_of_the_likelihood():
    rng = np.random.default_rng(0)
    X = rng.random((25, 3))
    mu, sd = standardise(smooth(X))
    D2 = ((X[:, None] - X[None]) ** 2).reshape(-1, 3)
    Z = (smooth(X) - mu) / sd
    p = np.array([0.1, -0.4, 0.9, np.log(1e-2)])
    num = approx_fprime(p, lambda q: objective(q, D2, Z)[0], 1e-6)
    np.testing.assert_allclose(objective(p, D2, Z)[1], num, rtol=1e-4, atol=1e-4)


def test_likelihood_against_the_dense_formula():
    """Profiled likelihood against the multivariate normal density written out for one output."""
    rng = np.random.default_rng(1)
    X = rng.random((12, 2))
    z = rng.normal(size=(12, 1))
    p = np.array([0.5, 0.5, np.log(1e-2)])                # the prior adds nothing at its mean
    r = np.sqrt(5 * ((X[:, None] - X[None]) ** 2).sum(axis=2)) / np.exp(0.5)
    C = (1 + r + r**2 / 3) * np.exp(-r) + 1e-2 * np.eye(12)
    s2 = float(z[:, 0] @ np.linalg.solve(C, z[:, 0])) / 12
    from scipy.stats import multivariate_normal
    ll = multivariate_normal(np.zeros(12), s2 * C).logpdf(z[:, 0])
    f = objective(p, ((X[:, None] - X[None]) ** 2).reshape(-1, 2), z)[0]
    assert f == pytest.approx(-ll - 6 * np.log(2 * np.pi) - 6, abs=1e-8)


def test_kriging_learns_a_smooth_function_and_interpolates():
    rng = np.random.default_rng(2)
    X, T = rng.random((80, 2)), rng.random((200, 2))
    k = Kriging().tune(X, smooth(X), rng).condition(X, smooth(X))
    assert np.abs(k(T) - smooth(T)).max() < 0.05
    assert np.abs(k(X) - smooth(X)).max() < 0.01


def test_transfer_needs_fewer_data_when_the_problems_are_similar():
    rng = np.random.default_rng(3)
    X, T, Xs = rng.random((8, 2)), rng.random((200, 2)), rng.random((100, 2))
    def target(X):
        return 1.7 * smooth(X) - 3 + 0.1 * X[:, :1]
    src = Kriging().tune(Xs, smooth(Xs), rng).condition(Xs, smooth(Xs))
    e = {}
    for name, m in (("alone", Kriging()), ("transferred", Transferred(src))):
        m.tune(X, target(X), rng).condition(X, target(X))
        e[name] = np.sqrt(np.mean((m(T) - target(T)) ** 2))
    assert e["transferred"] < 0.3 * e["alone"]


def test_outputs_and_inverse():
    F, G = np.array([[12.0, 48.0], [1e9, 1e9]]), np.array([[-0.2, 0.3], [1e6, -40.0]])
    Fi, Gi = inverse(outputs(F, G))
    np.testing.assert_allclose(Fi, [[12.0, 48.0], [1e4, 300.0]])
    np.testing.assert_allclose(Gi, [[-0.2, 0.3], [5.0, -5.0]])


def test_targets_change_only_what_they_say():
    a, b, s = TARGETS["F4"].__dict__, TARGETS["25deg"].__dict__, SOURCE_SPEC.__dict__
    assert {k for k in s if a[k] != s[k]} == {"epd"} and {k for k in s if b[k] != s[k]} == {"hfov"}
    assert s["efl"] / a["epd"] == 4.0 and b["hfov"] == 25.0 and s["stop_clear_min"] == 0.0


def test_source_front_is_feasible_and_nondominated(source):
    ev, _ = Triplet(SOURCE_SPEC).evaluate(source["front_xc"], source["front_glass"])
    F = np.column_stack([ev.rms, ev.track])
    assert ev.feasible.all() and len(nondominated(ObjectiveSpace().normalise(F))) == len(F)
    assert len(source["train_xc"]) == 1000 and np.isfinite(source["train_Y"]).all()


def test_spread_keeps_the_ends():
    assert list(spread(np.arange(100), 5)) == [0, 25, 50, 74, 99]
    assert list(spread(np.arange(3), 5)) == [0, 1, 2]


def test_first_population(source):
    sp = Triplet(TARGETS["F4"])
    none = first_population(sp, 20, 0.0, None, np.random.default_rng(1))
    half = first_population(sp, 20, 0.5, source, np.random.default_rng(1))
    assert none[2] == 0 and half[2] == min(10, len(source["front_xc"]))
    np.testing.assert_array_equal(none[0][half[2]:], half[0][half[2]:])      # the rest is the same random part
    np.testing.assert_array_equal(half[0][0], source["front_xc"][0])


@pytest.mark.parametrize("name", list(STRATEGIES))
def test_strategies_spend_the_budget_exactly_and_repeat(name, source):
    kw = dict(pop=20, budget=95, depth=2) if STRATEGIES[name][1] else dict(pop=20, budget=95, offspring=10)
    runs = [solve("F4", name, [1, 2], source, **kw) for _ in range(2)]
    (a, ia), (b, ib) = runs
    assert a.archive.n == 95 and np.isfinite(a.G).all()
    np.testing.assert_array_equal(a.archive.F, b.archive.F)
    np.testing.assert_array_equal(a.archive.glass, b.archive.glass)
    ev, _ = Triplet(TARGETS["F4"]).evaluate(a.archive.xc, a.archive.glass)
    np.testing.assert_allclose(np.maximum(ev.G, 0).sum(axis=1), a.archive.cv, rtol=1e-9)
    assert np.all(np.diff(ia["overhead"]) >= -1e-9)
    if STRATEGIES[name][1]:
        assert [n for n, *_ in ia["predicted"]] == [50, 60, 70, 80, 90]
        assert all((~m).sum() == round(FREE_SHARE * 10) and len(Y) == 10 for _, m, Y in ia["predicted"])


def test_strategies_share_their_first_population(source):
    first = {}
    for name in STRATEGIES:
        r, _ = solve("25deg", name, [4, 4], source, budget=20, pop=20)
        first[name] = r.archive.xc.copy()
    np.testing.assert_array_equal(first["A"], first["C"])
    np.testing.assert_array_equal(first["B"], first["D"])
    np.testing.assert_array_equal(first["B"], first["E"])


def test_recorder_counts_a_split_batch_once():
    sp = Triplet(TARGETS["F4"])
    from eclens.problems import BudgetExhausted
    rec = Recorder(sp, 7)
    x, g = sp.from_unit(np.random.default_rng(0).random((5, sp.n_cont))), np.zeros((5, 3), int)
    rec(x, g)
    with pytest.raises(BudgetExhausted):
        rec(x, g)
    assert [c[:2] for c in rec.calls] == [(0, 5), (5, 7)] and np.isfinite(rec.G).all()


def test_compiled_kernel_is_matern_5_2():
    rng = np.random.default_rng(8)
    A, B, length = rng.random((7, 4)), rng.random((9, 4)), np.array([0.3, 1.0, 2.0, 5.0])
    r = np.sqrt(5 * (((A[:, None] - B[None]) / length) ** 2).sum(axis=2))
    np.testing.assert_allclose(matern52(A, B, length), (1 + r + r**2 / 3) * np.exp(-r), rtol=1e-12)
