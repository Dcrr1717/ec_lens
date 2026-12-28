import numpy as np
import pytest
from scipy.linalg import cho_factor, cho_solve

from eclens import better as bt
from eclens import transfer as tr
from eclens.kriging import Kriging, matern52
from eclens.lens import Triplet
from eclens.objspace import ObjectiveSpace, hv2d


@pytest.fixture(scope="module")
def source():
    space = Triplet(tr.SOURCE_SPEC)
    rng = np.random.default_rng(3)
    xc = space.from_unit(rng.random((6000, space.n_cont)))
    gl = rng.integers(0, len(space.catalog), (6000, space.n_glass))
    ev, _ = space.evaluate(xc, gl)
    F = np.where(np.isfinite(np.column_stack([ev.rms, ev.track])), np.column_stack([ev.rms, ev.track]), 1e9)
    return tr.make_source(xc, gl, F, np.maximum(ev.G, 0).sum(axis=1), 1)


def data(n=60, d=4, q=3, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.random((n, d))
    return X, np.column_stack([np.sin(3 * X[:, 0]) + X[:, 1], X[:, 2] ** 2, X @ np.arange(1, d + 1)])[:, :q], rng


@pytest.mark.parametrize("front", [np.empty((0, 2)), np.array([[0.2, 0.7], [0.5, 0.4], [0.8, 0.1], [0.9, 0.9], [1.4, 0.0]])])
def test_ehvi_is_the_mean_improvement(front):
    rng = np.random.default_rng(1)
    mean = np.array([[0.4, 0.3], [0.7, 0.9], [1.2, 0.2], [0.1, 0.1]])
    sd = np.array([[0.1, 0.2], [0.3, 0.3], [0.2, 0.05], [0.01, 0.01]])
    base = hv2d(front, (1, 1))
    for m, s, e in zip(mean, sd, bt.ehvi(mean, sd, front)):
        x = rng.normal(m, s, (20000, 2))
        gain = np.array([hv2d(np.vstack([front, p]), (1, 1)) for p in x]) - base
        assert abs(gain.mean() - e) < 5 * gain.std() / np.sqrt(len(x)) + 1e-9


def test_ehvi_without_doubt_is_the_improvement():
    front = np.array([[0.2, 0.7], [0.5, 0.4], [0.8, 0.1]])
    P = np.random.default_rng(2).random((50, 2)) * 1.2
    want = [hv2d(np.vstack([front, p]), (1, 1)) - hv2d(front, (1, 1)) for p in P]
    np.testing.assert_allclose(bt.ehvi(P, np.full_like(P, 1e-9), front), want, atol=1e-7)


def test_doubt_same_mean_and_direct_formula():
    X, Y, rng = data()
    Q = rng.random((25, 4))
    k = bt.KrigingWithDoubt().tune(X, Y, np.random.default_rng(0)).condition(X, Y)
    plain = Kriging().tune(X, Y, np.random.default_rng(0)).condition(X, Y)
    c = bt.Candidates(k, Q)
    np.testing.assert_allclose(c.mean, plain(Q), rtol=1e-10)
    C = matern52(X, X, k.length) + np.exp(k.p[-1]) * np.eye(len(X))
    q = matern52(Q, X, k.length)
    np.testing.assert_allclose(c.var, 1 - np.einsum("ij,jk,ik->i", q, np.linalg.inv(C), q), atol=1e-6)
    assert bt.Candidates(k, X).sd.max() < c.sd.max()


def test_believing_is_adding_the_prediction_to_the_data():
    X, Y, rng = data()
    Q = rng.random((20, 4))
    k = bt.KrigingWithDoubt().tune(X, Y, np.random.default_rng(0)).condition(X, Y)
    c = bt.Candidates(k, Q)
    c.believe(3)
    c.believe(7)
    X2 = np.vstack([X, Q[[3, 7]]])
    cf = cho_factor(matern52(X2, X2, k.length) + np.exp(k.p[-1]) * np.eye(len(X2)), lower=True)
    q = matern52(Q, X2, k.length)
    np.testing.assert_allclose(c.var, np.maximum(1 - (q * cho_solve(cf, q.T).T).sum(axis=1), 1e-10), atol=1e-7)
    Z = (np.vstack([Y, c.mean[[3, 7]]]) - k.mu) / k.sd
    np.testing.assert_allclose(k.mu + k.sd * (q @ cho_solve(cf, Z)), c.mean, atol=1e-6)


def test_probability_of_the_constraints():
    rng = np.random.default_rng(4)
    mean, sd = np.zeros((1, 16)), np.full((1, 16), 0.5)
    mean[0, 2:15], mean[0, 15] = -0.8, 2.0
    sd[0, 15] = 1.5
    x = rng.normal(mean[0], sd[0], (400_000, 16))
    ok = (x[:, 2:15] <= 0).all(axis=1) & (np.abs(x[:, 15]) <= 3)
    assert abs(np.exp(bt.log_probability_feasible(mean, sd))[0] - ok.mean()) < 0.004


def test_signed_distortion_gives_back_the_constraint(source):
    rec = bt.SignedRecorder(Triplet(tr.TARGETS["F4"]), 150)
    rec(source["train_xc"][:140], source["train_glass"][:140])
    with pytest.raises(tr.BudgetExhausted):
        rec(source["train_xc"][140:160], source["train_glass"][140:160])      # only ten fit
    F, G = rec.archive.F, rec.G
    Y = bt.signed_outputs(F, G, rec.distortion)
    assert np.isfinite(Y).all() and (Y[:, -1] < 0).any() and (Y[:, -1] > 0).any()
    np.testing.assert_allclose(bt.as_constraint(Y), tr.outputs(F, G), atol=1e-9)
    np.testing.assert_array_equal(bt.as_constraint(Y)[:, 2:] <= 0, G <= 0)


def test_own_lengths_are_separate_models():
    X, Y, rng = data()
    Q = rng.random((9, 4))
    m = bt.OwnLengths(((0,), (2, 1))).tune(X, Y, np.random.default_rng(0)).condition(X, Y)
    r = np.random.default_rng(0)
    a = Kriging().tune(X, Y[:, [0]], r).condition(X, Y[:, [0]])(Q)
    b = Kriging().tune(X, Y[:, [2, 1]], r).condition(X, Y[:, [2, 1]])(Q)
    np.testing.assert_allclose(m(Q), np.column_stack([a[:, 0], b[:, 1], b[:, 0]]))


def test_groups_cover_every_output_once():
    ev = Triplet(tr.SOURCE_SPEC).evaluate(np.array([Triplet(tr.SOURCE_SPEC).from_unit(np.full(11, 0.5))]), np.zeros((1, 3), int))[0]
    assert sorted(i for g in bt.OWN for i in g) == list(range(2 + len(ev.names)))
    assert ev.names[-1] == "distortion"
    assert bt.LIMIT == pytest.approx(3.0) and {s.dist_max for s in tr.TARGETS.values()} == {0.03}


@pytest.mark.parametrize("name, depth", [("F", 1), ("G", 1), ("G", 10), ("K", 1)])
def test_runs_spend_the_budget_and_repeat(source, name, depth):
    seed = [1, 0, 2]
    a, info = bt.solve("25deg", name, seed, source, budget=140, pop=60, depth=depth)
    b, _ = bt.solve("25deg", name, seed, source, budget=140, pop=60, depth=depth)
    d, _ = tr.solve("25deg", "D", seed, source, budget=140, pop=60)
    assert a.archive.n == 140 and np.isfinite(a.G).all()
    np.testing.assert_array_equal(a.archive.xc, b.archive.xc)
    np.testing.assert_array_equal(a.archive.xc[:60], d.archive.xc[:60])       # same copies as D
    assert not np.array_equal(a.archive.xc, d.archive.xc)
    rows = np.column_stack([a.archive.xc, a.archive.glass])
    assert len(np.unique(rows[60:], axis=0)) == 80
    n0, chosen, Y = info["predicted"][0]
    assert n0 == 60 and chosen.sum() == 8 and Y.shape == (10, 16)
    assert ObjectiveSpace().ref == (1.0, 1.0)


def test_d_is_the_one_of_the_previous_study(source):
    a, _ = bt.solve("F4", "D", [1, 0, 2], source, budget=130, pop=60)
    b, _ = tr.solve("F4", "D", [1, 0, 2], source, budget=130, pop=60)
    np.testing.assert_array_equal(a.archive.xc, b.archive.xc)
