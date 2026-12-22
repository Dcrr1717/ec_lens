import dataclasses

import numpy as np
import pytest

from eclens.levels import front, score, solve
from eclens.lens import evaluate
from eclens.robust import (NO_ERRORS, MonteCarlo, ToleranceModel, draw, one_at_a_time, perturbed_batch, robust_spec,
                           spot_from_sensitivities)
from eclens.robust_runs import nominal_run, seed_of
from eclens.strategies import Spender, strategy_L, strategy_S
from eclens.robust_runs import load_pool, train_draws
from eclens.variants import VARIANTS

V = VARIANTS["levels"]
SPACE = V.space()
XC, GL = V.reference(SPACE)
_, (C, T, _) = SPACE.evaluate(XC, GL)
C, T, G = C[0], T[0], GL[0]
TOL4 = ToleranceModel().scaled(4.0)


def test_the_reference_leaves_the_clearance_of_the_variant():
    ev, _ = SPACE.evaluate(XC, GL)
    assert ev.G.max() <= 0 and 0.3 <= ev.extra["stop_clearance"].min() < 0.31


def rays(d, tol):
    """Intercepts and slopes of the merit rays of every perturbed copy, (K, F, P, 2), at the best focus."""
    spec = robust_spec(SPACE.spec)
    ck, tk, nm, dec, tilt = perturbed_batch(SPACE, C, T, G, d, tol)
    ev = evaluate(ck, tk, nm, SPACE.topo, spec, dec=dec, tilt=tilt, keep_rays=True)
    F = len(spec.field_weights)
    P, D = ev.extra["Pq"][:, :-F], ev.extra["Dq"][:, :-F]
    b = D[..., :2] / D[..., 2:]
    a = P[..., :2] + b * (ev.extra["z_img"][:, None, None] - P[..., 2:])
    return a.reshape(len(ck), F, -1, 2), b.reshape(len(ck), F, -1, 2), np.asarray(spec.field_weights)


def spot_on_plane(a, b, w, dz, theta):
    """RMS (um) of one system measured inside the plane z = dz + theta y (exact geometry)."""
    z = (dz + theta * a[..., 1]) / (1.0 - theta * b[..., 1])
    p = np.stack([a[..., 0] + b[..., 0] * z, (a[..., 1] + b[..., 1] * z) * np.sqrt(1 + theta**2)], -1)
    p = p - p.mean(axis=1, keepdims=True)
    return 1e3 * np.sqrt((w * (p**2).sum(-1).mean(-1)).sum())


def test_image_tilt_agrees_with_a_numerical_search_over_real_planes():
    from scipy.optimize import minimize
    d = draw(np.random.default_rng(11), 12, SPACE)
    fast = MonteCarlo(SPACE, d, TOL4, image_tilt=True).system(C, T, G)
    a, b, w = rays(d, TOL4)
    for k in range(12):
        r = minimize(lambda x: spot_on_plane(a[k], b[k], w, 0.1 * x[0], 0.01 * x[1]), [0.0, 0.0],
                     method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-9})
        assert abs(fast[k] / r.fun - 1) < 5e-3


def test_image_tilt_never_hurts_and_changes_nothing_in_a_centred_lens():
    d = draw(np.random.default_rng(12), 200, SPACE)
    foc = MonteCarlo(SPACE, d, TOL4).system(C, T, G)
    tlt = MonteCarlo(SPACE, d, TOL4, image_tilt=True).system(C, T, G)
    assert np.all(tlt <= foc * (1 + 1e-12)) and np.median(tlt / foc) < 0.99
    tol = dataclasses.replace(TOL4, decentre=0.0, tilt_arcmin=0.0)
    foc = MonteCarlo(SPACE, d, tol).system(C, T, G)
    assert np.allclose(MonteCarlo(SPACE, d, tol, image_tilt=True).system(C, T, G), foc, rtol=1e-9)


def test_moving_the_last_lens_helps_and_undoes_its_own_decentre():
    d = draw(np.random.default_rng(13), 100, SPACE)
    mc = MonteCarlo(SPACE, d, TOL4, image_tilt=True)
    assert np.all(mc.system_last_lens(C, T, G) <= mc.system(C, T, G))
    # only the last lens is decentred: the shift can bring it back
    d0 = {k: np.zeros_like(v) for k, v in d.items()}
    d0["decentre"][:, 2] = d["decentre"][:, 2]
    mc = MonteCarlo(SPACE, d0, dataclasses.replace(NO_ERRORS, decentre=0.1), image_tilt=True)
    nominal = SPACE.evaluate(XC, GL)[0].rms[0]
    moved = mc.system_last_lens(C, T, G)
    assert np.all(moved <= nominal * (1 + 1e-3))
    assert mc.system(C, T, G).max() > 1.02 * nominal


def test_sensitivities_predict_the_rms_over_the_errors():
    draws, w = one_at_a_time(SPACE)
    assert len(w) == 19 and np.isclose(w.sum(), 15.0)
    est = spot_from_sensitivities(MonteCarlo(SPACE, draws, TOL4, True).system(C, T, G), w)
    s = MonteCarlo(SPACE, draw(np.random.default_rng(14), 4000, SPACE), TOL4, True).system(C, T, G)
    assert abs(est / np.sqrt(np.mean(s**2)) - 1) < 0.15


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    f = tmp_path_factory.mktemp("pool")
    for j in range(2):
        nominal_run(f, 5, 0, j, 5000, "levels")
    return f


def test_strategies_spend_the_same_and_return_feasible_designs(folder):
    for kw in (dict(search=0.0, screen=1.0, spacing=0.03), dict(search=0.9, screen=0.1, spacing=0.01),
               dict(search=0.5, screen=0.2, spacing=0.01), dict(search=0.0, screen=0.4, spacing=0.01, k_search="sens")):
        r, scored = solve(folder, "levels", 5, 0, 4.0, 40_000, 5000, 2, **kw)
        assert r["units"] <= 40_000 + 1e-6 and r["units"] > 0.8 * 40_000
        assert (r["before"] is None) == (kw["search"] + kw["screen"] > 0.999)
        for cap, o in r["designs"].items():
            if o is not None:
                ev, _ = SPACE.evaluate(SPACE.from_unit(np.array(o["u"])[None]), np.array(o["glass"])[None])
                assert ev.G.max() <= 0 and ev.track[0] <= float(cap)
                assert o["train"] == min(v for v, t in zip(scored.value, scored.track) if t <= float(cap))


def test_solve_repeats_the_strategies_of_the_first_study(folder, monkeypatch):
    """With its error model and only refocusing, S and L deliver the designs of ``strategies``."""
    import eclens.levels as lv
    monkeypatch.setattr(lv, "spender", lambda sp, d, level: Spender(sp, d, "p90"))
    d = train_draws(SPACE, 5, 0)
    a, _ = solve(folder, "levels", 5, 0, 1.0, 40_000, 5000, 2, 0.0, 1.0, 0.03)
    b, *_ = strategy_S(SPACE, load_pool(folder, 0, 2), d, 30_000, spacing=0.03)
    assert a["designs"] == {f"{c:g}": o for c, o in b.items()}
    a, _ = solve(folder, "levels", 5, 0, 1.0, 40_000, 5000, 2, 0.9, 0.1, 0.01)
    b, *_ = strategy_L(SPACE, load_pool(folder, 0, 2), d, 30_000, seed=seed_of(5, 0, 2), screen=0.1, scale=0.1)
    assert a["designs"] == {f"{c:g}": o for c, o in b.items()}


def test_front_keeps_the_designs_that_nothing_beats():
    rms, value = np.random.default_rng(16).random((2, 200))
    f = front(rms, value)
    best = [i for i in range(200) if not np.any((rms <= rms[i]) & (value <= value[i]) & ((rms < rms[i]) | (value < value[i])))]
    assert sorted(f) == best and np.all(np.diff(rms[f]) > 0) and np.all(np.diff(value[f]) < 0)
    assert len(front([], [])) == 0


def test_score_joins_the_chunks():
    d = draw(np.random.default_rng(15), 120, SPACE)
    o = {"u": SPACE.to_unit(XC)[0].tolist(), "glass": G.tolist()}
    a, b = score(SPACE, o, d, 2.0, chunk=50), score(SPACE, o, d, 2.0, chunk=500)
    assert a == b and a["failed"] == 0
