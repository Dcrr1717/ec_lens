import numpy as np
import pytest

from eclens.algorithms import ALGORITHMS
from eclens.lens import Triplet
from eclens.objspace import ObjectiveSpace, hv_trajectory
from eclens.problems import Archive, BudgetExhausted, LensEvaluator, RelaxedEncoding

SPACE = Triplet()


@pytest.mark.parametrize("name", sorted(ALGORITHMS))
def test_every_algorithm_spends_exactly_the_budget(name):
    ev = LensEvaluator(SPACE, budget=1537)
    ALGORITHMS[name](ev, seed=3)
    assert ev.archive.n == 1537
    assert np.isfinite(ev.archive.F).all()


@pytest.mark.parametrize("name", ["random", "nsga2", "comocatcma"])
def test_same_seed_same_archive(name):
    runs = []
    for _ in range(2):
        ev = LensEvaluator(SPACE, budget=700)
        ALGORITHMS[name](ev, seed=11)
        runs.append(ev.archive.F.copy())
    assert np.array_equal(runs[0], runs[1])


def test_archive_refuses_beyond_budget():
    a = Archive(2, 1, budget=3)
    a.add(np.zeros((3, 2)), np.zeros(3), np.zeros((3, 2)), np.zeros((3, 1), dtype=int))
    with pytest.raises(BudgetExhausted):
        a.add(np.zeros((1, 2)), np.zeros(1), np.zeros((1, 2)), np.zeros((1, 1), dtype=int))


def test_relaxed_encoding_round_trip_recovers_catalogue_glasses():
    enc = RelaxedEncoding(SPACE)
    rng = np.random.default_rng(0)
    xc = SPACE.from_unit(rng.random((50, SPACE.n_cont)))
    g = rng.integers(0, len(SPACE.catalog), (50, 3))
    xc2, g2 = enc.decode(enc.encode(xc, g))
    assert np.allclose(xc, xc2) and np.array_equal(g, g2)


def test_hv_trajectory_is_monotone():
    ev = LensEvaluator(SPACE, budget=2000)
    ALGORITHMS["nsga2"](ev, seed=5)
    hv = hv_trajectory(ev.archive.F, ev.archive.cv, ObjectiveSpace(), [100, 500, 1000, 2000])
    assert np.all(np.diff(hv) >= 0)
