"""Three changes to strategy D of ``transfer`` (prereg/2026-12-28_better_models.md).

    F  the model learns the distortion with its sign instead of its absolute value
    G  F, and the designs are chosen by Bayesian optimisation: expected hypervolume improvement
       times the probability of meeting the constraints
    K  F, and the RMS spot, the track and the distortion have Kriging models of their own

Inside the models the last output is the signed distortion in %. Outside, predictions always have
the layout of ``transfer.outputs``, whose last column is the constraint |distortion| - 3.
"""
from __future__ import annotations

import time

import numpy as np
from pymoo.algorithms.moo.nsga2 import binary_tournament
from pymoo.core.duplicate import NoDuplicateElimination
from pymoo.core.mixed import MixedVariableDuplicateElimination, MixedVariableMating
from pymoo.core.population import Population
from pymoo.operators.selection.rnd import RandomSelection
from pymoo.operators.selection.tournament import TournamentSelection
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.special import log_ndtr, ndtr

from . import transfer as tr
from .kriging import Kriging, matern52, standardise
from .lens import Triplet
from .objspace import ObjectiveSpace, nondominated
from .problems import BudgetExhausted, MixedLensProblem, RelaxedEncoding

LIMIT = 100.0 * tr.SOURCE_SPEC.dist_max                # %, the same in every specification used
CLIP = LIMIT + 5.0                                     # the constraints are clipped at 5
SPACE = ObjectiveSpace()
OWN = ((0,), (1,), (15,), tuple(range(2, 15)))         # outputs of each model of K


# ---------------------------------------------------------------- signed distortion

class _Watched:
    """A design space that remembers the distortion of what it evaluates."""

    def __init__(self, space):
        self._space, self.seen = space, []

    def __getattr__(self, name):
        return getattr(self._space, name)

    def evaluate(self, *a, **kw):
        out = self._space.evaluate(*a, **kw)
        self.seen.append(out[0].distortion)
        return out


class SignedRecorder(tr.Recorder):
    """Recorder that also keeps the distortion with its sign (a fraction)."""

    def __init__(self, space, budget):
        super().__init__(_Watched(space), budget)
        self.distortion = np.full(budget, np.nan)

    def __call__(self, xc, glass):
        n0 = self.archive.n
        self.space.seen.clear()
        try:
            return super().__call__(xc, glass)
        finally:
            if self.space.seen:
                d = np.concatenate(self.space.seen)
                self.distortion[n0:n0 + len(d)] = d


def signed_outputs(F, G, distortion):
    Y = tr.outputs(F, G)
    Y[:, -1] = np.clip(np.nan_to_num(100.0 * distortion, nan=CLIP, posinf=CLIP, neginf=-CLIP), -CLIP, CLIP)
    return Y


def as_constraint(Y):
    """The layout of ``transfer.outputs``, from predictions with the signed distortion."""
    Y = Y.copy()
    Y[:, -1] = np.abs(Y[:, -1]) - LIMIT
    return Y


# ---------------------------------------------------------------- models

class Signed:
    """A model of the signed outputs that predicts in the layout of ``transfer.outputs``."""

    def __init__(self, model):
        self.model = model

    def tune(self, X, Y, rng):
        self.model.tune(X, Y, rng)
        return self

    def condition(self, X, Y):
        self.model.condition(X, Y)
        return self

    def __call__(self, X):
        return as_constraint(self.model(X))


class OwnLengths:
    """One Kriging model per group of outputs."""

    def __init__(self, groups=OWN):
        self.groups = [list(g) for g in groups]
        self.models = [Kriging() for _ in groups]

    def tune(self, X, Y, rng):
        for m, g in zip(self.models, self.groups):
            m.tune(X, Y[:, g], rng)
        return self

    def condition(self, X, Y):
        for m, g in zip(self.models, self.groups):
            m.condition(X, Y[:, g])
        return self

    def __call__(self, X):
        out = np.empty((len(X), sum(map(len, self.groups))))
        for m, g in zip(self.models, self.groups):
            out[:, g] = m(X)
        return out


class KrigingWithDoubt(Kriging):
    """The same predictions, plus their standard deviation."""

    def condition(self, X, Y):
        self.X = X
        self.length = np.exp(self.p[:-1])
        self.mu, self.sd = standardise(Y)
        C = matern52(X, X, self.length)
        C[np.diag_indices(len(X))] += np.exp(self.p[-1])
        cf = cho_factor(C, lower=True)
        Z = (Y - self.mu) / self.sd
        self.a = cho_solve(cf, Z)
        self.L = cf[0]
        self.scale = self.sd * np.sqrt(np.maximum((Z * self.a).sum(axis=0) / len(X), 1e-12))
        return self


class Candidates:
    """Predictions for a set of designs, whose doubt shrinks as some of them are taken as observed."""

    def __init__(self, model: KrigingWithDoubt, X):
        K = matern52(X, model.X, model.length)
        self.model, self.X = model, X
        self.mean = model.mu + model.sd * (K @ model.a)
        self.V = solve_triangular(model.L, K.T, lower=True)
        self.var = np.maximum(1.0 - (self.V * self.V).sum(axis=0), 1e-10)      # in units of scale^2
        self.extra = []

    @property
    def sd(self):
        return np.sqrt(self.var)[:, None] * self.model.scale

    def believe(self, i):
        """Takes the prediction of design i as if it had been simulated: the means do not change."""
        c = matern52(self.X, self.X[i:i + 1], self.model.length)[:, 0] - self.V.T @ self.V[:, i]
        for e in self.extra:
            c -= e * e[i]
        e = c / np.sqrt(self.var[i] + np.exp(self.model.p[-1]))
        self.extra.append(e)
        self.var = np.maximum(self.var - e * e, 1e-10)


# ---------------------------------------------------------------- criterion of G

def _g(u, m, s):
    """Integral of the normal distribution function: E[(u - Y)+] for Y ~ N(m, s)."""
    t = (u - m) / s
    return (u - m) * ndtr(t) + s * np.exp(-0.5 * t * t) / np.sqrt(2.0 * np.pi)


def ehvi(mean, sd, front, ref=(1.0, 1.0)):
    """Expected hypervolume improvement of independent normal pairs (minimisation), exact.

    The improvement of a point (a, b) is the integral over u in (a, r1) of (h(u) - b)+, where h is the
    staircase of the front. h is constant on every strip between two consecutive points of the
    front, so the expectation is a sum over the strips.
    """
    front = np.asarray(front, dtype=float).reshape(-1, 2)
    front = front[(front < np.asarray(ref)).all(axis=1)]
    if len(front):
        front = front[nondominated(front)]
    right = np.append(front[:, 0], ref[0])                 # right end of each strip
    height = np.append(ref[1], front[:, 1])
    G1 = _g(right[None], mean[:, :1], sd[:, :1])
    width = np.diff(np.column_stack([np.zeros(len(mean)), G1]), axis=1)
    return np.maximum(width * _g(height[None], mean[:, 1:2], sd[:, 1:2]), 0.0).sum(axis=1)


def log_probability_feasible(mean, sd):
    """Log-probability of meeting every constraint, taken as independent (signed layout)."""
    d, s = mean[:, -1], sd[:, -1]
    inside = ndtr((LIMIT - d) / s) - ndtr((-LIMIT - d) / s)
    return log_ndtr(-mean[:, 2:-1] / sd[:, 2:-1]).sum(axis=1) + np.log(np.maximum(inside, 1e-300))


def normalised(mean, sd):
    """Mean and deviation of both objectives in the box of the hypervolume."""
    r, t = SPACE.log_rms_hi - SPACE.log_rms_lo, SPACE.track_hi - SPACE.track_lo
    return (np.column_stack([(mean[:, 0] - SPACE.log_rms_lo) / r, (60.0 * mean[:, 1] - SPACE.track_lo) / t]),
            np.column_stack([sd[:, 0] / r, 60.0 * sd[:, 1] / t]))


def criterion(mean, sd, front):
    return np.log(np.maximum(ehvi(*normalised(mean, sd), front), 1e-300)) + log_probability_feasible(mean, sd)


# ---------------------------------------------------------------- algorithms

class SignedNSGA2(tr.FilteredNSGA2):
    """The filter of D with a model of the signed distortion."""

    def _learn(self):
        a = self.rec.archive
        X = self.enc.encode(a.xc[:a.n], a.glass[:a.n])
        Y = signed_outputs(a.F[:a.n], self.rec.G[:a.n], self.rec.distortion[:a.n])
        if a.n >= tr.TUNE_GROWTH * self.tuned_at:
            self.model.tune(X, Y, self.rng)
            self.tuned_at = a.n
        self.model.condition(X, Y)


class BayesianNSGA2(SignedNSGA2):
    """The proposals of NSGA-II, chosen by expected hypervolume improvement and feasibility."""

    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self.tournament = self.free
        self.any_parent = MixedVariableMating(selection=RandomSelection(), eliminate_duplicates=NoDuplicateElimination())

    def _infill(self):
        a = self.rec.archive
        if a.n < tr.MODEL_FROM:
            return super()._infill()
        self._learn()
        seen = set(map(bytes, np.column_stack([a.xc[:a.n], a.glass[:a.n].astype(float)])))
        front = SPACE.normalise(a.feasible_F())
        parents, proposals, values = self.pop, [], []
        for g in range(self.depth):
            self.free = self.tournament if g == 0 else self.any_parent
            off = self._propose(parents, tr.PROPOSALS // self.depth, seen)
            proposals.append(off)
            if self.depth > 1:
                c = self._candidates(off)
                values.append(criterion(c.mean, c.sd, front))
                every = Population.merge(*proposals) if g else off
                parents = every[np.argsort(-np.concatenate(values), kind="stable")[:self.pop_size]]
        every = Population.merge(*proposals) if len(proposals) > 1 else proposals[0]
        n_free = int(round(tr.FREE_SHARE * self.n_offsprings))
        chosen = self._choose(every, self.n_offsprings - n_free, front)
        others = np.setdiff1d(np.arange(len(proposals[0])), chosen)     # the first generation comes first in ``every``
        free = self.rng.choice(others, n_free, replace=False)
        batch = every[np.append(chosen, free)]
        self.predicted.append((a.n, np.arange(len(batch)) < len(chosen), np.array(list(batch.get("Y")))))
        return Population.new(X=batch.get("X"))

    def _candidates(self, pop):
        return Candidates(self.model.model, self.enc.encode(*self.problem.split(pop.get("X"))))

    def _choose(self, pop, n, front):
        """n designs one by one; each prediction is believed before choosing the next."""
        c = self._candidates(pop)
        Z = normalised(c.mean, c.sd)[0]
        good = (as_constraint(c.mean)[:, 2:] <= 0).all(axis=1)
        chosen = []
        for _ in range(n):
            v = criterion(c.mean, c.sd, front)
            v[chosen] = -np.inf
            i = int(np.argmax(v))
            chosen.append(i)
            c.believe(i)
            if good[i]:
                front = np.vstack([front, Z[i]])
        return np.array(chosen)


def solve(target, strategy, seed, source, budget=1000, pop=100, share=1.0, depth=1, batch=10):
    """Runs D, F, G or K; returns the recorder and what happened, like ``transfer.solve``."""
    if strategy == "D":
        return tr.solve(target, "D", seed, source, budget=budget, pop=pop, share=share, depth=depth, batch=batch)
    space = Triplet(tr.TARGETS[target])
    rec = SignedRecorder(space, budget)
    problem = MixedLensProblem(rec)
    rng = np.random.default_rng(seed)
    start = time.perf_counter()
    xc, gl, copied = tr.first_population(space, pop, share, source, rng)
    kw = dict(pop_size=pop, sampling=tr.as_population(problem, xc, gl), n_offsprings=batch,
              mating=MixedVariableMating(selection=TournamentSelection(func_comp=binary_tournament),
                                         eliminate_duplicates=MixedVariableDuplicateElimination()),
              eliminate_duplicates=MixedVariableDuplicateElimination())
    pm_seed = int(rng.integers(1, 2**31 - 1))
    kind = BayesianNSGA2 if strategy == "G" else SignedNSGA2
    model = Signed({"F": Kriging, "G": KrigingWithDoubt, "K": OwnLengths}[strategy]())
    algo = kind(rec, RelaxedEncoding(space), model, depth, pm_seed, **kw)
    algo.setup(problem, termination=("n_eval", 10**9), seed=pm_seed)
    try:
        while True:
            algo.next()
    except BudgetExhausted:
        pass
    return rec, {"copied": copied, "seconds": time.perf_counter() - start, "overhead": rec.overhead(start),
                 "predicted": algo.predicted}
