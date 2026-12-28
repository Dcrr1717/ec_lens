"""Five ways of spending 1 000 simulations on a new specification (prereg/2026-12-27_transfer.md).

    A  NSGA-II from a random population
    B  NSGA-II from designs copied from an earlier optimisation (the source)
    C  A with a Kriging filter: only the most promising candidates are simulated
    D  B with the same filter
    E  D, but the Kriging model also learns from the source

The five use NSGA-II of pymoo with the same operators. With the filter, the only thing that
changes is which offspring are simulated.
"""
from __future__ import annotations

import time

import numpy as np
from pymoo.algorithms.moo.nsga2 import NSGA2, binary_tournament
from pymoo.core.duplicate import NoDuplicateElimination
from pymoo.core.mixed import MixedVariableDuplicateElimination, MixedVariableMating
from pymoo.core.population import Population
from pymoo.operators.selection.tournament import TournamentSelection

from .kriging import Kriging, Transferred
from .lens import Triplet
from .objspace import ObjectiveSpace, nondominated
from .problems import BudgetExhausted, LensEvaluator, MixedLensProblem, RelaxedEncoding
from .variants import VARIANTS

SOURCE_SPEC = VARIANTS["clear_stop"].spec
TARGETS = {"F4": SOURCE_SPEC.with_(epd=12.5), "25deg": SOURCE_SPEC.with_(hfov=25.0)}
STRATEGIES = {                       # copies designs, uses Kriging, Kriging learns from the source
    "A": (False, False, False),
    "B": (True, False, False),
    "C": (False, True, False),
    "D": (True, True, False),
    "E": (True, True, True),
}
MODEL_FROM = 50                      # simulations before the model is used
PROPOSALS = 1000                     # candidates per iteration, over all the generations on the model
FREE_SHARE = 0.2                     # part of every batch taken from the proposals without the model
TUNE_GROWTH = 1.3                    # lengths are tuned again when the data have grown by this factor
N_SOURCE = 1000                      # source designs the source model is fitted to


def outputs(F, G):
    """What the model predicts: log10 RMS (um), track / 60 mm and every constraint, clipped."""
    return np.column_stack([np.log10(np.clip(F[:, 0], 1e-3, 1e4)), np.clip(F[:, 1], 0.0, 300.0) / 60.0,
                            np.clip(G, -5.0, 5.0)])


def inverse(Y):
    """Objectives and constraints of the predictions."""
    return np.column_stack([10.0 ** np.clip(Y[:, 0], -3.0, 4.0), 60.0 * Y[:, 1]]), Y[:, 2:]


class Recorder(LensEvaluator):
    """Evaluator that also keeps the constraints and the clock of every batch."""

    def __init__(self, space, budget):
        super().__init__(space, budget)
        self.G = None
        self.calls = []              # (simulations before, simulations after, start, end)

    def __call__(self, xc, glass):
        n0, t0 = self.archive.n, time.perf_counter()
        if len(np.atleast_2d(xc)) > self.archive.remaining:
            return super().__call__(xc, glass)       # splits the batch, or raises
        F, G = super().__call__(xc, glass)
        if self.G is None:
            self.G = np.full((self.archive.budget, G.shape[1]), np.nan)
        self.G[n0:self.archive.n] = G
        self.calls.append((n0, self.archive.n, t0, time.perf_counter()))
        return F, G

    def overhead(self, start):
        """(budget,) seconds spent outside the simulator until each simulation was asked for."""
        out = np.empty(self.archive.budget)
        inside = 0.0
        for n0, n1, a, b in self.calls:
            out[n0:n1] = a - start - inside
            inside += b - a
        return out


def make_source(xc, glass, F, cv, seed):
    """Front and training designs of a source run, from its stored evaluations.

    The constraints were not stored one by one, so the 1 000 training designs are traced again
    with the source specification: 100 spread along the front, 400 taken at random from the
    feasible designs and 500 from the whole run.
    """
    rng = np.random.default_rng(seed)
    feas = np.flatnonzero(cv <= 0)
    front = feas[nondominated(ObjectiveSpace().normalise(F[feas]))]
    chosen = list(spread(front, 100))
    for pool, n in ((feas, 500), (np.arange(len(F)), N_SOURCE)):
        rest = np.setdiff1d(pool, chosen)
        chosen += list(rng.choice(rest, min(n - len(chosen), len(rest)), replace=False))
    chosen = np.array(chosen)
    space = Triplet(SOURCE_SPEC)
    ev, _ = space.evaluate(xc[chosen], glass[chosen])
    Fs = np.where(np.isfinite(ev.rms), ev.rms, 1e9), np.where(np.isfinite(ev.track), ev.track, 1e9)
    return {"front_xc": xc[front], "front_glass": glass[front], "train_xc": xc[chosen],
            "train_glass": glass[chosen], "train_Y": outputs(np.column_stack(Fs), ev.G)}


def spread(idx, k):
    """k items of idx spread evenly over it (all of them if there are fewer)."""
    return idx if len(idx) <= k else idx[np.linspace(0, len(idx) - 1, k).round().astype(int)]


def first_population(space, size, share, source, rng):
    """``share`` of the population copied from the source front, the rest at random."""
    k = int(round(share * size))
    xc = space.from_unit(rng.random((size, space.n_cont)))
    gl = rng.integers(0, len(space.catalog), (size, space.n_glass))
    copied = 0
    if k:
        i = spread(np.arange(len(source["front_xc"])), k)
        copied = len(i)
        xc[:copied], gl[:copied] = source["front_xc"][i], source["front_glass"][i]
    return xc, gl, copied


def as_population(problem, xc, gl):
    names = problem.cont_names + problem.glass_names
    X = np.empty(len(xc), dtype=object)
    for i, (a, b) in enumerate(zip(xc, gl)):
        X[i] = dict(zip(names, [float(v) for v in a] + [int(v) for v in b]))
    return Population.new(X=X)


class FilteredNSGA2(NSGA2):
    """NSGA-II whose offspring are chosen by a model among many proposals.

    The proposals come from ``depth`` generations of the usual operators and survival, run on the
    predictions. Of every batch, a fifth is taken at random from the first of these generations.
    """

    def __init__(self, recorder, encoding, model, depth, seed, **kw):
        super().__init__(**kw)
        self.rec, self.enc, self.model, self.depth = recorder, encoding, model, depth
        self.rng = np.random.default_rng([seed, 77])
        self.free = MixedVariableMating(selection=self.mating.selection, eliminate_duplicates=NoDuplicateElimination())
        self.tuned_at = 0
        self.predicted = []          # (first simulation, by the model or not, predicted outputs)

    def _learn(self):
        a = self.rec.archive
        X = self.enc.encode(a.xc[:a.n], a.glass[:a.n])
        Y = outputs(a.F[:a.n], self.rec.G[:a.n])
        if a.n >= TUNE_GROWTH * self.tuned_at:
            self.model.tune(X, Y, self.rng)
            self.tuned_at = a.n
        self.model.condition(X, Y)

    def _propose(self, parents, n, seen):
        """n offspring with their predictions, without the designs already seen."""
        off = self.free.do(self.problem, parents, n, algorithm=self, random_state=self.random_state)
        xc, gl = self.problem.split(off.get("X"))
        new = []
        for i, key in enumerate(map(bytes, np.column_stack([xc, gl]))):
            if key not in seen:
                seen.add(key)
                new.append(i)
        off = off[new]
        if len(new):
            Y = self.model(self.enc.encode(xc[new], gl[new]))
            F, G = inverse(Y)
            off.set("F", F, "G", G, "Y", Y)
        return off

    def _survive(self, pop, n):
        return self.survival.do(self.problem, pop, n_survive=n, algorithm=self, random_state=self.random_state)

    def _infill(self):
        a = self.rec.archive
        if a.n < MODEL_FROM:
            return super()._infill()
        self._learn()
        seen = set(map(bytes, np.column_stack([a.xc[:a.n], a.glass[:a.n].astype(float)])))
        cur, proposals = self.pop, []
        for _ in range(self.depth):
            off = self._propose(cur, PROPOSALS // self.depth, seen)
            proposals.append(off)
            cur = self._survive(Population.merge(cur, off), self.pop_size)
        n_free = int(round(FREE_SHARE * self.n_offsprings))
        n_model = self.n_offsprings - n_free
        real = {id(p) for p in self.pop}
        best = cur[[i for i, p in enumerate(cur) if id(p) not in real]]
        if len(best) > n_model:
            best = self._survive(best, n_model)
        elif len(best) < n_model:
            taken = {id(p) for p in best}
            every = Population.merge(*proposals) if len(proposals) > 1 else proposals[0]
            rest = every[[i for i, p in enumerate(every) if id(p) not in taken]]
            best = Population.merge(best, self._survive(rest, n_model - len(best)))
        taken = {id(p) for p in best}
        others = [i for i, p in enumerate(proposals[0]) if id(p) not in taken]
        free = proposals[0][self.rng.choice(others, n_free, replace=False)]
        batch = Population.merge(best, free)
        self.predicted.append((a.n, np.arange(len(batch)) < len(best), np.array(list(batch.get("Y")))))
        return Population.new(X=batch.get("X"))


def solve(target, strategy, seed, source=None, budget=1000, pop=50, offspring=None, share=1.0, depth=1, batch=10):
    """Runs one strategy; returns the recorder and a dictionary with what happened in the run."""
    copies, kriging, learns = STRATEGIES[strategy]
    space = Triplet(TARGETS[target])
    rec = Recorder(space, budget)
    problem = MixedLensProblem(rec)
    rng = np.random.default_rng(seed)
    start = time.perf_counter()
    xc, gl, copied = first_population(space, pop, share if copies else 0.0, source, rng)
    kw = dict(pop_size=pop, sampling=as_population(problem, xc, gl),
              n_offsprings=batch if kriging else (offspring or pop),
              mating=MixedVariableMating(selection=TournamentSelection(func_comp=binary_tournament),
                                         eliminate_duplicates=MixedVariableDuplicateElimination()),
              eliminate_duplicates=MixedVariableDuplicateElimination())
    pm_seed = int(rng.integers(1, 2**31 - 1))
    info = {"copied": copied}
    if kriging:
        enc = RelaxedEncoding(space)
        model = Kriging()
        if learns:
            Xs = enc.encode(source["train_xc"], source["train_glass"])
            src = Kriging().tune(Xs, source["train_Y"], rng).condition(Xs, source["train_Y"])
            model = Transferred(src)
        algo = FilteredNSGA2(rec, enc, model, depth, pm_seed, **kw)
    else:
        algo = NSGA2(**kw)
    # pymoo.minimize would run a copy of the algorithm and lose its record of predictions
    algo.setup(problem, termination=("n_eval", 10**9), seed=pm_seed)
    try:
        while True:
            algo.next()
    except BudgetExhausted:
        pass
    info["seconds"] = time.perf_counter() - start
    info["overhead"] = rec.overhead(start)
    if kriging:
        info["predicted"] = algo.predicted
    return rec, info
