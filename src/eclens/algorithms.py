"""Optimisers compared under the same hard budget of evaluations.

Every driver receives a ``LensEvaluator`` (which owns the budget and the
archive) and a seed, and runs until the evaluator raises ``BudgetExhausted``.
Library defaults are kept unless stated here:

* ``random``      uniform sampling of the mixed space (baseline).
* ``nsga2``       pymoo NSGA-II, population 100, mixed-variable operators
                  (SBX + polynomial mutation on reals, uniform crossover + random
                  reset on glasses), binary tournament on rank and crowding.
* ``nsga2_rel``   the same NSGA-II on the relaxed encoding: each glass is a point
                  of the normalised (nd, Vd) map snapped to the nearest catalogue
                  glass (all variables real, SBX + polynomial mutation).
* ``smsemoa``     pymoo SMS-EMOA, population 100, steady state (one offspring
                  per iteration, as in Beume et al. 2007), mixed operators.
* ``comocma``     COMO-CMA-ES (Toure et al. 2019, package ``comocma``) on the
                  relaxed encoding, 10 kernels, sigma0 = 0.2 in [0, 1]^d, all
                  kernels sampled per iteration; restarted if it stops early.
* ``comocatcma``  COMO-CatCMA with Margin (Hamano et al., arXiv:2504.07884,
                  package ``cmaes``): the same Sofomore framework with native
                  categorical glass variables; continuous variables scaled to
                  [0, 1]; package defaults (10 kernels, sequential kernel updates).

Both COMO variants receive the normalised objectives of ``ObjectiveSpace`` with
reference point (1, 1); infeasible designs are pushed behind the reference
point by 1 + their total constraint violation.
"""
from __future__ import annotations

import numpy as np
from pymoo.algorithms.moo.nsga2 import NSGA2, binary_tournament
from pymoo.algorithms.moo.sms import SMSEMOA, cv_and_dom_tournament
from pymoo.core.mixed import (MixedVariableDuplicateElimination, MixedVariableMating,
                              MixedVariableSampling)
from pymoo.operators.selection.tournament import TournamentSelection
from pymoo.optimize import minimize

from .objspace import ObjectiveSpace
from .problems import BudgetExhausted, LensEvaluator, MixedLensProblem, RelaxedLensProblem


def _n_constr(evaluator):
    return MixedLensProblem._probe_names(evaluator.space).__len__()


def run_random(evaluator: LensEvaluator, seed: int, batch: int = 1000, **_):
    rng = np.random.default_rng(seed)
    sp = evaluator.space
    try:
        while True:
            k = min(batch, evaluator.archive.remaining)
            if k <= 0:
                raise BudgetExhausted
            u = rng.random((k, sp.n_cont))
            g = rng.integers(0, len(sp.catalog), size=(k, sp.n_glass))
            evaluator(sp.from_unit(u), g)
    except BudgetExhausted:
        pass


def _run_pymoo(problem, algorithm, seed):
    try:
        minimize(problem, algorithm, ("n_eval", 10**9), seed=seed, verbose=False)
    except BudgetExhausted:
        pass


def run_nsga2(evaluator, seed, pop_size=100, initial=None, **_):
    problem = MixedLensProblem(evaluator)
    sampling = MixedVariableSampling() if initial is None else initial
    algo = NSGA2(
        pop_size=pop_size,
        sampling=sampling,
        mating=MixedVariableMating(
            selection=TournamentSelection(func_comp=binary_tournament),
            eliminate_duplicates=MixedVariableDuplicateElimination()),
        eliminate_duplicates=MixedVariableDuplicateElimination(),
    )
    _run_pymoo(problem, algo, seed)


def run_nsga2_relaxed(evaluator, seed, pop_size=100, **_):
    problem = RelaxedLensProblem(evaluator, _n_constr(evaluator))
    _run_pymoo(problem, NSGA2(pop_size=pop_size), seed)


def run_smsemoa(evaluator, seed, pop_size=100, **_):
    problem = MixedLensProblem(evaluator)
    algo = SMSEMOA(
        pop_size=pop_size,
        n_offsprings=1,
        sampling=MixedVariableSampling(),
        mating=MixedVariableMating(
            selection=TournamentSelection(func_comp=cv_and_dom_tournament),
            eliminate_duplicates=MixedVariableDuplicateElimination()),
        eliminate_duplicates=MixedVariableDuplicateElimination(),
    )
    _run_pymoo(problem, algo, seed)


def run_comocma(evaluator, seed, n_kernels=10, sigma0=0.2, objspace: ObjectiveSpace | None = None, **_):
    import comocma

    objspace = objspace or ObjectiveSpace()
    problem = RelaxedLensProblem(evaluator, _n_constr(evaluator))
    enc = problem.enc
    ss = np.random.SeedSequence(seed)
    ref = list(objspace.ref)
    try:
        restart = 0
        while True:
            child = ss.spawn(1)[0]
            rng = np.random.default_rng(child)
            x0s = rng.random((n_kernels, enc.dim))
            seeds = rng.integers(1, 2**31 - 1, size=n_kernels)
            opts = [{"bounds": [0.0, 1.0], "verbose": -9, "seed": int(s)} for s in seeds]
            kernels = comocma.get_cmas(x0s, sigma0, opts, number_created_kernels=restart * n_kernels)
            moes = comocma.Sofomore(kernels, ref)
            while not moes.stop():
                X = np.array(moes.ask("all"))
                xc, gl = enc.decode(X)
                F, G = evaluator(xc, gl)
                Z = objspace.penalised(F, np.maximum(G, 0.0).sum(axis=1))
                moes.tell(list(X), Z.tolist())
            restart += 1
    except BudgetExhausted:
        pass


def run_comocatcma(evaluator, seed, objspace: ObjectiveSpace | None = None, **_):
    from cmaes import COMOCatCMAwM

    objspace = objspace or ObjectiveSpace()
    sp = evaluator.space
    opt = COMOCatCMAwM(x_space=[[0.0, 1.0]] * sp.n_cont, c_space=[len(sp.catalog)] * sp.n_glass,
                       reference_point=list(objspace.ref), seed=int(seed) % (2**31 - 1))
    try:
        while True:
            sols = list(opt.ask_iter())
            U = np.array([s.x for s in sols])
            gl = np.array([np.argmax(s.c, axis=1) for s in sols])
            F, G = evaluator(sp.from_unit(U), gl)
            Z = objspace.penalised(F, np.maximum(G, 0.0).sum(axis=1))
            opt.tell([(s, z.tolist()) for s, z in zip(sols, Z)])
    except BudgetExhausted:
        pass


ALGORITHMS = {
    "random": run_random,
    "nsga2": run_nsga2,
    "nsga2_rel": run_nsga2_relaxed,
    "smsemoa": run_smsemoa,
    "comocma": run_comocma,
    "comocatcma": run_comocatcma,
}

LABELS = {
    "random": "Random search",
    "nsga2": "NSGA-II (mixed)",
    "nsga2_rel": "NSGA-II (relaxed glass)",
    "smsemoa": "SMS-EMOA (mixed)",
    "comocma": "COMO-CMA-ES (relaxed glass)",
    "comocatcma": "COMO-CatCMAwM (categorical glass)",
}
