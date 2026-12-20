"""Bi-objective lens problems with a hard evaluation budget and an anytime archive.

Objectives (both minimised):
    f1 = polychromatic RMS spot radius at the best common focus, micrometres
    f2 = total track (first vertex to image plane), mm
A design is feasible when every constraint of ``lens.evaluate`` is <= 0.

Every evaluation is appended to an ``Archive`` in call order, so performance can
be measured at any number of evaluations (anytime / fixed-budget view), from all
designs an algorithm has seen, independently of what it keeps in its population.
"""
from __future__ import annotations

import numpy as np
from pymoo.core.problem import Problem
from pymoo.core.variable import Choice, Real

from .lens import DesignSpace


class BudgetExhausted(Exception):
    pass


class Archive:
    """Every evaluation in call order: objectives, total violation, decision vector."""

    def __init__(self, n_cont, n_glass, budget):
        self.budget = int(budget)
        self.F = np.full((self.budget, 2), np.nan)
        self.cv = np.full(self.budget, np.nan)
        self.xc = np.full((self.budget, n_cont), np.nan)
        self.glass = np.full((self.budget, n_glass), -1, dtype=int)
        self.n = 0

    @property
    def remaining(self):
        return self.budget - self.n

    def add(self, F, cv, xc, glass):
        k = len(F)
        if self.n + k > self.budget:
            raise BudgetExhausted
        s = slice(self.n, self.n + k)
        self.F[s] = F
        self.cv[s] = cv
        self.xc[s] = xc
        self.glass[s] = glass
        self.n += k

    def feasible_F(self, upto=None):
        upto = self.n if upto is None else min(upto, self.n)
        m = self.cv[:upto] <= 0.0
        return self.F[:upto][m]


class LensEvaluator:
    """Evaluates designs in batches and records them in the archive."""

    def __init__(self, space: DesignSpace, budget: int, batch: int = 128):
        self.space = space
        self.archive = Archive(space.n_cont, space.n_glass, budget)
        self.batch = batch

    def __call__(self, xc, glass):
        """Returns F (B, 2), G (B, m). Raises BudgetExhausted beyond the budget."""
        xc = np.atleast_2d(np.asarray(xc, dtype=float))
        glass = np.atleast_2d(np.asarray(glass, dtype=int))
        rem = self.archive.remaining
        if rem <= 0:
            raise BudgetExhausted
        if len(xc) > rem:
            # spend the last evaluations exactly, then stop the optimiser
            self(xc[:rem], glass[:rem])
            raise BudgetExhausted
        F_parts, G_parts = [], []
        for s in range(0, len(xc), self.batch):
            ev, _ = self.space.evaluate(xc[s:s + self.batch], glass[s:s + self.batch])
            F_parts.append(np.stack([ev.rms, ev.track], axis=1))
            G_parts.append(ev.G)
        F = np.concatenate(F_parts)
        G = np.concatenate(G_parts)
        F = np.where(np.isfinite(F), F, 1e9)
        cv = np.maximum(G, 0.0).sum(axis=1)
        self.archive.add(F, cv, xc, glass)
        return F, G


class MixedLensProblem(Problem):
    """pymoo view with Real variables (physical units) and Choice glass variables."""

    def __init__(self, evaluator: LensEvaluator):
        sp = evaluator.space
        self.evaluator = evaluator
        self.cont_names = list(sp.cont_names)
        self.glass_names = [f"glass{i + 1}" for i in range(sp.n_glass)]
        vars_ = {}
        for k, lo, hi in zip(sp.cont_names, sp.cont_lower, sp.cont_upper):
            vars_[k] = Real(bounds=(float(lo), float(hi)))
        for k in self.glass_names:
            vars_[k] = Choice(options=list(range(len(sp.catalog))))
        n_constr = len(self._probe_names(sp))
        super().__init__(vars=vars_, n_obj=2, n_ieq_constr=n_constr)

    @staticmethod
    def _probe_names(sp):
        xc = 0.5 * (sp.cont_lower + sp.cont_upper)
        ev, _ = sp.evaluate(xc[None, :], np.zeros((1, sp.n_glass), dtype=int))
        return ev.names

    def split(self, X):
        xc = np.array([[x[k] for k in self.cont_names] for x in X], dtype=float)
        gl = np.array([[x[k] for k in self.glass_names] for x in X], dtype=int)
        return xc, gl

    def _evaluate(self, X, out, *args, **kwargs):
        xc, gl = self.split(X)
        F, G = self.evaluator(xc, gl)
        out["F"] = F
        out["G"] = G


class RelaxedEncoding:
    """Real vector in [0, 1]^(n_cont + 2 n_glass): every glass is a point on the
    normalised (nd, Vd) glass map, replaced by the nearest catalogue glass before
    the design is evaluated ("model glass" snapped to the catalogue)."""

    def __init__(self, space: DesignSpace):
        self.space = space
        cat = space.catalog
        self.nd_lo, self.nd_hi = cat.nd.min(), cat.nd.max()
        self.vd_lo, self.vd_hi = cat.vd.min(), cat.vd.max()
        self.dim = space.n_cont + 2 * space.n_glass

    def decode(self, U):
        U = np.clip(np.atleast_2d(U), 0.0, 1.0)
        sp = self.space
        xc = sp.from_unit(U[:, :sp.n_cont])
        gl = np.empty((len(U), sp.n_glass), dtype=int)
        for i in range(sp.n_glass):
            a = U[:, sp.n_cont + 2 * i]
            b = U[:, sp.n_cont + 2 * i + 1]
            nd = self.nd_lo + a * (self.nd_hi - self.nd_lo)
            vd = self.vd_lo + b * (self.vd_hi - self.vd_lo)
            gl[:, i] = sp.catalog.nearest(nd, vd)
        return xc, gl

    def encode(self, xc, glass):
        sp = self.space
        cat = sp.catalog
        u = [sp.to_unit(np.atleast_2d(xc))]
        for i in range(sp.n_glass):
            g = np.atleast_2d(glass)[:, i]
            u.append(((cat.nd[g] - self.nd_lo) / (self.nd_hi - self.nd_lo))[:, None])
            u.append(((cat.vd[g] - self.vd_lo) / (self.vd_hi - self.vd_lo))[:, None])
        return np.concatenate(u, axis=1)


class RelaxedLensProblem(Problem):
    """pymoo view of the relaxed encoding (all variables real in [0, 1])."""

    def __init__(self, evaluator: LensEvaluator, n_constr: int):
        self.evaluator = evaluator
        self.enc = RelaxedEncoding(evaluator.space)
        super().__init__(n_var=self.enc.dim, n_obj=2, n_ieq_constr=n_constr, xl=0.0, xu=1.0)

    def _evaluate(self, U, out, *args, **kwargs):
        xc, gl = self.enc.decode(U)
        F, G = self.evaluator(xc, gl)
        out["F"] = F
        out["G"] = G
