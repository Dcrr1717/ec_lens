"""Ways of spending one computing budget on a lens that must survive manufacturing.

The budget is counted in units of traced rays: tracing a nominal design (435 rays) costs
1 unit and tracing one perturbed copy (725 rays) costs 725/435 = 5/3 units, so the risk of
a design estimated with 64 samples costs 106.7 units.

  N  ignore the errors: nominal runs only, keep the design with the smallest nominal spot.
  S  nominal runs, then measure the risk of a shortlist and keep the most robust design.
  R  fewer nominal runs, a local search on the nominal spot, a selection by risk, and then
     a local search on the risk itself.
  L  control for R: the same steps without the last one, whose units go to the search on
     the nominal spot. It separates "optimising with the errors" from "searching more".

Every strategy returns one design per track limit.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numba as nb
import numpy as np
from cmaes import CMA

from .lens import DesignSpace
from .robust import MonteCarlo, ToleranceModel, one_at_a_time, risk, spot_from_sensitivities

CAPS = (45.0, 50.0, 55.0, 60.0, 70.0)      # track limits, mm
RESTART = 100_000                          # evaluations of one nominal run
TOTAL = 1_000_000                          # units of one strategy
K_TRAIN = 64                               # samples per design while optimising
SAMPLE_COST = 725.0 / 435.0                # units per perturbed copy

# chosen on the pilot seeds (scripts/pilot_robust.py; table in the pre-registration)
SETTINGS_S = {"spacing": 0.03}
SETTINGS_R = {"prelude": 0.7, "screen": 0.1, "scale": 0.1}       # also used by L
SETTINGS_R_ALL = {"prelude": 0.0, "screen": 0.2, "scale": 0.1}   # the R of the first plan


@dataclass
class Pool:
    """Feasible designs already evaluated: unit-box variables, glasses, nominal RMS, track."""
    u: np.ndarray
    glass: np.ndarray
    rms: np.ndarray
    track: np.ndarray
    source: np.ndarray                     # which run produced the design

    def __len__(self):
        return len(self.rms)

    @staticmethod
    def concat(pools):
        return Pool(*(np.concatenate([getattr(p, k) for p in pools])
                      for k in ("u", "glass", "rms", "track", "source")))

    def take(self, idx):
        return Pool(self.u[idx], self.glass[idx], self.rms[idx], self.track[idx], self.source[idx])

    @staticmethod
    def from_archive(space: DesignSpace, A, source, keep=5000):
        """The ``keep`` best feasible designs of an archive under every track limit."""
        ok = np.flatnonzero((A.cv <= 0) & (A.F[:, 1] <= max(CAPS)))
        ok = ok[np.argsort(A.F[ok, 0], kind="stable")]
        sel = np.unique(np.concatenate([ok[A.F[ok, 1] <= cap][:keep] for cap in CAPS]))
        return Pool(space.to_unit(A.xc[sel]), A.glass[sel].astype(int), A.F[sel, 0], A.F[sel, 1],
                    np.full(len(sel), source))


@nb.njit(cache=True)
def _spaced(U, G, n, spacing):
    """Positions of the first n rows that keep the spacing to the rows already taken."""
    out = np.empty(n, dtype=np.int64)
    m = 0
    for i in range(U.shape[0]):
        if m == n:
            break
        free = True
        for a in range(m):
            k = out[a]
            same = True
            for g in range(G.shape[1]):
                if G[k, g] != G[i, g]:
                    same = False
                    break
            if not same:
                continue
            near = True
            for x in range(U.shape[1]):
                if abs(U[k, x] - U[i, x]) > spacing:
                    near = False
                    break
            if near:
                free = False
                break
        if free:
            out[m] = i
            m += 1
    return out[:m]


def shortlist(pool: Pool, cap, n, spacing=0.0, balanced=False):
    """Indices of up to n designs with track <= cap, in order of nominal RMS.

    A design is skipped when one already taken with the same glasses lies closer than
    ``spacing`` (largest coordinate difference in the unit box). ``balanced`` makes one such
    list per nominal run and merges them: the best design of every run first, then the
    second of every run, and so on.
    """
    idx = np.flatnonzero(pool.track <= cap)
    idx = idx[np.argsort(pool.rms[idx], kind="stable")]
    if not balanced:
        return idx[_spaced(pool.u[idx], pool.glass[idx], int(n), float(spacing))]
    parts, ranks = [], []
    for r in np.unique(pool.source[idx]):
        own = idx[pool.source[idx] == r]
        own = own[_spaced(pool.u[own], pool.glass[own], int(n), float(spacing))]
        parts.append(own)
        ranks.append(np.arange(len(own)))
    if not parts:
        return idx
    parts, ranks = np.concatenate(parts), np.concatenate(ranks)
    return parts[np.lexsort((pool.rms[parts], ranks))][:n]


@dataclass
class Scored:
    """Designs whose risk was estimated on the training samples."""
    u: list = field(default_factory=list)
    glass: list = field(default_factory=list)
    rms: list = field(default_factory=list)
    track: list = field(default_factory=list)
    value: list = field(default_factory=list)

    def add(self, u, glass, rms, track, value):
        self.u.append(np.array(u))
        self.glass.append(np.array(glass))
        self.rms.append(float(rms))
        self.track.append(float(track))
        self.value.append(float(value))

    def best(self, cap):
        v = np.where(np.asarray(self.track) <= cap, self.value, np.inf)
        if len(v) == 0 or not np.isfinite(v.min()):
            return None
        i = int(np.argmin(v))
        return {"u": self.u[i].tolist(), "glass": self.glass[i].tolist(), "rms": self.rms[i],
                "track": self.track[i], "train": self.value[i]}


class Spender:
    """Counts the units spent and evaluates designs."""

    def __init__(self, space: DesignSpace, draws=None, kind="p90", tol=ToleranceModel(), image_tilt=False):
        self.space = space
        self.draws = draws
        self.tol = tol
        self.image_tilt = image_tilt
        self.n_sens = len(one_at_a_time(space)[1])
        self.mc = {}
        self.K = 0 if draws is None else len(draws["temp"])
        self.kind = kind
        self.spent = 0.0

    def nominal(self, U, glass):
        """(rms, track, violation) of designs in the unit box; 1 unit each."""
        self.spent += len(U)
        ev, (c, t, _) = self.space.evaluate(self.space.from_unit(U), glass)
        rms = np.where(np.isfinite(ev.rms), ev.rms, 1e9)
        track = np.where(np.isfinite(ev.track), ev.track, 1e9)
        return rms, track, np.maximum(ev.G, 0.0).sum(axis=1), c, t

    def risk(self, c, t, glass, k=None):
        """Risk of one design whose nominal system was already traced.

        Uses the first k samples, or all of them; k = "sens" gives the estimate from one error at
        a time (``one_at_a_time``), which orders the designs but is not their P90.
        """
        k = k or self.K
        if k not in self.mc:
            if k == "sens":
                draws, self.weight = one_at_a_time(self.space)
            else:
                draws = {n: v[:k] for n, v in self.draws.items()}
            self.mc[k] = MonteCarlo(self.space, draws, self.tol, self.image_tilt)
        self.spent += self.cost(k)
        if k == "sens":
            return spot_from_sensitivities(self.mc[k].system(c, t, self.space.element_glass(glass[None])[0]), self.weight)
        return float(risk(self.mc[k].system(c, t, self.space.element_glass(glass[None])[0]), self.kind))

    def cost(self, k):
        return (self.n_sens if k == "sens" else k) * SAMPLE_COST

    @property
    def risk_cost(self):
        return self.cost(self.K)


def score_pool(sp: Spender, pool: Pool, idx, scored: Scored):
    """Risk of stored designs (their nominal evaluation is already paid for)."""
    paid = sp.spent
    for s in range(0, len(idx), 64):
        j = idx[s:s + 64]
        _, _, _, c, t = sp.nominal(pool.u[j], pool.glass[j])
        for b, i in enumerate(j):
            scored.add(pool.u[i], pool.glass[i], pool.rms[i], pool.track[i], sp.risk(c[b], t[b], pool.glass[i]))
    sp.spent = paid + len(idx) * sp.risk_cost


def valley_covariance(pool: Pool, u, glass, cap, n=100, floor=0.02):
    """Covariance of the n best stored designs with these glasses and track <= cap, plus floor^2 I."""
    d = len(u)
    m = np.flatnonzero((pool.track <= cap) & np.all(pool.glass == glass, axis=1))
    m = m[np.argsort(pool.rms[m], kind="stable")][:n]
    C = np.eye(d) * floor**2
    if len(m) > d:
        X = pool.u[m] - u
        C = C + X.T @ X / len(m)
    return C


def local_search(sp: Spender, pool: Pool, start, cap, units, seed, scored: Scored, robust=True,
                 popsize=None, scale=0.5, tol=1e-3, patience=30, max_batches=20, k_search=None, recheck=20):
    """CMA-ES on the continuous variables, glasses fixed, track <= cap.

    ``start`` is (u, glass, value). Infeasible samples are drawn again (each costs one nominal
    evaluation); if a generation cannot be filled, the missing members are infeasible designs
    ranked behind by their violation. Stops when the units are spent, or when the best value
    sampled in the last ``patience`` generations is not lower, by more than ``tol`` (relative),
    than the best one sampled before them. The value of the start does not count: the search
    begins with a wide step and needs some generations to come back to it.

    With ``k_search`` samples per design instead of all of them (or "sens", one error at a time)
    the search on the risk is cheaper and less exact; its ``recheck`` best designs are then measured with all the samples,
    and only those measurements count.
    """
    full = scored
    small = robust and k_search is not None and (k_search == "sens" or k_search < sp.K)
    if small:
        scored = Scored()
        units -= recheck * (1.0 + sp.risk_cost)
    u0, glass, best = np.array(start[0]), np.array(start[1]), float(start[2])
    d = len(u0)
    C = valley_covariance(pool, u0, glass, cap)
    s0 = float(np.sqrt(np.trace(C) / d))
    opt = CMA(mean=u0.copy(), sigma=scale * s0, bounds=np.tile([0.0, 1.0], (d, 1)), seed=int(seed),
              population_size=popsize, cov=C / s0**2)
    lam = opt.population_size
    end = sp.spent + units
    need = 1.0 + ((sp.cost(k_search) if small else sp.risk_cost) if robust else 0.0)
    history = []
    while sp.spent + lam * need <= end:
        good, bad = [], []
        for _ in range(max_batches):
            X = np.array([opt.ask() for _ in range(lam)])
            rms, track, cv, c, t = sp.nominal(X, np.tile(glass, (lam, 1)))
            viol = cv + np.maximum(track - cap, 0.0)
            for b in range(lam):
                (good if viol[b] <= 0 else bad).append((X[b], rms[b], track[b], c[b], t[b], viol[b]))
            if len(good) >= lam or sp.spent + lam * need > end:
                break
        good = good[:lam]
        tell = []
        for x, r, tr, cb, tb, _ in good:
            v = sp.risk(cb, tb, glass, k_search if small else None) if robust else r
            tell.append((x, v))
            scored.add(x, glass, r, tr, v)
            best = min(best, v)
        bad.sort(key=lambda b: b[5])
        for x, *_, vi in bad[:lam - len(good)]:
            tell.append((x, 1e6 + vi))
        opt.tell(tell)
        history.append(min(v for _, v in tell))
        if len(history) > patience and min(history[-patience:]) > min(history[:-patience]) * (1.0 - tol):
            break
    if small and scored.value:
        best = float(start[2])
        top = np.argsort(scored.value, kind="stable")[:recheck]
        X = np.array([scored.u[i] for i in top])
        rms, track, _, c, t = sp.nominal(X, np.tile(glass, (len(top), 1)))
        for b in range(len(top)):
            v = sp.risk(c[b], t[b], glass)
            full.add(X[b], glass, rms[b], track[b], v)
            best = min(best, v)
    return best


def starts_from(u, glass, value, track, cap, max_starts):
    """Designs to start from: the best one of every glass combination, best first."""
    idx = np.flatnonzero((np.asarray(track) <= cap) & np.isfinite(value))
    idx = idx[np.argsort(np.asarray(value)[idx], kind="stable")]
    seen, out = set(), []
    for i in idx:
        g = tuple(int(x) for x in glass[i])
        if g not in seen:
            seen.add(g)
            out.append((u[i], glass[i], value[i]))
            if len(out) == max_starts:
                break
    return out


def nominal_search(sp: Spender, pool: Pool, units, rng, max_starts=200, **kw):
    """Local searches on the nominal spot; returns the pool enlarged with what they found.

    The track limits share the units. Under each one the searches start from the best
    design of every glass combination, best first, until its units are spent.
    """
    stop = sp.spent + units
    for k, cap in enumerate(CAPS):
        end = sp.spent + (stop - sp.spent) / (len(CAPS) - k)
        found = Scored()
        for start in starts_from(pool.u, pool.glass, pool.rms, pool.track, cap, max_starts):
            if end - sp.spent < 100:
                break
            local_search(sp, pool, start, cap, end - sp.spent, rng.integers(1, 2**31 - 1), found, robust=False, **kw)
        if found.value:
            pool = Pool.concat([pool, Pool(np.array(found.u), np.array(found.glass), np.array(found.rms),
                                           np.array(found.track), np.full(len(found.rms), -1))])
    return pool


def strategy_N(pool: Pool):
    out = {}
    for cap in CAPS:
        i = shortlist(pool, cap, 1)
        out[cap] = None if len(i) == 0 else {
            "u": pool.u[i[0]].tolist(), "glass": pool.glass[i[0]].tolist(), "rms": float(pool.rms[i[0]]),
            "track": float(pool.track[i[0]]), "train": None}
    return out, 0.0


def select(sp: Spender, pool: Pool, units, scored: Scored, spacing, balanced):
    """Measure the risk of as many stored designs as the units pay for.

    The track limits take turns: each one adds the next design of its own shortlist that
    has not been measured yet.
    """
    total = int(units / sp.risk_cost + 1e-9)
    lists = [iter(shortlist(pool, cap, total, spacing, balanced)) for cap in CAPS]
    chosen, seen = [], set()
    while lists and len(chosen) < total:
        for it in list(lists):
            i = next((k for k in it if k not in seen), None)
            if i is None:
                lists.remove(it)
            elif len(chosen) < total:
                seen.add(i)
                chosen.append(i)
    score_pool(sp, pool, np.array(chosen, dtype=int), scored)
    return scored


def strategy_S(space, pool, draws, units, kind="p90", spacing=0.01, balanced=False):
    sp = Spender(space, draws, kind)
    scored = select(sp, pool, units, Scored(), spacing, balanced)
    return {cap: scored.best(cap) for cap in CAPS}, sp.spent, len(scored.value)


def strategy_R(space, pool, draws, units, seed, kind="p90", prelude=0.2, screen=0.2, spacing=0.01, balanced=False,
               max_starts=1, **kw):
    """Nominal search, selection by risk, then local searches on the risk itself.

    ``prelude`` and ``screen`` are the parts of the units spent on the first two steps. The
    rest is shared by the track limits, from the shortest to the longest; each one starts
    from the lowest risk seen so far under its limit. The third value returned holds the
    designs chosen before that last step.
    """
    rng = np.random.default_rng(seed)
    sp = Spender(space, draws, kind)
    pool = nominal_search(sp, pool, prelude * units, rng, **kw)
    scored = select(sp, pool, screen * units, Scored(), spacing, balanced)
    before = {cap: scored.best(cap) for cap in CAPS}
    for k, cap in enumerate(CAPS):
        end = sp.spent + (units - sp.spent) / (len(CAPS) - k)
        for start in starts_from(scored.u, scored.glass, scored.value, scored.track, cap, max_starts):
            if end - sp.spent < 12 * (1 + sp.risk_cost):
                break
            local_search(sp, pool, start, cap, end - sp.spent, rng.integers(1, 2**31 - 1), scored, robust=True, **kw)
    return {cap: scored.best(cap) for cap in CAPS}, sp.spent, before, len(scored.value)


def strategy_L(space, pool, draws, units, seed, kind="p90", prelude=0.2, screen=0.2, spacing=0.01, balanced=False,
               max_starts=1, **kw):
    """R without its last step: the units of the search on the risk go to the nominal search.

    It takes the same arguments as R (``prelude`` and ``max_starts`` have no effect).
    """
    sp = Spender(space, draws, kind)
    pool = nominal_search(sp, pool, (1.0 - screen) * units, np.random.default_rng(seed), **kw)
    scored = select(sp, pool, units - sp.spent, Scored(), spacing, balanced)
    return {cap: scored.best(cap) for cap in CAPS}, sp.spent, len(scored.value)
