"""The same question with larger manufacturing errors: S, L and R at several error levels.

At level k all the manufacturing limits of ``robust.ToleranceModel`` are multiplied by k and
every strategy works for that level. Every built lens is refocused and its image plane is
turned (``fast.rms_kernel`` with ``image_tilt``).

The nominal runs and the local search on the nominal spot do not see the errors. Their
results are therefore the same at every level: they are computed once per replicate and
stored, and their full cost is charged to every strategy that uses them.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .robust import MonteCarlo, ToleranceModel, risk
from .robust_runs import FIELDS, load_pool, seed_of, train_draws
from .strategies import CAPS, Pool, Scored, Spender, local_search, nominal_search, select, starts_from
from .variants import VARIANTS

LEVELS = (1.0, 2.0, 4.0)
SCALE = 0.1                                # first step of the local searches (pilot of the first study)


def spender(space, draws, level):
    return Spender(space, draws, "p90", ToleranceModel().scaled(level), image_tilt=True)


def searched_pool(folder, variant, base, rep, runs, units):
    """Pool of a replicate after ``units`` of local search on the nominal spot (stored).

    Returns the pool and the units really spent."""
    if units <= 0:
        return load_pool(folder, rep, runs), 0.0
    f = Path(folder) / f"searched_r{rep:02d}_{runs}_{units:.0f}.npz"
    if not f.exists():
        space = VARIANTS[variant].space()
        sp = Spender(space)
        p = nominal_search(sp, load_pool(folder, rep, runs), units, np.random.default_rng(seed_of(base, rep, 2)),
                           scale=SCALE)
        tmp = f.with_name(f.stem + ".tmp.npz")
        np.savez_compressed(tmp, spent=sp.spent, **{k: getattr(p, k) for k in FIELDS})
        tmp.replace(f)
    with np.load(f) as z:
        return Pool(*(z[k] for k in FIELDS)), float(z["spent"])


def solve(folder, variant, base, rep, level, total, restart, runs, search, screen, spacing, k_search=None):
    """One strategy at one level: nominal runs, local search on the nominal spot, selection by P90
    and, with the units that are left, local search on the P90.

    ``search`` and ``screen`` are parts of the units left after the nominal runs. S has search = 0
    and screen = 1; L has search + screen = 1; R leaves something for the last step.
    Returns the result and every design whose P90 was measured.
    """
    space = VARIANTS[variant].space()
    units = total - runs * restart
    pool, used = searched_pool(folder, variant, base, rep, runs, search * units)
    sp = spender(space, train_draws(space, base, rep), level)
    last = max(0.0, 1.0 - search - screen) if search + screen < 1.0 - 1e-9 else 0.0
    left = units - used
    scored = select(sp, pool, left if last == 0 else screen * units, Scored(), spacing, False)
    n_select = len(scored.value)
    before = {cap: scored.best(cap) for cap in CAPS}
    if last > 0:
        rng = np.random.default_rng(seed_of(base, rep, 3))
        for k, cap in enumerate(CAPS):
            end = sp.spent + (left - sp.spent) / (len(CAPS) - k)
            for start in starts_from(scored.u, scored.glass, scored.value, scored.track, cap, 1):
                if end - sp.spent >= 12 * (1 + sp.risk_cost):
                    local_search(sp, pool, start, cap, end - sp.spent, rng.integers(1, 2**31 - 1), scored,
                                 robust=True, scale=SCALE, k_search=k_search)
    out = {f"{cap:g}": scored.best(cap) for cap in CAPS}
    return ({"rep": rep, "level": level, "units": runs * restart + used + sp.spent, "selected": n_select,
             "measured": len(scored.value), "designs": out,
             "before": {f"{cap:g}": before[cap] for cap in CAPS} if last > 0 else None}, scored)


def front(rms, value):
    """Rows not beaten in both the nominal spot and the P90, in order of the nominal spot."""
    rms, value = np.asarray(rms), np.asarray(value)
    i = np.lexsort((value, rms))
    if len(i) == 0:
        return i
    return i[np.concatenate([[True], value[i][1:] < np.minimum.accumulate(value[i])[:-1]])]


def score(space, design, draws, level, image_tilt=True, last_lens=False, chunk=500):
    """Risk of one delivered design on unseen samples."""
    xc, g = space.from_unit(np.array(design["u"])[None]), np.array(design["glass"])[None]
    _, (c, t, _) = space.evaluate(xc, g)
    eg = space.element_glass(g)[0]
    K = len(draws["temp"])
    s = []
    for i in range(0, K, chunk):
        mc = MonteCarlo(space, {k: v[i:i + chunk] for k, v in draws.items()}, ToleranceModel().scaled(level), image_tilt)
        s.append((mc.system_last_lens if last_lens else mc.system)(c[0], t[0], eg))
    s = np.concatenate(s)
    return {"p90": float(risk(s, "p90")), "mean": float(risk(s, "mean")), "cvar90": float(risk(s, "cvar90")),
            "failed": int((~np.isfinite(s)).sum())}
