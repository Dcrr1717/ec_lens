"""Seeds, storage and tasks shared by the pilot and the main run of the robustness study."""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np

from .algorithms import run_comocatcma
from .problems import LensEvaluator
from .robust import draw
from .strategies import K_TRAIN, RESTART, Pool
from .variants import VARIANTS

FIELDS = ("u", "glass", "rms", "track", "source")


def seed_of(base, rep, stream, k=0):
    """Independent 32-bit seed for every use of random numbers (stream names the use)."""
    return int(np.random.SeedSequence([base, rep, stream, k]).generate_state(1)[0])


def train_draws(space, base, rep):
    """The samples a replicate uses while optimising: the same for all its strategies."""
    return draw(np.random.default_rng([base, rep, 1]), K_TRAIN, space)


def nominal_run(folder, base, rep, j, budget=RESTART, variant="robust"):
    """One COMO-CatCMAwM run on (nominal RMS, track); stores its best feasible designs."""
    f = Path(folder) / f"nominal_r{rep:02d}_{j}.npz"
    if f.exists():
        return rep, j, 0.0
    t0 = time.perf_counter()
    space = VARIANTS[variant].space()
    ev = LensEvaluator(space, budget=budget)
    run_comocatcma(ev, seed=seed_of(base, rep, 0, j))
    if ev.archive.n != budget:
        raise RuntimeError(f"{ev.archive.n} evaluations instead of {budget}")
    p = Pool.from_archive(space, ev.archive, j)
    tmp = f.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, **{k: getattr(p, k) for k in FIELDS})
    tmp.replace(f)
    return rep, j, time.perf_counter() - t0


def load_pool(folder, rep, n_runs):
    """Stored designs of the first n_runs nominal runs of a replicate."""
    parts = []
    for j in range(n_runs):
        with np.load(Path(folder) / f"nominal_r{rep:02d}_{j}.npz") as z:
            parts.append(Pool(*(z[k] for k in FIELDS)))
    return Pool.concat(parts)
