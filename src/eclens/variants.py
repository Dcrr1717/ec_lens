"""The two versions of the triplet problem used in the benchmarks, and their reference designs.

``free_stop``   the first benchmark (prereg/2026-12-20_benchmark.md): the stop is a thin
                plane and nothing keeps the lens edges from crossing it.
``clear_stop``  the second benchmark (prereg/2026-12-21_stop_clearance.md): no lens edge
                may cross the stop plane (clearance >= 0).

The reference is the N-SK16 / F2 / N-SK16 Cooke triplet. Its stop lies at the back
vertex of the negative lens, whose edge crosses the stop plane, so it is infeasible in
``clear_stop``. There the same lenses are used with the stop moved back by the first
multiple of 0.005 of the second air space that clears the edge (fraction 0.105).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .lens import Spec, Triplet

_R = (22.01359, -435.76044, -22.21328, 20.29192, 79.68360)
_T = (3.25896, 0.99997, 2.95208, 6.00755, 4.75041)
REFERENCE_GLASSES = ("N-SK16", "F2", "N-SK16")


@dataclass(frozen=True)
class Variant:
    name: str
    spec: Spec
    base_seed: int
    ref_stop_frac: float
    results: str                      # folder below the repository root
    raw: str                          # folder of the full archives (not versioned)

    def space(self):
        return Triplet(self.spec)

    def reference(self, space):
        """(xc, glass) of the reference triplet of this variant."""
        xc = np.array([[1.0 / r for r in _R] + list(_T) + [self.ref_stop_frac]])
        glass = np.array([[space.catalog.index(g) for g in REFERENCE_GLASSES]])
        return xc, glass


VARIANTS = {
    "free_stop": Variant("free_stop", Spec(), 20261221, 0.0, "results", "results_raw/archives"),
    "clear_stop": Variant("clear_stop", Spec(stop_clear_min=0.0), 20261222, 0.105, "results/clear_stop",
                          "results_raw/archives_clear_stop"),
}
