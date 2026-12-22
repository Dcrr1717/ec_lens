"""The versions of the triplet problem used in the experiments, and their reference designs.

``free_stop``   the first benchmark (prereg/2026-12-20_benchmark.md): the stop is a thin
                plane and nothing keeps the lens edges from crossing it.
``clear_stop``  the second benchmark (prereg/2026-12-21_stop_clearance.md): no lens edge
                may cross the stop plane (clearance >= 0).
``robust``      the robustness study: every lens edge stays 0.2 mm or more from the stop
                plane, so that the assembly errors cannot make the parts touch.
``levels``      the study of the size of the errors (prereg/2026-12-22_error_levels.md): the same
                with 0.3 mm, because its largest air-space error is 0.2 mm.

The reference is the N-SK16 / F2 / N-SK16 Cooke triplet. Its stop lies at the back
vertex of the negative lens, whose edge crosses the stop plane, so it is infeasible in
``clear_stop``. There the same lenses are used with the stop moved back by the first
multiple of 0.005 of the second air space that clears the edge (fraction 0.105), and in
``robust`` by the first one that leaves 0.2 mm (fraction 0.15); in ``levels``, 0.3 mm (0.17).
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
    "robust": Variant("robust", Spec(stop_clear_min=0.2), 20261223, 0.15, "results/robust", "results_raw/robust"),
    "levels": Variant("levels", Spec(stop_clear_min=0.3), 20261224, 0.17, "results/levels", "results_raw/levels"),
}
