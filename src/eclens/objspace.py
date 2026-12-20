"""Normalised objective space and the exact two-dimensional hypervolume.

Hypervolume is computed on z1 = (log10 RMS[um] - a1) / (b1 - a1) and
z2 = (track[mm] - a2) / (b2 - a2) with reference point (1, 1). The bounds were
fixed from a pilot run with seeds that are not used in the benchmark (see
README) and are not changed afterwards. Points outside the reference box do not
contribute. Log scale for the spot size because designs differ by orders of
magnitude in RMS; dominance is unaffected by the monotone transform.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class ObjectiveSpace:
    log_rms_lo: float = 0.0      # 1 um
    log_rms_hi: float = 2.0      # 100 um
    track_lo: float = 30.0       # mm
    track_hi: float = 90.0       # mm
    ref: tuple = (1.0, 1.0)

    def normalise(self, F):
        F = np.atleast_2d(np.asarray(F, dtype=float))
        with np.errstate(divide="ignore", invalid="ignore"):
            z1 = (np.log10(np.maximum(F[:, 0], 1e-12)) - self.log_rms_lo) / (self.log_rms_hi - self.log_rms_lo)
        z2 = (F[:, 1] - self.track_lo) / (self.track_hi - self.track_lo)
        return np.stack([z1, z2], axis=1)

    def penalised(self, F, cv):
        """Normalised objectives; infeasible points are pushed behind the
        reference point by 1 + their total constraint violation."""
        Z = self.normalise(F)
        bad = (np.asarray(cv) > 0) | ~np.isfinite(Z).all(axis=1)
        pen = np.asarray(self.ref) + 1.0 + np.minimum(np.nan_to_num(np.asarray(cv), nan=1e6), 1e6)[:, None]
        return np.where(bad[:, None], pen, Z)

    def hypervolume(self, F):
        """Exact HV of a set of raw objective vectors (feasible points only)."""
        if len(F) == 0:
            return 0.0
        return hv2d(self.normalise(F), self.ref)


def nondominated(Z):
    """Indices of the non-dominated rows of Z (minimisation, 2 objectives)."""
    Z = np.asarray(Z, dtype=float)
    if len(Z) == 0:
        return np.zeros(0, dtype=int)
    order = np.lexsort((Z[:, 1], Z[:, 0]))
    keep = []
    best2 = np.inf
    for i in order:
        if Z[i, 1] < best2:
            keep.append(i)
            best2 = Z[i, 1]
    return np.array(keep, dtype=int)


def hv2d(Z, ref):
    """Exact hypervolume of 2-D points Z (minimisation) w.r.t. ``ref``."""
    Z = np.asarray(Z, dtype=float)
    Z = Z[np.all(Z < np.asarray(ref), axis=1)]
    if len(Z) == 0:
        return 0.0
    nd = Z[nondominated(Z)]           # sorted by z1 ascending, z2 descending
    z1 = nd[:, 0]
    z2 = nd[:, 1]
    widths = np.diff(np.append(z1, ref[0]))
    return float(np.sum(widths * (ref[1] - z2)))


def hv_trajectory(F, cv, objspace, checkpoints):
    """HV of the feasible archive after each checkpoint (number of evaluations)."""
    F = np.asarray(F)
    feas = np.asarray(cv) <= 0
    Z = objspace.normalise(F)
    ref = np.asarray(objspace.ref)
    inside = feas & np.all(Z < ref, axis=1) & np.isfinite(Z).all(axis=1)
    out = []
    for k in checkpoints:
        sel = inside[:k]
        out.append(hv2d(Z[:k][sel], objspace.ref) if sel.any() else 0.0)
    return np.array(out)
