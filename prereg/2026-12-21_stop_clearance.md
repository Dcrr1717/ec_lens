# Pre-registration: the benchmark repeated with a stop-clearance constraint

Registered 2026-12-21, before any run of this variant. Changes after this date are
listed at the end with their date and reason.

## Why
After the first benchmark (`2026-12-20_benchmark.md`, results in `results/`) I found
that nothing in the model keeps a lens edge from crossing the plane of the aperture
stop. 81.9 % of the designs in the final non-dominated sets do so, and so does the
reference triplet (`results/stop_clearance.md`). This run asks whether the
conclusions of the first benchmark survive when those designs are infeasible.

## What is known before the runs (disclosed)
- All results of the first benchmark, in `results/summary.md`.
- The methods use the gap unequally. In a random sample of up to 1 500 final
  non-dominated designs per method, the share that already keeps the clearance is:
  random search 0.728, NSGA-II (mixed) 0.400, NSGA-II (relaxed) 0.299, SMS-EMOA 0.219,
  COMO-CatCMAwM 0.191, COMO-CMA-ES 0.111. The methods that won at 100 000 evaluations
  are the ones that relied on it most, so the ranking could change.
- No optimiser has been run on this variant at the time of registration. A smoke test
  (2 runs x 3 000 evaluations, base seed 9003, not used below) follows this commit and
  only checks that the script works.

## Problem
As in the first benchmark, plus two constraints (`Spec.stop_clear_min = 0.0`): at the
mechanical semi-diameter of every lens, the surface facing the stop must not cross the
stop plane (clearance >= 0 mm), before and after the stop. The stop is still a thin
plane. The value 0 is the weakest version of the constraint: a real diaphragm has a
thickness and would need more.

Reference triplet: the same lenses (N-SK16 / F2 / N-SK16) with the stop moved back to
the first multiple of 0.005 of the second air space that satisfies the constraint
(fraction 0.105): 11.343 um RMS, 60.167 mm track. The original, with the stop at the
vertex of the negative lens, is infeasible here (clearance -0.446 mm).

## Design
Same six methods and settings, 25 runs per method, 100 000 evaluations per run, same
hypervolume normalisation and reference point. New, independent seeds:
`SeedSequence([20261222, a, r])`.

## Hypotheses (stated before the runs)
"GA methods" are NSGA-II (mixed), NSGA-II (relaxed glass) and SMS-EMOA (mixed);
"COMO methods" are COMO-CMA-ES (relaxed glass) and COMO-CatCMAwM.
- C1: at 1 000 and 5 000 evaluations, each GA method has a higher HV than each COMO
  method (12 comparisons).
- C2: at 20 000 and 100 000 evaluations, each COMO method has a higher HV than each
  GA method (12 comparisons).
- C3: NSGA-II with the relaxed glass encoding has a higher HV than NSGA-II (mixed) at
  100 000 evaluations (this was the unexpected result of the first benchmark).
- C4: SMS-EMOA and NSGA-II (mixed) differ little at 100 000 evaluations
  (|A12 - 0.5| < 0.15).
- C5: the constraint costs hypervolume: both COMO methods have a lower HV at 100 000
  evaluations than in the first benchmark.
- C6 (exploratory, no direction): COMO-CatCMAwM and COMO-CMA-ES differ at 100 000.

## Analysis
- Within this benchmark: two-sided Mann-Whitney U tests on HV for the 15 pairs at each
  budget, Holm correction over the 15 pairs per budget, alpha = 0.05, effect size A12.
- C1 and C2 count as supported only if all 12 comparisons have the predicted direction
  and are significant. Otherwise they are reported as not supported, with the number
  that hold.
- C5: two-sided Mann-Whitney U tests between the two benchmarks for the six methods at
  100 000 evaluations, Holm correction over the six.
- Descriptive, without a prediction: best RMS with track <= 60 mm and the number of runs
  that dominate the reference triplet of this variant.
- `scripts/compare_variants.py`, committed together with this file, computes all of it.

## How the outcome will be reported
Whatever the outcome, the results of this variant become the main results of the README,
because its designs respect the stop. The first benchmark stays in the repository and is
reported next to them.

## Changes after registration
(none yet)
