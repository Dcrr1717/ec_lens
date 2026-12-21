# Pre-registration: fixed-budget benchmark on the Cooke triplet

Registered 2026-12-20, before any benchmark run, at commit `0b04483` (code of the
problem, the tracer and the optimiser drivers). Changes after this date are
listed at the end with their date and reason.

## Pilot (disclosed)
Two pilot runs used seeds 9001 and 9002, which are not used below. With a single
seed and 100 000 evaluations, COMO-CMA-ES reached a hypervolume of 0.42 and a
design of 8.0 um RMS at 54.1 mm track; NSGA-II (mixed and relaxed) stalled near
35 um and HV 0.16-0.17. These observations motivated H1 and H5. The objective
normalisation below was fixed after the pilot and is not changed afterwards.

## Problem
`eclens.lens.Triplet` with the default `Spec`: f = 50 mm, EPD = 10 mm (F/5),
half field 20 deg (fields 0, 14, 20 deg, equal weights), F, d, C lines, 48 pupil
rays per field and wavelength, last curvature solved for the focal length,
constraints as coded at the registration commit. Objectives: polychromatic RMS
spot radius at the best common focus (um) and total track (mm), both minimised.
Glass catalogue: the 24 Schott glasses in `data/glass/schott`.

## Design
- Algorithms (library defaults except as documented in `eclens/algorithms.py`):
  random search, NSGA-II (mixed), NSGA-II (relaxed glass), SMS-EMOA (mixed,
  steady state), COMO-CMA-ES (relaxed glass).
- 25 independent runs per algorithm; seed of run r of algorithm a:
  `SeedSequence([20261221, a, r])`.
- Budget: exactly 100 000 evaluations per run (the evaluator stops the run).
- Every evaluation is archived; performance at b evaluations uses all feasible
  designs evaluated up to b (anytime view).

## Metrics
- Primary: hypervolume of the feasible archive in the normalised space
  z1 = log10(RMS um) / 2, z2 = (track - 30) / 60, reference point (1, 1),
  at b = 100 000 (primary endpoint) and at b = 1 000, 5 000, 20 000 (secondary).
- Secondary: best RMS among feasible designs with track <= 60 mm, and whether a
  run finds a feasible design that dominates the reference triplet
  (11.41 um, 60.17 mm when evaluated by this code with N-SK16 / F2 / N-SK16).

## Hypotheses (stated before the runs)
- H1: at 100 000 evaluations COMO-CMA-ES has a higher HV than NSGA-II (mixed).
- H2: NSGA-II with the relaxed glass encoding and NSGA-II with mixed operators
  differ little at 100 000 evaluations (prediction: |A12 - 0.5| < 0.15).
- H3: every evolutionary method has a higher HV than random search at
  5 000, 20 000 and 100 000 evaluations.
- H4: SMS-EMOA has a higher HV than NSGA-II (mixed) at 100 000 evaluations.
- H5: COMO-CMA-ES finds a design that dominates the reference triplet in at least
  13 of 25 runs; NSGA-II (mixed) does so in fewer than 13.

## Analysis
- Two-sided Mann-Whitney U tests for all 10 pairs of algorithms at each budget;
  Holm correction over the 10 pairs within each budget; alpha = 0.05 after
  correction. Effect size: Vargha-Delaney A12.
- Every hypothesis is reported as supported or not supported, including the
  ones that fail. Medians and interquartile ranges are reported for all metrics.

## Changes after registration
- 2026-12-21, before any benchmark run: a sixth algorithm is added,
  COMO-CatCMA with Margin (`comocatcma`; Hamano et al., arXiv:2504.07884,
  package `cmaes` 0.13.1, MIT), which handles the glasses as native categorical
  variables inside the same Sofomore framework as COMO-CMA-ES. Reason: the
  literature check (2026-12-20) found it is the natural mixed-variable
  counterpart of the relaxed-glass COMO-CMA-ES. It was tried only with the pilot
  seeds 9001 and 9002 (20 000 evaluations: HV 0.18 and 0.19). Its seeds are
  `SeedSequence([20261221, 5, r])`; the seeds of the other five are unchanged.
  The pairwise tests and the Holm correction now cover 15 pairs per budget.
  - H6 (exploratory, no direction predicted): COMO-CatCMAwM and COMO-CMA-ES
    (relaxed glass) differ in HV at 100 000 evaluations (two-sided test).
- Erratum, added 2026-12-21, after the runs: the entry above is misdated. The sixth
  algorithm and this amendment were committed on 2026-12-20 at 13:19:41 (UTC-5, commit
  `67ec1db`), and the benchmark started after that, at 13:19:48. The entry's text is
  left as it was.
