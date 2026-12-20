# ec_lens — multi-objective evolutionary design of a Cooke triplet with glass choice

A learning project in progress (December 2026 – January 2027). I wrote a sequential
ray tracer for spherical lens systems, checked it ray by ray against an open-source
optics library, and used it to compare multi-objective evolutionary algorithms on a
small lens-design problem in which the **glass of each lens is a categorical
variable**. The comparison uses a **fixed budget of ray-traced designs**, and the
hypotheses and analysis were **written down and committed before any benchmark run**.

**Status.** Done: the tracer and its tests, and the fixed-budget benchmark below.
Not done yet: robust optimisation under manufacturing tolerances and temperature
(only the Monte Carlo error model exists, `src/eclens/robust.py`), sensitivity
analysis, transfer between problems and surrogate models. Nothing in this README
describes results of those parts.

Every number below is copied from files the scripts generate:
`results/summary.md`, `results/validation_optiland.txt` and `results/stop_clearance.md`.

## Main results (25 runs per method, 100 000 evaluations per run)

* **The ranking of the methods depends on the budget.** With 1 000 and 5 000
  evaluations, NSGA-II and SMS-EMOA reach a higher hypervolume than both COMO
  variants (for example, at 5 000 evaluations NSGA-II beats COMO-CMA-ES with
  A12 = 0.854, Holm-corrected p = 0.00014). At 20 000 and 100 000 evaluations, both
  COMO variants are ahead of NSGA-II and SMS-EMOA (at 100 000, COMO-CMA-ES beats
  NSGA-II with A12 = 0.920, p = 3·10⁻⁶). All 24 of these comparisons are significant
  after Holm correction. With 1 000 evaluations COMO-CatCMAwM is still below
  random search (A12 = 0.706 for random search, p = 0.013).
* **Of six pre-registered hypotheses, two were supported, three were not, and the
  exploratory one found no difference** (table below). The clearest miss: I expected
  the relaxed glass encoding to make no difference to NSGA-II, and it helps it at
  100 000 evaluations (A12 = 0.736, p = 0.013).
* **Best design found with total track ≤ 60 mm:** RMS spot radius 4.762 µm at 54.971 mm
  (N-LAK34 / F2 / N-LAK34, COMO-CMA-ES run 17). The reference Cooke triplet evaluated by
  the same code gives 11.414 µm at 60.167 mm. This is the best of 150 runs. For a typical
  run, the median best RMS with track ≤ 60 mm is 17.25 µm for COMO-CMA-ES and 13.51 µm
  for COMO-CatCMAwM.
* **The COMO runs are uneven.** At 100 000 evaluations the interquartile range of the
  hypervolume is 0.1992–0.3922 for COMO-CMA-ES and 0.2090–0.3689 for COMO-CatCMAwM.
  A feasible design that dominates the reference triplet was found in 10 of 25
  COMO-CMA-ES runs and 11 of 25 COMO-CatCMAwM runs, against 0 of 25 for NSGA-II (mixed).
* **A modelling limitation found after the runs** (see *Limitations*): in 81.9 % of
  the designs in the final non-dominated sets, a lens edge reaches past the plane of
  the aperture stop, which the model does not forbid. This is also true of the reference triplet.

![Hypervolume against evaluations](figures/fig1_hv_vs_evaluations.png)

## The problem

* **System:** three spherical singlets with the aperture stop between the second and
  third lens (Cooke triplet layout); focal length 50 mm, entrance pupil 10 mm (F/5),
  half field of view 20° (fields 0°, 14°, 20°, equal weights), F, d and C lines.
* **Variables:** 11 continuous (5 curvatures in [−0.08, 0.08] mm⁻¹; 3 centre
  thicknesses in [1, 8] mm; 2 air spaces in [0.5, 15] mm; the position of the stop
  inside the second air space) and 3 categorical (the glass of each lens, from 24
  Schott glasses). The last curvature is solved exactly so that the focal length is
  50 mm.
* **Objectives (both minimised):** polychromatic RMS spot radius at the best common
  image plane (µm), and total track from the first vertex to the image (mm).
* **Constraints:** no failed rays (miss, total internal reflection), edge thickness
  ≥ 1 mm, edge air clearance ≥ 0.5 mm, every surface defined over its semi-diameter,
  back focal distance ≥ 10 mm,
  |distortion| ≤ 3 %, |solved curvature| ≤ 0.08 mm⁻¹.
* **Hypervolume:** computed on log10(RMS)/2 and (track − 30)/60, reference point (1, 1),
  using every feasible design evaluated up to a given budget (anytime archive).

## Ray tracer and its validation

`src/eclens/trace.py` traces real rays through spheres (numerically stable
intersection, vector form of Snell's law), vectorised over batches of designs, with
paraxial ray aiming to the entrance pupil and 48 pupil rays per field and wavelength
on an equal-area grid. The best common focus has a closed form, because ray
intercepts are linear in the image-plane position.
Refractive indices use the Sellmeier coefficients and the Schott temperature model of
each glass, as published in the refractiveindex.info database.

Against [optiland](https://github.com/HarrisonKramer/optiland) 0.6.3 on the reference
triplet (`scripts/validate_optiland.py`):

| Check | Result |
|---|---|
| refractive indices (N-SK16, F2) | max difference 2.22·10⁻¹⁶ |
| effective focal length | 50.0213507194 mm in both |
| entrance pupil position | 11.5058014846 mm in both |
| image intercepts, 360 rays | max difference 3.91·10⁻¹⁴ mm |

The test suite (`tests/`) also checks paraxial limits, Snell's law, total internal
reflection, the plate focus shift, the closed-form focus against a numerical
minimum, symmetry, the budget accounting, seed reproducibility and the tolerance model.

## Methods compared

| Name | Glass handling | Implementation |
|---|---|---|
| Random search | uniform | own code |
| NSGA-II (mixed) | categorical | pymoo 0.6.2 (Blank and Deb, IEEE Access 8, 2020) |
| NSGA-II (relaxed glass) | (nd, Vd) map, snapped to the nearest catalogue glass | pymoo 0.6.2 |
| SMS-EMOA (mixed) | categorical | pymoo 0.6.2, steady state |
| COMO-CMA-ES (relaxed glass) | (nd, Vd) map, snapped | comocma 0.6.0 (Touré et al., GECCO 2019) |
| COMO-CatCMAwM | categorical, native | cmaes 0.13.1 (Hamano et al., arXiv:2504.07884) |

Library defaults are used throughout; no method was tuned. The relaxed encoding
represents a glass by its normalised (nd, Vd) coordinates and snaps it to the nearest
glass of the catalogue. Côté, Mannan, Thibault, Lalonde and Heide (CVPR 2023,
arXiv:2212.04441) use quantized continuous glass variables of this kind with
gradient-based optimisation, so it is not a new idea.

## Protocol and pre-registration

`prereg/2026-12-20_benchmark.md` was committed (`4195a41`) before any benchmark run.
It fixes the methods, seeds (`SeedSequence([20261221, method, run])`), budget,
metrics, hypotheses and tests. A sixth method (COMO-CatCMAwM) was added before
any benchmark run. That change is recorded, with its date and reason, in the same file
(commit `67ec1db`). Two pilot runs with other seeds are disclosed there.
Statistics: two-sided Mann–Whitney U tests on hypervolume, Holm correction over the
15 pairs at each budget, and the Vargha–Delaney A12 effect size (probability that a
run of the first method reaches a higher hypervolume than a run of the second).

### Hypervolume: median [Q1, Q3]

| Method | 1 000 | 5 000 | 20 000 | 100 000 |
|---|---|---|---|---|
| Random search | 0.0000 [0.0000, 0.0278] | 0.0404 [0.0257, 0.0466] | 0.0580 [0.0453, 0.0647] | 0.0761 [0.0742, 0.0859] |
| NSGA-II (mixed) | 0.0579 [0.0305, 0.0739] | 0.1117 [0.1055, 0.1237] | 0.1372 [0.1182, 0.1443] | 0.1505 [0.1312, 0.1732] |
| NSGA-II (relaxed glass) | 0.0581 [0.0447, 0.0801] | 0.1198 [0.1099, 0.1300] | 0.1386 [0.1272, 0.1461] | 0.1670 [0.1598, 0.2313] |
| SMS-EMOA (mixed) | 0.0677 [0.0487, 0.0934] | 0.1178 [0.1090, 0.1330] | 0.1302 [0.1209, 0.1538] | 0.1413 [0.1313, 0.1647] |
| COMO-CMA-ES (relaxed glass) | 0.0288 [0.0003, 0.0447] | 0.0921 [0.0864, 0.0975] | 0.1534 [0.1480, 0.1667] | 0.2742 [0.1992, 0.3922] |
| COMO-CatCMAwM | 0.0000 [0.0000, 0.0000] | 0.1016 [0.0958, 0.1116] | 0.1765 [0.1704, 0.2276] | 0.3149 [0.2090, 0.3689] |

### Pre-registered hypotheses

| | Prediction | Outcome |
|---|---|---|
| H1 | COMO-CMA-ES > NSGA-II (mixed) at 100 000 | supported: A12 = 0.920, p = 3·10⁻⁶ |
| H2 | relaxed and mixed NSGA-II equivalent (abs(A12 − 0.5) < 0.15) at 100 000 | not supported: A12 = 0.736, p = 0.013 |
| H3 | every evolutionary method > random search at 5 000, 20 000, 100 000 | supported: all 15 comparisons significant |
| H4 | SMS-EMOA > NSGA-II (mixed) at 100 000 | not supported: A12 = 0.432, p = 0.83 |
| H5 | COMO-CMA-ES dominates the reference in ≥ 13 of 25 runs, NSGA-II in < 13 | not supported: 10 of 25 and 0 of 25 |
| H6 | (exploratory) COMO-CatCMAwM and COMO-CMA-ES differ at 100 000 | no difference found: A12 = 0.542, p = 0.83 |

All p-values are Holm-corrected. The full pairwise tables at every budget are in
`results/summary.md`.

![Median attainment surfaces](figures/fig2_median_attainment.png)

![Reference triplet and best design](figures/fig3_layouts.png)

Spot diagrams of the same two designs: `figures/fig4_spot_diagrams.png`.

## Reproducing the results

```
uv venv --python 3.12 && uv pip install -e ".[test]"
python -m pytest                          # 29 tests
python scripts/validate_optiland.py       # comparison with optiland
python scripts/run_benchmark.py           # 6 methods x 25 runs x 100 000 evaluations
python scripts/make_tables.py             # results/summary.md
python scripts/make_figures.py            # figures/
python scripts/check_stop_clearance.py    # results/stop_clearance.md
```

The reported benchmark took 65.3 minutes with 8 processes on a desktop CPU; versions
and timing are in `results/benchmark_environment.json`. `tests/test_algorithms.py`
checks that the same seed gives the same archive. `scripts/run_benchmark.py --quick`
is a smoke test.

## Repository layout

```
src/eclens/glass.py       Schott glasses: Sellmeier, temperature model, air index
src/eclens/trace.py       paraxial and real ray tracing, pupil sampling
src/eclens/lens.py        design space, merit function, constraints
src/eclens/objspace.py    objective normalisation, hypervolume
src/eclens/problems.py    exact evaluation budget, archive, mixed and relaxed encodings
src/eclens/algorithms.py  drivers for the six methods
src/eclens/robust.py      tolerance and temperature Monte Carlo (not used in results yet)
data/glass/schott/        24 glass files from refractiveindex.info (CC0), unmodified
prereg/                   pre-registration
scripts/                  experiments, tables, figures, checks
results/                  results (compressed JSON) and generated summaries
figures/                  PNG and PDF figures
tests/                    tests
```

## Limitations

* **The aperture stop is a thin plane with no mechanical clearance constraint.** In
  the reference triplet the edge of the negative lens reaches 0.446 mm past the stop
  plane; in the best design with track ≤ 60 mm, 0.405 mm. Of the 116 509 designs in
  the final non-dominated sets of the 150 runs, 81.9 % cross the plane (median
  0.962 mm among those, maximum 2.275 mm).
  The search space therefore contains designs that a lens mount could not hold.
  I have not yet measured how much the results change when this is forbidden.
* One problem, one size: a triplet with spherical surfaces and 24 glasses. The
  ranking of the methods may not carry over to other lenses or larger catalogues.
* Geometric RMS spot only: no diffraction, MTF, vignetting or relative illumination.
  Polychromatic merit with three wavelengths and three fields.
* The simulator is cheap: a run of 100 000 designs takes a median of 43.3 s
  (COMO-CatCMAwM) to 430.4 s (SMS-EMOA), algorithm overhead included, with 8 runs in
  parallel on one desktop CPU. With an
  expensive simulator, only the low-budget part of the comparison would be relevant.
* Library defaults for every method; no tuning, so this compares default configurations.
* The hypervolume uses a normalisation fixed after the pilot runs (disclosed in the
  pre-registration).

## Related work

* Kononova, Shir, Tukker, Frisco, Zeng and Bäck, arXiv:2105.10541 (2021): Niching
  CMA-ES on a six-dimensional Cooke triplet problem.
* Antonov, Tukker, Botari, Bäck, Kononova and van Stein, *Quality–diversity-driven
  robust evolutionary optimization of optical designs*, Optical Engineering 64(7)
  075106 (2025).
* Antonov, Tukker, Botari, Bäck, Kononova and van Stein, *Lens-descriptor guided
  evolutionary algorithm for optimization of complex optical systems with glass
  choice*, arXiv:2601.22075 (2026).
* Côté, Mannan, Thibault, Lalonde and Heide, *The Differentiable Lens: Compound Lens
  Search over Glass Surfaces and Materials for Object Detection*, CVPR 2023,
  arXiv:2212.04441 (continuous glass variables quantized to a catalogue).
* Hamano, Nomura, Saito, Uchida and Shirakawa, *CatCMA with Margin for Single- and
  Multi-Objective Mixed-Variable Black-Box Optimization*, arXiv:2504.07884.

## Data

The glass data are 24 files from the
[refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database)
(CC0), commit `e6d15e364f70de1cad8a96a20f75689f2fba8b21`, copied unchanged with their
checksums (`data/glass/schott/SOURCE.md`, `SHA256SUMS`). The 24 glasses were chosen
before any run.

## Authorship and use of AI

Written by César Daniel Reinoso Reinoso between December 2026 and January 2027, as a
learning project in evolutionary computation and optical design. The code was developed
with the help of an AI coding assistant (Claude Code). All experiments were run
locally; every number in this README is copied from the output of the scripts above.

## License

MIT (see `LICENSE`).
