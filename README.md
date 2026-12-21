# ec_lens — multi-objective evolutionary design of a Cooke triplet with glass choice

A learning project in progress (December 2026 – January 2027). I wrote a sequential
ray tracer for spherical lens systems, checked it ray by ray against an open-source
optics library, and used it to compare multi-objective evolutionary algorithms on a
small lens-design problem in which the **glass of each lens is a categorical
variable**. The comparison uses a **fixed budget of ray-traced designs**, and the
hypotheses and analysis were **written down and committed before any benchmark run**.
The benchmark was then repeated, with a second pre-registration, because the first
one allowed lens edges to cross the aperture stop.

**Status.** Done: the tracer and its tests, and the two fixed-budget benchmarks below.
Not done yet: robust optimisation under manufacturing tolerances and temperature
(only the Monte Carlo error model exists, `src/eclens/robust.py`), sensitivity
analysis, transfer between problems and surrogate models. Nothing in this README
describes results of those parts.

Every number below is copied from files the scripts generate:
`results/clear_stop/summary.md` and `verification.txt` (second benchmark, the main one),
`results/summary.md` (first benchmark), `results/validation_optiland.txt` and
`results/stop_clearance.md`.

## Main results (25 runs per method, 100 000 evaluations per run)

These are the results of the second benchmark, in which no lens edge may cross the
plane of the aperture stop.

* **The ranking of the methods depends on the budget.** With 1 000 and 5 000
  evaluations, both NSGA-II variants and SMS-EMOA reach a higher hypervolume than both
  COMO variants (for example, at 5 000 evaluations NSGA-II (mixed) beats COMO-CMA-ES
  with A12 = 0.862, Holm-corrected p = 8·10⁻⁵). At 20 000 and 100 000 evaluations the
  order is reversed (at 100 000, COMO-CMA-ES beats NSGA-II (mixed) with A12 = 0.970,
  p = 1.2·10⁻⁷). I had predicted this from the first benchmark, and all 24 comparisons are
  significant after Holm correction in both benchmarks.
* **I expected the new constraint to cost the COMO methods hypervolume, and that was
  not detected.** Neither changes significantly between the two benchmarks (A12 = 0.450
  and 0.558, both p = 1). The runs vary a lot, so a cost cannot be excluded either.
* **One result of the first benchmark was not confirmed.** The advantage of the relaxed
  glass encoding in NSGA-II at 100 000 evaluations has the same direction but is no
  longer significant (A12 = 0.696, p = 0.054; it was 0.736, p = 0.013).
* **Best design found with total track ≤ 60 mm:** RMS spot radius 5.935 µm at 54.792 mm
  (N-SK16 / N-SF5 / N-LASF44, COMO-CatCMAwM run 7). The reference Cooke triplet
  evaluated by the same code gives 11.343 µm at 60.167 mm. This is the best of 150 runs.
  For a typical run, the median best RMS with track ≤ 60 mm is 13.29 µm for COMO-CMA-ES
  and 10.47 µm for COMO-CatCMAwM.
* **The COMO runs are uneven.** At 100 000 evaluations the interquartile range of the
  hypervolume is 0.1936–0.3503 for COMO-CMA-ES and 0.2828–0.3773 for COMO-CatCMAwM.
  A feasible design that dominates the reference triplet was found in 11 of 25
  COMO-CMA-ES runs and 13 of 25 COMO-CatCMAwM runs, against 0 of 25 for each of the
  other four methods.

![Hypervolume against evaluations](figures/clear_stop/fig1_hv_vs_evaluations.png)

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
  |distortion| ≤ 3 %, |solved curvature| ≤ 0.08 mm⁻¹. In the second benchmark, also: the
  edge of every lens, at its mechanical semi-diameter, stays on its own side of the stop
  plane (clearance ≥ 0).
* **Reference design:** the N-SK16 / F2 / N-SK16 triplet used for the validation below,
  with the last curvature solved for 50 mm. Its stop lies at the back vertex of the
  negative lens, whose edge crosses the stop plane by 0.446 mm. In the second benchmark
  the same lenses are used with the stop moved back until the edge clears it.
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
minimum, symmetry, the stop clearance, the budget accounting, seed reproducibility and
the tolerance model.

`scripts/verify_clear_stop.py` rebuilds the best design of the second benchmark in
optiland and gets the same RMS spot, track and stop clearance to the 8 decimals printed.
It also evaluates the 114 700 final non-dominated designs again (all feasible) and
recomputes the hypervolume of the 150 runs with pymoo (largest difference
1.22·10⁻¹⁵).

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

Two pre-registrations, each committed before any run of its benchmark:

* `prereg/2026-12-20_benchmark.md` (commit `4195a41`), first benchmark: methods, seeds,
  budget, metrics, hypotheses H1–H6 and tests. A sixth method (COMO-CatCMAwM) was added
  before any benchmark run; the change is recorded in the same file (commit `67ec1db`).
  Two pilot runs with other seeds are disclosed there.
* `prereg/2026-12-21_stop_clearance.md` (commit `7573264`), second benchmark: the same
  methods, settings, budget and metrics, one more constraint, new seeds and hypotheses
  C1–C6. They were written knowing the results of the first benchmark. The file also
  states, before the runs, that this benchmark would become the main result whatever
  its outcome.

Statistics: two-sided Mann–Whitney U tests on hypervolume, Holm correction over the
15 pairs at each budget, and the Vargha–Delaney A12 effect size (probability that a
run of the first method reaches a higher hypervolume than a run of the second).

### Second benchmark (stop clearance required)

Hypervolume, median [Q1, Q3]:

| Method | 1 000 | 5 000 | 20 000 | 100 000 |
|---|---|---|---|---|
| Random search | 0.0142 [0.0000, 0.0309] | 0.0305 [0.0123, 0.0494] | 0.0556 [0.0336, 0.0644] | 0.0775 [0.0721, 0.0841] |
| NSGA-II (mixed) | 0.0563 [0.0377, 0.0703] | 0.1092 [0.1040, 0.1147] | 0.1262 [0.1159, 0.1313] | 0.1467 [0.1343, 0.1629] |
| NSGA-II (relaxed glass) | 0.0598 [0.0381, 0.0831] | 0.1168 [0.1094, 0.1286] | 0.1328 [0.1224, 0.1393] | 0.1580 [0.1483, 0.2229] |
| SMS-EMOA (mixed) | 0.0617 [0.0174, 0.0765] | 0.1080 [0.1002, 0.1187] | 0.1217 [0.1172, 0.1347] | 0.1357 [0.1251, 0.1505] |
| COMO-CMA-ES (relaxed glass) | 0.0049 [0.0000, 0.0230] | 0.0819 [0.0614, 0.0952] | 0.1606 [0.1482, 0.1882] | 0.3214 [0.1936, 0.3503] |
| COMO-CatCMAwM | 0.0000 [0.0000, 0.0000] | 0.0983 [0.0911, 0.1019] | 0.2255 [0.1749, 0.2582] | 0.3352 [0.2828, 0.3773] |

"GA" below means both NSGA-II variants and SMS-EMOA; "COMO" means COMO-CMA-ES and
COMO-CatCMAwM.

| | Prediction | Outcome |
|---|---|---|
| C1 | each GA method > each COMO method at 1 000 and 5 000 | supported: 12 of 12 comparisons significant |
| C2 | each COMO method > each GA method at 20 000 and 100 000 | supported: 12 of 12 comparisons significant |
| C3 | NSGA-II relaxed > mixed at 100 000 | not supported: A12 = 0.696, p = 0.054 |
| C4 | SMS-EMOA and NSGA-II (mixed) differ little at 100 000 (abs(A12 − 0.5) < 0.15) | supported: A12 = 0.426, p = 0.37 |
| C5 | both COMO methods lose hypervolume against the first benchmark at 100 000 | not supported: A12 = 0.450 and 0.558, both p = 1 |
| C6 | (exploratory) COMO-CatCMAwM and COMO-CMA-ES differ at 100 000 | no difference found: A12 = 0.637, p = 0.2 |

All p-values are Holm-corrected. The full pairwise tables at every budget are in
`results/clear_stop/summary.md`. Outside the registered hypotheses: with 1 000
evaluations COMO-CatCMAwM is below random search (A12 = 0.763 for random search,
p = 0.0013), as in the first benchmark (0.706, p = 0.013).

![Median attainment surfaces](figures/clear_stop/fig2_median_attainment.png)

![Reference triplet and best design](figures/clear_stop/fig3_layouts.png)

Spot diagrams of the same two designs: `figures/clear_stop/fig4_spot_diagrams.png`.

### First benchmark (no stop clearance)

In 81.9 % of the 116 509 designs in the final non-dominated sets of this benchmark, a
lens edge reaches past the stop plane (median 0.962 mm among those, maximum 2.275 mm;
`results/stop_clearance.md`). I noticed it after the runs, and it is the reason for the
second benchmark. The best design with track ≤ 60 mm (4.762 µm at 54.971 mm,
N-LAK34 / F2 / N-LAK34, COMO-CMA-ES run 17) crosses it by 0.405 mm.

Hypervolume, median [Q1, Q3]:

| Method | 1 000 | 5 000 | 20 000 | 100 000 |
|---|---|---|---|---|
| Random search | 0.0000 [0.0000, 0.0278] | 0.0404 [0.0257, 0.0466] | 0.0580 [0.0453, 0.0647] | 0.0761 [0.0742, 0.0859] |
| NSGA-II (mixed) | 0.0579 [0.0305, 0.0739] | 0.1117 [0.1055, 0.1237] | 0.1372 [0.1182, 0.1443] | 0.1505 [0.1312, 0.1732] |
| NSGA-II (relaxed glass) | 0.0581 [0.0447, 0.0801] | 0.1198 [0.1099, 0.1300] | 0.1386 [0.1272, 0.1461] | 0.1670 [0.1598, 0.2313] |
| SMS-EMOA (mixed) | 0.0677 [0.0487, 0.0934] | 0.1178 [0.1090, 0.1330] | 0.1302 [0.1209, 0.1538] | 0.1413 [0.1313, 0.1647] |
| COMO-CMA-ES (relaxed glass) | 0.0288 [0.0003, 0.0447] | 0.0921 [0.0864, 0.0975] | 0.1534 [0.1480, 0.1667] | 0.2742 [0.1992, 0.3922] |
| COMO-CatCMAwM | 0.0000 [0.0000, 0.0000] | 0.1016 [0.0958, 0.1116] | 0.1765 [0.1704, 0.2276] | 0.3149 [0.2090, 0.3689] |

| | Prediction | Outcome |
|---|---|---|
| H1 | COMO-CMA-ES > NSGA-II (mixed) at 100 000 | supported: A12 = 0.920, p = 3·10⁻⁶ |
| H2 | relaxed and mixed NSGA-II equivalent (abs(A12 − 0.5) < 0.15) at 100 000 | not supported: A12 = 0.736, p = 0.013 |
| H3 | every evolutionary method > random search at 5 000, 20 000, 100 000 | supported: all 15 comparisons significant |
| H4 | SMS-EMOA > NSGA-II (mixed) at 100 000 | not supported: A12 = 0.432, p = 0.83 |
| H5 | COMO-CMA-ES dominates the reference in ≥ 13 of 25 runs, NSGA-II in < 13 | not supported: 10 of 25 and 0 of 25 |
| H6 | (exploratory) COMO-CatCMAwM and COMO-CMA-ES differ at 100 000 | no difference found: A12 = 0.542, p = 0.83 |

Full tables: `results/summary.md`; figures: `figures/`.

At 100 000 evaluations, no method differs significantly between the two benchmarks
(six comparisons, all p = 1 after Holm correction).

## Reproducing the results

```
uv venv --python 3.12 && uv pip install -e ".[test]"
python -m pytest                                          # 33 tests
python scripts/validate_optiland.py                       # comparison with optiland

# first benchmark (no stop clearance)
python scripts/run_benchmark.py --variant free_stop       # 6 methods x 25 runs x 100 000 evaluations
python scripts/make_tables.py                             # results/summary.md
python scripts/make_figures.py --variant free_stop        # figures/
python scripts/check_stop_clearance.py                    # results/stop_clearance.md

# second benchmark (stop clearance required); needs the results of the first
python scripts/run_benchmark.py --variant clear_stop
python scripts/compare_variants.py                        # results/clear_stop/summary.md
python scripts/make_figures.py --variant clear_stop       # figures/clear_stop/
python scripts/verify_clear_stop.py                       # results/clear_stop/verification.txt
```

With 8 processes on a desktop CPU, the first benchmark took 65.3 minutes and the second
74.2; versions and timing are in the `benchmark_environment.json` of each results folder.
`run_benchmark.py` does not overwrite existing results: move them away to repeat a run.
`tests/test_algorithms.py` checks that the same seed gives the same archive.
`scripts/run_benchmark.py --quick` is a smoke test.

## Repository layout

```
src/eclens/glass.py       Schott glasses: Sellmeier, temperature model, air index
src/eclens/trace.py       paraxial and real ray tracing, pupil sampling
src/eclens/lens.py        design space, merit function, constraints
src/eclens/variants.py    the two versions of the problem and their reference designs
src/eclens/objspace.py    objective normalisation, hypervolume
src/eclens/problems.py    exact evaluation budget, archive, mixed and relaxed encodings
src/eclens/algorithms.py  drivers for the six methods
src/eclens/robust.py      tolerance and temperature Monte Carlo (not used in results yet)
data/glass/schott/        24 glass files from refractiveindex.info (CC0), unmodified
prereg/                   the two pre-registrations
scripts/                  experiments, tables, figures, checks
results/                  first benchmark (compressed JSON) and generated summaries
results/clear_stop/       second benchmark, summary and verification
figures/                  PNG and PDF figures; figures/clear_stop/ for the second benchmark
tests/                    tests
```

## Limitations

* **The aperture stop is still a thin plane.** The second benchmark only asks that no
  lens edge crosses it (clearance ≥ 0), the weakest form of the constraint. A real
  diaphragm has a thickness and needs more room: 61.0 % of the final non-dominated
  designs keep less than 0.1 mm, and the best design with track ≤ 60 mm keeps 0.001 mm.
* One problem, one size: a triplet with spherical surfaces and 24 glasses. The
  ranking of the methods may not carry over to other lenses or larger catalogues.
* Geometric RMS spot only: no diffraction, MTF, vignetting or relative illumination.
  Polychromatic merit with three wavelengths and three fields.
* The simulator is cheap: a run of 100 000 designs takes a median of 61.4 s
  (COMO-CatCMAwM) to 513.3 s (SMS-EMOA) in the second benchmark, algorithm overhead included, with 8 runs in
  parallel on one desktop CPU. With an
  expensive simulator, only the low-budget part of the comparison would be relevant.
* Library defaults for every method; no tuning, so this compares default configurations.
* The hypervolume uses a normalisation fixed after the pilot runs of the first benchmark
  (disclosed in its pre-registration).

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
