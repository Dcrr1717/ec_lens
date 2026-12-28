# ec_lens — multi-objective evolutionary design of a Cooke triplet with glass choice

A learning project in progress (December 2026 – January 2027). I wrote a sequential
ray tracer for spherical lens systems, checked it ray by ray against an open-source
optics library, and used it to compare multi-objective evolutionary algorithms on a
small lens-design problem in which the **glass of each lens is a categorical
variable**. The comparison uses a **fixed budget of ray-traced designs**, and the
hypotheses and analysis were **written down and committed before any benchmark run**.
The benchmark was then repeated, with a second pre-registration, because the first
one allowed lens edges to cross the aperture stop. A third pre-registered study asks
whether it is worth **optimising with the manufacturing errors inside the loop**, and a
fourth one whether the answer changes when those errors are two and four times larger. A
fifth one asks how to **reuse an earlier optimisation** when a similar lens is needed and only
1 000 simulations are allowed. A sixth one
asks whether **better models** improve on that.

**Status.** Done: the tracer and its tests, the two fixed-budget benchmarks, the
robustness study with its sensitivity analysis, the study of the size of the errors, and the
two reuse studies with surrogate models. Not done: lenses with more elements, illumination, and
other ways of transferring what was learned.

Every number below is copied from files the scripts generate:
`results/clear_stop/summary.md` and `verification.txt` (second benchmark, the main one),
`results/summary.md` (first benchmark), `results/validation_optiland.txt`,
`results/stop_clearance.md`, and, for the robustness study, `summary.md`, `posthoc.md`,
`sensitivity.md`, `exploration.md`, `verification.txt` and
`validation_optiland_perturbed.txt` in `results/robust/`, and `summary.md`, `posthoc.md`,
`verification.txt` and `validation_optiland_image_tilt.txt` in `results/levels/`. For the reuse
study: `summary.md`, `posthoc.md` and `verification.txt` in `results/transfer/`, and for the second reuse
study `summary.md` and `verification.txt` in `results/better/`.

## Main results

### Comparing the algorithms (25 runs per method, 100 000 evaluations per run)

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

### Manufacturing errors and temperature (25 paired replicates, 1 000 000 units per strategy)

A built lens differs from the calculated one. The measure here is the P90 of the RMS spot:
the value that nine out of ten built lenses meet, over 10 000 simulated lenses that no
strategy saw while optimising. All strategies cost the same.

* **Optimising with the errors inside the loop was not worth it here.** Spending the last
  units on a search on the P90 itself (R) did not beat the same search without that step (L):
  median change +0.0 %, 95 % interval −0.3 % to +0.9 %, p = 1 after Holm correction. The
  decision rule, fixed before the runs, required R to beat both L and S.
* **Searching more around good designs helped more than choosing among more designs, by a
  small median amount.** L has a lower P90 than S, which only chooses at the end, in 22 of
  25 replicates (median −2.4 %, interval −7.4 % to −1.1 %, p = 0.015). A second test, on
  the mean, does not confirm it after correction (see the section below).
* **Choosing at the end by the P90 (S) did not beat ignoring the errors (N):** median change
  0, and in 12 of 25 replicates both deliver the same design.
* **This is a result about these strategies, this budget and this triplet**, not about
  robust optimisation in general: see the section below and the limitations.

![Final P90 by strategy](figures/robust/fig1_final_p90.png)

### Larger manufacturing errors (25 paired replicates, errors ×1, ×2 and ×4)

Each strategy works for its own size of the errors, with the same cost as above, and every
simulated lens is refocused and has its image plane turned.

* **Optimising with the errors inside the loop was not worth it at any of the three sizes.**
  The median change of the P90 of R against L is +0.0 % at ×1, −0.3 % at ×2 and −0.7 % at ×4,
  none of them significant. The rule fixed before the runs asked for a reduction of 5 % or more
  against both L and S.
* **The difference moves in the expected direction as the errors grow, but this was not
  confirmed:** −1.3 % from ×1 to ×4, interval −4.2 % to −0.0 %, p = 0.057 and 0.06 in the two tests.
* **With large errors, what mattered was to measure them before choosing the final design**
  (a check decided after seeing the results). At ×4 the design that L chose by its P90 has a P90
  33.0 % lower than the best nominal design of the same search (lower in 24 of 25 replicates,
  equal in one). At ×1 the difference is 1.7 %. That choice takes 5 % of the units of L.

![Change of the P90 by size of the errors](figures/levels/fig1_change_by_level.png)

### Reusing an earlier optimisation (25 paired replicates, 1 000 simulations of the new problem)

A triplet was already optimised at F/5 and ±20°. Two similar ones are now needed: F/4 with
±20°, and F/5 with ±25°. The measure is the hypervolume (HV) after 1 000 simulations.

* **Copying the earlier designs and filtering the candidates with a Kriging model beat copying
  alone in both problems:** median gain in HV of +0.037 (interval +0.000 to +0.087) and +0.061
  (+0.041 to +0.085), p < 0.01 in both tests after Holm correction.
* **Letting the model also learn from the earlier problem did not add a detectable
  improvement:** +0.002 and +0.006, with intervals on both sides of zero.
* **Copying alone was better than starting from scratch at ±25° (+0.042). At F/4 no difference
  was detected in HV,** although I expected one. The copied designs lie at the limit of the
  constraints, and in the median run none of the 20 copies is feasible in the new problem.
* **Kriging does not save time here.** It pays off when one simulation costs more than about 2 to
  3 ms, and here a whole run of 1 000 simulations from scratch takes about 0.5 s. Simulations are
  counted to imitate an expensive one.

![Differences of hypervolume](figures/transfer/fig1_differences.png)

### Better models for the reuse (75 new paired replicates, 1 000 simulations)

Three changes to the best confirmed strategy (copying plus Kriging), chosen after looking at where its model failed:

* **None of the three gave a detectable improvement** under the rule fixed in advance: learning the distortion with
  its sign, choosing by expected hypervolume improvement and probability of feasibility (Bayesian optimisation), and giving the RMS
  spot, the track and the distortion Kriging models of their own.
* **Bayesian optimisation came closest, at F/4:** +0.0125 in HV (+0.0016 to +0.0242). One of the two tests passed
  (p = 0.034) and the other did not (p = 0.076). At ±25° the difference was +0.0006.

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
minimum, symmetry, the stop clearance, the budget accounting, seed reproducibility,
the tolerance model (including the N-BK7 temperature coefficients of the Schott datasheet)
and the strategies of the robustness study.

`scripts/verify_clear_stop.py` rebuilds the best design of the second benchmark in
optiland and gets the same RMS spot, track and stop clearance to the 8 decimals printed.
It also evaluates the 114 700 final non-dominated designs again (all feasible) and
recomputes the hypervolume of the 150 runs with pymoo (largest difference
1.22·10⁻¹⁵).

Systems with manufacturing errors (tilted and decentred lenses, other temperatures) were
compared with optiland too, at twice the limits used in the study: 3 designs, 12 samples
each, 720 rays per sample (`scripts/validate_optiland_perturbed.py`). The largest
differences are 9.95·10⁻¹⁴ mm in the image intercepts and 1.62·10⁻¹² µm in the RMS spot.
Both programs trace the same rays there. The beam is aimed at the pupil of the centred
system; following the pupil moved by the errors changes the RMS by −0.22 % to +0.22 %.

The turn of the image plane was compared with optiland using a last surface that is really
tilted, at four times the limits (`scripts/validate_levels_optiland.py`, 3 designs, 12 samples
each). The merit moves the focus of a whole field at once, so a small difference is expected:
the largest is 0.14 %.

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

Six pre-registrations, each committed before any run of its study:

* `prereg/2026-12-20_benchmark.md` (commit `4195a41`), first benchmark: methods, seeds,
  budget, metrics, hypotheses H1–H6 and tests. A sixth method (COMO-CatCMAwM) was added
  before any benchmark run; the change is recorded in the same file (commit `67ec1db`).
  Two pilot runs with other seeds are disclosed there.
* `prereg/2026-12-21_stop_clearance.md` (commit `7573264`), second benchmark: the same
  methods, settings, budget and metrics, one more constraint, new seeds and hypotheses
  C1–C6. They were written knowing the results of the first benchmark. The file also
  states, before the runs, that this benchmark would become the main result whatever
  its outcome.
* `prereg/2026-12-22_robustness.md` (commit `8e34b98`), robustness study: error model,
  strategies, seeds, hypotheses, decision rule and tests, with the pilot disclosed.
* `prereg/2026-12-22_error_levels.md` (commit `0495a9f`), size of the errors: levels,
  compensators, settings, hypotheses H1–H3, decision rule and tests. It was written knowing the
  results of the robustness study, and it discloses the exploration and the pilot behind it.
* `prereg/2026-12-27_transfer.md` (commit `2f1fe06`), reuse of an earlier optimisation:
  strategies, grid of settings of the pilot, hypotheses H1–H4, decision rule and tests, committed
  before the code and the pilot. The settings that the pilot chose, two descriptive controls and the
  analysis scripts were committed before the main runs (commit `2d1e8c1`).
* `prereg/2026-12-28_better_models.md` (commit `82c4f53`), better models for the reuse: strategies F, G and K, hypotheses
  H5–H7 and tests, committed before their code. It discloses the exploration of the stored runs that suggested them. The
  setting of G and the scripts were committed before the main runs (commits `ef82600` and `562e85f`).

Statistics of the two benchmarks: two-sided Mann–Whitney U tests on hypervolume, Holm correction over the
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

## Robustness study

**Question.** With the same computing cost, is it better to minimise the risk of the built
lens during the search, or to optimise the nominal lens as usual and choose at the end the
design that resists the errors best?

**Errors.** Each one is normal with standard deviation half its limit, truncated at the
limit (parts outside their tolerance are rejected):

| Error | Limit |
|---|---|
| radius of every surface | 0.2 % |
| lens thickness, air space | 0.05 mm |
| refractive index, Abbe number | 0.0005, 0.5 % (step 3 of Schott) |
| decentre of every lens, in x and in y | 0.025 mm |
| tilt of every lens, about x and about y | 1′ |
| temperature (uniform) | −10 to 50 °C, aluminium housing |

The limits other than index and Abbe number are my choice, between the "commercial" and
"precision" classes of the table by R. Shannon quoted in J. Sasián's OPTI 517 notes where
that table has them (the tilt is the commercial value). The image plane is refocused for
every sample. The designs must keep 0.2 mm between every lens edge and the stop plane, also
my assumption.

**Cost.** One unit is one traced nominal design (435 rays). Measuring the P90 of one design
with 64 samples costs 106.7 units. Every strategy has 1 000 000 units per replicate, and a
nominal run is COMO-CatCMAwM with 100 000 evaluations.

| | Nominal runs | The other units |
|---|---|---|
| N | 10 | none; keeps the smallest nominal spot |
| S | 9 | measures the P90 of 937 stored designs and keeps the lowest |
| L | 5 | 90 % local search (CMA-ES, glasses fixed) on the nominal spot, 10 % choice by P90 |
| R | 5 | 70 % the same local search, 10 % choice by P90, 20 % local search on the P90 |
| R_all | 5 | 20 % choice by P90, 80 % local search on the P90; descriptive only |

R_all was the R of my first plan. In a pilot with other seeds it did worse than N on
average, so R was redesigned to start with a nominal search, and L was added as
its control: without L, a victory of R over S could come from searching more and not from
including the errors. All this, with the pilot figures, is in the pre-registration.

**Results** at track ≤ 60 mm (two-sided Wilcoxon signed-rank tests on 25 paired replicates,
Holm correction over the six tests; change is the median ratio of the P90 values):

| | Prediction | Change [95 % interval] | lower / equal / higher | p (Holm) | Outcome |
|---|---|---|---|---|---|
| T1 | S < N | +0.0 % [+0.0 %, +0.0 %] | 6 / 12 / 7 | 1 | not supported |
| T2 | R < S | −2.6 % [−8.4 %, −0.1 %] | 20 / 0 / 5 | 0.047 | supported, small and fragile |
| T2c | R < L | +0.0 % [−0.3 %, +0.9 %] | 11 / 0 / 14 | 1 | not supported |
| T2b | L < S | −2.4 % [−7.4 %, −1.1 %] | 22 / 0 / 3 | 0.015 | supported, small |
| T3S | S: unseen P90 > P90 seen while choosing | +0.4 % [−0.9 %, +1.3 %] | 8 / 0 / 17 | 1 | not supported |
| T3R | R: unseen P90 > P90 seen while optimising | +0.9 % [−0.5 %, +2.8 %] | 9 / 0 / 16 | 0.11 | not supported |

"Small" means a median reduction below 5 %, the threshold fixed before the runs. The pilot
had already suggested that T2c would not hold, and the pre-registration says so. The pilot
showed larger gains over N than the main study did: the mean ln ratio at 60 mm was between
−0.13 and −0.15 for L in the pilot (5 replicates, slightly different settings) and −0.07 here.

![Change of the P90 at every track limit](figures/robust/fig2_by_track.png)

At the shorter limits the median gain of L over S is larger (−8.9 % at 45 mm, with an
interval that reaches +1.4 %, and −11.3 % at 50 mm), and R and L stay equal in the median.
These comparisons are descriptive. The results at 70 mm repeat those at 60 mm.

**Second opinion, written before the results** (`results/robust/verification.txt`): a
sign-flip permutation test on the mean ln ratio, without correction, gives p = 0.05 for T2,
0.032 for T2b, 0.25 for T2c and 0.016 for T3R. With the Holm correction none would be
significant. The registered test is the Wilcoxon one, but the evidence for T2 and T2b is
moderate at best. That R does not beat L does not depend on the test.

**Checks decided after seeing the results** (`results/robust/posthoc.md`, not
pre-registered):

* T2 is fragile: leaving out one replicate makes it lose significance in 20 of the 25 cases.
  T2b stays significant in all of them.
* The last step of R lowered the P90 measured with its own 64 samples in 12 of 25 replicates,
  but on unseen samples the P90 went down in 2, stayed equal in 13 and went up in 10. The
  step fits the samples it sees. More samples or more units could change this; I have not
  tried.
* R and L deliver the same three glasses in 19 of 25 replicates.
* R_all left units unspent in 10 of 25 replicates (its local searches stop when they no longer
  improve; the smallest total is 849 001), so its comparison is not at exactly the same cost.

**Risk measure (exploratory, T4).** Optimising the mean or the CVaR90 instead of the P90
changes the P90 of the final design by about 0.4 % in the median. The glasses are the same in 18
and 24 of 25 replicates.

**Which errors matter most.** Total Sobol index of each group of errors (share of the
variance of the RMS spot, interactions included) for the reference triplet and for the
designs of N, R and L whose P90 is the median of their strategy; 40 960 systems per design
(`results/robust/sensitivity.md`):

| Errors | Reference | N | R | L |
|---|---|---|---|---|
| decentre | 0.592 | 0.896 | 0.853 | 0.852 |
| tilt | 0.124 | 0.129 | 0.252 | 0.244 |
| lens thickness | 0.192 | 0.050 | 0.073 | 0.074 |
| air space | 0.149 | 0.023 | 0.031 | 0.038 |
| radius | 0.046 | 0.027 | 0.018 | 0.010 |
| Abbe number | 0.025 | 0.001 | 0.005 | 0.001 |
| refractive index | 0.003 | 0.005 | 0.001 | 0.001 |
| temperature | 0.001 | 0.000 | 0.000 | 0.000 |

The decentre of the lenses dominates in the four designs. Temperature hardly counts because
the image is refocused for every sample, the housing expands uniformly and there are no
gradients. These shares depend on the limits chosen: a looser limit for one error raises its
share. They describe four designs, not every triplet.

![Total Sobol indices](figures/robust/fig3_sensitivity.png)

**Verification** (`scripts/verify_robust.py`). The 1 375 stored designs were evaluated again:
all feasible, with the same nominal RMS, track and training P90. The final P90 of the best
design of N, S, R and L is the same with the vectorised tracer (6 decimals printed), and 20
of its samples traced in optiland differ by less than 10⁻¹² µm. Strategies S and R of one
replicate, run again, give the same designs bit by bit.

## Study of the size of the errors

**Why.** Two published comparisons on triplets of 50 mm and F/5 found a gain from designing for
the built lens. Bauman and Schneider (2018) report a mean wavefront error of 0.502 instead of
0.808 waves, and Gu, Wang and Yan (2020) an 80th percentile of 0.872 instead of 1.055 waves. The
robustness study above found none. Two differences stand out. Their errors are larger: the
decentre has a standard deviation per axis about 16 and 5 times that of this project, and it acts
on every surface instead of every lens. And they compare with one local optimisation of a starting
design, not with a wide search. Sasián (2021), with surfaces tilted by 0.1°, reports for a triplet
of the same focal length and aperture a smaller spread (0.036 instead of 0.049 waves) but not a
better mean (0.37 against 0.34 waves). These papers measure the wavefront error, not the RMS spot.

An exploration on 153 stored designs, where nothing was optimised, pointed at the size of the
errors (`results/robust/exploration.md`): with the image plane turned, the rank correlation between
the nominal spot and the P90 is +0.83 at ×1, +0.27 at ×2 and −0.17 at ×4.

![Nominal spot against P90](figures/levels/fig3_nominal_vs_built.png)

**What changes.** All the manufacturing limits are multiplied by 1, 2 or 4. At ×4 the decentre limit
is 0.1 mm, the commercial value of Shannon's table; thickness, tilt, index and Abbe number are then
looser than that class. The image plane is refocused and turned for every sample, two of the
compensators used in both papers. The lens edges keep 0.3 mm from the stop instead of 0.2 mm.
S, L and R work separately for each level with at most 1 000 000 units. A pilot with other seeds chose their
settings at each level (6 settings of S, 8 of L, 17 of R). In all three, the best R estimated the risk
from one error at a time (19 copies instead of 64) and then measured its best designs with the
64 samples.

**Results** at track ≤ 60 mm. A difference counts as significant only if a Wilcoxon signed-rank
test and a sign-flip permutation test of the mean agree, each with Holm correction over the seven
comparisons:

| Comparison | Change [95 % interval] | lower / equal / higher | p Wilcoxon | p permutation | Lower by 5 % or more |
|---|---|---|---|---|---|
| R / L at ×1 | +0.0 % [−0.4 %, +0.6 %] | 11 / 0 / 14 | 0.95 | 0.28 | no |
| R / S at ×1 | −8.6 % [−13.7 %, −2.9 %] | 21 / 0 / 4 | 0.017 | 0.032 | yes |
| R / L at ×2 | −0.3 % [−2.0 %, +0.4 %] | 16 / 0 / 9 | 0.95 | 0.87 | no |
| R / S at ×2 | −2.2 % [−11.7 %, +0.1 %] | 16 / 0 / 9 | 0.25 | 0.28 | no |
| R / L at ×4 | −0.7 % [−1.5 %, +0.1 %] | 17 / 0 / 8 | 0.9 | 0.91 | no |
| R / S at ×4 | −4.8 % [−7.6 %, −1.8 %] | 21 / 0 / 4 | 0.057 | 0.18 | no |
| R / L at ×4 over R / L at ×1 | −1.3 % [−4.2 %, −0.0 %] | 18 / 0 / 7 | 0.057 | 0.06 | no |

* **H1, at ×1 R and L differ by less than 5 %: supported.**
* **H2, at ×4 R is lower than L by 5 % or more: not supported.** The interval excludes a median
  gain of 5 %. The pre-registration says that the pilot already pointed this way.
* **H3, the advantage of R grows from ×1 to ×4: not supported.** The direction is the expected
  one and the p values are close to 0.05, so this study does not settle it.
* **Decision rule: not worth it at ×1, ×2 or ×4.** At ×1, R is clearly lower than S, but so is L
  (−11.8 %), which never optimises with the errors: the gain comes from searching more.

![Final P90 by strategy and size of the errors](figures/levels/fig2_final_p90.png)

At ×1 the median P90 of R (7.317 µm) is higher than that of L (6.880 µm), although the median of the
paired ratios is +0.0 %: the replicates differ much more from each other than R from L, which is why the
comparisons are paired.

**Other compensators and track limits (descriptive).** With refocus only, or also moving the last
lens sideways, the median change of R against L stays between −1.4 % and +0.8 % at the three
levels. Over the five track limits it stays between −1.6 % and +0.6 %.

**Checks decided after seeing the results** (`results/levels/posthoc.md`, not pre-registered):

* Choosing by the built lens. L against the best nominal design of its own search, on unseen
  samples:

  | Errors | P90 of the best nominal design | P90 of L | Change [95 % interval] | lower / equal / higher |
  |---|---|---|---|---|
  | ×1 | 7.955 µm | 6.880 µm | −1.7 % [−8.0 %, +0.0 %] | 15 / 9 / 1 |
  | ×2 | 11.509 µm | 9.205 µm | −15.2 % [−28.3 %, −4.4 %] | 22 / 1 / 2 |
  | ×4 | 20.730 µm | 13.409 µm | −33.0 % [−43.6 %, −21.0 %] | 24 / 1 / 0 |

  The P90 columns are medians over the replicates; the change is the median of the paired ratios.
  So this result does not say that the errors can be ignored. It says that, here, measuring them on
  a shortlist gave nearly all that optimising with them gave.
* The last step of R does lower the unseen P90 at ×4, by 1.5 % in the median and in 21 of 25
  replicates (descriptive, in `summary.md`). L gets as far by spending those units on its nominal search.
* Two of the 2 250 final scores contain samples with a failed ray (97 and 101 of 10 000, both at ×4 and
  track ≤ 45 mm). They count as infinite spots; being about 1 %, they leave the P90 defined.

**Verification** (`scripts/verify_levels.py`, written before the results). The 1 500 stored designs
were evaluated again: all feasible, with the same nominal RMS, track and training P90. The final P90 of
the best design of L and of R at each level is the same with the vectorised tracer (6 decimals printed);
20 samples of each one, traced in optiland with a really tilted image plane, differ by at most 0.11 %. In
2 000 simulated copies of every design with track ≤ 60 mm, at its own level, no lens comes nearer than
0.218 mm to the stop plane. Four strategy runs of one replicate, repeated from its stored nominal runs,
give the same designs bit by bit. Leaving out one replicate never changes the outcome of R against L. It
does change R against S at ×1 (no longer significant in 10 of the 25 cases) and H3 (significant in 3 of
the 25).

## Reuse study

**Question.** With only 1 000 simulations of a new specification, is it enough to copy the designs of
an earlier optimisation, or does it also pay that a model learns from data, from the new problem
alone or from the earlier one too? Pan, Vermetten, López-Ibáñez, Bäck and Wang (2025) adapt a
surrogate model from one problem to another and leave as future work whether this makes an
optimiser faster. H4 asks a small version of that question on one lens.

**Source and new problems.** The source is the second benchmark: its 25 stored runs of
COMO-CatCMAwM, 100 000 evaluations each. Replicate r uses run r. Only the aperture (F/4) or the
field (±25°) changes; the constraints are the same.

| | First population | Kriging filter | The model learns from the source |
|---|---|---|---|
| A | random | no | no |
| B | copied from the source front | no | no |
| C | random | yes | no |
| D | copied | yes | no |
| E | copied | yes | yes |

The five use NSGA-II with the operators of the benchmarks. With the filter, the operators propose
1 000 candidates per iteration, the model predicts their objectives and constraints, and only 10 are
simulated: 8 chosen by the model and 2 at random. The model is a Kriging model with a Matérn 5/2 kernel
(own code, `src/eclens/kriging.py`); every glass enters as its (nd, Vd). In E, a model of the source is
scaled and shifted to the new data and a second one corrects the residuals, a simplified version of the
idea of Kennedy and O'Hagan (2000). A pilot with other seeds compared twelve settings of each strategy
(`prereg/transfer_pilot.md`).

**Results.** A hypothesis is supported if a Wilcoxon signed-rank test and a sign-flip permutation test
of the mean are both significant, with Holm correction over the eight comparisons, and the median gain
in HV is 0.01 or more.

| | New problem | Median difference [95 % interval] | higher / equal / lower | p Wilcoxon | p permutation | Outcome |
|---|---|---|---|---|---|---|
| H1: B > A | F/4 | +0.0000 [+0.0000, +0.0580] | 12 / 6 / 7 | 0.19 | 0.046 | not detected |
| H1: B > A | ±25° | +0.0418 [+0.0191, +0.0782] | 20 / 1 / 4 | 0.0036 | 0.0014 | supported |
| H2: C > A | F/4 | +0.0016 [+0.0000, +0.0178] | 14 / 6 / 5 | 0.2 | 0.44 | not detected |
| H2: C > A | ±25° | +0.0106 [+0.0027, +0.0366] | 19 / 3 / 3 | 0.015 | 0.039 | supported, fragile |
| **H3: D > B** | F/4 | +0.0372 [+0.0000, +0.0872] | 17 / 4 / 4 | 0.0076 | 0.0032 | **supported** |
| **H3: D > B** | ±25° | +0.0610 [+0.0409, +0.0855] | 24 / 0 / 1 | 0.00011 | 4·10⁻⁵ | **supported** |
| H4: E > D | F/4 | +0.0020 [−0.0139, +0.0433] | 13 / 1 / 11 | 0.75 | 0.59 | not detected |
| H4: E > D | ±25° | +0.0059 [−0.0263, +0.0119] | 16 / 0 / 9 | 0.99 | 0.72 | not detected |

H3 was the main question, and I had no prediction for it. I expected H1 to hold in both problems and
H4 to fail. H2 at ±25° is fragile: leaving out one replicate changes its outcome in 12 of the 25
cases. The other seven outcomes never change.

HV and best RMS spot with track ≤ 60 mm after 1 000 simulations, medians:

| | HV, F/4 | HV, ±25° | RMS, F/4 | RMS, ±25° |
|---|---|---|---|---|
| A, from scratch | 0.0013 | 0.0337 | 115.04 µm | 91.75 µm |
| B, copy | 0.0228 | 0.0753 | 86.34 µm | 61.04 µm |
| C, from scratch + Kriging | 0.0167 | 0.0494 | 89.42 µm | 71.94 µm |
| D, copy + Kriging | 0.0915 | 0.1287 | 55.53 µm | 43.84 µm |
| E, copy + Kriging that learns from the source | 0.0991 | 0.1478 | 50.41 µm | 38.63 µm |
| Reference: COMO-CatCMAwM from scratch, 100 000 evaluations | 0.2727 | 0.2708 | 14.84 µm | 15.11 µm |

The medians of E are higher than those of D, but replicate by replicate the difference is close to zero:
the replicates differ much more from each other than E from D.

![Hypervolume against simulations](figures/transfer/fig2_hv_by_sims.png)

**What else the runs show (descriptive):**

* **The gain of D comes from the model, not from its settings.** The pilot gave D a population of 100 and
  B one of 20. B with the settings of D (B0) is still behind D: +0.0438 and +0.0519 in favour of D.
* **1 000 simulations do not replace a full optimisation.** The reference needs a median of 10 930 (F/4) and
  17 051 (±25°) evaluations to reach the HV of D, but ends much higher.
* **The source is not free.** Charging its 100 000 evaluations, D pays off from 11 (F/4) and 7 (±25°) new
  problems of this kind on. The reference is a slow starter, so its comparison may favour the reuse.
* **When Kriging pays off.** D reaches the final HV of B with a median of 199 and 211 simulations; in 8 and
  1 of the 25 replicates it never does. Counting its computing time, that saves time if a simulation costs more
  than about 0.002 and 0.003 s. A run of D takes a median of 23.3 s, against 0.7 s for B.
* **How well the model predicts.** Among the candidates simulated at random, the rank correlation between
  predicted and simulated RMS is 0.68 and 0.70 in D. Of the designs that the model chose, 80 % and 76 %
  are feasible, against 27 % and 31 % of those taken at random.
* **Why the copies fail.** At F/4 most cross the stop plane (85 %) or have an edge that is too thin (40 %). At
  ±25° most have too much distortion (90 %).

![Median fronts](figures/transfer/fig3_fronts.png)

**Checks decided after seeing the results** (`results/transfer/posthoc.md`, not pre-registered). The HV
ignores designs with an RMS above 100 µm. At F/4, 12 runs of A and 10 of B end with an HV of zero for that
reason or, in one case, without a feasible design, so there the HV can hardly tell them apart. The best RMS
with track ≤ 60 mm has no such floor, and with it copying does help at F/4: −51.4 % in the median
[−56.6 %, −15.4 %], lower in 18 of 25 replicates. This does not change the outcome of H1. With the same measure, D
is lower than B in both problems (−25.5 % and −32.7 %) and E is close to D (−4.5 % and −1.0 %).

**Verification** (`scripts/verify_transfer.py`, written before the results). The 16 917 designs on the final
fronts were evaluated again: all feasible, with the same objectives. The hypervolume of the 350 runs and the
50 references was recomputed with pymoo (largest difference 9.4·10⁻¹⁶). The best designs of B, D and E,
rebuilt in optiland, have the same RMS spot, track and clearance to the decimals printed. The ten runs of one
replicate, repeated, are the same bit by bit. At least one reference run printed a numerical warning inside the
`cmaes` package; all 50 used their 100 000 evaluations.

## Second reuse study: better models

**Question.** Can copying plus Kriging (D) be improved by correcting where its model fails, by using how much the model
doubts, or by a more flexible model?

**Where the ideas came from.** In the stored runs of D, 30 % (F/4) and 33 % (±25°) of the designs simulated after the copies were
infeasible, and 85 % and 88 % of those broke the distortion limit. D learns the absolute value of the distortion, which has a kink at
zero. These numbers are exploration, listed in the pre-registration, and the study uses 75 new source runs instead of the 25 that
suggested the ideas.

| | What changes |
|---|---|
| D | nothing, run again on the new replicates |
| F | D, and the model learns the distortion with its sign |
| G | F, and the designs are chosen by expected hypervolume improvement × probability of meeting the constraints, one by one, believing each prediction before the next choice |
| K | F, with one Kriging model for the RMS spot, one for the track, one for the distortion and one for the other 13 constraints |

F and K keep the settings chosen for D. A pilot chose between 1 and 10 generations on the model for G (`prereg/better_pilot.md`). A
categorical kernel, an ensemble and a neural network were not tried; the pre-registration gives the reasons.

**Results.** Same measure, tests and rule as before, with Holm correction over the six comparisons.

| | New problem | Median difference [95 % interval] | higher / equal / lower | p Wilcoxon | p permutation | Outcome |
|---|---|---|---|---|---|---|
| H5: F > D | F/4 | +0.0059 [+0.0015, +0.0160] | 46 / 0 / 29 | 0.75 | 1 | not detected |
| H5: F > D | ±25° | −0.0047 [−0.0167, +0.0072] | 35 / 0 / 40 | 0.84 | 1 | not detected |
| H6: G > F | F/4 | +0.0125 [+0.0016, +0.0242] | 48 / 0 / 27 | 0.076 | 0.034 | not detected |
| H6: G > F | ±25° | +0.0006 [−0.0182, +0.0056] | 38 / 0 / 37 | 1 | 1 | not detected |
| H7: K > F | F/4 | +0.0023 [−0.0076, +0.0053] | 39 / 0 / 36 | 1 | 1 | not detected |
| H7: K > F | ±25° | +0.0077 [+0.0014, +0.0133] | 48 / 1 / 26 | 0.076 | 0.068 | not detected |

I expected a small gain at most from F and K and had no prediction for G. H6 at F/4 and H7 at ±25° are close to the rule: leaving
out one replicate changes their outcome in 8 and 4 of the 75 cases. The others never change.

![Differences of hypervolume](figures/better/fig1_differences.png)

HV and best RMS spot with track ≤ 60 mm after 1 000 simulations, medians. D has other values than in the first study because
the sources are other runs.

| | HV, F/4 | HV, ±25° | RMS, F/4 | RMS, ±25° | seconds per run |
|---|---|---|---|---|---|
| D | 0.1257 | 0.1487 | 46.09 µm | 37.64 µm | 22.3 |
| F | 0.1302 | 0.1470 | 43.74 µm | 37.90 µm | 22.2 |
| G | 0.1462 | 0.1463 | 36.95 µm | 38.43 µm | 28.0 |
| K | 0.1260 | 0.1558 | 46.73 µm | 36.38 µm | 47.1 |

**What else the runs show (descriptive, without tests):**

* **G against D.** At F/4 the median difference is +0.0248 [+0.0065, +0.0315]; at ±25° it is −0.0032 [−0.0172, +0.0073]. This comparison
  was not one of the tests, so it is not a confirmed gain.
* **The sign improved the prediction on random designs, hardly on the chosen ones.** On designs taken at random, F predicts the distortion limit right in 79 % and 80 % of the
  cases, against 73 % and 74 % for D. On the designs that the model chooses there is hardly any
  difference: 83 % against 82 %, and 77 % against 78 %.
* **G explores more.** Only 57 % of the designs it chooses are feasible, against 82 % and 76 % for F.

![Hypervolume against simulations](figures/better/fig2_hv_by_sims.png)

**Verification** (`scripts/verify_better.py`, committed before the main runs). The 45 224 designs on the final fronts were evaluated again: all feasible,
with the same objectives. The hypervolume of the 600 runs was recomputed with pymoo (largest difference 2.2·10⁻¹⁶). The best design of each
strategy, rebuilt in optiland, has the same RMS spot and track to the decimals printed. The eight runs of one replicate, repeated, are the
same bit by bit. The expected improvement, the variance and the probability of the constraints are tested against Monte Carlo or
direct formulas (`tests/test_better.py`).

## Reproducing the results

```
uv venv --python 3.12 && uv pip install -e ".[test]"
python -m pytest                                          # 90 tests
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

# robustness study
python scripts/validate_optiland_perturbed.py             # tilted, decentred and hot systems
python scripts/run_robust.py                              # resumes where it stopped
python scripts/analyse_robust.py                          # results/robust/summary.md
python scripts/posthoc_robust.py                          # results/robust/posthoc.md
python scripts/sensitivity_robust.py                      # results/robust/sensitivity.md
python scripts/verify_robust.py                           # results/robust/verification.txt
python scripts/make_robust_figures.py                     # figures/robust/

# size of the errors; the exploration needs the results of the robustness study
python scripts/explore_error_size.py                      # results/robust/exploration.md
python scripts/validate_levels_optiland.py                # turned image plane
python scripts/run_levels.py                              # resumes where it stopped
python scripts/analyse_levels.py                          # results/levels/summary.md
python scripts/posthoc_levels.py                          # results/levels/posthoc.md
python scripts/verify_levels.py                           # results/levels/verification.txt
python scripts/make_levels_figures.py                     # figures/levels/

# reuse study; needs the archives of the second benchmark
PYTHONPATH=scripts python scripts/pilot_transfer.py       # prereg/transfer_settings.json
python scripts/run_transfer.py                            # resumes where it stopped
python scripts/analyse_transfer.py                        # results/transfer/summary.md
python scripts/posthoc_transfer.py                        # results/transfer/posthoc.md
python scripts/verify_transfer.py                         # results/transfer/verification.txt
python scripts/make_transfer_figures.py                   # figures/transfer/

# second reuse study; needs the pilot sources of the first one
python scripts/run_better.py --pilot                      # prereg/better_settings.json
python scripts/run_better.py                              # resumes where it stopped
python scripts/analyse_better.py                          # results/better/summary.md
python scripts/verify_better.py                           # results/better/verification.txt
python scripts/make_better_figures.py                     # figures/better/
```

With 8 processes on a desktop CPU, the first benchmark took 65.3 minutes and the second
74.2; versions and timing are in the `benchmark_environment.json` of each results folder.
The robustness study took 87.1 minutes (`results/robust/robust_environment.json`); its Monte
Carlo kernel is compiled with numba, and a test checks it against the vectorised tracer.
The study of the size of the errors took 68.5 minutes (`results/levels/levels_environment.json`).
The main runs of the reuse study took 13.6 minutes (`results/transfer/transfer_environment.json`).
Those of the second reuse study took 46 minutes (`results/better/better_environment.json`).
The full archives of the runs (`results_raw/`) are not in the repository: the scripts write them.
`run_benchmark.py` does not overwrite existing results: move them away to repeat a run.
`tests/test_algorithms.py` checks that the same seed gives the same archive.
`scripts/run_benchmark.py --quick` is a smoke test.

## Repository layout

```
src/eclens/glass.py       Schott glasses: Sellmeier, temperature model, air index
src/eclens/trace.py       paraxial and real ray tracing, pupil sampling
src/eclens/lens.py        design space, merit function, constraints
src/eclens/variants.py    the versions of the problem and their reference designs
src/eclens/objspace.py    objective normalisation, hypervolume
src/eclens/problems.py    exact evaluation budget, archive, mixed and relaxed encodings
src/eclens/algorithms.py  drivers for the six methods
src/eclens/robust.py      tolerance and temperature Monte Carlo, risk measures
src/eclens/fast.py        compiled kernel of the Monte Carlo
src/eclens/strategies.py  strategies N, S, L and R of the robustness study
src/eclens/robust_runs.py seeds, samples and nominal runs of the robustness study
src/eclens/levels.py      S, L and R for several sizes of the errors
src/eclens/kriging.py     Kriging for many outputs and its two-step transfer
src/eclens/transfer.py    strategies A to E of the reuse study
src/eclens/better.py      strategies F, G and K of the second reuse study
data/glass/schott/        24 glass files from refractiveindex.info (CC0), unmodified
prereg/                   the six pre-registrations and the settings chosen by the pilots
scripts/                  experiments, tables, figures, checks
results/                  first benchmark (compressed JSON) and generated summaries
results/clear_stop/       second benchmark, summary and verification
results/robust/           robustness study: runs, summary, checks, sensitivity
results/levels/           size of the errors: runs, summary, checks
results/transfer/         reuse study: runs, summary, checks
results/better/           second reuse study: runs, summary, checks
figures/                  PNG and PDF figures; clear_stop/, robust/, levels/, transfer/ and better/ for the other studies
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
* **Robustness study.** One type of lens. The conclusions hold for these strategies and this
  budget: in R the local search on the P90 is short (20 % of 500 000 units shared by five track
  limits) and sees 64 samples. Not finding a difference between R and L does not prove that
  they are equal. The settings of S and R were chosen in a pilot of 5 replicates, and L was not
  piloted with its final split. The errors do not include wedge, surface irregularity or
  temperature gradients, and the tolerance limits are not those of a real manufacturer.
  The cost counts traced rays, not seconds.
* **Size of the errors.** All the errors grow together, in fixed proportions. R still spends only
  20 % of 500 000 units on the risk; the pilot settings with a larger share did worse, but they do not
  cover every robust optimiser. The levels share their nominal runs, so they are not three independent
  studies. The fields lie on one line, so a turn of the image plane about the other axis is not tested.
* **Reuse study.** One type of lens and two changes of specification, both moderate: it does not say when
  copying would do harm. Only one way of transferring a model was tried, and only with the predicted mean. With 25 replicates only large differences are detected, so not detecting H4 does not show
  that such a transfer is useless. The pilot was noisy (5 replicates per target). Several constraints could be
  computed without tracing rays; here the simulator is a black box for all of them.
* **Second reuse study.** Not detecting H5–H7 does not show that those ideas are useless: with 75 replicates differences below about
  0.015 to 0.03 can go unnoticed. F and K keep the settings of D, which may favour D. The probability of feasibility treats
  the constraints as independent, which they are not. This says nothing about Bayesian optimisation in general.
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
* Moustapha, Galimshina, Habert and Sudret, Structural and Multidisciplinary Optimization
  65:357 (2022), arXiv:2203.01996: NSGA-II on quantiles of the objectives with common random
  numbers and mixed variables. The method used here to optimise the P90 is not new.
* Bauman and Schneider, Optics Express 26(11):13819 (2018), and Gu, Wang and Yan, *Optical
  system optimization method for as-built performance based on nodal aberration theory*, Optics
  Express 28(6):7928 (2020): optimising a lens for its performance as built.
* Sasián, Applied Sciences 11(9):3928 (2021), and *Lens desensitizing: theory and practice*, Applied
  Optics 61(3):A62 (2022; abstract read): according to the second, a well optimised lens is often
  already desensitised, and going further needs new degrees of freedom or another form of lens.
* McGuire, *Designing easily manufactured lenses using a global method*, Proc. SPIE 6342, 63420O (2006;
  abstract read): global optimisation, then sorting by predicted as-built performance. S and L follow
  the same idea.
* Rogers, *Global optimization and desensitization*, Proc. SPIE 9633, 96330S (2015; abstract read):
  a sensitivity term during the global search.
* Kruisselbrink, Emmerich, Deutz and Bäck, IEEE CEC 2010, doi:10.1109/CEC.2010.5586235 (abstract
  read): a Kriging model inside CMA-ES to estimate robustness with fewer evaluations. Not tried here.
* Mak, Morton and Wood, Operations Research Letters 24 (1999): why the value seen while
  optimising on a sample is optimistic, and has to be measured again on other samples.
* Pan, Vermetten, López-Ibáñez, Bäck and Wang, *Transfer Learning of Surrogate Models: Integrating Domain
  Warping and Affine Transformations*, GECCO Companion 2025, doi:10.1145/3712255.3734291: the work whose open
  question H4 takes up in a small case. Their method is not the one used here.
* De Winter, van Stein and Bäck, *SAMO-COBRA*, EMO 2021, doi:10.1007/978-3-030-72062-9_22 (abstract read):
  surrogate models for several objectives and constraints with few evaluations. Not compared here.
* Yang, Emmerich, Deutz and Bäck, Journal of Global Optimization 75:3–34 (2019), doi:10.1007/s10898-019-00798-7 (abstract read):
  exact computation of the expected hypervolume improvement. G uses a sum over strips for two objectives, own code.
* Schonlau, Welch and Jones (1998), doi:10.1214/lnms/1215456182, and Ginsbourger, Le Riche and Carraro (2010),
  doi:10.1007/978-3-642-10701-6_6 (bibliographic data only): expected improvement with constraints, and choosing several
  designs at once with Kriging.
* De Ath, Everson, Rahat and Fieldsend, ACM TELO 1(1) (2021), doi:10.1145/3425501 (abstract read): with one objective and up to 10
  dimensions, mostly trusting the predicted mean competes with criteria that use the uncertainty.
* Kennedy and O'Hagan, Biometrika 87:1–13 (2000), doi:10.1093/biomet/87.1.1: the structure "scaled model plus
  correction" that E simplifies.
* Friedrich and Wagner, Applied Soft Computing 33:223–230 (2015), doi:10.1016/j.asoc.2015.04.043: seeding the first
  population of multi-objective evolutionary algorithms.
* Nomura, Watanabe, Akimoto, Ozaki and Onishi, AAAI 2021, doi:10.1609/aaai.v35i10.17109 (abstract read): warm start of
  CMA-ES from similar tasks.
* Sheng, Zhao, Zhou, Lin, Du and Lou, Applied Sciences 12:6810 (2022), doi:10.3390/app12136810: Kriging and NSGA-III
  on a triplet, each variable within ±1 %.
* Hamano, Nomura, Saito, Uchida and Shirakawa, *CatCMA with Margin for Single- and
  Multi-Objective Mixed-Variable Black-Box Optimization*, arXiv:2504.07884.

## Data

The glass data are 24 files from the
[refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database)
(CC0), commit `e6d15e364f70de1cad8a96a20f75689f2fba8b21`, copied unchanged with their
checksums (`data/glass/schott/SOURCE.md`, `SHA256SUMS`). The 24 glasses were chosen
before any run.

The steps of index and Abbe number are those of SCHOTT, *Making High-Quality Optical Glass
with Tight Tolerances* (19 May 2021) and TIE-04 (August 2023), and the temperature coefficients
used in the test are those of the N-BK7 datasheet (as of 1 December 2023). Truncating the errors
at their limits follows Kaufman, Malone, Frayer, Griffin and Light, Proc. SPIE 12222, 122220F
(2022).

## Authorship and use of AI

Written by César Daniel Reinoso Reinoso between December 2026 and January 2027, as a
learning project in evolutionary computation and optical design. The code was developed
with the help of an AI coding assistant (Claude Code). All experiments were run
locally; every number in this README is copied from the output of the scripts above.

## License

MIT (see `LICENSE`).
