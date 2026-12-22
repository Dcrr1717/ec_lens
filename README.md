# ec_lens — multi-objective evolutionary design of a Cooke triplet with glass choice

A learning project in progress (December 2026 – January 2027). I wrote a sequential
ray tracer for spherical lens systems, checked it ray by ray against an open-source
optics library, and used it to compare multi-objective evolutionary algorithms on a
small lens-design problem in which the **glass of each lens is a categorical
variable**. The comparison uses a **fixed budget of ray-traced designs**, and the
hypotheses and analysis were **written down and committed before any benchmark run**.
The benchmark was then repeated, with a second pre-registration, because the first
one allowed lens edges to cross the aperture stop. A third pre-registered study asks
whether it is worth **optimising with the manufacturing errors inside the loop**.

**Status.** Done: the tracer and its tests, the two fixed-budget benchmarks, and the
robustness study with its sensitivity analysis. Not done yet: transfer between problems
and surrogate models. Nothing in this README describes results of those parts.

Every number below is copied from files the scripts generate:
`results/clear_stop/summary.md` and `verification.txt` (second benchmark, the main one),
`results/summary.md` (first benchmark), `results/validation_optiland.txt`,
`results/stop_clearance.md`, and, for the robustness study, `summary.md`, `posthoc.md`,
`sensitivity.md`, `verification.txt` and `validation_optiland_perturbed.txt` in
`results/robust/`.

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

Three pre-registrations, each committed before any run of its study:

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

## Reproducing the results

```
uv venv --python 3.12 && uv pip install -e ".[test]"
python -m pytest                                          # 50 tests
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
```

With 8 processes on a desktop CPU, the first benchmark took 65.3 minutes and the second
74.2; versions and timing are in the `benchmark_environment.json` of each results folder.
The robustness study took 87.1 minutes (`results/robust/robust_environment.json`); its Monte
Carlo kernel is compiled with numba, and a test checks it against the vectorised tracer.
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
data/glass/schott/        24 glass files from refractiveindex.info (CC0), unmodified
prereg/                   the three pre-registrations
scripts/                  experiments, tables, figures, checks
results/                  first benchmark (compressed JSON) and generated summaries
results/clear_stop/       second benchmark, summary and verification
results/robust/           robustness study: runs, summary, checks, sensitivity
figures/                  PNG and PDF figures; clear_stop/ and robust/ for the other two studies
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
* Mak, Morton and Wood, Operations Research Letters 24 (1999): why the value seen while
  optimising on a sample is optimistic, and has to be measured again on other samples.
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
