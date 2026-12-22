# Pre-registration: from what size of the errors does it pay to optimise with them?

Registered 2026-12-22, before any run with the seeds of this study (base 20261224). Changes
after this date are listed at the end with their date and reason.

## Question
The first robustness study (`prereg/2026-12-22_robustness.md`) found no gain from putting the
manufacturing errors inside the optimisation. Two published comparisons on triplets of the same
focal length and aperture did find one (Bauman and Schneider 2018; Gu, Wang and Yan 2020), but
with much larger errors and against a single local optimisation. Does the answer change when the
errors grow?

## Model
The error model of `src/eclens/robust.py` with every manufacturing limit multiplied by 1, 2 or 4
(temperature unchanged). At x4 the limits are 0.1 mm of decentre, 4 arcmin of tilt, 0.2 mm of
thickness and air space, 0.8 % of radius, 0.002 of index and 2 % of Abbe number. The decentre is
then the "commercial" value of the table by R. Shannon quoted in J. Sasian's OPTI 517 notes; the
thickness, tilt, index and Abbe limits are looser than that class and the radius is tighter.

Two changes from the first study, at every level:
- Every built lens is refocused **and its image plane is turned** about the x axis, two of the
  compensators that both articles use. Checked against optiland with a really tilted plane
  (`results/levels/validation_optiland_image_tilt.txt`; largest difference 0.14 %).
- The clearance between the lens edges and the stop is 0.3 mm instead of 0.2 mm, because at x4 an
  air space can lose 0.2 mm.

Risk of a design: P90 of its RMS spot at the level the strategy works for.

## Strategies
Each one works separately for each level, with at most 1 000 000 units per replicate (one unit is
a traced nominal design, 435 rays; the P90 with 64 samples costs 106.7).

| | Nominal runs (100 000 each) | The other units |
|---|---|---|
| S | 9 | choice by P90 among the stored designs |
| L | 5 | 90 % local search on the nominal spot, 10 % choice by P90 |
| R | 5 | 70 % the same local search, 10 % choice by P90, 20 % local search on the risk |

New in R: while searching, its last step estimates the risk from one error at a time (19 copies,
31.7 units) and then measures its 20 best designs with the 64 samples. Exact settings:
`prereg/error_levels_settings.json`. Code: `src/eclens/levels.py`, `scripts/run_levels.py`.
The nominal runs and the nominal searches do not depend on the level, so they are computed once
and charged in full to every strategy and level that uses them. The three levels of a replicate
are therefore not independent; H3 uses that pairing.

## Design
25 replicates. Within a replicate all the strategies share the nominal runs and the 64 samples.
Final score: P90 over 10 000 samples that no strategy has seen, the same for all.

## What is known before the runs (disclosed)
**Exploration** on 153 stored designs of the first study, nothing optimised
(`results/robust/exploration.md`): the rank correlation between nominal spot and P90, with the
image plane turned, is +0.83 at x1, +0.27 at x2 and -0.17 at x4. This is why the question is
asked. With the designs of the first study and 200 samples, the median of R / L stayed at 1.00
with refocus, with the turn of the image plane and with a sideways move of the last lens.

**Pilot** (`scripts/pilot_levels.py`, base 9201, 5 replicates, 2 000 unseen samples). For each
strategy and level it kept the setting with the lowest mean of ln(P90) over the five track limits:
6 settings of S, 8 of L and 17 of R were compared. A second round was added because the first one had
offered L, but not R, a wider spacing of the shortlist, which helped L at x4. Mean of
ln(P90 / P90 of S) for the settings kept:

| Level | L, all limits | R, all limits | L, 60 mm | R, 60 mm |
|---|---|---|---|---|
| x1 | -0.1813 | -0.1774 | -0.2223 | -0.2249 |
| x2 | -0.1041 | -0.1037 | -0.1060 | -0.1122 |
| x4 | -0.0559 | -0.0700 | -0.0652 | -0.0845 |

So the pilot suggests that R gains on L at x4 by about 1 to 2 %, less than the 5 % that H2 asks for.
**I expect H1 to hold and H2 not to hold**; they are kept as written in the plan. Settings of R with
more units for the search on the risk were worse at every level.
A smoke test of the whole program ran with base 9202 (2 replicates, a fifth of the budget).

## Hypotheses (P90 at track <= 60 mm)
- H1: at x1, R and L differ by less than 5 %. Supported if the 95 % bootstrap interval of the
  median ratio lies inside 0.95 to 1.05.
- H2: at x4, R is lower than L. Supported if both tests are significant and the median reduction
  is 5 % or more.
- H3: the advantage of R over L grows from x1 to x4. Supported if both tests on the paired
  difference of ln(R / L) are significant in that direction, whatever its size.

**Decision rule.** At a level, optimising with the errors is called worth it only if R is lower than
L **and** than S, by a median of 5 % or more in both cases, with both tests significant.

## Analysis
`scripts/analyse_levels.py`, committed with this file.
- Seven comparisons: R / L and R / S at the three levels, and H3. For each one, a two-sided
  Wilcoxon signed-rank test and a two-sided sign-flip permutation test of the mean ln ratio
  (200 000 draws). Holm correction over the seven, separately for each test, alpha 0.05. Both must
  agree: in the first study they did not for two comparisons.
- Median ratios with 95 % bootstrap intervals (10 000 resamples of the replicates).
- Not finding a difference is not proof of equality; the interval is reported.
- Without tests: the other track limits; L against S; refocus only, and also moving the last lens
  sideways (2 000 samples); every design measured at the other levels; the last step of R; the
  front between nominal spot and P90.

Every outcome is reported in the README, whichever strategy wins.

## Limits known in advance
One type of lens. Errors that grow all together, in fixed proportions. No wedge, irregularity,
diffraction or vignetting. The fields of the merit lie on one line, so a turn of the image plane
about the other axis has no effect. The conclusions hold for these strategies and this budget.

## Changes after registration
None in the design, the hypotheses, the tests or the decision rule.

- 2026-12-22, during the runs and before any result: `scripts/verify_levels.py` and
  `scripts/make_levels_figures.py` added (commit `144349b`).
- 2026-12-22, after the results: `scripts/posthoc_levels.py` added (failed rays, L against the best
  nominal design of its own search, L against S). It is labelled as not pre-registered and changes no
  outcome. Labels of one figure changed.
