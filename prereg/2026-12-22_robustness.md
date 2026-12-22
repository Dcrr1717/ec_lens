# Pre-registration: is it worth optimising with the manufacturing errors inside the loop?

Registered 2026-12-22, before any run with the seeds of this study. Changes after this
date are listed at the end with their date and reason.

## Question
A lens is never built exactly as calculated. With the same computing budget, is it better
to minimise the risk of the built lens during the search, or to optimise the nominal lens
as usual and choose at the end the design that resists the errors best?

## Model
`src/eclens/robust.py`. Limits of the errors (normal with standard deviation half the
limit, truncated at the limit): radius 0.2 %, lens thickness 0.05 mm, air space 0.05 mm,
index 0.0005 and Abbe number 0.5 % (Schott step 3), decentre 0.025 mm and tilt 1 arcmin of
every lens about each axis; temperature uniform from -10 to 50 C; refocus allowed. The
stop clearance is 0.2 mm (my assumption: the assembly errors must not make parts touch).
Checked against optiland with tilted, decentred and hot systems
(`results/robust/validation_optiland_perturbed.txt`).

Risk of a design: P90 of its RMS spot, the value that nine out of ten built lenses meet.

## Strategies
Same cost for all: 1 000 000 units per replicate. One unit is a traced nominal design (435
rays); a perturbed copy costs 725/435 units, so one design measured with 64 samples costs
106.7. A nominal run is COMO-CatCMAwM with 100 000 evaluations.

| | Nominal runs | The other units |
|---|---|---|
| N | 10 | none; smallest nominal spot |
| S | 9 | 100 000: P90 of 937 stored designs, keep the lowest |
| R | 5 | 500 000: 70 % local search on the nominal spot, 10 % selection by P90, 20 % local search on P90 |
| L | 5 | 500 000: R without its last step, 90 % local search on the nominal spot, 10 % selection by P90 |
| R_all | 5 | 500 000: 20 % selection by P90, 80 % local search on P90 (the R of my first plan) |
| R_mean, R_cvar | 5 | as R, with the mean or the CVaR90 instead of the P90 |

The local search is CMA-ES on the 11 continuous variables with the glasses fixed. Every
strategy delivers one design for each track limit: 45, 50, 55, 60 and 70 mm.
Code: `src/eclens/strategies.py`, `scripts/run_robust.py`.

## Design
25 replicates, base seed 20261223. Within a replicate the strategies share their first
nominal runs and the 64 samples used while optimising, so comparisons are paired. Final
score: P90 over 10 000 samples that no strategy has seen, the same for all.

## What is known before the runs (disclosed)
Pilot with other seeds (base 9101): 5 replicates, 2 000 unseen samples. It chose the
settings of S and R by the mean of ln(P90 / P90 of N) over the five limits and the five
replicates. The nominal runs of N were 9 instead of 10.

| Setting | Mean over the limits | At 60 mm |
|---|---|---|
| S, six variants of the shortlist | -0.0165 to -0.0170 | -0.0254 to -0.0264 |
| L (search 80 %, selection 20 %), three step sizes | -0.1522 to -0.1548 | -0.1304 to -0.1497 |
| R, no nominal search (R_all), three step sizes | +0.0069 to +0.0162 | +0.0546 to +0.0678 |
| R, nominal search 20 %, four variants | -0.0823 to -0.0887 | -0.0276 to -0.0380 |
| R, nominal search 40 %, 64 or 16 samples | -0.0946, -0.0979 | -0.0453, -0.0500 |
| R, nominal search 60 %, three variants | -0.1427 to -0.1451 | -0.1307 to -0.1333 |
| **R, nominal search 70 % (chosen)** | -0.1489 | -0.1351 |

So the pilot points against the idea I started with: the more units go to the nominal
search, the better the built lens, and no version of R beat L. L was added after a first
look at the pilot, because without it a victory of R over S could come from searching more
and not from including the errors. L was not piloted with its final split (90 % / 10 %).
A smoke test of the whole program (base 9102, 2 replicates, a fifth of the budget) gave the
same order: L lowest, R close, S far behind.

Earlier, on the best designs of the second benchmark and with a previous version of the
error model (no tilt, no truncation): the best nominal design, 5.94 um, had a P90 of 9.13
um, and another one of 6.15 um had 7.02 um.

## Hypotheses (main measure: final P90 at track <= 60 mm)
As stated in the plan, before the pilot:
- T1: S is lower than N.
- T2: R is lower than S.
- T3: the P90 seen while optimising is optimistic: the unseen P90 is higher, in S (T3S)
  and in R (T3R).
- T4 (exploratory): the designs change with the risk measure (mean, P90 or CVaR90).

Added after the pilot:
- T2c: R is lower than L. The pilot suggests that this will **not** hold.
- T2b: L is lower than S. The pilot suggests that it will hold.

**Decision rule.** Optimising with the errors inside the loop is called worth it only if T2
and T2c are both supported. If T2 holds and T2c does not, the conclusion is that searching
more around good designs pays, not that including the errors does.

## Analysis
`scripts/analyse_robust.py`, committed with this file:
- Two-sided Wilcoxon signed-rank tests on the paired ln ratios (Pratt zeros, normal
  approximation), Holm correction over T1, T2, T2c, T2b, T3S and T3R, alpha 0.05.
- Median ratio with a 95 % bootstrap interval (10 000 resamples of the replicates).
- A hypothesis is supported if its test is significant in the stated direction. For the
  comparisons between strategies, a median reduction below 5 % is reported as small.
- Not finding a difference is not proof of equality; the interval is reported.
- Without tests: the other track limits, half and twice the tolerances, R_all, the gain of
  the last step of R, T4.
- `scripts/sensitivity_robust.py`: Sobol indices by groups of errors for the reference
  triplet and for the designs of N, R and L whose P90 is the median of their strategy.

Every outcome is reported in the README, whichever strategy wins.

## Limits known in advance
One type of lens and one field, aperture and spectrum. Rays only: no diffraction, no
surface irregularity, no wedge, no vignetting. The beam is aimed at the pupil of the
centred system; following the real pupil changed the RMS by less than 0.25 % in the
validation, at twice the tolerances. The cost counts traced rays, not seconds. The
conclusions hold for this way of searching on the risk, not for every robust optimiser.

## Changes after registration
None in the design, the hypotheses, the tests or the decision rule.

- 2026-12-22, after the results: `scripts/posthoc_robust.py` added (stability of the tests,
  effect of the last step of R, units not spent). It is labelled as not pre-registered and
  changes no outcome.
- Noted after the runs: R_all left units unspent in 10 of 25 replicates (smallest total
  849 001), because its local searches stopped improving. It is only descriptive.
