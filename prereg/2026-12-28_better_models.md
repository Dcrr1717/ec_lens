# Pre-registration: does a better model improve on copying plus Kriging?

Registered 2026-12-28, before writing the code of F, G and K and before any run of this study, pilot
included. It follows `2026-12-27_transfer.md`; its results are not touched, and strategies, problems, measure
and tests not described here are the ones defined there. Changes after this date are listed at the end.

## Question
Copying earlier designs and filtering the candidates with Kriging (strategy D) was better than copying alone in both
new problems. Can it be improved by correcting where its model fails, by using how much the model doubts, or
by a more flexible model?

## Strategies
Each one spends exactly 1 000 simulations of the target per replicate. The two targets are the same (F/4 with 20
degrees, F/5 with 25 degrees). Within a replicate and target the four start from the same 100 copies.

| | What it is | What changes |
|---|---|---|
| D | copy + Kriging, as it was | nothing; run again on the new replicates |
| F | D, the model learns the **distortion with its sign** | only that |
| G | F with **Bayesian optimisation** | the criterion that chooses the designs, see below |
| K | F with **own lengths**: the RMS spot, the track and the distortion each have their own Kriging model | only that |

- **F.** The limit is |distortion| <= 3 %. D learns the constraint, which has a kink where the distortion is
  zero. F learns the signed distortion, clipped to +-8 % (the same clipping as before), and computes the constraint
  from the prediction.
- **G.** The candidates are ordered by the expected hypervolume improvement times the probability of meeting all
  the constraints. The first is exact for two independent Gaussian predictions, in the box of the HV; the
  second is the product over the constraints, taken as independent, and for the distortion it is the probability of
  the interval from -3 to 3 %. The eight designs of a batch are chosen one by one: after each one, the
  model takes its own prediction as if it had been observed (Kriging believer). The two designs taken at random stay.
  When it searches with several generations on the model, the parents of the next one are the 100 proposals with the
  highest criterion.
- **K.** Four Kriging models of the same kind as before: one for the RMS spot, one for the track, one for
  the distortion and one, with shared lengths, for the other 13 constraints. Everything else is as in F.

**Why own lengths and not another model.** The model of D uses the same length per variable for its 16 outputs, but the
distortion depends on one ray and the RMS spot on all of them, so the variables that matter need not be the
same. With the stored runs of D this lowered the error of the RMS spot (see "What is known"). A categorical kernel
for the glass was discarded because the physics of a glass enters almost completely through its (nd, Vd), and an ensemble
or a neural network because there are at most 1 000 data and the functions are smooth once the distortion has its
sign. Neither of them was tried. K is compared with F, not with G, so that the comparison changes the model only and
does not depend on whether G works.

## Hypotheses (HV at 1 000 simulations)

| | Comparison | What I expect |
|---|---|---|
| H5 | F higher than D: learning the signed distortion helps | perhaps, a little |
| H6 | G higher than F: using the doubt of the model adds something | I do not know |
| H7 | K higher than F: own lengths add something | perhaps, a little |

**Decision rule.** The same: supported on a target if both paired tests (two-sided Wilcoxon signed-rank and
sign-flip permutation of the mean, 200 000 draws) are below 0.05 after Holm correction over the **six** comparisons, separately
for each test, and the median paired difference of HV is +0.01 or more. Each target is reported on its own.

## Replicates
**75 replicates with new source runs**: COMO-CatCMAwM, 100 000 evaluations, same problem as the source, base seed
20261228. The ideas of this study came from looking at the runs of the 25 stored sources, so those are not used to
test them. With 75 replicates differences of about 0.02 can be detected, with 25 about 0.03 to 0.04
(approximate calculation with the standard deviation of E - D).

## Settings
D, F and K use the settings that the pilot of the previous study chose for D (population 100, all copies, 1 generation
on the model, 10 simulations per iteration). F and K get no tuning of their own. **G** compares two settings in a
small pilot: 1 or 10 generations on the model, always with 1 000 proposals in all. Five pilot sources of the previous
study (base seed 9301), both targets; the one with the higher mean HV is used for both targets. One round only.

## Also reported, without tests
- G - D and K - D, with 95 % bootstrap intervals; HV at 250 and 500 simulations.
- Best RMS with track up to 60 mm, which has no floor at 100 um, for the same comparisons. Runs that end with HV zero.
- Share of simulated designs that are feasible, and share of designs whose distortion limit was predicted right.
- Rank correlation and median error of the predicted RMS on designs predicted before being simulated.
- Computing time per run.

Every outcome is reported in the README, whichever strategy wins.

## What is known before the runs (disclosed)
Exploration of 2026-12-28 with the stored runs of the previous study; their designs were traced again to know
the sign of the distortion. These numbers are not results and will not be cited as such.

- After the copies, 30 % (F/4) and 33 % (25 degrees) of the designs that D simulates are infeasible, and 85 % and 88 % of
  those exceed the distortion limit.
- From 300 simulations on, a model trained on the first n designs of a run tells whether the next 100 meet that limit in
  77-83 % of the cases, and in 86-89 % with the signed distortion.
- With own lengths the median error of log10 RMS on the next 100 designs falls between 12 and 33 % from 300
  simulations on; with 150 simulations own lengths predict the distortion slightly worse.
- On those designs, choosing ten by the criterion of G did not find clearly more hypervolume than choosing
  them by the predicted mean. That check favours the mean, because the mean had chosen most of them.
- In the pilot of the previous study, D was worse with 10 generations on the model than with 1 in the six pairs of settings.

## Limits known in advance
- One type of lens and two changes of specification. The simulator is cheap: simulations are counted to imitate problems
  in which each one is expensive, and none of these strategies saves time here.
- The probability of meeting the constraints treats them as independent, which they are not.
- F and K inherit settings chosen for D, which may favour D.
- G changes the criterion and, if the pilot says so, the depth of the search: its comparison is that of the whole method.

## Changes after registration
- 2026-12-28, after the pilot and before the main runs: G uses 1 generation on the model (`better_pilot.md`,
  `better_settings.json`). Four runs of K and of D per target with pilot seeds were timed to estimate the duration; only their
  seconds were read and they were deleted. The analysis, verification and figure scripts are committed before
  the main runs. Hypotheses, tests and decision rule are unchanged.
