# Robustness study: checks decided after seeing the results

Not pre-registered. They do not change the outcomes of `summary.md`. All numbers come from `scripts/posthoc_robust.py`.

## Are the tests stable? (track <= 60 mm)

| Test | p, exact | Holm, exact | Holm leaving one replicate out: smallest to largest | times not significant |
|---|---|---|---|---|
| T1 | 0.98 | 1 | 0.67 to 1 | 25 of 25 |
| T2 | 0.0081 | 0.04 | 0.01 to 0.082 | 20 of 25 |
| T2c | 0.4 | 1 | 0.6 to 1 | 25 of 25 |
| T2b | 0.0016 | 0.0098 | 0.0024 to 0.026 | 0 of 25 |
| T3S | 0.4 | 1 | 0.6 to 1 | 25 of 25 |
| T3R | 0.027 | 0.11 | 0.06 to 0.19 | 25 of 25 |

## R against L, replicate by replicate (track <= 60 mm)

- Same three glasses in 19 of 25 replicates.
- P90 less than 5 % apart in 23 of 25; the whole range is -4.8 % to +9.7 %.

## What the last step of R did (the search on the P90 itself)

Unseen P90 after the step against the design chosen before it. Seen: the same with the 64 samples used while optimising.

| Track limit | unseen: lower / equal / higher | seen: lower / equal / higher |
|---|---|---|
| 45 mm | 4 / 19 / 2 | 6 / 19 / 0 |
| 50 mm | 1 / 22 / 2 | 3 / 22 / 0 |
| 55 mm | 3 / 18 / 4 | 7 / 18 / 0 |
| 60 mm | 2 / 13 / 10 | 12 / 13 / 0 |
| 70 mm | 2 / 13 / 10 | 12 / 13 / 0 |

## Mean of ln(P90 / P90 of N), the measure of the pilot

| Strategy | mean over the five limits | track <= 60 mm |
|---|---|---|
| S | -0.0063 | -0.0045 |
| R | -0.0849 | -0.0637 |
| L | -0.0942 | -0.0703 |
| R_mean | -0.0795 | -0.0549 |
| R_cvar | -0.0874 | -0.0676 |
| R_all | +0.0464 | +0.0286 |

## Units not spent

A local search stops when it no longer improves, so a strategy can finish below 1 000 000 units.

| Strategy | replicates below 99 % of the budget | smallest |
|---|---|---|
| N | 0 of 25 | 1000000 |
| S | 0 of 25 | 999947 |
| R | 0 of 25 | 998823 |
| L | 0 of 25 | 999919 |
| R_mean | 0 of 25 | 998830 |
| R_cvar | 0 of 25 | 998826 |
| R_all | 10 of 25 | 849001 |
