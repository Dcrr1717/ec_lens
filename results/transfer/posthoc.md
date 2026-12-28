# Reuse study: checks decided after the results

Not pre-registered. All numbers come from `scripts/posthoc_transfer.py`.

## Runs that end with a hypervolume of zero

The hypervolume only counts feasible designs with RMS below 100 um and track below 90 mm. Replicates (of 25) that end at zero, and how many of them do have feasible designs.

| New problem | Strategy | HV = 0 | of these, with feasible designs | median of their best feasible RMS (um) |
|---|---|---|---|---|
| F/4, 20 deg | A | 12 | 11 | 145 |
| F/4, 20 deg | B | 10 | 10 | 105 |
| F/4, 20 deg | C | 9 | 9 | 162 |
| F/4, 20 deg | D | 5 | 5 | 124 |
| F/4, 20 deg | E | 2 | 2 | 107 |
| F/5, 25 deg | A | 9 | 9 | 136 |
| F/5, 25 deg | B | 2 | 2 | 104 |
| F/5, 25 deg | C | 6 | 6 | 174 |
| F/5, 25 deg | D | 0 | 0 | - |
| F/5, 25 deg | E | 0 | 0 | - |

## Best RMS spot with track <= 60 mm, paired

Median change of the RMS spot at 1 000 simulations [95 % bootstrap interval]; lower is better. This measure also counts the designs above 100 um. The p values are not corrected for several tests.

| Comparison | New problem | Change | lower / equal / higher | p Wilcoxon | p permutation |
|---|---|---|---|---|---|
| B / A | F/4, 20 deg | -51.4 % [-56.6 %, -15.4 %] | 18 / 0 / 7 | 0.00081 | 0.0019 |
| B / A | F/5, 25 deg | -28.9 % [-49.5 %, -21.5 %] | 20 / 0 / 5 | 0.00014 | 5e-05 |
| C / A | F/4, 20 deg | -12.9 % [-32.3 %, -2.0 %] | 18 / 1 / 6 | 0.041 | 0.21 |
| C / A | F/5, 25 deg | -11.7 % [-30.4 %, -1.9 %] | 18 / 1 / 6 | 0.046 | 0.0051 |
| D / B | F/4, 20 deg | -25.5 % [-44.9 %, -4.3 %] | 20 / 0 / 5 | 0.00081 | 0.0004 |
| D / B | F/5, 25 deg | -32.7 % [-43.7 %, -23.5 %] | 23 / 0 / 2 | 2.5e-05 | 5e-06 |
| E / D | F/4, 20 deg | -4.5 % [-24.2 %, +5.3 %] | 14 / 0 / 11 | 0.19 | 0.15 |
| E / D | F/5, 25 deg | -1.0 % [-9.7 %, +13.6 %] | 13 / 0 / 12 | 0.8 | 0.55 |
| D / A | F/4, 20 deg | -58.7 % [-81.9 %, -19.0 %] | 19 / 0 / 6 | 0.00036 | 0.00037 |
| D / A | F/5, 25 deg | -56.4 % [-68.0 %, -51.2 %] | 25 / 0 / 0 | 1.2e-05 | 5e-06 |

A replicate in which only one of the two strategies has such a design counts as an infinite ratio: it enters the median, the counts and the Wilcoxon test, but not the permutation test of the mean.
