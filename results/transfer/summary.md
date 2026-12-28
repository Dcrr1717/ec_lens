# Reuse study: results

25 replicates, 1000 simulations of the new problem per strategy and replicate. Hypervolume (HV): higher is better. All numbers come from `scripts/analyse_transfer.py`.

Strategies: **A** from scratch; **B** copy; **C** from scratch + Kriging; **D** copy + Kriging; **E** copy + Kriging that learns from the source.

## Pre-registered tests: HV at 1000 simulations

Median paired difference [95 % bootstrap interval]; replicates higher / equal / lower; p after Holm over the eight comparisons, with the Wilcoxon test and with the permutation test of the mean. Supported: both p below 0.05 and median gain of 0.01 or more.

| Hypothesis | New problem | Median difference | Counts | p Wilcoxon | p permutation | Outcome |
|---|---|---|---|---|---|---|
| H1: B higher than A | F/4, 20 deg | +0.0000 [+0.0000, +0.0580] | 12 / 6 / 7 | 0.19 | 0.046 | no difference detected |
| H1: B higher than A | F/5, 25 deg | +0.0418 [+0.0191, +0.0782] | 20 / 1 / 4 | 0.0036 | 0.0014 | supported |
| H2: C higher than A | F/4, 20 deg | +0.0016 [+0.0000, +0.0178] | 14 / 6 / 5 | 0.2 | 0.44 | no difference detected |
| H2: C higher than A | F/5, 25 deg | +0.0106 [+0.0027, +0.0366] | 19 / 3 / 3 | 0.015 | 0.039 | supported |
| H3: D higher than B | F/4, 20 deg | +0.0372 [+0.0000, +0.0872] | 17 / 4 / 4 | 0.0076 | 0.0032 | supported |
| H3: D higher than B | F/5, 25 deg | +0.0610 [+0.0409, +0.0855] | 24 / 0 / 1 | 0.00011 | 4e-05 | supported |
| H4: E higher than D | F/4, 20 deg | +0.0020 [-0.0139, +0.0433] | 13 / 1 / 11 | 0.75 | 0.59 | no difference detected |
| H4: E higher than D | F/5, 25 deg | +0.0059 [-0.0263, +0.0119] | 16 / 0 / 9 | 0.99 | 0.72 | no difference detected |

## HV during the run, median [quartiles]

| New problem | Strategy | 250 simulations | 500 simulations | 1000 simulations |
|---|---|---|---|---|
| F/4, 20 deg | A | 0.0000 [0.0000, 0.0000] | 0.0000 [0.0000, 0.0005] | 0.0013 [0.0000, 0.0234] |
| F/4, 20 deg | B | 0.0000 [0.0000, 0.0593] | 0.0137 [0.0000, 0.0722] | 0.0228 [0.0000, 0.0737] |
| F/4, 20 deg | C | 0.0000 [0.0000, 0.0000] | 0.0000 [0.0000, 0.0272] | 0.0167 [0.0000, 0.0482] |
| F/4, 20 deg | D | 0.0494 [0.0000, 0.0768] | 0.0760 [0.0000, 0.1100] | 0.0915 [0.0050, 0.1436] |
| F/4, 20 deg | E | 0.0765 [0.0282, 0.1155] | 0.0900 [0.0629, 0.1529] | 0.0991 [0.0749, 0.1583] |
| F/5, 25 deg | A | 0.0000 [0.0000, 0.0000] | 0.0000 [0.0000, 0.0194] | 0.0337 [0.0000, 0.0396] |
| F/5, 25 deg | B | 0.0338 [0.0000, 0.0743] | 0.0635 [0.0081, 0.0852] | 0.0753 [0.0236, 0.0960] |
| F/5, 25 deg | C | 0.0000 [0.0000, 0.0321] | 0.0377 [0.0000, 0.0486] | 0.0494 [0.0037, 0.0621] |
| F/5, 25 deg | D | 0.0841 [0.0542, 0.1028] | 0.1136 [0.0854, 0.1470] | 0.1287 [0.1100, 0.1644] |
| F/5, 25 deg | E | 0.1056 [0.0407, 0.1411] | 0.1155 [0.0554, 0.1729] | 0.1478 [0.0882, 0.1820] |

Median paired differences at fewer simulations, without tests:

| Comparison | New problem | 250 simulations | 500 simulations |
|---|---|---|---|
| B - A | F/4, 20 deg | +0.0000 [+0.0000, +0.0423] | +0.0000 [+0.0000, +0.0507] |
| B - A | F/5, 25 deg | +0.0310 [+0.0000, +0.0583] | +0.0583 [+0.0158, +0.0728] |
| C - A | F/4, 20 deg | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0067] |
| C - A | F/5, 25 deg | +0.0000 [+0.0000, +0.0268] | +0.0181 [+0.0000, +0.0385] |
| D - B | F/4, 20 deg | +0.0260 [+0.0000, +0.0515] | +0.0301 [+0.0000, +0.0781] |
| D - B | F/5, 25 deg | +0.0423 [+0.0333, +0.0545] | +0.0484 [+0.0338, +0.0792] |
| E - D | F/4, 20 deg | +0.0006 [-0.0128, +0.0604] | +0.0038 [-0.0178, +0.0478] |
| E - D | F/5, 25 deg | +0.0007 [-0.0258, +0.0267] | +0.0031 [-0.0326, +0.0148] |

## Is it the model or the settings? (descriptive, without tests)

The pilot gave the strategies with and without the model different populations. A0 and B0 are A and B with the population, copies and simulations per iteration of C and D. Median HV and median paired difference.

| New problem | Comparison | HV of the control | Difference | Counts |
|---|---|---|---|---|
| F/4, 20 deg | D - B0 | 0.0145 | +0.0438 [+0.0050, +0.0893] | 19 / 4 / 2 |
| F/5, 25 deg | D - B0 | 0.0893 | +0.0519 [+0.0338, +0.0742] | 22 / 0 / 3 |
| F/4, 20 deg | C - A0 | 0.0000 | +0.0070 [-0.0016, +0.0338] | 13 / 4 / 8 |
| F/5, 25 deg | C - A0 | 0.0290 | +0.0078 [-0.0017, +0.0354] | 15 / 1 / 9 |

## Best RMS spot with track <= 60 mm at 1000 simulations

| New problem | Strategy | median (um) | quartiles | replicates without such a design |
|---|---|---|---|---|
| F/4, 20 deg | A | 115.04 | 82.77 to 262.10 | 3 |
| F/4, 20 deg | B | 86.34 | 58.33 to 104.52 | 0 |
| F/4, 20 deg | C | 89.42 | 71.47 to 112.16 | 1 |
| F/4, 20 deg | D | 55.53 | 40.75 to 96.96 | 0 |
| F/4, 20 deg | E | 50.41 | 36.59 to 59.55 | 0 |
| F/5, 25 deg | A | 91.75 | 77.67 to 117.32 | 1 |
| F/5, 25 deg | B | 61.04 | 51.58 to 83.52 | 0 |
| F/5, 25 deg | C | 71.94 | 63.82 to 97.20 | 3 |
| F/5, 25 deg | D | 43.84 | 31.64 to 47.41 | 0 |
| F/5, 25 deg | E | 38.63 | 30.99 to 53.88 | 0 |

## Against the reference: COMO-CatCMAwM from scratch, 100000 evaluations

Evaluations that the reference of the same replicate needs to reach the final HV of each strategy, median [quartiles]. The last column charges the source run: new problems of this kind needed before the 100000 evaluations of the source are recovered, with the median saving.

| New problem | Strategy | evaluations of the reference | never reached | new problems to recover the source |
|---|---|---|---|---|
| F/4, 20 deg | A | 1514 [0, 4275] | 0 | nothing to recover |
| F/4, 20 deg | B | 4069 [0, 7967] | 0 | 33 |
| F/4, 20 deg | C | 3210 [0, 5158] | 0 | nothing to recover |
| F/4, 20 deg | D | 10930 [3989, 16229] | 1 | 11 |
| F/4, 20 deg | E | 13319 [7361, 21403] | 1 | 9 |
| F/5, 25 deg | A | 2966 [0, 3797] | 0 | nothing to recover |
| F/5, 25 deg | B | 8882 [3759, 11713] | 0 | 13 |
| F/5, 25 deg | C | 4719 [2795, 7146] | 0 | nothing to recover |
| F/5, 25 deg | D | 17051 [11829, 26080] | 1 | 7 |
| F/5, 25 deg | E | 16229 [9149, 27673] | 1 | 7 |

- Final HV of the reference, F/4, 20 deg: median 0.2727; best RMS with track <= 60 mm: 14.84 um.
- Final HV of the reference, F/5, 25 deg: median 0.2708; best RMS with track <= 60 mm: 15.11 um.

## From what cost per simulation Kriging pays off

Simulations with which the strategy with Kriging reaches the final HV of the one without it, and cost per simulation from which that saves time. Medians [quartiles]. Computing time measured with 8 runs at once, so it is an upper estimate.

| Comparison | New problem | simulations needed | cost per simulation (s) | replicates that never reach it |
|---|---|---|---|---|
| D against B | F/4, 20 deg | 199 [142, never] | 0.002 [0.001, never] | 8 |
| D against B | F/5, 25 deg | 211 [158, 256] | 0.003 [0.001, 0.004] | 1 |
| E against B | F/4, 20 deg | 137 [113, 342] | 0.002 [0.001, 0.011] | 5 |
| E against B | F/5, 25 deg | 196 [133, 303] | 0.003 [0.002, 0.009] | 5 |
| C against A | F/4, 20 deg | 835 [501, never] | 0.081 [0.013, never] | 11 |
| C against A | F/5, 25 deg | 592 [314, 941] | 0.022 [0.006, 0.272] | 6 |

## How well the model predicts during the run (medians over the replicates)

Every design was predicted before being simulated. Chosen: by the model. Free: taken at random from the proposals. Rank correlation between predicted and simulated values; share of designs whose feasibility was predicted right; share that is feasible.

| New problem | Strategy | RMS, chosen | RMS, free | track, free | feasibility right, chosen | free | feasible, chosen | free |
|---|---|---|---|---|---|---|---|---|
| F/4, 20 deg | C | 0.93 | 0.82 | 0.94 | 81 % | 73 % | 80 % | 37 % |
| F/4, 20 deg | D | 0.89 | 0.68 | 0.93 | 81 % | 76 % | 80 % | 27 % |
| F/4, 20 deg | E | 0.90 | 0.67 | 0.95 | 83 % | 78 % | 83 % | 28 % |
| F/5, 25 deg | C | 0.93 | 0.84 | 0.94 | 77 % | 68 % | 75 % | 39 % |
| F/5, 25 deg | D | 0.92 | 0.70 | 0.93 | 76 % | 76 % | 76 % | 31 % |
| F/5, 25 deg | E | 0.94 | 0.73 | 0.95 | 77 % | 75 % | 77 % | 29 % |

## What happens to the copied designs

- F/4, 20 deg: 20 copies per run of B; feasible in the new problem: median 0.0 % [0.0, 0.0]. Constraints broken (median share of the copies): stop_clear_before 85 %, edge_0 40 %, stop_clear_after 30 %, edge_2 15 %, distortion 5 %.
- F/5, 25 deg: 20 copies per run of B; feasible in the new problem: median 0.0 % [0.0, 0.0]. Constraints broken (median share of the copies): distortion 90 %, stop_clear_before 60 %, edge_0 40 %, stop_clear_after 30 %, edge_2 15 %, ray_failures 5 %.

## Checks

- Simulations per run: 1000 to 1000; runs: 350.
- Feasible designs, median share of the run: F4 A 37 %; F4 B 34 %; F4 C 66 %; F4 D 62 %; F4 E 64 %; 25deg A 37 %; 25deg B 39 %; 25deg C 59 %; 25deg D 61 %; 25deg E 60 %.
- Runs that end with HV = 0: F4 A 12; F4 B 10; F4 C 9; F4 D 5; F4 E 2; 25deg A 9; 25deg B 2; 25deg C 6.
- Median seconds per run: A 0.5, B 0.7, C 17.3, D 23.3, E 29.0.
- Size of the source fronts: 318 to 2086 designs; HV of the source runs: median 0.3352.
