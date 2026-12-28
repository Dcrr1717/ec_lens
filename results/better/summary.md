# Second reuse study: results

75 replicates with new source runs, 1000 simulations of the new problem per strategy and replicate. Hypervolume (HV): higher is better. All numbers come from `scripts/analyse_better.py`.

Strategies: **D** copy + Kriging, as in the first study; **F** D that learns the distortion with its sign; **G** F with Bayesian optimisation; **K** F with own lengths for the RMS spot, the track and the distortion.

## Pre-registered tests: HV at 1000 simulations

Median paired difference [95 % bootstrap interval]; replicates higher / equal / lower; p after Holm over the six comparisons, with the Wilcoxon test and with the permutation test of the mean. Supported: both p below 0.05 and median gain of 0.01 or more.

| Hypothesis | New problem | Median difference | Mean | Counts | p Wilcoxon | p permutation | Outcome |
|---|---|---|---|---|---|---|---|
| H5: F higher than D | F/4, 20 deg | +0.0059 [+0.0015, +0.0160] | +0.0091 | 46 / 0 / 29 | 0.75 | 1 | no difference detected |
| H5: F higher than D | F/5, 25 deg | -0.0047 [-0.0167, +0.0072] | -0.0047 | 35 / 0 / 40 | 0.84 | 1 | no difference detected |
| H6: G higher than F | F/4, 20 deg | +0.0125 [+0.0016, +0.0242] | +0.0180 | 48 / 0 / 27 | 0.076 | 0.034 | no difference detected |
| H6: G higher than F | F/5, 25 deg | +0.0006 [-0.0182, +0.0056] | +0.0032 | 38 / 0 / 37 | 1 | 1 | no difference detected |
| H7: K higher than F | F/4, 20 deg | +0.0023 [-0.0076, +0.0053] | -0.0004 | 39 / 0 / 36 | 1 | 1 | no difference detected |
| H7: K higher than F | F/5, 25 deg | +0.0077 [+0.0014, +0.0133] | +0.0106 | 48 / 1 / 26 | 0.076 | 0.068 | no difference detected |

## The whole change against D (descriptive, without tests)

| Comparison | New problem | Median difference | Mean | Counts |
|---|---|---|---|---|
| G - D | F/4, 20 deg | +0.0248 [+0.0065, +0.0315] | +0.0271 | 48 / 0 / 27 |
| G - D | F/5, 25 deg | -0.0032 [-0.0172, +0.0073] | -0.0015 | 36 / 0 / 39 |
| K - D | F/4, 20 deg | +0.0042 [-0.0011, +0.0089] | +0.0087 | 42 / 1 / 32 |
| K - D | F/5, 25 deg | +0.0048 [-0.0046, +0.0200] | +0.0059 | 43 / 0 / 32 |

## HV during the run, median [quartiles]

| New problem | Strategy | 250 simulations | 500 simulations | 1000 simulations | runs with HV = 0 at the end |
|---|---|---|---|---|---|
| F/4, 20 deg | D | 0.0861 [0.0313, 0.1400] | 0.1154 [0.0505, 0.1619] | 0.1257 [0.0685, 0.1847] | 3 |
| F/4, 20 deg | F | 0.0829 [0.0228, 0.1547] | 0.1147 [0.0620, 0.1729] | 0.1302 [0.0798, 0.1990] | 2 |
| F/4, 20 deg | G | 0.0970 [0.0666, 0.1559] | 0.1161 [0.0894, 0.1603] | 0.1462 [0.1052, 0.1910] | 0 |
| F/4, 20 deg | K | 0.0839 [0.0390, 0.1544] | 0.1239 [0.0456, 0.1747] | 0.1260 [0.0755, 0.2002] | 7 |
| F/5, 25 deg | D | 0.0926 [0.0545, 0.1331] | 0.1263 [0.0895, 0.1568] | 0.1487 [0.1029, 0.1842] | 0 |
| F/5, 25 deg | F | 0.1040 [0.0672, 0.1245] | 0.1321 [0.0859, 0.1513] | 0.1470 [0.1028, 0.1739] | 1 |
| F/5, 25 deg | G | 0.1024 [0.0719, 0.1342] | 0.1169 [0.0938, 0.1532] | 0.1463 [0.1094, 0.1777] | 0 |
| F/5, 25 deg | K | 0.0900 [0.0550, 0.1385] | 0.1373 [0.0940, 0.1787] | 0.1558 [0.1103, 0.1933] | 1 |

Median paired differences at fewer simulations, without tests:

| Comparison | New problem | 250 simulations | 500 simulations |
|---|---|---|---|
| F - D | F/4, 20 deg | +0.0000 [-0.0084, +0.0075] | +0.0021 [-0.0069, +0.0087] |
| F - D | F/5, 25 deg | +0.0003 [-0.0059, +0.0191] | -0.0034 [-0.0179, +0.0077] |
| G - F | F/4, 20 deg | +0.0141 [-0.0008, +0.0208] | -0.0014 [-0.0083, +0.0165] |
| G - F | F/5, 25 deg | +0.0025 [-0.0119, +0.0121] | +0.0003 [-0.0114, +0.0105] |
| K - F | F/4, 20 deg | +0.0000 [-0.0025, +0.0044] | +0.0000 [-0.0038, +0.0073] |
| K - F | F/5, 25 deg | -0.0085 [-0.0187, +0.0043] | +0.0080 [-0.0004, +0.0169] |
| G - D | F/4, 20 deg | +0.0033 [-0.0017, +0.0151] | +0.0059 [-0.0039, +0.0253] |
| G - D | F/5, 25 deg | +0.0061 [-0.0094, +0.0180] | -0.0093 [-0.0229, +0.0054] |
| K - D | F/4, 20 deg | +0.0000 [-0.0040, +0.0068] | +0.0044 [+0.0000, +0.0112] |
| K - D | F/5, 25 deg | +0.0074 [-0.0030, +0.0176] | +0.0086 [-0.0032, +0.0199] |

## Best RMS spot with track <= 60 mm at 1000 simulations (descriptive)

Lower is better.

| New problem | Strategy | median (um) | quartiles | replicates without such a design |
|---|---|---|---|---|
| F/4, 20 deg | D | 46.09 | 29.36 to 63.93 | 0 |
| F/4, 20 deg | F | 43.74 | 25.73 to 60.56 | 0 |
| F/4, 20 deg | G | 36.95 | 27.54 to 48.41 | 0 |
| F/4, 20 deg | K | 46.73 | 26.10 to 62.53 | 0 |
| F/5, 25 deg | D | 37.64 | 29.50 to 50.28 | 0 |
| F/5, 25 deg | F | 37.90 | 32.02 to 51.08 | 0 |
| F/5, 25 deg | G | 38.43 | 30.24 to 47.94 | 0 |
| F/5, 25 deg | K | 36.38 | 27.71 to 47.92 | 0 |

| Comparison | New problem | median change of the RMS | lower / equal / higher |
|---|---|---|---|
| F / D | F/4, 20 deg | -4.1 % [-10.3 %, +1.7 %] | 44 / 0 / 31 |
| F / D | F/5, 25 deg | +2.7 % [-2.6 %, +11.9 %] | 32 / 0 / 43 |
| G / F | F/4, 20 deg | -10.9 % [-18.4 %, -2.9 %] | 52 / 0 / 23 |
| G / F | F/5, 25 deg | +2.2 % [-8.6 %, +8.6 %] | 37 / 0 / 38 |
| K / F | F/4, 20 deg | -2.3 % [-4.1 %, +6.1 %] | 41 / 0 / 34 |
| K / F | F/5, 25 deg | -5.8 % [-9.5 %, -2.5 %] | 48 / 0 / 27 |
| G / D | F/4, 20 deg | -18.7 % [-23.0 %, -7.0 %] | 51 / 0 / 24 |
| G / D | F/5, 25 deg | +2.2 % [-6.9 %, +9.5 %] | 34 / 0 / 41 |
| K / D | F/4, 20 deg | -3.3 % [-5.8 %, +0.7 %] | 43 / 0 / 32 |
| K / D | F/5, 25 deg | -4.1 % [-10.8 %, +3.0 %] | 43 / 0 / 32 |

## How well the model predicts during the run (medians over the replicates)

Every design was predicted before being simulated. Chosen: by the model. Free: taken at random from the proposals. Error of the RMS spot: median of |log10 predicted - log10 simulated|.

| New problem | Strategy | designs | feasible | distortion limit met | that limit predicted right | rank correlation of the RMS | error of the RMS |
|---|---|---|---|---|---|---|---|
| F/4, 20 deg | D | chosen | 80 % | 82 % | 82 % | 0.87 | 0.016 |
| F/4, 20 deg | D | free | 27 % | 41 % | 73 % | 0.62 | 0.103 |
| F/4, 20 deg | F | chosen | 82 % | 83 % | 83 % | 0.90 | 0.019 |
| F/4, 20 deg | F | free | 25 % | 39 % | 79 % | 0.60 | 0.108 |
| F/4, 20 deg | G | chosen | 57 % | 61 % | 70 % | 0.46 | 0.152 |
| F/4, 20 deg | G | free | 25 % | 38 % | 79 % | 0.55 | 0.161 |
| F/4, 20 deg | K | chosen | 82 % | 84 % | 84 % | 0.90 | 0.020 |
| F/4, 20 deg | K | free | 26 % | 40 % | 79 % | 0.68 | 0.093 |
| F/5, 25 deg | D | chosen | 76 % | 78 % | 78 % | 0.91 | 0.027 |
| F/5, 25 deg | D | free | 31 % | 42 % | 74 % | 0.64 | 0.104 |
| F/5, 25 deg | F | chosen | 76 % | 77 % | 77 % | 0.93 | 0.028 |
| F/5, 25 deg | F | free | 27 % | 39 % | 80 % | 0.67 | 0.102 |
| F/5, 25 deg | G | chosen | 57 % | 61 % | 70 % | 0.48 | 0.161 |
| F/5, 25 deg | G | free | 26 % | 36 % | 79 % | 0.59 | 0.155 |
| F/5, 25 deg | K | chosen | 71 % | 73 % | 73 % | 0.92 | 0.029 |
| F/5, 25 deg | K | free | 27 % | 38 % | 77 % | 0.74 | 0.088 |

## Checks

- Simulations per run: 1000 to 1000; runs: 600.
- Median seconds per run, 8 runs at once: D 22.3, F 22.2, G 28.0, K 47.1.
- Standard deviation of the paired differences: H5 F4 0.072, H5 25deg 0.045, H6 F4 0.055, H6 25deg 0.052, H7 F4 0.065, H7 25deg 0.037.
- Source runs: 75; median HV 0.3394; fronts of 310 to 2288 designs.
