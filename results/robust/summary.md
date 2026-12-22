# Robustness study: results

25 replicates, 1 000 000 units per strategy and replicate, tolerances of `ToleranceModel`, score on 10 000 unseen samples. All numbers come from `scripts/analyse_robust.py`.

## P90 of the RMS spot (um), median [quartiles] over the replicates

| Strategy | track <= 45 mm | track <= 50 mm | track <= 55 mm | track <= 60 mm | track <= 70 mm |
|---|---|---|---|---|---|
| N | 36.296 [34.164, 39.327] | 15.238 [14.409, 17.068] | 8.904 [8.744, 10.229] | 8.480 [7.713, 8.877] | 8.480 [7.713, 8.877] |
| S | 36.044 [34.243, 38.358] | 15.535 [14.409, 16.885] | 8.865 [8.410, 10.229] | 8.427 [7.713, 8.843] | 8.427 [7.713, 8.843] |
| R | 33.414 [31.915, 36.147] | 13.134 [11.797, 16.029] | 8.396 [7.351, 8.793] | 7.634 [7.069, 8.449] | 7.634 [7.069, 8.449] |
| L | 33.414 [31.915, 36.147] | 12.880 [11.797, 15.565] | 8.427 [7.144, 8.746] | 7.697 [6.919, 8.625] | 7.697 [6.919, 8.625] |
| R_mean | 33.793 [32.183, 35.914] | 13.075 [11.912, 16.029] | 8.543 [7.346, 8.869] | 7.617 [7.109, 8.772] | 7.617 [7.109, 8.772] |
| R_cvar | 33.438 [31.962, 35.882] | 13.075 [11.797, 16.029] | 8.358 [7.346, 8.748] | 7.609 [7.056, 8.427] | 7.609 [7.056, 8.427] |
| R_all | 37.997 [36.735, 41.775] | 16.966 [15.274, 18.478] | 9.381 [8.744, 10.122] | 8.486 [7.707, 9.204] | 8.486 [7.707, 9.204] |

## Pre-registered tests at track <= 60 mm

Ratio of P90 values per replicate: median change [95 % bootstrap interval]. Counts: replicates in which the first strategy is lower / equal / higher.

| Test | Comparison | Change | Counts | p | p (Holm) | Outcome |
|---|---|---|---|---|---|---|
| T1 | S against N | +0.0 % [+0.0 %, +0.0 %] | 6 / 12 / 7 | 0.97 | 1 | not supported (no significant difference) |
| T2 | R against S | -2.6 % [-8.4 %, -0.1 %] | 20 / 0 / 5 | 0.0094 | 0.047 | supported, but the reduction is below 5 % (small) |
| T2c | R against L (same search, without the errors) | +0.0 % [-0.3 %, +0.9 %] | 11 / 0 / 14 | 0.38 | 1 | not supported (no significant difference) |
| T2b | L against S | -2.4 % [-7.4 %, -1.1 %] | 22 / 0 / 3 | 0.0025 | 0.015 | supported, but the reduction is below 5 % (small) |
| T3S | S: unseen P90 against the P90 seen while choosing | +0.4 % [-0.9 %, +1.3 %] | 8 / 0 / 17 | 0.38 | 1 | not supported (no significant difference) |
| T3R | R: unseen P90 against the P90 seen while optimising | +0.9 % [-0.5 %, +2.8 %] | 9 / 0 / 16 | 0.028 | 0.11 | not supported (no significant difference) |

Optimising with the errors inside the loop is called worth it only if T2 and T2c are both supported: they are not.

## Descriptive: the same ratios for every track limit

| Comparison | 45 mm | 50 mm | 55 mm | 60 mm | 70 mm |
|---|---|---|---|---|---|
| S / N | +0.0 % [-3.5 %, +0.0 %] | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [+0.0 %, +0.0 %] |
| R / S | -8.9 % [-11.8 %, -0.3 %] | -9.5 % [-18.3 %, -6.1 %] | -6.2 % [-13.3 %, -0.9 %] | -2.6 % [-8.4 %, -0.1 %] | -2.6 % [-8.4 %, -0.1 %] |
| L / S | -8.9 % [-11.5 %, +1.4 %] | -11.3 % [-19.6 %, -6.7 %] | -5.0 % [-15.8 %, -0.7 %] | -2.4 % [-7.4 %, -1.1 %] | -2.4 % [-7.4 %, -1.1 %] |
| R / L | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [-0.4 %, +0.4 %] | +0.0 % [-0.3 %, +1.0 %] | +0.0 % [-0.3 %, +0.9 %] | +0.0 % [-0.3 %, +0.9 %] |
| R_all / S | +0.7 % [-0.5 %, +15.2 %] | +3.9 % [-1.0 %, +17.9 %] | +0.1 % [-0.5 %, +5.3 %] | -0.5 % [-0.8 %, +0.1 %] | -0.5 % [-0.8 %, +0.1 %] |
| R_all / L | +15.3 % [+12.4 %, +16.5 %] | +20.3 % [+12.1 %, +32.4 %] | +12.1 % [+2.3 %, +25.0 %] | +3.5 % [+1.3 %, +12.5 %] | +3.5 % [+1.3 %, +12.5 %] |
| R / R before its last step | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [+0.0 %, +0.5 %] | +0.0 % [+0.0 %, +0.5 %] |

## Descriptive: other tolerances, same designs, track <= 60 mm

| Comparison | half the limits | the model | twice the limits |
|---|---|---|---|
| S / N | +0.4 % [+0.0 %, +1.2 %] | +0.0 % [+0.0 %, +0.0 %] | +0.0 % [-1.3 %, +0.0 %] |
| R / S | -12.8 % [-15.1 %, -1.6 %] | -2.6 % [-8.4 %, -0.1 %] | -0.3 % [-3.5 %, +12.8 %] |
| L / S | -12.1 % [-18.3 %, -1.1 %] | -2.4 % [-7.4 %, -1.1 %] | +1.8 % [-2.6 %, +12.3 %] |
| R / L | +0.1 % [-0.5 %, +3.3 %] | +0.0 % [-0.3 %, +0.9 %] | -0.4 % [-0.9 %, +0.8 %] |
| R_all / S | +0.2 % [-0.3 %, +0.5 %] | -0.5 % [-0.8 %, +0.1 %] | -1.6 % [-2.7 %, -0.1 %] |
| R_all / L | +14.5 % [+1.5 %, +31.0 %] | +3.5 % [+1.3 %, +12.5 %] | -1.4 % [-7.0 %, +2.0 %] |

## Descriptive: nominal spot and spread, track <= 60 mm (medians)

| Strategy | nominal RMS (um) | mean | P90 | CVaR90 | P90 / nominal | track (mm) | designs scored |
|---|---|---|---|---|---|---|---|
| N | 7.044 | 7.688 | 8.480 | 9.013 | 1.137 | 55.516 | 0 |
| S | 7.395 | 7.830 | 8.427 | 8.822 | 1.133 | 55.373 | 937 |
| R | 6.309 | 7.148 | 7.634 | 7.930 | 1.287 | 55.456 | 1381 |
| L | 6.139 | 7.244 | 7.697 | 8.000 | 1.263 | 55.541 | 468 |
| R_mean | 5.890 | 6.814 | 7.617 | 7.931 | 1.442 | 55.663 | 1381 |
| R_cvar | 6.422 | 7.091 | 7.609 | 7.915 | 1.228 | 55.497 | 1381 |
| R_all | 7.389 | 7.948 | 8.486 | 8.983 | 1.124 | 55.681 | 4611 |

## T4 (exploratory): does the risk measure change the design? Track <= 60 mm

Rows: measure used while optimising. Columns: median ratio to the strategy that optimised the measure of the column.

| Optimised | mean | P90 | CVaR90 | same glasses as R |
|---|---|---|---|---|
| R_mean | +0.0 % | +0.4 % | +2.2 % | 18/25 |
| R | +1.3 % | +0.0 % | +0.7 % | 25/25 |
| R_cvar | +2.2 % | -0.4 % | +0.0 % | 24/25 |

## Checks

- Samples with a failed ray in all the final scores: 28.
- Track limits without a design: {'N': 0, 'S': 0, 'R': 0, 'L': 0, 'R_mean': 0, 'R_cvar': 0, 'R_all': 0}.
- Units spent, smallest and largest: N 1000000 to 1000000; S 999947 to 999947; R 998823 to 999964; L 999919 to 999919; R_mean 998830 to 999765; R_cvar 998826 to 999824; R_all 849001 to 999973.
