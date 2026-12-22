# Study of error levels: results

25 replicates, at most 1 000 000 units per strategy, replicate and level. P90 of the RMS spot over 10 000 unseen samples at the level each strategy worked for, refocused and with the image plane turned. All numbers come from `scripts/analyse_levels.py`.

## Pre-registered tests, track <= 60 mm

Median change of the P90 [95 % bootstrap interval]; replicates lower / equal / higher; p after Holm over the seven tests, with the Wilcoxon test and with the permutation test of the mean.

| Comparison | Change | Counts | p Wilcoxon | p permutation | both < 0.05 | lower by 5 % or more |
|---|---|---|---|---|---|---|
| R/L x1 | +0.0 % [-0.4 %, +0.6 %] | 11 / 0 / 14 | 0.95 | 0.28 | no | no |
| R/S x1 | -8.6 % [-13.7 %, -2.9 %] | 21 / 0 / 4 | 0.017 | 0.032 | yes | yes |
| R/L x2 | -0.3 % [-2.0 %, +0.4 %] | 16 / 0 / 9 | 0.95 | 0.87 | no | no |
| R/S x2 | -2.2 % [-11.7 %, +0.1 %] | 16 / 0 / 9 | 0.25 | 0.28 | no | no |
| R/L x4 | -0.7 % [-1.5 %, +0.1 %] | 17 / 0 / 8 | 0.9 | 0.91 | no | no |
| R/S x4 | -4.8 % [-7.6 %, -1.8 %] | 21 / 0 / 4 | 0.057 | 0.18 | no | no |
| H3: R/L at x4 divided by R/L at x1 | -1.3 % [-4.2 %, -0.0 %] | 18 / 0 / 7 | 0.057 | 0.06 | no | no |

- H1 (at x1, R and L differ by less than 5 %: the interval lies inside +-5 %): supported.
- H2 (at x4, R is lower than L by 5 % or more, both tests significant): not supported.
- H3 (the advantage of R over L grows from x1 to x4, both tests significant): not supported.
- Decision rule, optimising with the errors is worth it: x1: no; x2: no; x4: no.

## P90 (um), median [quartiles] over the replicates

| Level | Strategy | track <= 45 mm | track <= 50 mm | track <= 55 mm | track <= 60 mm | track <= 70 mm |
|---|---|---|---|---|---|---|
| x1 | S | 36.858 [35.265, 38.141] | 14.648 [12.980, 16.666] | 8.528 [8.122, 9.356] | 8.269 [7.304, 9.205] | 8.269 [7.304, 9.205] |
| x1 | L | 34.980 [31.211, 37.866] | 12.187 [11.351, 13.184] | 7.988 [6.920, 8.339] | 6.880 [6.600, 8.000] | 6.880 [6.600, 8.000] |
| x1 | R | 35.037 [31.221, 37.443] | 12.322 [11.314, 14.447] | 7.976 [6.817, 8.414] | 7.317 [6.652, 8.228] | 7.317 [6.652, 8.228] |
| x2 | S | 40.517 [38.163, 43.431] | 16.431 [15.057, 19.200] | 10.370 [10.006, 10.902] | 10.264 [9.562, 10.356] | 10.264 [9.562, 10.356] |
| x2 | L | 38.284 [35.699, 46.210] | 14.314 [13.243, 16.930] | 9.841 [9.229, 10.660] | 9.205 [8.278, 10.006] | 9.205 [8.278, 10.006] |
| x2 | R | 37.171 [35.895, 39.638] | 13.881 [13.285, 17.167] | 9.668 [9.161, 10.378] | 9.267 [8.556, 10.260] | 9.267 [8.556, 10.260] |
| x4 | S | 44.222 [42.982, 49.718] | 21.861 [20.992, 23.829] | 14.738 [14.274, 15.130] | 14.274 [13.710, 14.674] | 14.274 [13.710, 14.674] |
| x4 | L | 45.965 [42.456, 52.287] | 19.440 [18.855, 21.928] | 14.045 [13.386, 14.815] | 13.409 [12.229, 13.826] | 13.409 [12.229, 13.826] |
| x4 | R | 44.684 [42.026, 51.307] | 19.192 [18.382, 21.888] | 13.867 [13.434, 13.959] | 13.484 [12.331, 13.615] | 13.484 [12.331, 13.615] |

## Descriptive: every track limit

| Level | Comparison | 45 mm | 50 mm | 55 mm | 60 mm | 70 mm |
|---|---|---|---|---|---|---|
| x1 | R / L | -0.1 % [-0.2 %, +0.0 %] | +0.0 % [-0.3 %, +0.3 %] | +0.6 % [-0.2 %, +1.6 %] | +0.0 % [-0.4 %, +0.6 %] | +0.0 % [-0.4 %, +0.6 %] |
| x1 | R / S | -5.7 % [-9.8 %, -3.2 %] | -10.3 % [-20.4 %, -2.6 %] | -7.4 % [-13.0 %, -2.5 %] | -8.6 % [-13.7 %, -2.9 %] | -8.6 % [-13.7 %, -2.9 %] |
| x1 | L / S | -5.6 % [-9.3 %, -3.2 %] | -10.0 % [-20.2 %, -5.9 %] | -10.5 % [-14.9 %, -4.1 %] | -11.8 % [-17.4 %, -4.0 %] | -11.8 % [-17.4 %, -4.0 %] |
| x2 | R / L | +0.0 % [-0.5 %, +1.3 %] | -0.2 % [-1.2 %, +0.1 %] | -0.5 % [-3.4 %, +0.4 %] | -0.3 % [-2.0 %, +0.4 %] | -0.3 % [-2.0 %, +0.4 %] |
| x2 | R / S | -7.7 % [-12.3 %, -2.0 %] | -9.8 % [-16.7 %, -3.2 %] | -4.9 % [-10.1 %, -0.5 %] | -2.2 % [-11.7 %, +0.1 %] | -2.2 % [-11.7 %, +0.1 %] |
| x2 | L / S | -4.1 % [-9.2 %, +1.4 %] | -8.8 % [-16.4 %, -4.4 %] | -3.0 % [-7.3 %, -0.4 %] | -2.7 % [-12.0 %, -0.7 %] | -2.7 % [-12.0 %, -0.7 %] |
| x4 | R / L | -0.7 % [-1.9 %, -0.0 %] | -1.6 % [-2.6 %, -0.4 %] | -0.6 % [-1.7 %, +0.2 %] | -0.7 % [-1.5 %, +0.1 %] | -0.7 % [-1.5 %, +0.1 %] |
| x4 | R / S | -2.2 % [-7.2 %, +0.4 %] | -8.6 % [-13.3 %, -4.0 %] | -6.4 % [-10.3 %, -1.8 %] | -4.8 % [-7.6 %, -1.8 %] | -4.8 % [-7.6 %, -1.8 %] |
| x4 | L / S | +0.0 % [-3.4 %, +0.9 %] | -8.2 % [-11.9 %, -1.0 %] | -4.9 % [-9.6 %, -0.2 %] | -4.3 % [-8.0 %, -1.1 %] | -4.3 % [-8.0 %, -1.1 %] |

## Descriptive: other compensators, track <= 60 mm

Same designs. The last column also moves the last lens sideways (2 000 samples).

| Level | Comparison | refocus only | + turn of the image plane (main) | + last lens |
|---|---|---|---|---|
| x1 | R / L | +0.1 % [-0.9 %, +4.4 %] | +0.0 % [-0.4 %, +0.6 %] | +0.8 % [+0.1 %, +1.5 %] |
| x1 | R / S | -5.3 % [-14.7 %, -0.8 %] | -8.6 % [-13.7 %, -2.9 %] | -11.1 % [-16.3 %, -0.6 %] |
| x2 | R / L | -0.4 % [-2.0 %, +1.1 %] | -0.3 % [-2.0 %, +0.4 %] | +0.4 % [-0.5 %, +2.4 %] |
| x2 | R / S | -2.5 % [-11.5 %, +0.7 %] | -2.2 % [-11.7 %, +0.1 %] | -3.7 % [-12.7 %, -0.1 %] |
| x4 | R / L | -1.4 % [-2.6 %, +0.4 %] | -0.7 % [-1.5 %, +0.1 %] | -0.9 % [-1.4 %, +1.9 %] |
| x4 | R / S | -4.4 % [-8.5 %, -1.6 %] | -4.8 % [-7.6 %, -1.8 %] | -5.5 % [-10.2 %, -1.7 %] |

Median P90 (um) with each set of compensators:

| Level | Strategy | refocus only | + turn of the image plane | the same, 2 000 samples | + last lens |
|---|---|---|---|---|---|
| x1 | S | 8.766 | 8.269 | 8.306 | 7.935 |
| x1 | L | 7.481 | 6.880 | 6.912 | 6.555 |
| x1 | R | 7.726 | 7.317 | 7.325 | 7.075 |
| x2 | S | 11.058 | 10.264 | 10.307 | 9.521 |
| x2 | L | 10.715 | 9.205 | 9.255 | 8.138 |
| x2 | R | 10.382 | 9.267 | 9.324 | 8.391 |
| x4 | S | 16.133 | 14.274 | 14.415 | 12.690 |
| x4 | L | 15.342 | 13.409 | 13.512 | 11.683 |
| x4 | R | 15.313 | 13.484 | 13.632 | 11.867 |

## Descriptive: the design made for one level, measured at another (track <= 60 mm)

Median P90 (um). Rows: level the strategy worked for.

| Strategy | made for | at x1 | at x2 | at x4 |
|---|---|---|---|---|
| S | x1 | 8.269 | 10.352 | 15.910 |
| S | x2 | 8.528 | 10.264 | 14.274 |
| S | x4 | 9.345 | 10.388 | 14.274 |
| L | x1 | 6.880 | 9.280 | 14.659 |
| L | x2 | 7.062 | 9.205 | 14.329 |
| L | x4 | 8.251 | 9.517 | 13.409 |
| R | x1 | 7.317 | 9.504 | 16.212 |
| R | x2 | 7.327 | 9.267 | 14.025 |
| R | x4 | 9.205 | 10.206 | 13.484 |

## Descriptive: what the designs look like, track <= 60 mm (medians)

| Level | Strategy | nominal spot (um) | P90 / nominal | P90 seen while choosing | unseen / seen | designs measured | same glasses as L |
|---|---|---|---|---|---|---|---|
| x1 | S | 7.014 | 1.132 | 8.277 | 1.001 | 937 | 4/25 |
| x1 | L | 6.177 | 1.096 | 6.907 | 1.002 | 468 | 25/25 |
| x1 | R | 6.374 | 1.177 | 7.254 | 1.007 | 568 | 17/25 |
| x2 | S | 7.969 | 1.252 | 10.072 | 1.001 | 937 | 5/25 |
| x2 | L | 6.235 | 1.309 | 8.923 | 1.012 | 468 | 25/25 |
| x2 | R | 6.838 | 1.290 | 9.263 | 1.016 | 568 | 16/25 |
| x4 | S | 8.895 | 1.605 | 14.097 | 1.016 | 937 | 9/25 |
| x4 | L | 7.778 | 1.644 | 13.144 | 1.011 | 468 | 25/25 |
| x4 | R | 8.807 | 1.573 | 13.094 | 1.017 | 568 | 17/25 |

R against its own design before the last step (unseen P90, track <= 60 mm):

- x1: +0.0 % [-0.1 %, +0.1 %], replicates 9 / 4 / 12.
- x2: -0.2 % [-0.6 %, +0.0 %], replicates 15 / 2 / 8.
- x4: -1.5 % [-1.8 %, -1.1 %], replicates 21 / 2 / 2.

## Descriptive: nominal quality against built quality, track <= 60 mm

Among the designs whose P90 each run of L measured (64 samples): the one with the best nominal spot and the one with the best P90. Medians (um).

| Level | best nominal: spot | its P90 | best P90: spot | its P90 | designs on the front |
|---|---|---|---|---|---|
| x1 | 6.005 | 8.044 | 6.177 | 6.907 | 2 |
| x2 | 6.005 | 11.204 | 6.235 | 8.923 | 14 |
| x4 | 6.005 | 20.434 | 7.778 | 13.144 | 5 |

## Checks

- Samples with a failed ray in all the final scores: 198.
- Track limits without a design: 0.
- Units spent, smallest and largest: S x1 999947 to 999947; S x2 999947 to 999947; S x4 999947 to 999947; L x1 999919 to 999919; L x2 999919 to 999919; L x4 999919 to 999919; R x1 983076 to 999928; R x2 992701 to 999983; R x4 993383 to 999999.
