# Study of error levels: checks decided after the results

Not pre-registered. All numbers come from `scripts/posthoc_levels.py`.

## Samples with a failed ray

- L x4, replicate 9, track <= 45 mm, measured 'own': 97 samples.
- R x4, replicate 9, track <= 45 mm, measured 'own': 101 samples.

2250 final scores in total; 2 of those listed are at the level the strategy worked for. A failed sample counts as an infinite spot, so it raises the P90 only if more than one in ten fail.

## What choosing by the built lens is worth

L against the design with the best nominal spot of the same search (track <= 60 mm, unseen samples). The choice costs 10 % of the units left after the nominal runs.

| Level | best nominal: spot | its P90 | L: spot | its P90 | change | lower / equal / higher |
|---|---|---|---|---|---|---|
| x1 | 6.005 | 7.955 | 6.177 | 6.880 | -1.7 % [-8.0 %, +0.0 %] | 15 / 9 / 1 |
| x2 | 6.005 | 11.509 | 6.235 | 9.205 | -15.2 % [-28.3 %, -4.4 %] | 22 / 1 / 2 |
| x4 | 6.005 | 20.730 | 7.778 | 13.409 | -33.0 % [-43.6 %, -21.0 %] | 24 / 1 / 0 |

## L against S

| Level | Change | Counts | p Wilcoxon | p permutation |
|---|---|---|---|---|
| x1 | -11.8 % [-17.4 %, -4.0 %] | 22 / 0 / 3 | 0.00055 | 0.00098 |
| x2 | -2.7 % [-12.0 %, -0.7 %] | 18 / 0 / 7 | 0.023 | 0.035 |
| x4 | -4.3 % [-8.0 %, -1.1 %] | 19 / 1 / 5 | 0.0098 | 0.018 |

The p values are not corrected for several tests.
