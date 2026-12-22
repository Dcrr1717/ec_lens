# Exploration: does the nominal spot predict the built lens?

153 different designs of the first robustness study (track <= 60 mm), all of them chosen for x1. Nothing was optimised. 2 000 samples per design; 400 where the last lens moves.

| Errors | Compensators | P90 / nominal spot (median) | rank correlation of nominal spot and P90 | median P90 (um) |
|---|---|---|---|---|
| x1 | refocus | 1.25 | +0.71 | 8.37 |
| x1 | + turn of the image plane | 1.16 | +0.83 | 7.75 |
| x1 | + last lens | 1.09 | +0.95 | 7.06 |
| x2 | refocus | 1.79 | +0.09 | 11.09 |
| x2 | + turn of the image plane | 1.56 | +0.27 | 9.59 |
| x2 | + last lens | 1.32 | +0.66 | 8.68 |
| x4 | refocus | 3.14 | -0.19 | 19.79 |
| x4 | + turn of the image plane | 2.59 | -0.17 | 16.26 |
| x4 | + last lens | 1.98 | -0.05 | 12.99 |

With 25 replicates, the first study could see a difference between R and L of about 1.5 % (80 % power, before the correction for several tests).
