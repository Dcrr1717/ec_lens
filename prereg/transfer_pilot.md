# Pilot of the reuse study: settings compared

Base seed 9301, 5 replicates per target. Mean HV at 1 000 simulations. Not a result: it only chooses the settings (the highest mean over both targets, in bold). Written by `scripts/pilot_transfer.py`.

## A

| Setting | F4 | 25deg | both |
|---|---|---|---|
| pop 20, offspring 5 | 0.0286 | 0.0194 | 0.0240 |
| pop 20, offspring 10 | 0.0200 | 0.0250 | 0.0225 |
| pop 20, offspring 20 | 0.0186 | 0.0117 | 0.0151 |
| pop 30, offspring 5 | 0.0108 | 0.0206 | 0.0157 |
| pop 30, offspring 10 | 0.0282 | 0.0238 | 0.0260 |
| **pop 30, offspring 30** | **0.0277** | **0.0383** | **0.0330** |
| pop 50, offspring 5 | 0.0364 | 0.0225 | 0.0295 |
| pop 50, offspring 10 | 0.0151 | 0.0380 | 0.0265 |
| pop 50, offspring 50 | 0.0246 | 0.0236 | 0.0241 |
| pop 100, offspring 5 | 0.0084 | 0.0217 | 0.0150 |
| pop 100, offspring 10 | 0.0199 | 0.0232 | 0.0216 |
| pop 100, offspring 100 | 0.0195 | 0.0181 | 0.0188 |

## B

| Setting | F4 | 25deg | both |
|---|---|---|---|
| pop 20, share 0.5, offspring 10 | 0.0057 | 0.0437 | 0.0247 |
| pop 20, share 0.5, offspring 20 | 0.0490 | 0.0541 | 0.0515 |
| **pop 20, share 1.0, offspring 10** | **0.0427** | **0.0905** | **0.0666** |
| pop 20, share 1.0, offspring 20 | 0.0257 | 0.0663 | 0.0460 |
| pop 50, share 0.5, offspring 10 | 0.0558 | 0.0688 | 0.0623 |
| pop 50, share 0.5, offspring 50 | 0.0520 | 0.0595 | 0.0558 |
| pop 50, share 1.0, offspring 10 | 0.0407 | 0.0619 | 0.0513 |
| pop 50, share 1.0, offspring 50 | 0.0434 | 0.0550 | 0.0492 |
| pop 100, share 0.5, offspring 10 | 0.0216 | 0.0599 | 0.0408 |
| pop 100, share 0.5, offspring 100 | 0.0000 | 0.0517 | 0.0259 |
| pop 100, share 1.0, offspring 10 | 0.0632 | 0.0592 | 0.0612 |
| pop 100, share 1.0, offspring 100 | 0.0423 | 0.0775 | 0.0599 |

## C

| Setting | F4 | 25deg | both |
|---|---|---|---|
| pop 20, depth 1, batch 10 | 0.0352 | 0.0454 | 0.0403 |
| pop 20, depth 1, batch 20 | 0.0361 | 0.0161 | 0.0261 |
| pop 20, depth 10, batch 10 | 0.0241 | 0.0456 | 0.0349 |
| pop 20, depth 10, batch 20 | 0.0427 | 0.0209 | 0.0318 |
| pop 50, depth 1, batch 10 | 0.0060 | 0.0289 | 0.0175 |
| pop 50, depth 1, batch 20 | 0.0314 | 0.0396 | 0.0355 |
| pop 50, depth 10, batch 10 | 0.0292 | 0.0355 | 0.0324 |
| pop 50, depth 10, batch 20 | 0.0220 | 0.0244 | 0.0232 |
| pop 100, depth 1, batch 10 | 0.0291 | 0.0369 | 0.0330 |
| pop 100, depth 1, batch 20 | 0.0345 | 0.0373 | 0.0359 |
| **pop 100, depth 10, batch 10** | **0.0374** | **0.0565** | **0.0470** |
| pop 100, depth 10, batch 20 | 0.0273 | 0.0410 | 0.0341 |

## D

| Setting | F4 | 25deg | both |
|---|---|---|---|
| pop 20, depth 1, share 0.5, batch 10 | 0.0706 | 0.1043 | 0.0874 |
| pop 20, depth 1, share 1.0, batch 10 | 0.0254 | 0.0967 | 0.0611 |
| pop 20, depth 10, share 0.5, batch 10 | 0.0168 | 0.0996 | 0.0582 |
| pop 20, depth 10, share 1.0, batch 10 | 0.0310 | 0.0406 | 0.0358 |
| pop 50, depth 1, share 0.5, batch 10 | 0.0622 | 0.1408 | 0.1015 |
| pop 50, depth 1, share 1.0, batch 10 | 0.0787 | 0.1210 | 0.0999 |
| pop 50, depth 10, share 0.5, batch 10 | 0.0238 | 0.0765 | 0.0501 |
| pop 50, depth 10, share 1.0, batch 10 | 0.0446 | 0.0881 | 0.0664 |
| pop 100, depth 1, share 0.5, batch 10 | 0.0990 | 0.0741 | 0.0865 |
| **pop 100, depth 1, share 1.0, batch 10** | **0.1146** | **0.1354** | **0.1250** |
| pop 100, depth 10, share 0.5, batch 10 | 0.0359 | 0.1099 | 0.0729 |
| pop 100, depth 10, share 1.0, batch 10 | 0.0747 | 0.1133 | 0.0940 |

## E

| Setting | F4 | 25deg | both |
|---|---|---|---|
| pop 20, depth 1, share 0.5, batch 10 | 0.1060 | 0.1052 | 0.1056 |
| pop 20, depth 1, share 1.0, batch 10 | 0.0336 | 0.1096 | 0.0716 |
| pop 20, depth 10, share 0.5, batch 10 | 0.0378 | 0.0883 | 0.0630 |
| pop 20, depth 10, share 1.0, batch 10 | 0.0555 | 0.1230 | 0.0893 |
| pop 50, depth 1, share 0.5, batch 10 | 0.0734 | 0.1662 | 0.1198 |
| pop 50, depth 1, share 1.0, batch 10 | 0.0685 | 0.0989 | 0.0837 |
| pop 50, depth 10, share 0.5, batch 10 | 0.1041 | 0.1427 | 0.1234 |
| pop 50, depth 10, share 1.0, batch 10 | 0.0554 | 0.0885 | 0.0720 |
| pop 100, depth 1, share 0.5, batch 10 | 0.0943 | 0.1120 | 0.1032 |
| **pop 100, depth 1, share 1.0, batch 10** | **0.1481** | **0.1092** | **0.1287** |
| pop 100, depth 10, share 0.5, batch 10 | 0.0275 | 0.0983 | 0.0629 |
| pop 100, depth 10, share 1.0, batch 10 | 0.0466 | 0.0832 | 0.0649 |
