# Node2 Z parity at HWP 22.8: QWP 193 vs 196, ABBA order test

Generated 2026-11-18 17:01:18 by `S:/p20/analyse.py`. parity_11 single-node, blocks of 50 heralds; RIDs A 41434, B 41437.

**Result (11-18 reporting order; the GLM below is a secondary check):** 193 - 196 per scan: -0.040 +- 0.067 in A and -0.020 +- 0.070 in B (same sign); repeatability at identical settings passes for both settings (QWP 193: exact p 0.792, QWP 196: exact p 0.905). By the 11-18 rule the QWP difference is CONSISTENT across the scans. The QWP effect (the average of the two) is -0.030 +- 0.048 (z -0.62, 95% [-0.125, +0.065]): consistent in sign (QWP 196 ahead in both scans) but NOT significant, so neither QWP is resolved as better at this statistics.

First block vs the same-setting last block: A1-A4 -0.120 +- 0.101 (z -1.18), B1-B4 -0.080 +- 0.095 (z -0.85); pooled QWP-balanced first-vs-rest -0.073 +- 0.063 (z -1.17): the first block is NOT systematically better.

## Runs

- Scan A: RID 41434, `000041434-GeneralVariableScan_master_satellite_single_node.h5`, QWP order 193, 196, 196, 193, HWP 22.8, n 50 per block; heralds 200, passes 10725, atom loads 821; iteration 3, progress 98 %; run start 2026-11-18 15:30:34.
  - MW F01 RID 41432: OK, fidelity 0.97, stored 336899000.0 (before 336898000.0), ended 2026-11-18 15:22:25
  - MW F11 RID 41433: OK, fidelity 0.94, stored 339164000.0 (before 339168000.0), ended 2026-11-18 15:30:18
  - the scan ran with f01 336899000.0, f11 339164000.0 (archive); underflow retries per point [0, 0, 0, 0]; skipped points none
- Scan B: RID 41437, `000041437-GeneralVariableScan_master_satellite_single_node.h5`, QWP order 196, 193, 193, 196, HWP 22.8, n 50 per block; heralds 200, passes 9595, atom loads 800; iteration 3, progress 98 %; run start 2026-11-18 16:06:30.
  - MW F01 RID 41435: OK, fidelity 0.96, stored 336901000.0 (before 336899000.0), ended 2026-11-18 15:57:21
  - MW F11 RID 41436: OK, fidelity 0.87, stored 339167000.0 (before 339164000.0), ended 2026-11-18 16:06:09
  - the scan ran with f01 336901000.0, f11 339167000.0 (archive); underflow retries per point [0, 0, 0, 0]; skipped points none

## 1. Blocks in acquisition order

E +- SE with SE = sqrt((1-E^2)/n); CP68 = exact 68 % Clopper-Pearson interval of E (use it near E = 1). Loads: loader records (new atoms in brackets: the rest were found at the first 10 ms check, mostly an atom still trapped). CPU: system-wide, time-weighted mean / max over the block.

| # | block | RID pt | QWP / HWP | start - end | min | n | k(+1) / anti | E +- SE | 68% CP | dark | H/V | passes | loads (new) | exc | confirm | passes/new atom | CPU % | MW11 age min | bounds p/l |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | A1 | 41434 0 | 193 / 22.8 | 15:30:38 - 15:34:58 | 4.3 | 50 | 45 / 5 | +0.800 +- 0.085 | [+0.677, +0.885] | 0.40 | 23/27 | 2886 | 244 (206) | 2886 | 3012 | 14.0 | 23/38 | 0 | exact/exact |
| 2 | A2 | 41434 1 | 196 / 22.8 | 15:34:58 - 15:39:20 | 4.4 | 50 | 48 / 2 | +0.920 +- 0.055 | [+0.820, +0.971] | 0.52 | 28/22 | 2680 | 188 (179) | 2680 | 2793 | 15.0 | 58/63 | 5 | exact/exact |
| 3 | A3 | 41434 2 | 196 / 22.8 | 15:39:20 - 15:43:46 | 4.4 | 50 | 47 / 3 | +0.880 +- 0.067 | [+0.771, +0.945] | 0.58 | 32/18 | 2462 | 227 (181) | 2462 | 2568 | 13.6 | 60/69 | 9 | exact/exact |
| 4 | A4 | 41434 3 | 193 / 22.8 | 15:43:46 - 15:47:32 | 3.8 | 50 | 48 / 2 | +0.920 +- 0.055 | [+0.820, +0.971] | 0.48 | 26/24 | 2697 | 162 (159) | 2697 | 2788 | 17.0 | 61/63 | 13 | exact/exact |
| 5 | B1 | 41437 0 | 196 / 22.8 | 16:06:31 - 16:10:33 | 4.0 | 50 | 46 / 4 | +0.840 +- 0.077 | [+0.723, +0.916] | 0.56 | 28/22 | 2596 | 216 (172) | 2596 | 2701 | 15.1 | 61/74 | 0 | exact/exact |
| 6 | B2 | 41437 1 | 193 / 22.8 | 16:10:33 - 16:14:03 | 3.5 | 50 | 46 / 4 | +0.840 +- 0.077 | [+0.723, +0.916] | 0.66 | 33/17 | 2399 | 239 (200) | 2399 | 2524 | 12.0 | 56/63 | 4 | exact/exact |
| 7 | B3 | 41437 2 | 193 / 22.8 | 16:14:03 - 16:17:13 | 3.2 | 50 | 47 / 3 | +0.880 +- 0.067 | [+0.771, +0.945] | 0.54 | 28/22 | 2111 | 150 (137) | 2111 | 2194 | 15.4 | 56/63 | 8 | exact/exact |
| 8 | B4 | 41437 3 | 196 / 22.8 | 16:17:13 - 16:20:52 | 3.7 | 50 | 48 / 2 | +0.920 +- 0.055 | [+0.820, +0.971] | 0.66 | 31/19 | 2489 | 195 (185) | 2489 | 2602 | 13.5 | 56/64 | 11 | exact/exact |

## 2. Repeatability at identical settings

QWP 193 / HWP 22.8 (blocks A1, A4, B2, B3): homogeneity chi2 1.54 on 3 dof, asymptotic p 0.674, **exact p 0.792** (exact (full enumeration of the 2 x m tables with both margins fixed)); pooled E +0.860. Passes (exact p >= 0.05).

| pair | E difference | SE | z | note |
|---|---|---|---|---|
| A1-A4 | -0.120 | 0.101 | -1.18 |  |
| A1-B2 | -0.040 | 0.114 | -0.35 |  |
| A1-B3 | -0.080 | 0.108 | -0.74 |  |
| A4-B2 | +0.080 | 0.095 | +0.85 |  |
| A4-B3 | +0.040 | 0.087 | +0.46 |  |
| B2-B3 | -0.040 | 0.102 | -0.39 | adjacent repeat (no plate move) |

QWP 196 / HWP 22.8 (blocks A2, A3, B1, B4): homogeneity chi2 1.06 on 3 dof, asymptotic p 0.787, **exact p 0.905** (exact (full enumeration of the 2 x m tables with both margins fixed)); pooled E +0.890. Passes (exact p >= 0.05).

| pair | E difference | SE | z | note |
|---|---|---|---|---|
| A2-A3 | +0.040 | 0.087 | +0.46 | adjacent repeat (no plate move) |
| A2-B1 | +0.080 | 0.095 | +0.85 |  |
| A2-B4 | +0.000 | 0.078 | +0.00 |  |
| A3-B1 | +0.040 | 0.102 | +0.39 |  |
| A3-B4 | -0.040 | 0.087 | -0.46 |  |
| B1-B4 | -0.080 | 0.095 | -0.85 |  |

Context, not pooled (earlier runs at HWP 22.8, n 100, other calibration): 41430 point 1 QWP 196: E +0.920 +- 0.039; 41431 point 1 QWP 193: E +0.940 +- 0.034; 41431 point 2 QWP 196: E +0.720 +- 0.069.

## 3. 193 - 196 per scan

- A: mean(A1, A4) - mean(A2, A3) = -0.040 +- 0.067 (z -0.60, 95% [-0.171, +0.091]); 193 at the edges (positions [1, 4])
- B: mean(B2, B3) - mean(B1, B4) = -0.020 +- 0.070 (z -0.29, 95% [-0.156, +0.116]); 193 in the middle (positions [2, 3])
- consistency, difference of the two: -0.020 +- 0.096 (z -0.21); (193-196 in A) - (193-196 in B)
- average = QWP effect: -0.030 +- 0.048 (z -0.62); average of the two per-scan differences = the QWP effect (each QWP once per position)
- half-difference = edge vs middle: -0.010 +- 0.048 (z -0.21); half the difference of the per-scan differences (193 at the edges in A, in the middle in B) = mean(E | edge positions) - mean(E | middle positions)

In A the 193 blocks are at the edges (positions [1, 4]) and in B in the middle (positions [2, 3]), so each per-scan difference = QWP effect +- an edge-vs-middle effect: their average is the QWP effect, half their difference the edge-vs-middle effect.

## 4. First block

- A1-A4 (first vs last of the scan, same QWP): -0.120 +- 0.101 (z -1.18)
- A1 - mean(A2, A3, A4): -0.107 +- 0.092 (z -1.16); QWP-unbalanced within one scan (the first block has one QWP, the rest are mixed)
- B1-B4 (first vs last of the scan, same QWP): -0.080 +- 0.095 (z -0.85)
- B1 - mean(B2, B3, B4): -0.040 +- 0.086 (z -0.47); QWP-unbalanced within one scan (the first block has one QWP, the rest are mixed)
- pooled first-vs-rest, QWP-balanced over A+B (mean(E | position 1) - mean(E | positions 2-4); QWP-balanced): -0.073 +- 0.063 (z -1.17)
- context (not pooled; other calibration, n 100, QWP/HWP and position confounded): 41430: point 1 E +0.920 vs the later points +0.880, +0.740 (point 1 the best); 41431: point 1 E +0.940 vs the later points +0.720, +0.740 (point 1 the best)

## Conclusion (reporting order)

193 - 196 per scan: -0.040 +- 0.067 in A and -0.020 +- 0.070 in B (same sign); repeatability at identical settings passes for both settings (QWP 193: exact p 0.792, QWP 196: exact p 0.905). By the 11-18 rule the QWP difference is CONSISTENT across the scans. The QWP effect (the average of the two) is -0.030 +- 0.048 (z -0.62, 95% [-0.125, +0.065]): consistent in sign (QWP 196 ahead in both scans) but NOT significant, so neither QWP is resolved as better at this statistics.

First block vs the same-setting last block: A1-A4 -0.120 +- 0.101 (z -1.18), B1-B4 -0.080 +- 0.095 (z -0.85); pooled QWP-balanced first-vs-rest -0.073 +- 0.063 (z -1.17): the first block is NOT systematically better.

Rule: 'consistent' only if both per-scan 193-196 differences have the same sign and neither repeatability test (the per-setting homogeneity, exact conditional p) is below 0.05.

## 5. Secondary check: contrasts on block E and the pre-registered GLM

Balance cancels only effects that are the same in both scans and constant or linear in position; a step change or a nonlinear drift is not removed.

| contrast | value | SE | z | p | 95% interval | definition |
|---|---|---|---|---|---|---|
| QWP | -0.030 | 0.048 | -0.62 | 0.534 | [-0.125, +0.065] | mean(E | QWP 193) - mean(E | QWP 196); each QWP once per position over A+B, so position effects cancel |
| QWP_within_A | -0.040 | 0.067 | -0.60 | 0.549 | [-0.171, +0.091] | within scan A: mean(E | 193) - mean(E | 196) |
| QWP_within_B | -0.020 | 0.070 | -0.29 | 0.774 | [-0.156, +0.116] | within scan B: mean(E | 193) - mean(E | 196) |
| QWP_A_minus_B | -0.020 | 0.096 | -0.21 | 0.836 | [-0.209, +0.169] | consistency: (193-196 in A) - (193-196 in B) |
| EDGE_vs_MIDDLE | -0.010 | 0.048 | -0.21 | 0.836 | [-0.105, +0.085] | half the difference of the per-scan 193-196 differences; with 193 at the edges in A and in the middle in B = mean(E | positions 1, 4) - mean(E | 2, 3) |
| FIRST | -0.073 | 0.063 | -1.17 | 0.243 | [-0.196, +0.050] | mean(E | position 1) - mean(E | positions 2-4); QWP-balanced |
| FIRST_QWP193 | -0.080 | 0.093 | -0.86 | 0.391 | [-0.263, +0.103] | within QWP 193: position 1 minus positions 2-4 |
| FIRST_QWP196 | -0.067 | 0.084 | -0.79 | 0.428 | [-0.231, +0.098] | within QWP 196: position 1 minus positions 2-4 |
| DRIFT | +0.030 | 0.022 | +1.37 | 0.170 | [-0.013, +0.073] | linear position slope (contrast -3,-1,1,3 within each scan, averaged over scans): E change per block |
| DRIFT_A | +0.032 | 0.032 | +1.01 | 0.312 | [-0.030, +0.094] | linear position slope within scan A (contrast -3,-1,1,3 / 10): E change per block |
| DRIFT_B | +0.028 | 0.030 | +0.93 | 0.353 | [-0.031, +0.087] | linear position slope within scan B (contrast -3,-1,1,3 / 10): E change per block |
| SCAN | +0.010 | 0.048 | +0.21 | 0.836 | [-0.085, +0.105] | mean(scan A) - mean(scan B) |
| REPEAT_A2_A3 | +0.040 | 0.087 | +0.46 | 0.646 | [-0.131, +0.211] | A2 - A3 (both QWP 196; the second without a plate move) |
| REPEAT_B2_B3 | -0.040 | 0.102 | -0.39 | 0.695 | [-0.240, +0.160] | B2 - B3 (both QWP 193; the second without a plate move) |

Correlations between contrast estimates (sum c_i c_j SE^2 / (SE_i SE_j)): QWP~FIRST +0.02, QWP~DRIFT -0.08, QWP~SCAN +0.03, FIRST~DRIFT -0.83, FIRST~SCAN +0.09, DRIFT~SCAN -0.01. FIRST and DRIFT are NOT orthogonal: a linear drift s per block shows up as FIRST = -2 s, and a pure first-point step d as DRIFT = -0.3 d; the GLM below separates them.

### Logistic GLM per herald

logit P(y = +1) = b0 + bQ [QWP=193] + bF [position=1] + bD (position-2.5) + bS [scan B]; 400 heralds, IRLS converged in 8 iterations.

| term | regressor | b | SE | Wald z | p (Wald) | LR chi2 (drop-one, 1 dof) | p (LR) | AME on E | AME SE |
|---|---|---|---|---|---|---|---|---|---|
| b0 | intercept | +2.986 | 0.451 | +6.61 | 0.000 | - | - | - | - |
| bQ | [QWP = 193] | -0.265 | 0.418 | -0.63 | 0.526 | 0.40 | 0.525 | -0.031 | 0.048 |
| bF | [position = 1] | -0.195 | 0.744 | -0.26 | 0.793 | 0.07 | 0.792 | -0.023 | 0.093 |
| bD | (position - 2.5) | +0.194 | 0.319 | +0.61 | 0.544 | 0.37 | 0.542 | +0.023 | 0.037 |
| bS | [scan B] | -0.103 | 0.418 | -0.25 | 0.805 | 0.06 | 0.805 | -0.012 | 0.049 |

Model with bQ only (ignores order): bQ -0.257 +- 0.416 (z -0.62), LR 0.38 (p 0.535), AME -0.030 +- 0.048.

### Homogeneity (Pearson chi2 over the blocks)

- vs a constant E (+0.875): chi2 3.03 on 7 dof, p 0.882
- vs the full GLM: chi2 0.57 on 3 dof, p 0.904 (deviance G2 0.55)

### Pre-registered decision rule (secondary since the 11-18 reporting note)

**QWP optimum by the registered rule: NOT ESTABLISHED**.
Rule: |z_Q| >= 2 in the full GLM AND the 193-196 difference has the same sign within scan A and within scan B.

- |z_Q| = 0.63 < 2 (Wald z of bQ in the full GLM (as pre-registered))
- within-scan 193-196 differences A -0.040, B -0.020 have the same sign
- QWP effect E(193) - E(196) = -0.030 +- 0.048 (95% [-0.125, +0.065]); GLM AME -0.031 (95% [-0.126, +0.064])
- First-point effect: FIRST -0.073 +- 0.063 (z -1.17); GLM bF -0.195 +- 0.744 (z -0.26, LR p 0.792), AME -0.023 +- 0.093
- Drift: DRIFT +0.030 per block (z +1.37); GLM AME +0.023 per block (z +0.61)

QWP vs order, on the same E scale: QWP -0.030 +- 0.048 (z -0.62) against FIRST -0.073 +- 0.063 (z -1.17) and DRIFT +0.030 per block (z +1.37); |FIRST| / |QWP| = 2.4. In the GLM (all four together) bQ z -0.63, bF z -0.26, bD z +0.61, bS z -0.25. By the registered rule the QWP difference is not established once order is accounted for; the estimate and its interval are above.

## Context only (earlier runs, NOT pooled)

| RID | point (position) | scanned | QWP | HWP | n | E +- SE | dark |
|---|---|---|---|---|---|---|---|
| 41430 | 0 (1) | target_780_HWP | 196 | 22.8 | 100 | +0.920 +- 0.039 | 0.59 |
| 41430 | 1 (2) | target_780_HWP | 196 | 25.8 | 100 | +0.880 +- 0.047 | 0.60 |
| 41430 | 2 (3) | target_780_HWP | 196 | 28.8 | 100 | +0.740 +- 0.067 | 0.57 |
| 41431 | 0 (1) | target_780_QWP | 193 | 22.8 | 100 | +0.940 +- 0.034 | 0.57 |
| 41431 | 1 (2) | target_780_QWP | 196 | 22.8 | 100 | +0.720 +- 0.069 | 0.57 |
| 41431 | 2 (3) | target_780_QWP | 199 | 22.8 | 100 | +0.740 +- 0.067 | 0.58 |

## Reconciliation and boundaries

- Scan A: heralds ok; passes ok (by construction); excitation_cycles ok (by construction); first_shot_confirm_tries ok (by construction); atom_loads ok (by construction); atom_check_two_per_load ok; passes_boundaries_ordered ok; loads_boundaries_ordered ok; loads_within_confirm_try_bounds ok; snapshot_consistency ok; last_point_start_monitor_vs_final ok; heralds_at_point_changes ok; left_schedule_lengths ok
  - loads vs confirm-try bounds: A1 198 <= 244 <= 3012; A2 175 <= 188 <= 2793; A3 173 <= 227 <= 2568; A4 158 <= 162 <= 2788
  - passes: pt 0: 0 (exact); pt 1: 2886 (exact); pt 2: 5566 (exact); pt 3: 8028 (exact); pt 4: 10725 (exact)
  - loads: pt 0: 0 (exact); pt 1: 244 (exact); pt 2: 432 (exact); pt 3: 659 (exact); pt 4: 821 (exact)
- Scan B: heralds ok; passes ok (by construction); excitation_cycles ok (by construction); first_shot_confirm_tries ok (by construction); atom_loads ok (by construction); atom_check_two_per_load ok; passes_boundaries_ordered ok; loads_boundaries_ordered ok; loads_within_confirm_try_bounds ok; snapshot_consistency ok; last_point_start_monitor_vs_final ok; heralds_at_point_changes ok; left_schedule_lengths ok
  - loads vs confirm-try bounds: B1 171 <= 216 <= 2701; B2 193 <= 239 <= 2524; B3 138 <= 150 <= 2194; B4 190 <= 195 <= 2602
  - passes: pt 0: 0 (exact); pt 1: 2596 (exact); pt 2: 4995 (exact); pt 3: 7106 (exact); pt 4: 9595 (exact)
  - loads: pt 0: 0 (exact); pt 1: 216 (exact); pt 2: 455 (exact); pt 3: 605 (exact); pt 4: 800 (exact)

## Caveats

- host CPU load per block (monitor, time-weighted mean / max %): A1 23/38, A2 58/63, A3 60/69, A4 61/63, B1 61/74, B2 56/63, B3 56/63, B4 56/64. This is the SYSTEM-WIDE psutil.cpu_percent of the lab PC (every process: analysis or check scripts, screensaver, dashboard), not the worker's own load; host load stretches passes and has raised atom loss before, so compare with the per-block E only as a hint.
- minutes since the scan's MW11 calibration ended, at each block start: A1 0, A2 5, A3 9, A4 13, B1 0, B2 4, B3 8, B4 11. f11 drift since the calibration grows with block position, which is one candidate mechanism for a first-point/order effect.
- SE and GLM assume independent heralds; heralds of one block can share a trapped atom (passes per new atom in the table). The homogeneity test against the full GLM checks for extra-binomial scatter between blocks.
- reporting order (user, 11-18, USER_REPORTING_1118.md): blocks, repeatability at identical settings and the 193-196 difference per scan come first and give the 'consistent' verdict; the GLM and the pre-registered rule (|z_Q| >= 2 AND the same sign within A and B) are a secondary check. The balanced order cancels only effects that are the same in both scans and constant or linear in position.
- atom loads count loader records; parity_11 calls the loader on every pass until a point's first herald, so an atom still in the trap is logged as a load found at the first check: the new-atom count excludes those (and the occasional MOT load caught within the first 10 ms check).
- the earlier 41430/41431 points are context only: different calibration, n 100, and QWP/position confounded.

## Files

- `block_1_A1_QWP193.json`
- `block_1_A1_QWP193_heralds.csv`
- `block_2_A2_QWP196.json`
- `block_2_A2_QWP196_heralds.csv`
- `block_3_A3_QWP196.json`
- `block_3_A3_QWP196_heralds.csv`
- `block_4_A4_QWP193.json`
- `block_4_A4_QWP193_heralds.csv`
- `block_5_B1_QWP196.json`
- `block_5_B1_QWP196_heralds.csv`
- `block_6_B2_QWP193.json`
- `block_6_B2_QWP193_heralds.csv`
- `block_7_B3_QWP193.json`
- `block_7_B3_QWP193_heralds.csv`
- `block_8_B4_QWP196.json`
- `block_8_B4_QWP196_heralds.csv`
- `blocks_summary.csv`
- `order_test.svg`
- `analysis.md`
- `results.json`
