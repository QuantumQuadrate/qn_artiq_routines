# Node1 Z parity at HWP 78.2: QWP 76 vs 73, ABBA order test

Generated 2026-11-18 18:01:05 by `S:/p21/analysis/analyse_order_test.py` (--node Node1). parity_11 single-node, blocks of 50 heralds; RIDs A 41444, B 41447.

**Result (11-18 reporting order; the GLM below is a secondary check):** 76 - 73 per scan: -0.080 +- 0.048 in A and +0.020 +- 0.034 in B (opposite signs); repeatability at identical settings passes for both settings (QWP 73: exact p 0.619, QWP 76: exact p 0.519). By the 11-18 rule the QWP difference is NOT consistent across the scans. The QWP effect (the average of the two) is -0.030 +- 0.029 (z -1.02, 95% [-0.088, +0.028]): neither consistent nor significant; no QWP preference is resolved.

First block vs the same-setting last block: A1-A4 +0.040 +- 0.087 (z +0.46), B1-B4 -0.080 +- 0.055 (z -1.44); pooled QWP-balanced first-vs-rest -0.047 +- 0.042 (z -1.12): the first block is NOT systematically better.

## Runs

- Scan A: RID 41444, `000041444-GeneralVariableScan_master_satellite_single_node.h5`, QWP order 76, 73, 73, 76, HWP 78.2, n 50 per block; heralds 200, passes 9899, atom loads 440; iteration 3, progress 98 %; run start 2026-11-18 17:20:46.
  - MW F01 RID 41442: OK, fidelity 0.97, stored 336852000.0 (before 336851000.0), ended 2026-11-18 17:15:18
  - MW F11 RID 41443: OK, fidelity 0.98, stored 339018000.0 (before 339016000.0), ended 2026-11-18 17:20:35
  - the scan ran with f01 336852000.0, f11 339018000.0 (archive); underflow retries per point [0, 0, 0, 0]; skipped points none
  - dark = AllSPCMs_parity_RO / 0.01 s <= 10000 c/s (t_SPCM_second_shot_Node1, single_atom_threshold_Node1; datasets before archive)
- Scan B: RID 41447, `000041447-GeneralVariableScan_master_satellite_single_node.h5`, QWP order 73, 76, 76, 73, HWP 78.2, n 50 per block; heralds 200, passes 10479, atom loads 293; iteration 3, progress 98 %; run start 2026-11-18 17:44:06.
  - MW F01 RID 41445: OK, fidelity 0.94, stored 336850000.0 (before 336852000.0), ended 2026-11-18 17:38:04
  - MW F11 RID 41446: OK, fidelity 0.96, stored 339017000.0 (before 339018000.0), ended 2026-11-18 17:43:59
  - the scan ran with f01 336850000.0, f11 339017000.0 (archive); underflow retries per point [0, 0, 0, 0]; skipped points none
  - dark = AllSPCMs_parity_RO / 0.01 s <= 10000 c/s (t_SPCM_second_shot_Node1, single_atom_threshold_Node1; datasets before archive)
- Design: QWP 76 (w) vs 73 (c) at HWP 78.2; A 76, 73, 73, 76; B 73, 76, 76, 73; source: state.json order_test. Each scan's scan_sequence1 and HWP are checked against it (a PROBLEM above when they differ).

## 1. Blocks in acquisition order

E +- SE with SE = sqrt((1-E^2)/n); CP68 = exact 68 % Clopper-Pearson interval of E (use it near E = 1). Loads: loader records (new atoms in brackets: the rest were found at the first 10 ms check, mostly an atom still trapped). CPU: system-wide, time-weighted mean / max over the block.

| # | block | RID pt | QWP / HWP | start - end | min | n | k(+1) / anti | E +- SE | 68% CP | dark | H/V | passes | loads (new) | exc | confirm | passes/new atom | CPU % | MW11 age min | bounds p/l |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | A1 | 41444 0 | 76 / 78.2 | 17:20:50 - 17:23:50 | 3.0 | 50 | 48 / 2 | +0.920 +- 0.055 | [+0.820, +0.971] | 0.70 | 37/13 | 2800 | 118 (96) | 2800 | 2819 | 29.2 | 23/49 | 0 | exact/exact |
| 2 | A2 | 41444 1 | 73 / 78.2 | 17:23:50 - 17:26:16 | 2.4 | 50 | 49 / 1 | +0.960 +- 0.040 | [+0.871, +0.993] | 0.50 | 26/24 | 2241 | 102 (84) | 2241 | 2264 | 26.7 | 25/29 | 3 | exact/exact |
| 3 | A3 | 41444 2 | 73 / 78.2 | 17:26:16 - 17:28:52 | 2.6 | 50 | 50 / 0 | +1.000 +- 0.000 | [+0.928, +1.000] | 0.58 | 29/21 | 2224 | 133 (107) | 2224 | 2251 | 20.8 | 26/38 | 6 | exact/approx |
| 4 | A4 | 41444 3 | 76 / 78.2 | 17:28:52 - 17:31:33 | 2.7 | 50 | 47 / 3 | +0.880 +- 0.067 | [+0.771, +0.945] | 0.58 | 30/20 | 2634 | 87 (81) | 2634 | 2652 | 32.5 | 28/31 | 8 | exact/approx |
| 5 | B1 | 41447 0 | 73 / 78.2 | 17:44:10 - 17:47:03 | 2.9 | 50 | 48 / 2 | +0.920 +- 0.055 | [+0.820, +0.971] | 0.60 | 30/20 | 2541 | 74 (72) | 2541 | 2571 | 35.3 | 30/54 | 0 | exact/exact |
| 6 | B2 | 41447 1 | 76 / 78.2 | 17:47:03 - 17:50:07 | 3.1 | 50 | 50 / 0 | +1.000 +- 0.000 | [+0.928, +1.000] | 0.70 | 35/15 | 3129 | 70 (66) | 3129 | 3148 | 47.4 | 29/32 | 3 | exact/exact |
| 7 | B3 | 41447 2 | 76 / 78.2 | 17:50:07 - 17:52:36 | 2.5 | 50 | 49 / 1 | +0.960 +- 0.040 | [+0.871, +0.993] | 0.64 | 31/19 | 2299 | 83 (78) | 2299 | 2315 | 29.5 | 34/40 | 6 | exact/exact |
| 8 | B4 | 41447 3 | 73 / 78.2 | 17:52:36 - 17:55:04 | 2.5 | 50 | 50 / 0 | +1.000 +- 0.000 | [+0.928, +1.000] | 0.66 | 33/17 | 2510 | 66 (63) | 2510 | 2532 | 39.8 | 27/39 | 9 | exact/exact |

## 2. Repeatability at identical settings

QWP 73 / HWP 78.2 (blocks A2, A3, B1, B4): homogeneity chi2 3.72 on 3 dof, asymptotic p 0.293, **exact p 0.619** (exact (full enumeration of the 2 x m tables with both margins fixed)); pooled E +0.970. Passes (exact p >= 0.05).

| pair | E difference | SE | z | note |
|---|---|---|---|---|
| A2-A3 | -0.040 | 0.040 | -1.01 | adjacent repeat (no plate move) |
| A2-B1 | +0.040 | 0.068 | +0.59 |  |
| A2-B4 | -0.040 | 0.040 | -1.01 |  |
| A3-B1 | +0.080 | 0.055 | +1.44 |  |
| A3-B4 | +0.000 | 0.000 | - |  |
| B1-B4 | -0.080 | 0.055 | -1.44 |  |

QWP 76 / HWP 78.2 (blocks A1, A4, B2, B3): homogeneity chi2 3.44 on 3 dof, asymptotic p 0.329, **exact p 0.519** (exact (full enumeration of the 2 x m tables with both margins fixed)); pooled E +0.940. Passes (exact p >= 0.05).

| pair | E difference | SE | z | note |
|---|---|---|---|---|
| A1-A4 | +0.040 | 0.087 | +0.46 |  |
| A1-B2 | -0.080 | 0.055 | -1.44 |  |
| A1-B3 | -0.040 | 0.068 | -0.59 |  |
| A4-B2 | -0.120 | 0.067 | -1.79 |  |
| A4-B3 | -0.080 | 0.078 | -1.03 |  |
| B2-B3 | +0.040 | 0.040 | +1.01 | adjacent repeat (no plate move) |

Context, not pooled (earlier runs at HWP 78.2, n 100, other calibration): 41440 point 2 QWP 76: E +0.940 +- 0.034; 41441 point 1 QWP 73: E +0.940 +- 0.034; 41441 point 2 QWP 76: E +0.940 +- 0.034.

## 3. 76 - 73 per scan

- A: mean(A1, A4) - mean(A2, A3) = -0.080 +- 0.048 (z -1.67, 95% [-0.174, +0.014]); 76 at the edges (positions [1, 4])
- B: mean(B2, B3) - mean(B1, B4) = +0.020 +- 0.034 (z +0.59, 95% [-0.047, +0.087]); 76 in the middle (positions [2, 3])
- consistency, difference of the two: -0.100 +- 0.059 (z -1.70); (76-73 in A) - (76-73 in B)
- average = QWP effect: -0.030 +- 0.029 (z -1.02); average of the two per-scan differences = the QWP effect (each QWP once per position)
- half-difference = edge vs middle: -0.050 +- 0.029 (z -1.70); half the difference of the per-scan differences (76 at the edges in A, in the middle in B) = mean(E | edge positions) - mean(E | middle positions)

In A the 76 blocks are at the edges (positions [1, 4]) and in B in the middle (positions [2, 3]), so each per-scan difference = QWP effect +- an edge-vs-middle effect: their average is the QWP effect, half their difference the edge-vs-middle effect.

## 4. First block

- A1-A4 (first vs last of the scan, same QWP): +0.040 +- 0.087 (z +0.46)
- A1 - mean(A2, A3, A4): -0.027 +- 0.061 (z -0.44); QWP-unbalanced within one scan (the first block has one QWP, the rest are mixed)
- B1-B4 (first vs last of the scan, same QWP): -0.080 +- 0.055 (z -1.44)
- B1 - mean(B2, B3, B4): -0.067 +- 0.057 (z -1.17); QWP-unbalanced within one scan (the first block has one QWP, the rest are mixed)
- pooled first-vs-rest, QWP-balanced over A+B (mean(E | position 1) - mean(E | positions 2-4); QWP-balanced): -0.047 +- 0.042 (z -1.12)
- context (not pooled; other calibration, n 100, QWP/HWP and position confounded): 41440: point 1 E +0.900 vs the later points +0.940, +0.880; 41441: point 1 E +0.940 vs the later points +0.940, +0.880

## Conclusion (reporting order)

76 - 73 per scan: -0.080 +- 0.048 in A and +0.020 +- 0.034 in B (opposite signs); repeatability at identical settings passes for both settings (QWP 73: exact p 0.619, QWP 76: exact p 0.519). By the 11-18 rule the QWP difference is NOT consistent across the scans. The QWP effect (the average of the two) is -0.030 +- 0.029 (z -1.02, 95% [-0.088, +0.028]): neither consistent nor significant; no QWP preference is resolved.

First block vs the same-setting last block: A1-A4 +0.040 +- 0.087 (z +0.46), B1-B4 -0.080 +- 0.055 (z -1.44); pooled QWP-balanced first-vs-rest -0.047 +- 0.042 (z -1.12): the first block is NOT systematically better.

Rule: 'consistent' only if both per-scan 76-73 differences have the same sign and neither repeatability test (the per-setting homogeneity, exact conditional p) is below 0.05.

## 5. Secondary check: contrasts on block E and the pre-registered GLM

Balance cancels only effects that are the same in both scans and constant or linear in position; a step change or a nonlinear drift is not removed.

| contrast | value | SE | z | p | 95% interval | definition |
|---|---|---|---|---|---|---|
| QWP | -0.030 | 0.029 | -1.02 | 0.307 | [-0.088, +0.028] | mean(E | QWP 76) - mean(E | QWP 73); each QWP once per position over A+B, so position effects cancel |
| QWP_within_A | -0.080 | 0.048 | -1.67 | 0.094 | [-0.174, +0.014] | within scan A: mean(E | 76) - mean(E | 73) |
| QWP_within_B | +0.020 | 0.034 | +0.59 | 0.557 | [-0.047, +0.087] | within scan B: mean(E | 76) - mean(E | 73) |
| QWP_A_minus_B | -0.100 | 0.059 | -1.70 | 0.089 | [-0.215, +0.015] | consistency: (76-73 in A) - (76-73 in B) |
| EDGE_vs_MIDDLE | -0.050 | 0.029 | -1.70 | 0.089 | [-0.108, +0.008] | half the difference of the per-scan 76-73 differences; with 76 at the edges in A and in the middle in B = mean(E | positions 1, 4) - mean(E | 2, 3) |
| FIRST | -0.047 | 0.042 | -1.12 | 0.264 | [-0.129, +0.035] | mean(E | position 1) - mean(E | positions 2-4); QWP-balanced |
| FIRST_QWP76 | -0.027 | 0.061 | -0.44 | 0.663 | [-0.147, +0.093] | within QWP 76: position 1 minus positions 2-4 |
| FIRST_QWP73 | -0.067 | 0.057 | -1.17 | 0.242 | [-0.178, +0.045] | within QWP 73: position 1 minus positions 2-4 |
| DRIFT | +0.006 | 0.016 | +0.38 | 0.703 | [-0.025, +0.037] | linear position slope (contrast -3,-1,1,3 within each scan, averaged over scans): E change per block |
| DRIFT_A | -0.008 | 0.026 | -0.30 | 0.762 | [-0.060, +0.044] | linear position slope within scan A (contrast -3,-1,1,3 / 10): E change per block |
| DRIFT_B | +0.020 | 0.017 | +1.17 | 0.242 | [-0.014, +0.054] | linear position slope within scan B (contrast -3,-1,1,3 / 10): E change per block |
| SCAN | -0.030 | 0.029 | -1.02 | 0.307 | [-0.088, +0.028] | mean(scan A) - mean(scan B) |
| REPEAT_A2_A3 | -0.040 | 0.040 | -1.01 | 0.312 | [-0.118, +0.038] | A2 - A3 (both QWP 73; the second without a plate move) |
| REPEAT_B2_B3 | +0.040 | 0.040 | +1.01 | 0.312 | [-0.038, +0.118] | B2 - B3 (both QWP 76; the second without a plate move) |

Correlations between contrast estimates (sum c_i c_j SE^2 / (SE_i SE_j)): QWP~FIRST -0.15, QWP~DRIFT +0.45, QWP~SCAN +0.55, FIRST~DRIFT -0.87, FIRST~SCAN -0.15, DRIFT~SCAN +0.28. FIRST and DRIFT are NOT orthogonal: a linear drift s per block shows up as FIRST = -2 s, and a pure first-point step d as DRIFT = -0.3 d; the GLM below separates them.

### Logistic GLM per herald

logit P(y = +1) = b0 + bQ [QWP=76] + bF [position=1] + bD (position-2.5) + bS [scan B]; 400 heralds, IRLS converged in 9 iterations.

| term | regressor | b | SE | Wald z | p (Wald) | LR chi2 (drop-one, 1 dof) | p (LR) | AME on E | AME SE |
|---|---|---|---|---|---|---|---|---|---|
| b0 | intercept | +4.537 | 0.977 | +4.64 | 0.000 | - | - | - | - |
| bQ | [QWP = 76] | -0.490 | 0.803 | -0.61 | 0.542 | 0.37 | 0.541 | -0.021 | 0.033 |
| bF | [position = 1] | -2.129 | 1.637 | -1.30 | 0.194 | 2.05 | 0.152 | -0.172 | 0.238 |
| bD | (position - 2.5) | -0.585 | 0.615 | -0.95 | 0.342 | 0.98 | 0.321 | -0.025 | 0.028 |
| bS | [scan B] | +0.490 | 0.803 | +0.61 | 0.542 | 0.37 | 0.541 | +0.021 | 0.033 |

Model with bQ only (ignores order): bQ -0.708 +- 0.714 (z -0.99), LR 1.04 (p 0.307), AME -0.030 +- 0.030.

### Homogeneity (Pearson chi2 over the blocks)

- vs a constant E (+0.955): chi2 8.07 on 7 dof, p 0.326
- vs the full GLM: chi2 4.45 on 3 dof, p 0.217 (deviance G2 5.87)

### Pre-registered decision rule (secondary since the 11-18 reporting note)

**QWP optimum by the registered rule: NOT ESTABLISHED**.
Rule: |z_Q| >= 2 in the full GLM AND the 76-73 difference has the same sign within scan A and within scan B.

- |z_Q| = 0.61 < 2 (Wald z of bQ in the full GLM (as pre-registered))
- within-scan 76-73 differences A -0.080, B +0.020 do NOT have the same sign
- QWP effect E(76) - E(73) = -0.030 +- 0.029 (95% [-0.088, +0.028]); GLM AME -0.021 (95% [-0.085, +0.044])
- First-point effect: FIRST -0.047 +- 0.042 (z -1.12); GLM bF -2.129 +- 1.637 (z -1.30, LR p 0.152), AME -0.172 +- 0.238
- Drift: DRIFT +0.006 per block (z +0.38); GLM AME -0.025 per block (z -0.95)

QWP vs order, on the same E scale: QWP -0.030 +- 0.029 (z -1.02) against FIRST -0.047 +- 0.042 (z -1.12) and DRIFT +0.006 per block (z +0.38); |FIRST| / |QWP| = 1.6. In the GLM (all four together) bQ z -0.61, bF z -1.30, bD z -0.95, bS z +0.61. By the registered rule the QWP difference is not established once order is accounted for; the estimate and its interval are above.

## 3-point runs before the order test (state.json par; context, NOT pooled)

Per point in measurement order: k / n from state.json (the driver's blocks_E), E +- SE with SE = sqrt((1-E^2)/n), CP68 = exact 68 % Clopper-Pearson interval of E; h5 = the same point recomputed here from the run's file (when the run is in the context). Other calibration than the scans (the start MW pair); never pooled with the blocks.

| run | RID | # | scanned | fixed | n | k(+1) / anti | E +- SE | 68% CP | dark | pick | h5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hwp3 | 41440 | 1 | HWP 75.2 | QWP 76 | 100 | 95 / 5 | +0.900 +- 0.044 | [+0.836, +0.943] | 0.72 |  | agrees |
| hwp3 | 41440 | 2 | HWP 78.2 | QWP 76 | 100 | 97 / 3 | +0.940 +- 0.034 | [+0.884, +0.972] | 0.58 | HWP | agrees |
| hwp3 | 41440 | 3 | HWP 81.2 | QWP 76 | 100 | 94 / 6 | +0.880 +- 0.047 | [+0.812, +0.927] | 0.63 |  | agrees |
| qwp3 | 41441 | 1 | QWP 73 | HWP 78.2 | 100 | 97 / 3 | +0.940 +- 0.034 | [+0.884, +0.972] | 0.61 | c | agrees |
| qwp3 | 41441 | 2 | QWP 76 | HWP 78.2 | 100 | 97 / 3 | +0.940 +- 0.034 | [+0.884, +0.972] | 0.66 | w | agrees |
| qwp3 | 41441 | 3 | QWP 79 | HWP 78.2 | 100 | 94 / 6 | +0.880 +- 0.047 | [+0.812, +0.927] | 0.58 |  | agrees |

Picks (driver: largest E, a tie keeps the current setting): HWP 78.2, then QWP 76 at that HWP; partner = the current QWP, or the runner-up when the winner is the current one. Order test QWP 76 (w) vs 73 (c): A 76, 73, 73, 76; B 73, 76, 76, 73.

## Context only (earlier runs, NOT pooled)

| RID | point (position) | scanned | QWP | HWP | n | E +- SE | dark |
|---|---|---|---|---|---|---|---|
| 41440 | 0 (1) | target_780_HWP | 76 | 75.2 | 100 | +0.900 +- 0.044 | 0.72 |
| 41440 | 1 (2) | target_780_HWP | 76 | 78.2 | 100 | +0.940 +- 0.034 | 0.58 |
| 41440 | 2 (3) | target_780_HWP | 76 | 81.2 | 100 | +0.880 +- 0.047 | 0.63 |
| 41441 | 0 (1) | target_780_QWP | 73 | 78.2 | 100 | +0.940 +- 0.034 | 0.61 |
| 41441 | 1 (2) | target_780_QWP | 76 | 78.2 | 100 | +0.940 +- 0.034 | 0.66 |
| 41441 | 2 (3) | target_780_QWP | 79 | 78.2 | 100 | +0.880 +- 0.047 | 0.58 |

## Reconciliation and boundaries

- Scan A: heralds ok; passes ok (by construction); excitation_cycles ok (by construction); first_shot_confirm_tries ok (by construction); atom_loads ok (by construction); atom_check_two_per_load ok; passes_boundaries_ordered ok; loads_boundaries_ordered ok; loads_within_confirm_try_bounds ok; snapshot_consistency ok; last_point_start_monitor_vs_final ok; heralds_at_point_changes ok; left_schedule_lengths ok; driver_state_rows ok
  - loads vs confirm-try bounds: A1 62 <= 118 <= 2819; A2 59 <= 102 <= 2264; A3 64 <= 133 <= 2251; A4 52 <= 87 <= 2652
  - passes: pt 0: 0 (exact); pt 1: 2800 (exact); pt 2: 5041 (exact); pt 3: 7265 (exact); pt 4: 9899 (exact)
  - loads: pt 0: 0 (exact); pt 1: 118 (exact); pt 2: 220 (exact); pt 3: 353 (approx); pt 4: 440 (exact)
    - pt 3 loads: the 12.27 s gap does not dominate its window
- Scan B: heralds ok; passes ok (by construction); excitation_cycles ok (by construction); first_shot_confirm_tries ok (by construction); atom_loads ok (by construction); atom_check_two_per_load ok; passes_boundaries_ordered ok; loads_boundaries_ordered ok; loads_within_confirm_try_bounds ok; snapshot_consistency ok; last_point_start_monitor_vs_final ok; heralds_at_point_changes ok; left_schedule_lengths ok; driver_state_rows ok
  - loads vs confirm-try bounds: B1 72 <= 74 <= 2571; B2 64 <= 70 <= 3148; B3 63 <= 83 <= 2315; B4 58 <= 66 <= 2532
  - passes: pt 0: 0 (exact); pt 1: 2541 (exact); pt 2: 5670 (exact); pt 3: 7969 (exact); pt 4: 10479 (exact)
  - loads: pt 0: 0 (exact); pt 1: 74 (exact); pt 2: 144 (exact); pt 3: 227 (exact); pt 4: 293 (exact)

## Caveats

- host CPU load per block (monitor, time-weighted mean / max %): A1 23/49, A2 25/29, A3 26/38, A4 28/31, B1 30/54, B2 29/32, B3 34/40, B4 27/39. This is the SYSTEM-WIDE psutil.cpu_percent of the lab PC (every process: analysis or check scripts, screensaver, dashboard), not the worker's own load; host load stretches passes and has raised atom loss before, so compare with the per-block E only as a hint.
- minutes since the scan's MW11 calibration ended, at each block start: A1 0, A2 3, A3 6, A4 8, B1 0, B2 3, B3 6, B4 9. f11 drift since the calibration grows with block position, which is one candidate mechanism for a first-point/order effect.
- scan A: approximate or unknown loads boundaries at points [3] (see the boundary notes)
- blocks with E = +-1 (A3, B2, B4): SE = sqrt((1-E^2)/n) = 0 there, so contrasts that involve them have too small an SE (no z when every block in a contrast has SE 0): read the Clopper-Pearson intervals
- SE and GLM assume independent heralds; heralds of one block can share a trapped atom (passes per new atom in the table). The homogeneity test against the full GLM checks for extra-binomial scatter between blocks.
- reporting order (user, 11-18, USER_REPORTING_1118.md): blocks, repeatability at identical settings and the 76-73 difference per scan come first and give the 'consistent' verdict; the GLM and the pre-registered rule (|z_Q| >= 2 AND the same sign within A and B) are a secondary check. The balanced order cancels only effects that are the same in both scans and constant or linear in position.
- atom loads count loader records; parity_11 calls the loader on every pass until a point's first herald, so an atom still in the trap is logged as a load found at the first check: the new-atom count excludes those (and the occasional MOT load caught within the first 10 ms check).
- the earlier 41440/41441 points are context only: different calibration, n 100, and QWP/position confounded.

## Files

- `block_1_A1_QWP76.json`
- `block_1_A1_QWP76_heralds.csv`
- `block_2_A2_QWP73.json`
- `block_2_A2_QWP73_heralds.csv`
- `block_3_A3_QWP73.json`
- `block_3_A3_QWP73_heralds.csv`
- `block_4_A4_QWP76.json`
- `block_4_A4_QWP76_heralds.csv`
- `block_5_B1_QWP73.json`
- `block_5_B1_QWP73_heralds.csv`
- `block_6_B2_QWP76.json`
- `block_6_B2_QWP76_heralds.csv`
- `block_7_B3_QWP76.json`
- `block_7_B3_QWP76_heralds.csv`
- `block_8_B4_QWP73.json`
- `block_8_B4_QWP73_heralds.csv`
- `blocks_summary.csv`
- `order_test.svg`
- `analysis.md`
- `results.json`
