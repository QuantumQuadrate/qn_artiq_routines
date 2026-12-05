# Node2 PGC beam balance: PGC-only fiber-AOM factors (science endpoint)

**Started:** 2026-12-05 **Status:** deployed append-only for the bounded Node2 PGC beam-balance study
(Documents/reports/20261205_node2_pgc_balance/PROTOCOL.md). Nothing existing was edited; no ExperimentVariable was added;
nothing is stored by these runs.

## What was added
- `subroutines/experiment_functions.py` (appended block, `### PGCB` markers):
  - `load_MOT_and_FORT_until_atom_recycle_pgcb(self, f1, f2, f3, f4)`: a copy of `load_MOT_and_FORT_until_atom_recycle`.
    In both PGC blocks (reused atom, fresh load) it sets the fiber AOMs A1-A4 to (live feedback amplitude x f) right after
    the PGC cooling-DP set, while the cooling light is still off, and back to the live feedback amplitudes right after the
    PGC light-off. Each group is followed by `delay(5 * us)`. MOT loading, RO1, RO2 and the next loading all run at the
    feedback amplitudes; the stabilizer itself is never written.
  - `_pgcb_science_kernel`: a copy of the 12-04 `_science_release_recapture_parity_11_kernel` that picks each row's arm
    (`row % n_arms`) and passes its factors to the loader copy; per-row / per-attempt / per-point `pgcb_*` records.
  - `_pgcb_science_host`, `_pgcb_factor_for` and the entries `science_PGC_balance_13_experiment` (pair A1/A3) and
    `science_PGC_balance_24_experiment` (pair A2/A4). Node2 only. Run-only inputs: `dummy_variable` = x_max (<= 0.30),
    and the per-beam relative-power calibration file
    `C:/Users/QC/Documents/reports/20261205_node2_pgc_balance/calibration/C0_latest.json` (validated; its text and sha256
    are recorded in each run's datasets). Arms: x = x_max x (0, -1, -0.5, 0, +0.5, +1), relative power P_a (1 + x), P_b (1 - x).
    Factors x live amplitude above 0.9 x max_ampl are refused, never clamped.
- `tests/MOTBeamPowerCheck_2_master_satellite.py`: atom-free photodiode scan of chosen fiber AOMs vs the DDS amplitude
  factor (cooling DP at the PGC setting; dark per channel); nothing written back.
- `tests/test_pgc_balance_master_satellite.py`: structural guards (each copy minus its `### PGCB` lines equals the original;
  apply / restore placement and counts; nothing assigns to the stabilizer; datasets created at the first point; refusals).

## Why a copy and not a variable
No existing variable reaches only the post-loading PGC: set-point overrides never reach the feedback, `p_AOM_A*` is rewritten
by every feedback run, and the `*_optimization` variables drive a different stage (`atom_loading_for_PGC_optimization`
runs its test PGC with every fiber AOM off and moves the Node2 852 plates to absolute 0/0). Editing the shared loader would
touch dozens of callers on both nodes.

## Physics caveat (Node2)
RO1 uses exactly the PGC light (130 MHz, cooling-DP fraction 0.8, A1-A4, PGC coils) for 10 ms right after the 1 ms PGC, and
every endpoint follows RO1; a PGC-only change is expected to be largely re-equilibrated. The study therefore starts with a
pre-registered sensitivity gate. The MOT repump is mixed into the cooling light upstream of A1-A4 (inferred), so a candidate
also scales that beam's repump during the 1 ms PGC only.

## Verification before deployment
41 structural tests (new + bt + trap-frequency) pass on the mirror; offline compile 4/4 (bt science Node2 control, both
pair entries, the C0 experiment); emulator (Node2 parity emulator): 0 underflow candidates, at most 6 events per timestamp,
every PGC block has exactly 4 apply + 4 restore writes, factor ratios match the arm in every block, the restore equals the
feedback amplitude, no candidate amplitude at any MOT / RO1 / RO2 light-on edge (including rejected first shots, losses and
an injected first-point underflow retry), PGC light unchanged at 1.000 ms, timeline +10.02 us before the PGC light and
before RO1 for every arm.
