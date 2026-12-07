# Node2 2 x 2: PGC-stage temperature vs first readout (PGC2 block)

**Started:** 2026-12-05 **Status:** deployed append-only for the bounded Node2 diagnostic
(Documents/reports/20261205_node2_pgc_ro1_2x2/PROTOCOL.md). Nothing existing was edited; no ExperimentVariable was added;
nothing is stored by these runs.

## What was added
- `subroutines/experiment_functions.py` (appended block, `### PGC2` markers):
  - `load_MOT_and_FORT_until_atom_recycle_pgc2(self, f1, f2, f3, f4, rel_a, ctrl)`: a copy of the deployed
    `load_MOT_and_FORT_until_atom_recycle_pgcb` (the PGC-only A1-A4 factors). Added:
    - the PGC light-off instant is recorded (CPU only);
    - in both PGC blocks, when `rel_a` is True, the arm-(a) release slot follows the restore writes: 10 us, A1-A4 closed,
      10 us, FORT RF off for the row's window (the DDS stays at the science amplitude), FORT RF on. A zero-release control
      (`ctrl`) waits the same window with the FORT on;
    - the fresh branch's two record appends (`Atom_loading_time`, `atom_loading_wall_clock`) sit before the MOT-dissipation
      wait without their 11 ms of slack delays, so the loader returns right after the PGC block in both branches. The fresh
      atoms' preparation up to the PGC is unchanged; their PGC-to-first-shot gap is 1.03 ms as for reused atoms.
  - `first_shot_dark_pgc2(self)`: `first_shot` with its two light-on edges (cooling DP, MOT repump) replaced by off writes at
    the same instants and without the chopped-readout branch. Used only by the conditional control.
  - `_pgc2_kernel`: a copy of `_pgcb_science_kernel` without the optical-pumping DMA and without the first-shot confirm loop.
    Each row's arm (balance x endpoint), control type (0 release, 1 zero-release control, 2 background cell) and window come
    from the host's per-point schedule. Arm (a) is released inside the loader copy 30 us after the PGC light-off, with no
    first shot in the row (RO1 recorded as -1). Arm (b) runs the unchanged `first_shot`, recorded and not gating, then the
    release 30 us after its light-off. Arm (c) is the same with `first_shot_dark_pgc2`. Every arm then takes the 12-04 bt
    post-release path (recapture at science, second shot). Every trial is kept.
  - `_pgc2_schedule`, `_pgc2_host` and the entries `science_PGC_RO1_2x2_experiment` (design "ab": balance {original, test}
    x endpoint {(a), (b)}) and `science_PGC_RO1_2x2_control_experiment` (design "bc": endpoints {(b), (c)}, the conditional
    control). Node2 only. Scan `dummy_variable` over the block indices; `n_measurements` = 56 (one block per point:
    per arm 10 release rows at 3-50 us, 3 zero-release controls, 1 background cell of 1 ms, in a random order seeded by
    20261205 + block index). The test balance is fixed in the code: A2 / A4 at x = +0.30 (P2 x 1.30, P4 x 0.70 in each
    beam's relative power units), with factors from this study's photodiode calibration file
    (`PGC2_CALIBRATION_PATH`, validated; its text and sha256 are recorded in every run). Factors x live amplitude above
    0.9 x max_ampl are refused, never clamped. The host refuses overrides of the FORT, plates, PGC, readout, loading, coil and
    beam settings, `use_chopped_readout`, `t_recooling_after_first_shot` > 0 and the magnetometer monitor.
- `tests/test_pgc_ro1_2x2_master_satellite.py`: structural guards (each copy minus its `### PGC2` lines equals its original;
  slot placement and contents; nothing between the PGC light-off and the arm-(a) release, or between the first shot and the
  arm-(b) release, except the prescribed lines; the dark copy; no confirm loop or readout gating; schedule balance; host
  refusals; datasets created at the first point).

## Why a copy and not a variable
No existing variable places a release right after the post-loading PGC or keeps every trial: the deployed kernels release
only RO1-accepted atoms (their confirm loop retries a dark first shot with a fresh load), and the 12-04 release point lies
after optical pumping. Editing the shared loader or kernels would change every running experiment.

## Removal
Delete the appended `### PGC2` block and the test file; nothing else refers to them.
