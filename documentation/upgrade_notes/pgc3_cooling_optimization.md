# Node2 cooling optimization, stage 1: the PGC3 block (2D, weak-z and 3D PGC, each optimized on its own)

**Started:** 2026-12-06 **Status:** verified offline (structural tests, mutation runs, emulation with AD9910 decoding,
offline kernel compile, the full test suite before / after); deployed only by
`S:/n2opt/impl/integrate/deploy_n2opt.py` at an empty pipeline, together with the MBPC3 calibration tool and its test
(sections at the end).
Nothing existing is edited: an append-only block in `subroutines/experiment_functions.py`, new names only, no new
ExperimentVariable, nothing persisted. Spec: the n2opt spec, section 2 (driver, analysis and the MBPC3 calibration tool
are separate components). Plan: `C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization_plan/PLAN_v3_draft.md`.

## What it does
Per row, the post-loading PGC runs one arm of a stage JSON written by the n2opt driver (at an empty schedule) to
`C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/stage/PGC3_STAGE.json`:
- the cooling-DP frequency and amplitude (the deployed `f_cooling_DP_PGC` / `ampl_cooling_DP_PGC` for the reference arms,
  byte-identical; explicit values per branch otherwise);
- the A1-A6 fiber-AOM amplitudes: a calibrated relative optical power rho per beam, applied as
  `live feedback amplitude x factor`, the factor interpolated per row from a per-point table (31 entries, live amplitude
  within +-15 % of the point's starting amplitude a0); rho == 1.0 means the live amplitude exactly;
- the z switch (A5/A6 RF on inside the PGC window only) and the in-plane switch (A1-A4 RF off only in diagnostic arms);
- the PGC duration T (0.5-4 ms; `delay_mu` of the arm's T in place of `delay(self.t_PGC_after_loading)`).
Right after the PGC light-off everything is restored: A5/A6 RF off at the light-off instant, the DP back to
`f_cooling_DP_PGC` / `ampl_cooling_DP_PGC`, A1-A6 back to the live feedback amplitudes, A1-A4 RF on. Every other stage
(MOT loading, RO1, RO2, feedback) sees the deployed values. Endpoints: (a) released right after the PGC (A1-A4 off 23.792
us, FORT off 33.792 us after the light-off; no first shot), (b) after the unchanged first readout (RO1 light-on 1036.304 us
after the PGC light-off; FORT off 30 us after the RO1 light-off). Release rows, zero-release controls and background
cells come in seeded random blocks; every trial is kept (no confirm loop, RO1 never gates).

## Entry and functions (all appended, `### PGC3` markers in the loader / kernel copies)
- `science_PGC3_cooling_experiment` (GVS entry, host only) -> `_pgc3_host`. Scan `dummy_variable` over the point indices
  P = stage_code x 100000 + local point; `n_measurements` = the stage's `rows_per_point` (56).
- `_pgc3_host`: refusals (Node2 only; scan variables; n_measurements; feedback on; `do_PGC_after_loading` and
  `PGC_and_RO_with_on_chip_beams` True; no chopped readout; no recooling; no magnetometer; no forbidden override; the point
  index and its stage code); the stage JSON read ONCE per run (a GVS-retried first attempt re-parses the cached text);
  run-local datasets and constants at the first point; per point the schedule, the factor tables at the live amplitudes
  (a problem is written to `pgc3_refusal` and the point is refused, never clamped), the kernel lists, the kernel, the host
  point records.
- `_pgc3_row_light` (@kernel, CPU only): the row's light exactly as `_pgc3_row_factor` per beam; when any beam is invalid
  (live outside the table, or an invalid entry) the whole row reverts to the deployed recipe and `pgc3_flag_of_row` = 1.
- `load_MOT_and_FORT_until_atom_recycle_pgc3` = the PGC2 loader with the PGC3 statements in its two PGC blocks.
- `_pgc3_kernel` = the PGC2 kernel with the condition schedule, endpoints (a) / (b) only and the PGC3 records.
- The pure functions `_pgc3_*` and the shared `PGC3_*` constants are the n2opt spec's shared reference, verbatim; the
  driver and the analysis execute them from this file. `json` and `hashlib` are imported at module level for them.

## Datasets (run-local, archived, never persisted)
- Run constants: `pgc3_code_version`, `pgc3_stage_json` (full text), `pgc3_stage_sha256` (text read with universal
  newlines), `pgc3_design_sha256`, `pgc3_stage_id`, `pgc3_stage_code`, `pgc3_revision`, `pgc3_conditions`,
  `pgc3_cond_arm`, `pgc3_cond_endpoint`, `pgc3_arm_ids`, `pgc3_arm_dp_f_hz`, `pgc3_arm_dp_ampl` (2 NA: fresh then reused),
  `pgc3_arm_z`, `pgc3_arm_inplane`, `pgc3_arm_t_mu`, `pgc3_t_ref_mu`, `pgc3_ref_dp`, `pgc3_timing_mu` (JSON) and the text
  disclosures `pgc3_endpoints`, `pgc3_rows_rule`, `pgc3_window`.
- Per row (once, after `end_measurement`, in this order): `pgc3_cond_of_row`, `pgc3_ctrl_of_row` (0 release, 1 zero-release
  control, 2 background), `bt_release_mu_of_row`, `bt_release_start_mu_of_row`, `bt_loads_of_row` (1 fresh, 0 recycled),
  `bt_level_amplitude_of_row`, `pgc3_pgc_on_mu_of_row`, `pgc3_pgc_off_mu_of_row`, `pgc3_ro1_end_mu_of_row` (-1 in (a)
  rows), `pgc3_flag_of_row` (bit 0: reverted), `pgc3_timeouts_of_row`, `pgc3_light_of_row` (17 floats: live A1-A6,
  applied A1-A6, DP frequency, DP amplitude, T in mu, z, in-plane). `bt_control_of_row` / `bt_gate_of_row` are not written.
- Per point: `bt_amplitude_loading/science/holding_of_point`, `bt_APD_level/dark_V_of_point`, `pgc3_live_amp_of_point`,
  `pgc3_monitor_of_point` (the PD / set-point ratios of the last feedback), and from the host `pgc3_point_of_point`,
  `pgc3_a0_of_point`, `pgc3_fcentre_of_point`.

## Timing (`PGC3_TIMING_MU`, 1 ns)
| Quantity | PGC2 | PGC3 |
|---|---|---|
| (a) release start - PGC light-off | 30024 | 33792 (A1-A4 off at 23792) |
| (b) PGC light-off -> RO1 light-on | 1032536 | 1036304 |
| (b) release start - first-shot end stamp | 20000 | 20000 |
| (b) first-shot end stamp - PGC light-off | 11342536 (hardware, RID 42768) | 11346304 |
| PGC light-off - light-on | 1000000 | the row's T (deployed 1000000) |
| fresh: FORT step write -> PGC light-on | 12536 | 15048 |
The apply group gains two writes (A5/A6, +2.512 us before the light-on) and the restore group three (DP, A5, A6; +3.768
us after the light-off), in every arm and branch, the reference included. The emulator floors `seconds_to_mu(10 ms)` to
9 999 999 mu, so an emulated (b) row reads 11346303; the hardware value is 11346304 (the PGC2 2 x 2 data).

## Events per timestamp (limit 8, the 9th is dropped)
New groups: PGC light-on 4; light-off 4 switches + the first SPI event of the DP restore = 5; fresh rows' A1-A4 in-plane
switch + the last IO_UPDATE edge of the apply group = 5; A1-A4 RF on after the restore 4. The deployed 6-event groups
(MOT start, second shot, the kernel's six RF-off) are unchanged; the maximum stays 6.

## Restoration on every path
Normal reused / fresh rows; (a) and (b) rows (first_shot / second_shot rewrite the DP anyway; the restore leaves the
register as deployed); loading-timeout feedback (the row helper reads the moved live amplitudes; the table follows them,
or the row reverts); kernel start (core reset, DP to MOT, feedback); `initialize_hardware` per point and per GVS attempt
(every DDS rewritten and switched off); underflow retry (rollback, recomputed tables, identical schedule); host refusal
(no hardware change); worker kill (candidate values last until the next `initialize_hardware`, as today; not
emulatable). Nothing assigns to the stabilizer, the deployed DP attributes, `t_PGC_after_loading` or the on-chip flag.

## Verification (offline)
- `tests/test_pgc3_master_satellite.py` (35 tests, C:/Python39 and artiq7; fix_r1 added the per-point a0 refresh,
  fix_r2 the later-point host checks): the shared code equals the reference; the
  loader and kernel copies reverse to the PGC2 copies; the exact statement sequences of both PGC blocks; straight-line
  apply-to-restore window; nothing between the light-off and the FORT-off but the listed statements; records once per
  row / point; no forbidden assignment or persist; the row helper equals the Python replica bit for bit (incl. the
  revert); the host refusals, the read-once stage, the init-after-kernel rule; the schedule and factor-table properties.
- Emulator (Node2 single-node emulator, AD9910 SPI / IO_UPDATE / RF-switch decoding): mixed stage with O, a DP
  candidate, balance (incl. a branch correction), weak-z, 3D, T 0.5 / 4 ms, ZR, DARK and ZONLY at (a) and (b) over 3
  points crossing a block boundary (zero and realistic costs); a loading timeout with the photodiode gains x 0.95 (table
  interpolation) and x 0.80 (rows revert; the next point valid; and a stage whose next point is refused with
  `pgc3_refusal`); an RTIOUnderflow at row 9 of point 0 (rollback, same schedule); a stress-cost run (underflow candidates
  only inside the kernel-start feedback, identical to PGC2 under the same costs). Checked per row: schedule, stamps,
  timing, the DP FTW / ASF and A1-A6 ASF / RF at every DP light-on edge (the candidate only inside the PGC window; MOT / RO
  values elsewhere), A5/A6 RF never on in RO1, RO2 or a release slot, the restore group, the reference rows' light equal to
  the PGC2 reference rows' (same live amplitudes), `initialize_hardware` before every kernel launch.
- Mutations (DP restore, A5/A6 restore, A5/A6 off pair, T replacement, revert, A1-A4 RF back on, z switch): every mutant
  fails the structural tests and the emulator check.
- Offline compile on a mirror: the PGC3 entry with three stage shapes (37, 12 and 4 arms), 2 points each, and the PGC2
  entry as the harness control. `sw.set_o(<bool attribute>)` compiles. The ARTIQ 7 embedding types a list of Python
  bools as int32, so the host passes the z / in-plane lists as numpy bools.
- The full test suite before / after on mirrors: the failure set is unchanged (the pre-existing registry-count failure
  reads 51 instead of 50: the new entry point).

## Notes and limits
- The z light during the MOT loading is the deployed MOT (A5/A6 at the live amplitude, RF on); PGC3 changes A5/A6 only
  inside the PGC window, and A5/A6 RF are off at every RO1 / RO2 / release slot.
- The MOT repump is mixed into the cooling light upstream of the fiber AOMs [inferred]: the A1-A6 targets scale each
  beam's repump during the PGC, the DP knobs do not (G changes the cooling / repump ratio); the repump window lengthens
  with T. Disclosed in `pgc3_window`.
- `PGC3_FORBIDDEN_OVERRIDE_PREFIXES = PGC2_FORBIDDEN_OVERRIDE_PREFIXES` is not a literal: code that executes the PGC3_*
  constants alone must also execute the BT_ / PGCB_ / PGC2_ constants (or skip this one).
- The table interpolation between two grid points can exceed the 0.9 max_ampl cap by at most about 2.5e-5 relative
  (the product of two linear functions); every grid entry is within the cap (host re-check) [inferred].
- After deployment the PGC2 driver's code pin (`S:/pgc2/driver/pgc2.py`) no longer matches; the completed 2 x 2 needs
  no protection, a rerun of that driver would need a re-pin.

## MBPC3: the calibration tool (`tests/MOTBeamPowerCheck_3_master_satellite.py`)
New file, installed by the same deployment. A copy of `MOTBeamPowerCheck_2_master_satellite.py` (MBPC2 stays
byte-identical: the 2 x 2 driver's hash guard) driven by a plan JSON (schema `mbpc3_plan_v1`) instead of a factor list.
Atom free; every cell measures ONE beam.
- Class `MOTBeamPowerCheck_3_master_satellite`; arguments `selected_node` (Node1 / Node2, default Node2) and `plan_path`
  (default `C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/calibration/MBPC3_PLAN.json`; the n2opt
  driver writes one plan file per calibration step under `.../calibration/plans/` and passes its path). Import-safe.
- Static cells (C1-6 curves, C2-6 DP map, C5 separability, C7 repump fraction, V replay, C3 session end, darks) are
  measured exactly as MBPC2 measures (DP set when it changes + `dp_settle_ms`, DP switch, MOT-repump TTL, beam amplitude,
  beam RF on, `t_measure_delay`, `laser_stabilizer.measure()`, RF off); one record per cell with all 16 Sampler channels.
- Pulse cells (C4): the PGC3 fresh or reused light history replayed with only the beam under test switched, the
  candidate PGC pulse sampled on the beam's own Sampler card, the light-off at T, the PGC3 7-write restore group and an
  RO1-like pulse 1036.304 us after the light-off (sampled too).
- Refusals before any kernel (ValueError, never clamped): unknown schema / mode / beam / node; an amplitude above 0.9 x
  the channel's max_ampl; a DP amplitude above `ampl_cooling_DP_MOT`; a DP frequency outside 110-150 MHz; T outside
  0.2-5 ms; offsets outside their windows (50 us end margin, 12 us minimum spacing); more than 8000 static or 600 pulse
  cells.
- Datasets are run-local (`mbpc3_*`, listed in the file's docstring); MBPC2's datasets are not written. Nothing is
  written back to any stored value, no feedback runs, and the node is left as MBPC2 leaves it (MOT light on, every AOM at
  the power the feedback left, the pumping repump blocked). An RTIOUnderflow inside a cell lists that cell in
  `mbpc3_underflow_cells`, re-initializes the node and continues.

## Installed tests (C:/Python39 unittest, import-safe)
- `tests/test_pgc3_master_satellite.py` (35 tests): the guards listed under Verification above, plus (fix_r1) the
  per-point refresh of the host's a0 from the amplitudes the previous kernel's feedback left (SPEC 2.2 step 6), and
  (fix_r2) the per-point host steps at a LATER point: a factor-table refusal (pgc3_refusal, no kernel), the stage-code
  check, and the a0 record equal to the a0 the tables used when the kernel's feedback moves the amplitudes.
- `tests/test_mbpc3_master_satellite.py` (18 tests): MBPC2 byte-identical; MBPC3 import safety, class and arguments;
  every plan refusal (executed from the file's AST); the start / end state equal MBPC2's statements; every cell guarded by
  `break_realtime` and `RTIOUnderflow -> recover()`; the pulse-cell structure (sampling loops, light-off at T, restore
  group, RO1-like gap); no persist, feedback or stored-value write; the run-local datasets; (fix_r1) the statements
  that make MBPC3 measure what the plan asks for: pulse samples on the beam's own Sampler card, a DP change detected on
  frequency or amplitude, the DP re-set after an underflow and after every pulse cell; (fix_r2) the 0.9 x max_ampl
  refusal at its boundary (1e-6 above refused, 1e-6 below accepted, A4 / A1 / A5), the pulse-history durations (fresh MOT
  100 ms, dissipation 51 ms, reused gap 17.5 ms), the reused history's RO-like DP write at the RO setting and a pulse-cell
  underflow listed in `mbpc3_underflow_cells`.
- The full suite before / after (mirrors): the failure set is unchanged; the pre-existing registry-count failure reads
  51 instead of 50 (the PGC3 entry point).

## How the pieces fit (nothing below lives in the repository)
- The n2opt driver (`S:/n2opt/driver/n2opt.py`, tn-based, Node2 only) is the only process that submits stage-1 runs. It
  writes the stage JSON `PGC3_STAGE_PATH` and the MBPC3 plans only while the ARTIQ schedule is empty, and at every start
  checks the deployment against `CODE_PIN_pgc3.json` (base + block at its offset, MBPC3 sha, MBPC2 unchanged) and the
  deployed PGC3 pure functions against the shared reference (`S:/n2opt/impl/spec/pgc3_shared_ref.py`).
- The calibration converters `S:/n2opt/calib/n2cal.py` turn MBPC3 results into CAL_* JSON (curves, DP map, pulse
  factors); the analysis `S:/n2opt/analysis/n2opt_fit.py` reads the PGC3 results (finished RIDs only) and returns the
  pre-registered picks. Both execute the PGC3 pure functions from the deployed `experiment_functions.py`.
- Installed by `S:/n2opt/impl/integrate/install_n2opt_tools.py` (pinned copies; the driver's N2OPT_CONFIG.json names
  every path it reads).

## Deployment and rollback
- Deployed by `S:/n2opt/impl/integrate/deploy_n2opt.py` (the lead, at an empty schedule with no campaign driver alive;
  the master runs the working tree, so the appended block is live on the next submission). It refuses unless the live
  `experiment_functions.py` is sha16 660a856cd31f8f12, the PGC2 and TF3 blocks are present once each, MBPC2 is sha16
  8a2fc4a51240d5d2 and the new files are absent; it backs up the file to
  `C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/backup/`, appends the block atomically, installs
  MBPC3, the two tests and this note, verifies the bytes (base + block; PGC2 / TF3 unchanged at their offsets), runs the
  new and the related structural tests on the live tree, rolls everything back on any failure, and writes
  `CODE_PIN_pgc3.json`.
- `deploy_n2opt.py --rollback` restores the backed-up file and removes the installed files (only when the live tree is
  exactly the deployed state, at an empty schedule with no driver alive). The completed PGC2 2 x 2 and the TF3 runs need
  no protection; a rerun of the PGC2 driver would need a re-pin.
