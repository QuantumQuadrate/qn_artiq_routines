# FORT trap frequency v3: RAM re-record after a loader feedback re-run (TF3 block)

**Started:** 2026-12-05 **Status:** DRAFT. Verified offline (structural tests, mutation tests, emulation, kernel compile),
not deployed. Nothing existing is edited; no ExperimentVariable is added; feedback stays enabled; FORT set points, ramps,
coils, PGC and MOT loading parameters are unchanged.

## The bug in v2
`_trap_frequency_RAM_AM_2_kernel` writes the FORT DDS RAM table once per scan point, from
`a0 = stabilizer_FORT.amplitudes[level]` (level 1 science, 2 holding) right after the point's feedback, with the FORT RF off
and no atom held. When a loading attempt reaches `max_tries` (100 empty atom checks), `load_until_atom_smooth_FORT_recycle`
re-runs `run_feedback_and_record_FORT_MM_power(self, record_power = False)`. That FORT feedback can move
`amplitudes[level]`. Nothing re-recorded the RAM, so every later window of that point played words built from the old
`a0`, while the dwell, the exit and the shots used the new amplitudes. v2 only counted those rows in
`tf_n_stale_rows_of_point`. RID 42762 had 3 stale points (235, 240 and 215 rows).

## What was added
All of it is in `subroutines/experiment_functions.py`, as an appended block (`### TF3` markers):
- `trap_frequency_RAM_AM_science_3_experiment` and `trap_frequency_RAM_AM_holding_3_experiment` call
  `_trap_frequency_RAM_AM_3_host(self, 1 | 2)`. Use them instead of the `_2_` entries. The scan variables, waveform,
  controls, the per-point no-atom strobe check and every v2 record are unchanged.
- `_trap_frequency_RAM_AM_3_host` and `_trap_frequency_RAM_AM_3_kernel` are the v2 host and kernel plus `### TF3` lines:
  - The kernel calls `load_until_atom_smooth_FORT_recycle_tf3`, the loader copy.
  - `self._tf3_a0` holds the baseline that the RAM holds. The kernel sets it at the point-start load and the re-record
    updates it.
  - The stale count compares `amplitudes[level]` with `self._tf3_a0`. It is expected to be 0.
  - Each row stores its provenance in kernel lists at the window entry. No RPC is made per row.
  - At the end of the point, the kernel records the per-point and per-re-record datasets.
- `load_until_atom_smooth_FORT_recycle_tf3` is the loader plus one `### TF3` block. It runs right after the loader's
  feedback re-run, inside the `max_tries` loop, so it follows every timeout. When `amplitudes[self._tf_level]` differs
  from `self._tf3_a0`, it re-records the RAM:
  - It applies the point-start validity checks and RAM-load sequence: the same calls, arguments and words formula
    `a (1 + m s_k)`, using buffers that the host preallocates.
  - It runs with the FORT RF switched off. No atom is held at this point: the attempt found none, and the stabilizer
    switched the FORT off.
  - It leaves the FORT as the feedback left it: single tone at the loading amplitude, RF off. The loader's next lines
    switch it back on.
  - If the new amplitude is not positive, or `a0 (1 + m)` exceeds `max_ampl`, it raises `ValueError`. These are the same
    refusals as at the point start.

## Paths that can change `stabilizer_FORT.amplitudes[level]` after the point-start load
`FeedbackChannel.feedback` and `__init__` in `subroutines/aom_feedback.py` are the only writers. In the v3 kernel's call
graph they are reached only through `run_feedback_and_record_FORT_MM_power`. That function is called twice:
1. At the point start, before the bake.
2. In the loader copy, directly followed by the re-record. This covers:
   - every timeout of one attempt, because the re-record is inside the `while True` loop;
   - every loader call of the confirm loop;
   - the no-confirm branch.

The following paths cannot change the amplitudes:
- The shim-tuning branch: it only writes Zotino values and counts, then `continue`s.
- `first_shot`, `second_shot` and `end_measurement`, together with the magnetometer, GRIN and Sampler monitors.
- `FORT_ramp1_smoothstep`: it only reads the amplitudes.

An underflow retry runs the whole point again: a fresh feedback, a fresh bake and fresh buffers.

No extra re-record is needed in the row loop. An atom is held there, and the only place where the amplitude can change
with no atom held already re-records. The test `test_every_amplitude_changing_path_is_covered` keeps it that way. Any
future violation would still show in the stale count and in the per-row provenance.

## New datasets (all created at the first point, archived, not broadcast)
- Per row: one list of `n_measurements` per point. Row i is the window of measurement i.
  - `tf3_row_baseline_of_point`: the baseline that the RAM held at the window entry.
  - `tf3_row_level_amplitude_of_point`: `amplitudes[level]` at the window entry.
  - `tf3_row_ram_version_of_point`: the number of re-records so far in the point. 0 is the point-start load.
- Per point:
  - `tf3_n_rebakes_of_point`
  - `tf3_ram_amplitude_last_of_point`
  - `tf3_ram_checksum_of_point`: the checksum of the point-start words.
- Per re-record: flat lists in time order.
  - `tf3_rebake_point`: the position of the point in the `*_of_point` datasets.
  - `tf3_rebake_row`
  - `tf3_rebake_feedback_count`: the value of `n_feedback_per_iteration` at the re-record.
  - `tf3_rebake_old_amplitude` and `tf3_rebake_new_amplitude`
  - `tf3_rebake_checksum`
- Run constants:
  - `tf3_checksum_rule`. The checksum is `sum_k (k + 1) u_k`, where `u_k` is RAM word k as an unsigned 32-bit value,
    equal to `ASF_k << 18`. `ASF_k` is `a (1 + m s_k) x 16383`, rounded half away from zero, which is how
    `amplitude_to_asf` compiles for the core device.
  - `tf3_rebake_rule`
  - `tf3_rebake_log_cap`. The log holds 256 re-records per point. A re-record beyond the cap still happens; only its log
    entry is dropped.
- `tf_code_version` = `20261205_trap_frequency_RAM_AM_v3`.

## Checking a run
`check_tf3_provenance.py --rid RID` (or `check_tf3_provenance.py RID`, the form `val3.py` uses; `--h5 PATH` for a file)
resolves the run's h5 through the `tn` helper, which refuses scheduled RIDs. Exactly one of the three is accepted. It then
verifies the following:
- in every row, the baseline equals the level amplitude;
- the stale count is 0;
- the re-record log is consistent: counts, rows, feedback counts and the chain from old to new baseline;
- each row's version and baseline;
- every checksum, recomputed offline from `tf_ram_table(P, Nm)`, `m` and the baselines.

It prints a summary. The exit code is 0 for PASS, 1 for any inconsistency, and 2 for a run that is not v3, unreadable, or
refused.

The Node2 recheck chain runs it on the recheck run (`tfcheck2.py`, after the pre-registered comparison) and stores the exit
code in `RESULT_<rid>.json`. The C3 restart (`apply_c3_restart.py`) requires exit 0 for the same RID in addition to a PASS
verdict; otherwise the recheck counts as INCONCLUSIVE for the restart and the 2 x 2 comparison stays stopped. The comparison
rules themselves (frequency agreement, stale-row limit, health criteria) are unchanged.

## Verification (S:/tfr/impl)
- Tests: `tests/test_trap_frequency_RAM_AM_3_master_satellite.py` has 20 tests. They cover:
  - R2: the copies differ from their originals only in the marked lines, and only the listed lines are replaced;
  - the re-record is the point-start sequence;
  - every amplitude-changing path is covered;
  - row provenance and datasets;
  - no new public attributes;
  - the host executed with a stub kernel;
  - the loader copy executed with fake devices.

  The full suite on mirrors before and after gives the same pre-existing 4 failures and 2 errors; 362 tests become 382.
- Mutation tests: 22 of 22 single-fault mutants are caught by a test other than the source pin.
  - In the emulator, 5 of the 6 selected mutants also fail the decode or provenance checks.
  - The sixth mutant hides staleness in the provenance. Its effect is invisible while the fix works, so only the
    structural test catches it.
- Emulation: 22 zero-cost runs plus 8 realistic-cost runs. They cover v2 and v3 for scenarios (a) to (h), two points, the
  no-confirm branch and a holding run with no change.
  - The v3 checks pass, based on decoded AD9910 SPI writes: the words of every RAM load and window equal the words of the
    baseline that held at that window's entry.
  - The RAM constant words equal the single tone that the FORT held just before each entry.
  - After every re-record, the FORT state equals the state the feedback left.
  - The normal path's RTIO event stream is identical to v2's.
  - v2 reproduces the stale windows.
- Kernel compile: both v3 entries, 2 points each, on a mirror equal to the live file plus the block.

## Notes
- The re-record's final single tone uses `self.f_FORT`, as the point-start load and every other TF write do. The
  feedback writes `stabilizer_FORT.frequency`, which the stabilizer captures at prepare. The two are equal unless
  `f_FORT` is overridden for the run. TF runs do not override it, and v2 has the same property at the point start.
- The emulator does not model CPU time. The re-record's word and checksum loops run before its `break_realtime`, as the
  point-start load does.
- The emulator executes `amplitude_to_asf` on the host, which rounds half to even. The core device rounds half away from
  zero. The checker uses the core device's rounding by default; for emulator data use `--rounding py`. The two differ
  only at exact ties.
- An invalid new baseline stops the run with `ValueError`, as at the point start. No waveform can be built from it.
- The host now refuses a change of `n_measurements` within a run, because the per-row datasets are 2-D.

## Deployment
`deploy_tf3.py` deploys only at an empty pipeline. It refuses unless the live file's sha16 is `cd04c7db0f569c42` and the
block rebuilt from the live file equals the verified block. It then makes a backup, appends the block atomically, checks
that the PGC2 block is unchanged, installs the test and this note, and runs the tf, pgc2, pgcb and bt tests on the live
tree. If anything fails, it rolls back.

The PGC2 driver (`S:/pgc2/driver/pgc2.py`) pins `experiment_functions.py` at start-up. After this deploy the file no longer
ends with the PGC2 block, so the driver refuses to start. That is intended while the 2 x 2 comparison is stopped. The C3
restart re-pins it (`repin_pgc2_after_tf3.py`, called by `apply_c3_restart.py`): the pin check becomes offset-aware, with
the PGC2 block at offset 647148 and the TF3 block as a pinned tail (whole file `660a856cd31f8f12`). This is code-pin
bookkeeping; no setting changes.

## Removal
Delete the appended `### TF3` block and the test file. Nothing else refers to them.
