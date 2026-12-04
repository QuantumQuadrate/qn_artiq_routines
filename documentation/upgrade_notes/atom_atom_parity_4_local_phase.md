# Node1's analysis phase and a one-click local phase scan: `Two_nodes_atom_atom_parity_4_experiment`, `Two_nodes_atom_atom_local_phase_experiment`

**Started:** 2026-11-26. **Status:** staged and tested in a scratch copy (scratchpad `aa/stageD/`); not deployed. Deploy
only at an empty pipeline and after the user's OK (this note is copied to `documentation/upgrade_notes/` by the deploy).

User, 2026-11-26 (atom-atom X/Y analysis axes, decision D3 of that day's plan): "build the parity_3 variant". Two things
were missing for an XX/XY/YX/YY measurement and for calibrating its axes:

- parity_3 fixes Node1's analysis phase at 0, so YX and YY cannot be programmed;
- each node's local phase reference has to be measured in the atom-atom cycle itself: the 11-26 single-node pilot
  (parity_11_2, RID 42031) has a 6 us longer photon-to-mapping interval and a different coil history, so its phase
  does not transfer.

---

## 1. What changed

`subroutines/experiment_functions_two_nodes.py`: one block appended at the end; nothing above it is edited. The block is
generated from parity_3's source by exact substitutions (each found once), so everything not listed here is parity_3's.

- `Two_nodes_atom_atom_parity_4_experiment`: parity_3's host wrapper with Node1's phase programmable. It runs parity_3's
  kernel `_run_atom_atom_phase_scan_latest_ZZ_3` and mapping recorder unchanged (the kernel's print still names parity_3).
  **dummy_variable = 1000 x Node1 phase + Node2 phase, both in turns**: the integer part is Node1's RF phase in
  milliturns (0-999), the fraction Node2's. 250.5 = Node1 0.25, Node2 0.5 turn; a value in [0, 1) is parity_3's scan
  (Node1 at 0). Node1's phase goes to the recorder the way Node2's always did (`_atom_atom_phase_Node1`) and to the
  per-herald `parity_MW_RF_phase_turns_Node1`. New archive records: `atomic_parity_code_version =
  "20261126_parity_4_node1_phase_v1"`, `atomic_parity_phase_source = "dummy_variable_1000xNode1_plus_Node2_in_turns"`,
  `atomic_parity_mode = "atom_atom_two_click_herald"`, `atom_atom_herald_clicks = 2`, `atom_atom_mapping_reference =
  "mean_of_the_two_herald_clicks"`; `atomic_parity_base_commit` = d6cb5ee.
- `Two_nodes_atom_atom_local_phase_experiment` + kernel `_run_atom_atom_local_phase_scan_ZZ_3`: the same production
  cycle with ONE node excited and a ONE-click herald. The kernel is parity_3's with two statements changed, both on the
  herald path: the herald is `n_clicked == 1` (parity_3: 2), and the mapping trace plays at that click + the mapping lead
  (parity_3: at the mean of its two clicks + the lead). So each node's photon-to-mapping interval, its coil history,
  pumping, maintenance, mapping recorder (both nodes' traces), blow-away and readout are the atom-atom ones. Two, three or
  four clicks end a cycle's attempts without a herald.
  - **The excited node:** the idle node's excitation is switched off with the run-only override `p_GRIN2_excitation:
    -150.0` in its node dictionary, the one-node check `Two_nodes_HOM_experiment` documents (that GRIN2 DDS gets no RF,
    everything else runs unchanged). The wrapper raises before the kernel unless exactly one node's `p_GRIN2_excitation`
    is above `LOCAL_PHASE_EXCITATION_OFF_DB` (-100 dB). The idle node keeps its atom, pumping, mapping and readout; its
    readout is not a measurement.
  - **Phases:** the same encoding. Node1 local: scan the integer part (0, 125, 250, ..., 875 = 8 phases); Node2 local:
    scan the fraction (0, 0.125, ..., 0.875).
  - Records: parity_3's datasets; `atomic_parity_basis = "local_equatorial_phase_scan"` (so the parity notebook's
    section F does not read it as a two-node phase scan), `atomic_parity_mode = "local_one_click_herald"`,
    `atomic_parity_excited_node`, `atom_atom_herald_clicks = 1`, `atom_atom_mapping_reference = "herald_click"`,
    `atomic_parity_code_version = "20261126_local_phase_one_click_v1"`.
- `LOCAL_PHASE_EXCITATION_OFF_DB = -100.0` (module constant).

`applets_master_satellite.py`: both entry points added to `FIRST_SHOT_ALIVE_EXPERIMENTS` (they run parity_3's confirm loop).

Tests: both entry points in the entry-point, registry, kernel and version-string tables of
`tests/test_experiment_functions_two_nodes.py` and the two registry sets and first-shot-alive cases of
`tests/test_general_variable_scan_master_satellite.py`; new `test_parity_4_and_the_local_phase_scan_change_parity_3_only_as_documented`
(the local kernel's AST differs from parity_3's in exactly the two statements; parity_4 runs parity_3's kernel; both
wrappers differ from parity_3's only by the decode, the records and, for the local scan, the excitation check).

## 2. Verification before the deploy

- Unit tests (`aa/stageD/run_tests_d.py`, base Anaconda python as for earlier deploys): an unmodified copy of today's live
  tree Ran 293 with 4 failures; the staged copy Ran 294 with the same 4 (all pre-existing:
  `test_each_stabilizer_binds_only_its_own_nodes_ambient_devices`, `test_no_run_of_switch_events_shares_a_timestamp` with
  an identical offender list, `test_single_node_registry_uses_current_functions_and_exclusions`,
  `test_two_node_feedback_writes_the_histories_the_feedback_rf_applets_plot`). The new test passes.
- Kernel emulator (the 11-18 emulator, `aa/stageD/emu`, fresh device_db/dataset_db copies):
  - parity_3 on the unmodified and the staged tree: identical.
  - parity_4 at Node1 0 vs parity_3 (herald_cycle0): RTIO outputs and DMA recordings identical in absolute time; only the
    new archive records and the results file name differ.
  - parity_4 at Node1 0.25 turn vs parity_3: one word differs, in the mapping trace on Node1's MW_RF DDS (urukul0_ch3):
    +16384 = 0.25 x 65536 in the phase offset word.
  - local scan, Node1 excited vs parity_3: the idle Node2 GRIN2 DDS amplitude word is 0 (the override); one click
    heralds and the mapping plays at that click + the lead (6 mu before / after parity_3's two-click mean in the two
    passes); resync points shift by those few mu; the five DMA recordings are identical.
  - local scan, Node2 excited, 2 attempts per cycle: a two-click attempt ends its cycle without a herald, a one-click
    attempt heralds (cycle 2, attempt 1 recorded).
  - local scan with both nodes excited: refused with the ValueError before the kernel.
- Offline compile with the ARTIQ 7 compiler (`aa/stageD/compile/run_d0_compile.py`, template RID 41333, n 5): parity_3
  control, parity_4 at Node1 0/0.25/0.5/0.875, the local scan with Node1 excited and with Node2 excited all PASS; the
  Node1 phases written per point and the excited node are the expected ones.

## 3. Use and expectations

- parity_4 XX/XY/YX/YY with Node1 X1 / Y1 = X1 + 0.25 and Node2 X2 / Y2 = X2 + 0.25 (turns): dummy_variable =
  1000 x phase1 + phase2, e.g. X1 0.137, X2 0.420 -> XX 137.42, XY 137.67, YX 387.42, YY 387.67. Node1's phase has
  0.001-turn (0.36 deg) steps.
- Local scan: one-click heralds come at the single-photon rate (a few % of cycles), so a 400-herald 8-phase fringe
  should take well under an hour per node in the production cycle (~46 ms per non-herald cycle).
- The mapping lead (`t_start_MW_mapping_mu`) is unchanged; the single-click herald path has the same instructions as
  parity_3's except that the click sum is not halved.
