# Local phase reference with a preparation-only cycle (2026-11-30)

**Purpose: the Node2 Stage 1 pilot.** It asks whether the Node2 cycle-0 phase offset (+78° in the Stage F references) comes from the different history before a pass's first excitation cycle.

**What changes.** Everything is in `subroutines/experiment_functions_two_nodes.py`, and it is additions only: no existing function, recorder or ExperimentVariable changes.

## New functions

### `_run_atom_atom_local_phase_scan_ZZ_3_2` (kernel)

A copy of `_run_atom_atom_local_phase_scan_ZZ_3`, controlled by the run-local attribute `_local_phase_prep_cycles`:

- **0 prep cycles (arm A):** the copy is the deployed kernel event for event.
- **1 prep cycle (arm B):** every pass runs one *preparation-only cycle* before its first excitation cycle.

**The preparation cycle** is a complete non-herald cycle:
- the OP trace;
- the excitation trace with its photon reads and drains;
- 1 ms at the OP field;
- the coil reset dwell;
- recool, atom check, recool.

It differs from a later cycle in one way: the excited node's GRIN2 RF stays off from the pass set-up until that cycle's excitation trace has played, so there is no excitation light. A click in it (background) never heralds.

**Placement of the RF switch.** It goes back on right after the excitation trace, 1 ms before the PGC coils, and stays on as in every later cycle. Each pass thus has one GRIN2 RF on-event moved; no other output changes.

**Records** (`_2:` comments mark every change):
- `excitation_cycle_of_row` and `n_excitation_cycles` count **excitation** cycles only. 0 is the first one; −1 means the pass ended in its preparation cycle.
- Per pass: `local_phase_pass_prep_cycles`, `local_phase_pass_heralded`, `local_phase_pass_checks_passed`.

### `Two_nodes_atom_atom_local_phase_2_experiment` (host entry point)

A copy of `Two_nodes_atom_atom_local_phase_experiment`, with the condition taken from the scan variable:

`dummy_variable` = 1000 × condition + the excited node's RF phase (turns, [0, 1))

| Condition | Arm | Readout |
|---|---|---|
| 0 | A (current sequence) | X: π/2 analysis |
| 1 | B (one preparation cycle) | X |
| 2 | A | Z: no analysis pulse on the excited node |
| 3 | B | Z |

The idle node always plays its π/2, so its events are the same in every condition. A and B points interleave inside one run, i.e. one calibration epoch. The Z photon plates come from the run's node dictionary.

**New records** (programmed values and recorded outcomes only):

- **Per herald:**
  - `local_phase_condition_of_row`, `local_phase_prep_cycles_of_row`, `local_phase_readout_Z_of_row`;
  - the leads: `local_phase_lead_mu_Node1_of_row`, `local_phase_lead_mu_Node2_of_row`, `local_phase_playback_lead_mu_of_row`;
  - the excited node's calibration: `local_phase_f11_Hz_of_row`, `local_phase_f_m11_Hz_of_row`, `local_phase_f_MW_RF_Hz_of_row`, `local_phase_t_MW11_s_of_row`.
- **Per scan point:** `local_phase_point_condition`, `local_phase_point_t_start_s`, `local_phase_point_t_end_s`, `local_phase_point_heralds`.

Command timing reconstructed from the programmed values is an analysis step. It is not a measured latency.

## Verification

**Scratch copies:** `S:/hp/base` (deployed) and `S:/hp/work`.

**Unit tests** (`tests/test_experiment_functions_two_nodes.py`):
- New tests:
  - a documented-diff test of the kernel and of the wrapper's records;
  - a host test of the wrapper: conditions, gating, pulses and phases, restore, per-herald, per-point and per-pass rows, underflow trim, refusals.
- Updated tests: the entry-point lists; the herald test now accepts `n_clicked == 1 and not prep_cycle`; the no-applet set.
- Result: 25 tests. The one failure (`test_no_run_of_switch_events_shares_a_timestamp`) predates this change and appears identically on the deployed copy.

**Emulator** (`S:/hp/emu`, template RID 42331):
- **Arm A vs the deployed kernel:** all 31,690 RTIO outputs and all DMA recordings are identical.
- **Arm B:**
  - each preparation cycle equals a later non-herald cycle except the moved GRIN2 RF on-event (DDS SPI writes matched within the 8-mu grid);
  - B's excitation cycles equal A's;
  - a stray click in a preparation cycle does not herald;
  - a failed preparation check ends the pass with `n_excitation_cycles` −1.
- **Mixed run:** the per-point records and the Z points (no Node2 MW+RF; Node1 unchanged) are correct.

**Offline ARTIQ compile:** conditions 0–3, the light-off blow-away survival run, the Z plates, and the deployed entry point all compile.
