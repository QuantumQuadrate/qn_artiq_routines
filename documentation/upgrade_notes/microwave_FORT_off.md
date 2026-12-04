# FORT-OFF microwave spectroscopy: `microwave_Rabi_2_FORT_off_experiment`

**Started:** 2026-11-30 **Status:** DEPLOYED 2026-11-30 (night), uncommitted. Built in a scratch copy, compiled
offline and run in the emulator there; unit tests on the scratch copy and the live tree.

User, 2026-11-30: baseline comparison of the CURRENT FORT-OFF MW00 and MW01 resonances on both nodes before any
field matching; no FORT-ON measurement or light-shift-corrected estimate may stand in for an OFF resonance.
Every existing MW00/MW01 scan (`microwave_Rabi_2_experiment`, MSO Frequency_00/01_Scan) holds the atom at the
HOLDING FORT level during the pulse, so a new sequence was needed.

## 1. What changed

`subroutines/experiment_functions.py`: one function appended at the end; nothing above it is edited.

`microwave_Rabi_2_FORT_off_experiment` is `microwave_Rabi_2_experiment` with exactly three statements changed
inside `if self.t_microwave_pulse > 0.0:`:

1. the pre-pulse FORT set writes `amplitudes[1]` (science) instead of `amplitudes[2]` (holding). It is the same SPI
   transaction with the same IO_UPDATE time, so every later event keeps its timestamp;
2. `dds_FORT.sw.off()` 1 us before the MW switch opens (the parent's `delay(2 * us)` split 1 + 1 us);
3. `dds_FORT.sw.on()` 1 us after the MW switch closes (the second `delay(2 * us)` split 1 + 1 us).

The FORT is dark for `t_microwave_pulse + 2 us` (programmed command times) and comes back at the science
amplitude. Everything else is the parent's: loading and recycling, first shot, recooling, the OP DMA and the
coil timeline, the MW DDS settings, the `t_FORT_drop` branch (a separate release after the restore), the
chopped blow-away, the second shot, end_measurement and every dataset. No ExperimentVariable, no dataset and no
DMA name is added. With `t_microwave_pulse` 0 the function plays exactly the parent's events.

`tests/test_fort_off_microwave_functions_master_satellite.py` (new, 11 AST tests): the child is the parent plus
exactly these three changes, the MW edge keeps its time, the FORT is dark across the pulse and comes back at
science, no two switch events share a timestamp, nothing new is read or written.

## 2. Verification before deploy

- Emulator (scratch copy, run overrides of RIDs 42347 Node1 / 42353 and 42360 Node2): child output = parent
  output + 2 FORT switch events per shot and the pre-pulse amplitude word (holding -> science); MW-on time
  identical; O.P.-coil LDAC -> MW on = 1621.029 us on both nodes; FORT dark 6.2 / 16.9 us (Node1 MW00 / MW01,
  pulses 4.2 / 14.9 us) and 9.3 / 7.4 us (Node2 MW00 / MW01, 7.3 / 5.4 us); no underflow candidate; at most 7
  events on one timestamp.
- Offline compile (`compile_check_master_satellite.py`, GVS single node): Node1 and Node2, MW00 and MW01 pulses: PASS.
- Unit tests (scratch and live, analysis venv): the new file 11/11 OK; the holding (24) and MSO (34) suites OK;
  the GVS (3 failures) and two-node (1 failure) suites fail exactly as before the change.

## 3. Use

- GVS single node (`GeneralVariableScan_master_satellite_single_node`), `experiment_function`
  `microwave_Rabi_2_FORT_off_experiment`, `scan_variable1_name` `f_microwaves_dds`, `run_health_check` False and
  `health_check_optimize_directly` False. Nothing is written back.
- Put the node's ACQUISITION overrides in its own override field (run-only AY: Node1 3.346 V, Node2 6.651 V on
  2026-11-30) and `'t_microwave_pulse'` = the pi time of the line, unchanged within a comparison.
- Survival: the atom is released for `t + 2 us` from science after OP. Release-recapture in this context (Node1,
  2026-11-25, RID 41978/41981): 10 us -> ~0.45 of the no-release retention, 20 us -> ~0.2, 100 us -> ~0. The loss
  is state-independent: it lowers the contrast, not the line centre. Measure the OFF-window survival with a
  far-detuned point (f_microwaves_00_dds - 12 MHz) in this function against the same point in the parent.
- Not measured optically: the FORT light during the window (Urukul RF switch + AOM, sub-us edges; the chopped
  readout relies on 0.35-0.5 us FORT-off windows). The atomic release-recapture shows the trap is off.
