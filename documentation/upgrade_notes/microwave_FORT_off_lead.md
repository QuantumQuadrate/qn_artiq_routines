# FORT-off microwave spectroscopy: FORT turn-off lead and fixed restore (2026-12-01)

## Why

The 11-30/12-01 FORT-OFF campaign found that Node2's FORT-off Rabi MW01 centre moves by about −39 kHz when the pulse
is halved, from 5.4 to 2.91 µs at the same −1 dB. A joint refit with a shared Rabi frequency keeps the shift, so it is
not a fit artefact.

One candidate is FORT light left during the first part of the pulse. In `microwave_Rabi_2_FORT_off_experiment` the FORT
RF switches off only 1 µs before the MW switch opens, and the optical extinction has never been measured. A second
problem: that function restores the FORT 1 µs after each pulse, so the half pulse had a shorter dark time and different
recapture timing (survival 0.79 against 0.57).

## What

Three new experiment functions and their shared body, appended to `subroutines/experiment_functions.py`:

| Function | FORT RF off before the MW opens (programmed / emulator) |
|---|---|
| `microwave_Rabi_2_FORT_off_lead1_experiment` | 1 µs / 1.000 µs |
| `microwave_Rabi_2_FORT_off_lead3_experiment` | 3 µs / 2.993 µs |
| `microwave_Rabi_2_FORT_off_lead5_experiment` | 5 µs / 4.993 µs |
| `_microwave_Rabi_2_FORT_off_window(self, lead_us)` | the shared body (not registered with GVS) |

The body is `microwave_Rabi_2_FORT_off_experiment` with three edits:

1. **The FORT switch-off moves earlier.** The MW-open instant does not move: OP-coil LDAC → MW open stays 1621.029 µs at
   1.5 ms / 100 µs / 2 µs. The 5 µs lead switches the FORT off inside the 10 µs gap that follows the OP DMA, about 8 µs
   after the last OP event.
2. **The FORT comes back at a fixed time:** MW open + max(`t_microwave_pulse` + 1 µs, `t_FORT_drop`). Setting
   `t_FORT_drop` (run-only override) to the longest pulse of a run + 1 µs gives every pulse length of the run the same
   restore instant, the same dark time (lead + window) and the same later timeline. `t_FORT_drop` = 0 restores 1 µs after
   the pulse, as before.
3. **No separate release.** In these versions `t_FORT_drop` only sets that window; the deployed function's extra
   release after the pulse is not played.

No new ExperimentVariable, dataset or DMA name. Overrides are validated against the existing variables, so the lead is
fixed per function. `microwave_Rabi_2_FORT_off_experiment` is unchanged.

## Verified before deploying

- **Emulator** (`S:/fo2/emu_lead.py`): Node2 at 5.4 and 2.91 µs with a 6.4 µs window, plus Node1 MW00/MW01.
  - LDAC → MW open is 1621.029 µs and OP light off → MW open is 17.761 µs in every variant.
  - The FORT comes back 6.4 µs after MW open for both pulse lengths. Dark time: 7.400 / 9.393 / 11.393 µs.
  - Within a lead, full and half differ only in the MW-close edge.
  - Lead 1 at 5.4 µs is event-identical to the deployed function. Lead 3 and 5 differ only in FORT events before the MW
    edge.
  - No underflow candidate and no timeline rewind. A zero pulse switches no FORT.
- **Offline compile:** 10/10 PASS.
- **Unit tests:** `tests/test_fort_off_lead_microwave_functions_master_satellite.py` 9/9. The existing FORT-off (11),
  holding (24) and MSO (34) suites pass. The GVS and two-node suites fail as before. The GVS registry count goes from 33
  to 36, which is these three functions.

## Not verified

- **Programmed timing only.** The optical FORT extinction time and the MW turn-on are not measured by this code. The
  0.42 µs "dead time" is a Rabi-fit parameter, not a measured latency.
