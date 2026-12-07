# Atom-photon parity with excitation-anchored MW11 mapping (direct mapping v2)

**Started:** 2026-12-06. **Status:** deployed 2026-12-06. Source: the user-supplied package `direct_mapping_v2.zip` (HANDOVER_FOR_CLAUDE.txt; offline-tested against a44933c). Report, backups, package copy and validation: `Documents/reports/20261206_direct_mapping_v2/`.

## What was added (nothing existing is edited)
- **`subroutines/experiment_functions.py`, appended after the PGC3 block.** The package's three functions:
  - `prepare_direct_mapping_metadata`: a dataset-only RPC;
  - `record_excitation_direct_mapping`: a DMA recorder;
  - `atom_photon_parity_direct_mapping_experiment`: the GVS entry.
  - Also its `from artiq.coredevice.exceptions import RTIOUnderflow`.
  - parity11 and every existing helper are unchanged; their ASTs were verified identical.
- **One deviation from the package**, needed for the ARTIQ compiler: the kernel indexed the DMA-offset tuple (`offsets[k]`), which ARTIQ kernels cannot do. The six offsets are now unpacked into named locals. Behaviour is unchanged; the package's 20 offline tests pass on the result.
- **`ExperimentVariables_master_satellite_Node1.py` / `_Node2.py`:** `t_FORT_on_to_MW_mapping_NodeX` (SECONDS, GUI in us, default 2e-6). In a selected-node GVS it is scanned as the bare name `t_FORT_on_to_MW_mapping`.
- **`InitializeDirectMappingDelay.py` (repo root):** creates only those two datasets, only if absent, at 2e-6, with no hardware. It must have run before the declarations are live (it ran on 2026-12-06), otherwise every master-satellite experiment stops at prepare with missing datasets.

## Sequence (per OP cycle, one excitation attempt)
1. first_shot, then OP at science.
2. MW11 DDS setup and the existing 5 us wait, then FORT to holding (`amplitudes[2]`) immediately before the excitation DMA, so the atom spends about 5 us at holding before release (the DMA keeps its 5 us EXC0-on to FORT-off lead). Reordered 12-06 22:16; before that, holding was set right after OP, about 11 us before release. Whether this changes survival is not yet established.
3. Excitation DMA: FORT off; the original excitation and gates; FORT on at the original time, now at holding; MW11 on at FORT-on + `t_FORT_on_to_MW_mapping`; the calibrated pi; then the fixed-time MW DDS change.
4. Timestamps; on a single-channel herald, the RF analysis at a fixed time (200 us after the DMA end), then FORT back to science, blow-away, parity shot.
5. A miss restores science and returns through second_shot / end_measurement. No second attempt is made from the mapped state.

`t_MW_RF_pulse` is used literally: 0 for Z, the calibrated pi/2 for transverse parity. `dummy_variable` is the RF phase in TURNS. The timestamp phase correction is OFF (`phase_correction_hz = 0.0`).

## Restore
Restore the three backed-up files from `Documents/reports/20261206_direct_mapping_v2/backup_pre_deploy/` (sha16 77dac06c9ef656e3 / b6ad5c09c2559a1f / 69baaad9e3cf7315) and delete `InitializeDirectMappingDelay.py`. The two datasets can stay; nothing reads them once the declarations are gone.

## 2026-12-06 18:12: timestamp phase-correction override
- **Variable:** `direct_mapping_phase_correction_hz_Node1/2` (Hz, default 0.0 = OFF; the GUI shows MHz). Created by the extended InitializeDirectMappingDelay (RID 42816) before the declarations went live.
- **Kernel change:** only the local coefficient line, now `phase_correction_hz = self.direct_mapping_phase_correction_hz`. Everything else is unchanged.
- **Verified on hardware (RID 42817):**
  - OFF records zero correction and programmed = nominal;
  - ON records k·dt;
  - every timing column is identical.
- experiment_functions ec39445b2a1b8be1; ExperimentVariables Node1 8a52beefa35cf193, Node2 51dae74c12fd7f0e.
- Backup of the previous version: Documents/reports/20261206_direct_mapping_v2/backup_pre_phasecorr_patch/.
