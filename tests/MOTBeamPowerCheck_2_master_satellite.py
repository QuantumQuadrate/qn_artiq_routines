"""
MOTBeamPowerCheck_2: one node's fiber-AOM beam photodiodes vs the DDS amplitude factor, atom free (2026-12-05, Node2 PGC
beam-balance study C0; Documents/reports/20261205_node2_pgc_balance/PROTOCOL.md).

Same measurement as MOTBeamPowerCheck_master_satellite (one beam at a time, cooling double-pass on, repump RF blocked,
exactly how AOMPowerStabilizer measures its "series" channels), with two additions:
  * the cooling double pass runs at the PGC setting (f_cooling_DP_PGC, ampl_cooling_DP_PGC): the light the PGC uses;
  * each selected beam is sampled at a list of DDS amplitude factors f (amplitude = the power feedback left x f), and
    with its AOM off (the photodiode dark value of that channel).
Per round and beam: dark, then every factor in order, the beam off in between; the beam is restored to the power feedback
left before the next beam. Nothing is written back to any stored value; no feedback runs.

Results (run-local, archived in the h5):
  MOT_beam_scan_factors                         the factor list
  MOT_beam_scan_PD_A<k>_<node>                  raw volts, round-major: n_factors values per round
  MOT_beam_scan_dark_A<k>_<node>                raw volts with that AOM off, one per round
  MOT_beam_scan_p_AOM_dB_<node>                 the feedback-left powers applied (dB), A1..A6
analyze() prints each beam's relative power r(f) = (V(f) - V_dark) / (V(1) - V_dark) (mean over rounds).

At the end the node is left in the MOT-light state feedback leaves it in, every AOM back at the power feedback left.
The other node is not touched.
"""

from artiq.experiment import *
import logging
import numpy as np

import sys, os
### ARTIQ puts only this file's own directory on sys.path; the worker's cwd is
### artiq-master, so add the repository from there before any repo import.
cwd = os.getcwd() + "\\"
sys.path.append(cwd)
sys.path.append(cwd + "\\repository\\qn_artiq_routines")

from utilities.BaseExperiment_master_satellite import (
    BaseExperimentMasterSatellite,
    _DatasetRedirectMixin,
)
from utilities.conversions import dB_to_V


class MOTBeamPowerCheck_2_master_satellite(_DatasetRedirectMixin, EnvExperiment):
    """MOTBeamPowerCheck_2_master_satellite
    One node's fiber-AOM photodiodes vs the DDS amplitude factor (dark included), atom free, at the PGC cooling setting;
    nothing written back.
    """

    VALID_NODES = ("Node1", "Node2")
    ALL_BEAMS = ("dds_AOM_A1", "dds_AOM_A2", "dds_AOM_A3", "dds_AOM_A4", "dds_AOM_A5", "dds_AOM_A6")
    FACTOR_MIN, FACTOR_MAX = 0.3, 1.8

    def build(self):
        self.base = BaseExperimentMasterSatellite(experiment=self)
        self.base.build()

        self.setattr_argument(
            "selected_node",
            EnumerationValue(self.VALID_NODES, default="Node2"),
            "Node selection",
            tooltip="Node1 = alice, Node2 = bob. Only this node's hardware is initialized and used.",
        )
        self.setattr_argument(
            "beams",
            StringValue("A1,A2,A3,A4"),
            tooltip="Comma-separated beams to scan (A1..A6).",
        )
        self.setattr_argument(
            "factors",
            StringValue("0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4"),
            tooltip="Comma-separated DDS amplitude factors (x the power feedback left), strictly increasing.",
        )
        self.setattr_argument(
            "n_rounds",
            NumberValue(20, type='int', scale=1, ndecimals=0, step=1),
            tooltip="How many times to scan every selected beam.",
        )
        self.setattr_argument(
            "t_between_rounds_ms",
            NumberValue(10, type='int', scale=1, ndecimals=0, step=1),
            tooltip="Pause after each round.",
        )
        print("build - done")

    def prepare(self):
        node = str(self.selected_node)
        if node not in self.VALID_NODES:
            raise ValueError(f"Unsupported selected_node {self.selected_node!r}; expected 'Node1' or 'Node2'.")
        names = [s.strip() for s in str(self.beams).split(",") if s.strip()]
        if not names or any(n not in ("A1", "A2", "A3", "A4", "A5", "A6") for n in names) or len(set(names)) != len(names):
            raise ValueError(f"beams must be distinct names among A1..A6, got {self.beams!r}")
        fac = [float(s) for s in str(self.factors).split(",") if s.strip()]
        if len(fac) < 4 or any(b <= a for a, b in zip(fac, fac[1:])) or not (self.FACTOR_MIN <= fac[0] and fac[-1] <= self.FACTOR_MAX):
            raise ValueError(f"factors must be >= 4 strictly increasing values in [{self.FACTOR_MIN}, {self.FACTOR_MAX}]")
        if 1.0 not in fac:
            raise ValueError("factors must include 1.0 (the reference)")
        self.base.configure_execution("single_node", node)
        ### The shared feedback code reads the alice/bob presentation.
        self.which_node = self.base.NODE_LEGACY_NAMES[node]
        self.base.prepare()
        ### Builds self.laser_stabilizer from the node's feedback config, with every channel at its stored frequency and
        ### p_AOM_A*_<node> power.
        self.base.prepare_laser_stabilizer()

        channels = {ch.name: ch for ch in self.laser_stabilizer.all_channels}
        missing = [b for b in self.ALL_BEAMS if b not in channels]
        if missing:
            raise RuntimeError(f"{node}'s laser stabilizer has no channel for {missing}.")
        self.all_beams = [channels[b] for b in self.ALL_BEAMS]
        self.scan_beams = [channels["dds_AOM_" + n] for n in names]
        self.scan_names = names
        self.factor_list = fac
        self.n_factors = len(fac)
        self._node = node
        self.scan_datasets = [f"MOT_beam_scan_PD_{n}_{node}" for n in names]
        self.dark_datasets = [f"MOT_beam_scan_dark_{n}_{node}" for n in names]
        self.applied_power_dataset = f"MOT_beam_scan_p_AOM_dB_{node}"
        self.applied_dB = []
        ### run-local names nothing else writes; seeded on the host (append_to_dataset needs an existing dataset)
        for name in self.scan_datasets + self.dark_datasets:
            self.set_dataset(name, [], broadcast=False, persist=False, archive=True)
        self.set_dataset("MOT_beam_scan_factors", fac, broadcast=False, persist=False, archive=True)
        self.set_dataset("MOT_beam_scan_beams", ",".join(names), broadcast=False, persist=False, archive=True)
        for ch in self.scan_beams:
            print(f"{node} {ch.name}: stabilizer sampler #{ch.buffer_index // 8}, ch {ch.buffer_index % 8}, "
                  f"set point {float(ch.set_points[0])}")
        print("prepare - done")

    def run(self):
        ### The powers feedback left, read NOW (see MOTBeamPowerCheck_master_satellite.run).
        self.applied_dB = []
        for ch in self.all_beams:
            dB = float(self.get_dataset(ch.dB_dataset, archive=False))
            ch.amplitude = dB_to_V(dB)
            ch.amplitudes[0] = ch.amplitude
            self.applied_dB.append(dB)
        self.set_dataset(self.applied_power_dataset, self.applied_dB, broadcast=False, persist=False, archive=True)
        self.scan_amplitudes = [[ch.amplitude * f for f in self.factor_list] for ch in self.scan_beams]
        if any(a > ch.max_ampl for row, ch in zip(self.scan_amplitudes, self.scan_beams) for a in row):
            raise ValueError("a scan amplitude exceeds the channel's max_ampl; lower the largest factor")
        self.measure_scan()

    @kernel
    def measure_scan(self):
        self.base.initialize_hardware()
        self.core.break_realtime()
        delay(1 * ms)

        ### As AOMPowerStabilizer.run before a series measurement: the photodiodes see the cooling light only.
        self.ttl_repump_switch.on()            # block RF to the repump AOM
        self.ttl_pumping_repump_switch.on()    # block RF to the pumping repump AOM
        delay(1 * ms)
        for ch in self.all_beams:
            ch.set_dds_to_defaults()
            delay(0.1 * ms)
            ch.dds_obj.sw.off()
            delay(0.1 * ms)
        ### the PGC light: cooling DP at the PGC setting
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
        delay(0.1 * ms)
        self.dds_cooling_DP.sw.on()
        delay(1 * ms)

        for n in range(self.n_rounds):
            self.core.break_realtime()
            b = 0
            for ch in self.scan_beams:
                ### dark: this AOM off (every AOM is off between measurements)
                delay(ch.t_measure_delay)
                self.laser_stabilizer.measure()
                delay(0.1 * ms)
                self.append_to_dataset(self.dark_datasets[b], self.laser_stabilizer.measurement_array[ch.buffer_index])
                for k in range(self.n_factors):
                    ch.dds_obj.set(frequency=ch.frequency, amplitude=self.scan_amplitudes[b][k])
                    delay(0.1 * ms)
                    ch.dds_obj.sw.on()
                    delay(ch.t_measure_delay)      # detector rise time
                    self.laser_stabilizer.measure()
                    delay(0.1 * ms)
                    self.append_to_dataset(self.scan_datasets[b], self.laser_stabilizer.measurement_array[ch.buffer_index])
                    ch.dds_obj.sw.off()
                    delay(0.1 * ms)
                    self.core.break_realtime()
                ### back to the power feedback left
                ch.dds_obj.set(frequency=ch.frequency, amplitude=ch.amplitude)
                delay(0.1 * ms)
                b += 1
            delay(self.t_between_rounds_ms * ms)

        ### Leave the MOT light on at the feedback-left powers, as feedback does (leave_MOT_AOMs_on).
        self.core.break_realtime()
        for ch in self.all_beams:
            ch.set_dds_to_defaults()
            delay(0.1 * ms)
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        self.ttl_repump_switch.off()           # enable RF to the repump AOM
        delay(0.1 * ms)
        for ch in self.all_beams:
            ch.dds_obj.sw.on()
            delay(10 * us)
        self.dds_cooling_DP.sw.on()
        delay(1 * ms)

    def analyze(self):
        print(f"MOT beam photodiode scan, {self._node}, cooling DP at the PGC setting:")
        fac = np.asarray(self.factor_list, dtype=float)
        i1 = int(np.argmin(np.abs(fac - 1.0)))
        for name, ds, dk in zip(self.scan_names, self.scan_datasets, self.dark_datasets):
            v = np.asarray(self.get_dataset(ds), dtype=float)
            d = np.asarray(self.get_dataset(dk), dtype=float)
            if v.size < len(fac) or d.size == 0:
                print(f"  {name}: no complete round")
                continue
            m = v[: (v.size // len(fac)) * len(fac)].reshape(-1, len(fac))
            r = (m - d[: m.shape[0], None]) / (m[:, [i1]] - d[: m.shape[0], None])
            print(f"  {name}: dark {d.mean():.4f} V, V(1) {m[:, i1].mean():.4f} V; r(f) " +
                  ", ".join(f"{f:.2f}:{x:.3f}" for f, x in zip(fac, r.mean(0))))
