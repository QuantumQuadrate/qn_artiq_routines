"""
MOTBeamPowerCheck_3: one node's fiber-AOM beam photodiodes for the Node2 cooling optimization calibration, atom free
(2026-12-06; SPEC S:/n2opt/impl/spec/SPEC.md section 3; plan v3 section 5: C1-6, C2-6, C4, C5, C7, V, C3-end).

A copy of MOTBeamPowerCheck_2_master_satellite (MBPC2, which stays byte-identical) driven by a plan JSON
(schema mbpc3_plan_v1, argument plan_path) instead of a factor list. Every cell measures ONE beam:
  * static cell (C1-6, C2-6, C5, C7, V, C3-end, darks), as MBPC2 measures: per cell the cooling double pass is set when
    it differs from the previous cell (then dp_settle_ms), the DP switch per dp_on, the MOT-repump TTL per repump (blocked
    except in repump cells), the beam's amplitude, the beam's RF on (not for darks), the channel's t_measure_delay (5 ms
    for A1-A6 on Node2), laser_stabilizer.measure() (every Sampler channel of the stabilizer, 20 averages), the beam's RF
    off and back to the power feedback left; one record [cell index, all 8 x num_samplers channel values] per cell;
  * pulse cell (C4, mode "pulse" only): the PGC3 fresh or reused light history replayed with only the beam under test
    switched, a candidate PGC pulse (double pass at (dp_f_hz, dp_ampl), the beam at its amplitude, light on for T_s)
    sampled directly (Sampler.sample_mu, converted to volts after the timed part exactly as Sampler.sample does) on the
    beam's own Sampler card at pulse_offsets_us after the light-on, the light-off at T_s, the PGC3 7-write restore group
    (DP back to the PGC setting, A1..A6 back to the live amplitudes), and 1036.304 us after the light-off an RO1-like
    pulse (DP at the RO setting, the beam on if it is one of A1-A4, A5/A6 off) sampled at ro_offsets_us. Static
    companion cells may be mixed in. A cell that raises RTIOUnderflow is listed in mbpc3_underflow_cells (a pulse cell is
    also recorded with status 1, a static cell gets no record), the node is re-initialized (core.reset clears every RTIO
    FIFO) and the run continues.
The plan's cell order is the execution order (the driver randomizes it with the plan's recorded seed). Nothing is written
back to any stored value; no feedback runs; at the end the node is left exactly as MBPC2 leaves it (MOT light on, every
AOM at the power feedback left, the pumping repump blocked). The other node is not touched.

Refusals (ValueError before any kernel): unknown schema / mode / beam / node; a resolved amplitude above 0.9 x the
channel's max_ampl; dp_ampl above ampl_cooling_DP_MOT; dp_f outside [110, 150] MHz; T_s outside [0.2, 5] ms; pulse
offsets outside [0, T - 50 us] or RO offsets outside [0, 10.3 ms - 50 us], spacing below 12 us; more than 8000 static or
600 pulse cells; malformed cells.

Results (run-local, archived; MBPC2's datasets are not written):
  mbpc3_plan_json, mbpc3_plan_sha256      the plan text (universal newlines) and its sha256
  mbpc3_mode, mbpc3_version, mbpc3_plan_path
  mbpc3_cells                             JSON text of the cells as executed: "index", "amp" = absolute amplitude
  mbpc3_live_amp, mbpc3_live_dB           A1..A6 amplitude / dB the feedback left, read in run()
  mbpc3_max_ampl                          A1..A6 max_ampl of the stabilizer channels
  mbpc3_ref_dp                            [f_PGC, ampl_PGC, f_MOT, ampl_MOT, f_RO, ampl_RO] of the cooling double pass
  mbpc3_channel_map                       JSON text: beam -> [sampler index, channel] (+ FORT, sampler names)
  mbpc3_meas                              static records [cell index, 8 x num_samplers volts]
  mbpc3_pulse, mbpc3_pulse_layout         pulse records (fixed length per run) and their layout (JSON text)
  mbpc3_underflow_cells                   indices of cells that raised RTIOUnderflow (normally empty)
  mbpc3_t_start, mbpc3_t_end              host wall clock around the kernel
"""

from artiq.experiment import *
from artiq.coredevice.sampler import adc_mu_to_volt
import hashlib
import json
import math
import time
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


MBPC3_VERSION = "20261206_mbpc3_v1"
MBPC3_SCHEMA = "mbpc3_plan_v1"
MBPC3_MODES = ("static", "pulse")
MBPC3_BEAMS = ("A1", "A2", "A3", "A4", "A5", "A6")
MBPC3_INPLANE = ("A1", "A2", "A3", "A4")
MBPC3_DEFAULT_PLAN_PATH = "C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/calibration/MBPC3_PLAN.json"
MBPC3_MAX_STATIC_CELLS = 8000
MBPC3_MAX_PULSE_CELLS = 600
MBPC3_CAP_FRACTION = 0.9                 # fiber AOM amplitude <= 0.9 x max_ampl of its stabilizer channel
MBPC3_DP_F_MIN_HZ = 110.0e6              # the C2-6 grid includes 110-112 MHz (atom free)
MBPC3_DP_F_MAX_HZ = 150.0e6
MBPC3_DP_AMPL_TOL = 1e-9                 # relative tolerance of the dp_ampl <= ampl_cooling_DP_MOT refusal
MBPC3_T_MIN_S = 0.2e-3
MBPC3_T_MAX_S = 5.0e-3
MBPC3_RO_S = 10.3e-3                     # RO1-like pulse (and the reused history's RO-like pulse)
MBPC3_END_MARGIN_US = 50.0               # the last sample sits >= 50 us before its light-off
MBPC3_MIN_SPACING_US = 12.0              # one 8-channel sample occupies 8.96 us of RTIO timeline (cnv + 4 SPI words)
MBPC3_MAX_PULSE_SAMPLES = 250
MBPC3_MAX_RO_SAMPLES = 120
MBPC3_SETTLE_MAX_MS = 1000.0
MBPC3_WARMUP_MAX_MS = 10000.0
MBPC3_RO_GAP_MU = 1036304                # PGC light-off -> RO1 light-on in PGC3 (b) rows (SPEC 2.8)
MBPC3_RO_DP_LEAD_MU = 10000              # the RO1-like DP write 10 us before its light-on [I]
MBPC3_FRESH_MOT_S = 0.100                # fresh history: MOT-setting DP on with the beam RF on
MBPC3_FRESH_DARK_S = 0.051               # ... then the loader's MOT-dissipation wait (DP, repump off; beam RF on)
MBPC3_REUSED_GAP_S = 17.5e-3             # reused history: RO-like light-off -> pulse light-on, all RF off
MBPC3_REUSED_APPLY_S = 7 * 1.256e-6 + 5e-6 + 0.1e-3   # PGC3 reused-branch apply group before the light-on
MBPC3_PULSE_HEADER = ("cell", "status", "n_pulse", "n_ro", "t_off_minus_t_on_mu", "t_ro_minus_t_off_mu")


def _mbpc3_text_sha256(text):
    """sha256 (hex) of a text read with universal newlines (as the stage JSON rule of SPEC 1.1)."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _mbpc3_parse_plan(text, ref):
    """Parse and validate an MBPC3 plan JSON text. ref = {"node": selected node, "a_dp_mot": ampl_cooling_DP_MOT,
    "max_ampl": [A1..A6 max_ampl]}. Returns the normalized plan (defaults filled in); raises ValueError listing every
    problem (never repairs). Factor cells are checked against the live amplitudes later (_mbpc3_resolve)."""
    try:
        plan = json.loads(text)
    except ValueError as error:
        raise ValueError("MBPC3 plan JSON does not parse: %s" % error)
    p = []

    def need(cond, msg):
        if not cond:
            p.append(msg)
        return bool(cond)

    def is_num(v):
        return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v))

    if not isinstance(plan, dict):
        raise ValueError("MBPC3 plan refused: top level is not an object")
    need(plan.get("schema") == MBPC3_SCHEMA, "unknown schema %r (expected %r)" % (plan.get("schema"), MBPC3_SCHEMA))
    need(plan.get("node") == ref["node"], "plan node %r != selected_node %r" % (plan.get("node"), ref["node"]))
    mode = plan.get("mode")
    need(mode in MBPC3_MODES, "unknown mode %r (expected one of %s)" % (mode, MBPC3_MODES))
    need(isinstance(plan.get("tag"), str) and plan.get("tag"), "tag must be a non-empty string")
    seed = plan.get("seed")
    need(isinstance(seed, int) and not isinstance(seed, bool), "seed must be an int (recorded; the driver ordered the cells)")
    settle = plan.get("dp_settle_ms", 1.0)
    need(is_num(settle) and 0.0 <= float(settle) <= MBPC3_SETTLE_MAX_MS,
         "dp_settle_ms must be a number in [0, %.0f]" % MBPC3_SETTLE_MAX_MS)
    warm = plan.get("dp_warmup_ms", 1.0)
    need(is_num(warm) and 0.0 <= float(warm) <= MBPC3_WARMUP_MAX_MS,
         "dp_warmup_ms must be a number in [0, %.0f]" % MBPC3_WARMUP_MAX_MS)
    cells = plan.get("cells")
    if not need(isinstance(cells, list) and len(cells) > 0, "cells must be a non-empty list"):
        raise ValueError("MBPC3 plan refused (never repaired): " + "; ".join(p))
    a_mot = float(ref["a_dp_mot"])
    out = []
    n_static = 0
    n_pulse = 0
    for i, c in enumerate(cells):
        if not isinstance(c, dict):
            p.append("cell %d is not an object" % i)
            continue
        pulse = "history" in c
        kind = c.get("kind", "beam")
        beam = c.get("beam")
        need(beam in MBPC3_BEAMS, "cell %d: unknown beam %r" % (i, beam))
        need(kind in ("beam", "dark"), "cell %d: kind %r must be 'beam' or 'dark'" % (i, kind))
        f = c.get("dp_f_hz")
        need(is_num(f) and MBPC3_DP_F_MIN_HZ <= float(f) <= MBPC3_DP_F_MAX_HZ,
             "cell %d: dp_f_hz %r outside [%.0f, %.0f] Hz" % (i, f, MBPC3_DP_F_MIN_HZ, MBPC3_DP_F_MAX_HZ))
        a = c.get("dp_ampl")
        need(is_num(a) and 0.0 <= float(a) <= a_mot * (1.0 + MBPC3_DP_AMPL_TOL),
             "cell %d: dp_ampl %r outside [0, ampl_cooling_DP_MOT %.6f]" % (i, a, a_mot))
        need(isinstance(c.get("tag", ""), str), "cell %d: tag must be a string" % i)
        need(isinstance(c.get("warmup", False), bool), "cell %d: warmup must be a bool" % i)
        amp, fac = c.get("amp"), c.get("factor")
        if amp is None and fac is None:
            need(kind == "dark", "cell %d: exactly one of amp / factor (only a dark may omit both)" % i)
        else:
            need((amp is None) != (fac is None), "cell %d: exactly one of amp / factor" % i)
        if amp is not None:
            if need(is_num(amp) and float(amp) > 0.0, "cell %d: amp %r must be a positive number" % (i, amp)) and \
                    beam in MBPC3_BEAMS:
                cap = MBPC3_CAP_FRACTION * float(ref["max_ampl"][MBPC3_BEAMS.index(beam)])
                need(float(amp) <= cap, "cell %d: amp %.6f > 0.9 x max_ampl %.6f of %s" % (i, float(amp), cap, beam))
        if fac is not None:
            need(is_num(fac) and float(fac) > 0.0, "cell %d: factor %r must be a positive number" % (i, fac))
        d = {"kind": kind, "beam": beam, "amp": amp, "factor": fac, "dp_f_hz": f, "dp_ampl": a,
             "tag": c.get("tag", ""), "warmup": bool(c.get("warmup", False)), "pulse": pulse}
        if not pulse:
            n_static += 1
            need(isinstance(c.get("dp_on"), bool), "cell %d: dp_on must be a bool" % i)
            need(isinstance(c.get("repump"), bool), "cell %d: repump must be a bool" % i)
            d["dp_on"] = c.get("dp_on")
            d["repump"] = c.get("repump")
        else:
            n_pulse += 1
            need(c.get("history") in ("fresh", "reused"), "cell %d: history %r must be 'fresh' or 'reused'" %
                 (i, c.get("history")))
            need(c.get("z_style") == "pgc3", "cell %d: z_style %r must be 'pgc3'" % (i, c.get("z_style")))
            T = c.get("T_s")
            T_ok = need(is_num(T) and MBPC3_T_MIN_S - 1e-12 <= float(T) <= MBPC3_T_MAX_S + 1e-12,
                        "cell %d: T_s %r outside [%.4f, %.4f] s" % (i, T, MBPC3_T_MIN_S, MBPC3_T_MAX_S))
            T_us = float(T) * 1e6 if T_ok else 0.0
            for key, top, nmax, nmin in (("pulse_offsets_us", T_us - MBPC3_END_MARGIN_US, MBPC3_MAX_PULSE_SAMPLES, 1),
                                         ("ro_offsets_us", MBPC3_RO_S * 1e6 - MBPC3_END_MARGIN_US, MBPC3_MAX_RO_SAMPLES, 0)):
                offs = c.get(key)
                if not need(isinstance(offs, list) and nmin <= len(offs) <= nmax and all(is_num(x) for x in offs),
                            "cell %d: %s must be a list of %d..%d numbers" % (i, key, nmin, nmax)):
                    continue
                if T_ok or key == "ro_offsets_us":
                    need(all(0.0 <= float(x) <= top + 1e-6 for x in offs),
                         "cell %d: %s outside [0, %.1f] us (the window minus the %.0f us end margin)" %
                         (i, key, top, MBPC3_END_MARGIN_US))
                need(all(float(y) - float(x) >= MBPC3_MIN_SPACING_US - 1e-6 for x, y in zip(offs, offs[1:])),
                     "cell %d: %s must increase in steps >= %.0f us" % (i, key, MBPC3_MIN_SPACING_US))
            d.update(history=c.get("history"), z_style=c.get("z_style"), T_s=T,
                     pulse_offsets_us=c.get("pulse_offsets_us"), ro_offsets_us=c.get("ro_offsets_us"))
        out.append(d)
    need(n_static <= MBPC3_MAX_STATIC_CELLS, "%d static cells > %d" % (n_static, MBPC3_MAX_STATIC_CELLS))
    need(n_pulse <= MBPC3_MAX_PULSE_CELLS, "%d pulse cells > %d" % (n_pulse, MBPC3_MAX_PULSE_CELLS))
    if mode == "static":
        need(n_pulse == 0, "a static plan holds %d pulse cells" % n_pulse)
    elif mode == "pulse":
        need(n_pulse >= 1, "a pulse plan needs at least one pulse cell")
    if p:
        raise ValueError("MBPC3 plan refused (never repaired): " + "; ".join(p))
    return {"schema": MBPC3_SCHEMA, "node": plan["node"], "tag": plan["tag"], "seed": seed, "mode": mode,
            "dp_settle_ms": float(settle), "dp_warmup_ms": float(warm), "notes": plan.get("notes", ""),
            "n_static": n_static, "n_pulse": n_pulse, "cells": out}


def _mbpc3_resolve(plan, live_amp, max_ampl):
    """Absolute amplitude of every cell: amp as given, or factor x the live (feedback-left) amplitude read in run(); a
    dark without amp / factor gets the live amplitude. Refuses (ValueError) a non-positive live amplitude and any
    amplitude <= 0 or > 0.9 x max_ampl. Returns new cell dicts with "index" and "amp" filled in ("factor" kept)."""
    p = []
    for b, a0 in enumerate(live_amp):
        if not (math.isfinite(float(a0)) and float(a0) > 0.0):
            p.append("live amplitude %s = %r is not positive" % (MBPC3_BEAMS[b], a0))
    if p:
        raise ValueError("MBPC3 cells refused: " + "; ".join(p))
    out = []
    for i, c in enumerate(plan["cells"]):
        b = MBPC3_BEAMS.index(c["beam"])
        if c["amp"] is not None:
            a = float(c["amp"])
        elif c["factor"] is not None:
            a = float(c["factor"]) * float(live_amp[b])
        else:
            a = float(live_amp[b])
        cap = MBPC3_CAP_FRACTION * float(max_ampl[b])
        if not (math.isfinite(a) and 0.0 < a <= cap):
            p.append("cell %d: %s amplitude %.6f outside (0, 0.9 x max_ampl %.6f]" % (i, c["beam"], a, cap))
        d = dict(c)
        d["index"] = i
        d["amp"] = a
        out.append(d)
    if p:
        raise ValueError("MBPC3 cells refused (never clamped): " + "; ".join(p))
    return out


class MOTBeamPowerCheck_3_master_satellite(_DatasetRedirectMixin, EnvExperiment):
    """MOTBeamPowerCheck_3_master_satellite
    One node's fiber-AOM photodiodes per an MBPC3 plan JSON (static cells; C4 pulse cells), atom free; nothing written
    back.
    """

    VALID_NODES = ("Node1", "Node2")
    ALL_BEAMS = ("dds_AOM_A1", "dds_AOM_A2", "dds_AOM_A3", "dds_AOM_A4", "dds_AOM_A5", "dds_AOM_A6")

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
            "plan_path",
            StringValue(MBPC3_DEFAULT_PLAN_PATH),
            tooltip="MBPC3 plan JSON (schema mbpc3_plan_v1), written by the driver with an empty schedule.",
        )
        print("build - done")

    def prepare(self):
        node = str(self.selected_node)
        if node not in self.VALID_NODES:
            raise ValueError(f"Unsupported selected_node {self.selected_node!r}; expected 'Node1' or 'Node2'.")
        plan_path = str(self.plan_path).strip()
        with open(plan_path, encoding="utf-8") as fh:      # universal newlines, as the sha256 rule
            text = fh.read()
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
        self._node = node
        self.max_ampl = [float(ch.max_ampl) for ch in self.all_beams]
        ref = {"node": node, "a_dp_mot": float(self.ampl_cooling_DP_MOT), "max_ampl": self.max_ampl}
        self.plan = _mbpc3_parse_plan(text, ref)
        self.plan_text = text
        self.plan_sha256 = _mbpc3_text_sha256(text)

        samplers = self.laser_stabilizer.sampler_list
        names = []
        for s in samplers:
            hit = [n for n in ("sampler0", "sampler1", "sampler2") if getattr(self, n, None) is s]
            names.append(hit[0] if hit else "?")
        chmap = {b: [int(ch.buffer_index) // 8, int(ch.buffer_index) % 8] for b, ch in zip(MBPC3_BEAMS, self.all_beams)}
        if "dds_FORT" in channels:
            chmap["FORT"] = [int(channels["dds_FORT"].buffer_index) // 8, int(channels["dds_FORT"].buffer_index) % 8]
        chmap["_samplers"] = names
        chmap["_n_values"] = 8 * len(samplers)
        self.channel_map = chmap
        self._n_buf = 8 * len(samplers)

        ### run-local names nothing else writes; seeded on the host (append_to_dataset needs an existing dataset)
        for name, value in (("mbpc3_version", MBPC3_VERSION), ("mbpc3_plan_path", plan_path),
                            ("mbpc3_plan_json", text), ("mbpc3_plan_sha256", self.plan_sha256),
                            ("mbpc3_mode", self.plan["mode"]), ("mbpc3_max_ampl", list(self.max_ampl)),
                            ("mbpc3_ref_dp", [float(self.f_cooling_DP_PGC), float(self.ampl_cooling_DP_PGC),
                                              float(self.f_cooling_DP_MOT), float(self.ampl_cooling_DP_MOT),
                                              float(self.f_cooling_DP_RO), float(self.ampl_cooling_DP_RO)]),
                            ("mbpc3_channel_map", json.dumps(chmap, sort_keys=True)),
                            ("mbpc3_meas", []), ("mbpc3_pulse", []), ("mbpc3_underflow_cells", [])):
            self.set_dataset(name, value, broadcast=False, persist=False, archive=True)
        for b, ch in zip(MBPC3_BEAMS, self.all_beams):
            print(f"{node} {b}: stabilizer sampler #{ch.buffer_index // 8}, ch {ch.buffer_index % 8}, "
                  f"set point {float(ch.set_points[0])}, max_ampl {float(ch.max_ampl):.5f}")
        print(f"MBPC3 plan {self.plan['tag']} ({self.plan['mode']}): {self.plan['n_static']} static + "
              f"{self.plan['n_pulse']} pulse cells, sha256 {self.plan_sha256[:16]}")
        print("prepare - done")

    def run(self):
        ### The powers feedback left, read NOW (see MOTBeamPowerCheck_master_satellite.run).
        live_dB = []
        for ch in self.all_beams:
            dB = float(self.get_dataset(ch.dB_dataset, archive=False))
            ch.amplitude = dB_to_V(dB)
            ch.amplitudes[0] = ch.amplitude
            live_dB.append(dB)
        live = [float(ch.amplitude) for ch in self.all_beams]
        self.set_dataset("mbpc3_live_dB", live_dB, broadcast=False, persist=False, archive=True)
        self.set_dataset("mbpc3_live_amp", live, broadcast=False, persist=False, archive=True)
        cells = _mbpc3_resolve(self.plan, live, self.max_ampl)
        self.set_dataset("mbpc3_cells", json.dumps(cells, sort_keys=True), broadcast=False, persist=False, archive=True)
        self._kernel_tables(cells)
        self.set_dataset("mbpc3_t_start", time.time(), broadcast=False, persist=False, archive=True)
        try:
            self.measure_cells()
        finally:
            self.set_dataset("mbpc3_t_end", time.time(), broadcast=False, persist=False, archive=True)

    def _kernel_tables(self, cells):
        """Per-cell kernel lists, the pulse tables (offsets in mu, AD9910 words computed here with the drivers' own
        conversions, so the timed part writes exactly the words set() would) and the record buffers."""
        n = len(cells)
        ref_period = float(self.core.ref_period)

        def mu(seconds):
            ### rounded, as delay() and _pgc3_arm_tables do (Core.seconds_to_mu floors: 1 ms -> 999999 mu)
            return int(round(float(seconds) / ref_period))

        self._k_n_cells = n
        self._k_type = np.zeros(n, dtype=np.int32)       # 0 static beam, 1 static dark, 2 pulse beam, 3 pulse dark
        self._k_beam = np.zeros(n, dtype=np.int32)
        self._k_amp = np.zeros(n, dtype=float)
        self._k_dp_f = np.zeros(n, dtype=float)
        self._k_dp_a = np.zeros(n, dtype=float)
        self._k_dp_on = np.zeros(n, dtype=np.int32)
        self._k_repump = np.zeros(n, dtype=np.int32)
        self._k_pidx = np.full(n, -1, dtype=np.int32)
        self._k_settle = float(self.plan["dp_settle_ms"]) * 1e-3
        self._k_warmup = float(self.plan["dp_warmup_ms"]) * 1e-3
        pulses = [c for c in cells if c["pulse"]]
        npc = max(1, len(pulses))
        NP = max([1] + [len(c["pulse_offsets_us"]) for c in pulses])
        NR = max([1] + [len(c["ro_offsets_us"]) for c in pulses])
        self._np_max = NP
        self._nr_max = NR
        self._p_hist = np.zeros(npc, dtype=np.int32)
        self._p_T_mu = np.zeros(npc, dtype=np.int64)
        self._p_n = np.zeros(npc, dtype=np.int32)
        self._p_r = np.zeros(npc, dtype=np.int32)
        self._p_off0 = np.zeros(npc, dtype=np.int32)
        self._p_roff0 = np.zeros(npc, dtype=np.int32)
        self._p_card = np.zeros(npc, dtype=np.int32)
        self._p_chan = np.zeros(npc, dtype=np.int32)
        self._p_inplane = np.zeros(npc, dtype=np.int32)
        self._p_dp_ftw = np.zeros(npc, dtype=np.int32)
        self._p_dp_asf = np.zeros(npc, dtype=np.int32)
        self._p_amp_asf = np.zeros(npc, dtype=np.int32)
        offs, roffs = [], []
        dp = self.dds_cooling_DP
        j = 0
        for i, c in enumerate(cells):
            b = MBPC3_BEAMS.index(c["beam"])
            ch = self.all_beams[b]
            self._k_beam[i] = b
            self._k_amp[i] = float(c["amp"])
            self._k_dp_f[i] = float(c["dp_f_hz"])
            self._k_dp_a[i] = float(c["dp_ampl"])
            if not c["pulse"]:
                self._k_type[i] = 0 if c["kind"] == "beam" else 1
                self._k_dp_on[i] = 1 if c["dp_on"] else 0
                self._k_repump[i] = 1 if c["repump"] else 0
                continue
            self._k_type[i] = 2 if c["kind"] == "beam" else 3
            self._k_pidx[i] = j
            self._p_hist[j] = 0 if c["history"] == "fresh" else 1
            self._p_T_mu[j] = mu(float(c["T_s"]))
            self._p_n[j] = len(c["pulse_offsets_us"])
            self._p_r[j] = len(c["ro_offsets_us"])
            self._p_off0[j] = len(offs)
            self._p_roff0[j] = len(roffs)
            offs += [int(mu(float(x) * 1e-6)) for x in c["pulse_offsets_us"]]
            roffs += [int(mu(float(x) * 1e-6)) for x in c["ro_offsets_us"]]
            self._p_card[j] = int(ch.buffer_index) // 8
            self._p_chan[j] = int(ch.buffer_index) % 8
            self._p_inplane[j] = 1 if c["beam"] in MBPC3_INPLANE else 0
            self._p_dp_ftw[j] = dp.frequency_to_ftw(float(c["dp_f_hz"]))
            self._p_dp_asf[j] = dp.amplitude_to_asf(float(c["dp_ampl"]))
            self._p_amp_asf[j] = ch.dds_obj.amplitude_to_asf(float(c["amp"]))
            j += 1
        self._p_offs = np.array(offs or [0], dtype=np.int64)
        self._p_roffs = np.array(roffs or [0], dtype=np.int64)
        self._w_beam_ftw = np.array([ch.dds_obj.frequency_to_ftw(ch.frequency) for ch in self.all_beams], dtype=np.int32)
        self._w_live_asf = np.array([ch.dds_obj.amplitude_to_asf(ch.amplitude) for ch in self.all_beams], dtype=np.int32)
        self._w_dp_pgc_ftw = int(dp.frequency_to_ftw(float(self.f_cooling_DP_PGC)))
        self._w_dp_pgc_asf = int(dp.amplitude_to_asf(float(self.ampl_cooling_DP_PGC)))
        self._w_dp_ro_ftw = int(dp.frequency_to_ftw(float(self.f_cooling_DP_RO)))
        self._w_dp_ro_asf = int(dp.amplitude_to_asf(float(self.ampl_cooling_DP_RO)))
        self._ro_gap_mu = np.int64(MBPC3_RO_GAP_MU)
        self._ro_dp_lead_mu = np.int64(MBPC3_RO_DP_LEAD_MU)
        self._ro_mu = np.int64(mu(MBPC3_RO_S))
        self._t_fresh_mot = MBPC3_FRESH_MOT_S
        self._t_fresh_dark = MBPC3_FRESH_DARK_S
        self._t_reused_ro = MBPC3_RO_S
        self._t_reused_lead = MBPC3_REUSED_GAP_S - MBPC3_REUSED_APPLY_S
        self._tm = np.zeros(3, dtype=np.int64)
        self._moffs = np.zeros(NP + NR, dtype=np.int64)
        self._raw = np.zeros(8 * (NP + NR), dtype=np.int32)
        self._smp8 = [0] * 8                              # a list, as Sampler.sample passes to sample_mu
        self._rec_static = np.zeros(1 + self._n_buf, dtype=float)
        self._rec_pulse = np.zeros(len(MBPC3_PULSE_HEADER) + 9 * (NP + NR), dtype=float)
        layout = {"header": list(MBPC3_PULSE_HEADER), "NP": NP, "NR": NR, "values_per_sample": 8,
                  "fields": ["header", "pulse offsets (NP, mu from the pulse light-on)",
                             "RO offsets (NR, mu from the RO1-like light-on)", "pulse values (NP x 8 V, card channels 0-7)",
                             "RO values (NR x 8 V)"],
                  "unused": {"offset": -1.0, "value": 0.0},
                  "status": {"0": "ok", "1": "RTIOUnderflow caught: the cell's samples are invalid"},
                  "ro_gap_mu": MBPC3_RO_GAP_MU, "ro_mu": int(self._ro_mu), "card_of_beam": {
                      b: [int(ch.buffer_index) // 8, int(ch.buffer_index) % 8] for b, ch in zip(MBPC3_BEAMS, self.all_beams)}}
        self.set_dataset("mbpc3_pulse_layout", json.dumps(layout, sort_keys=True), broadcast=False, persist=False,
                         archive=True)

    @kernel
    def measure_cells(self):
        self.base.initialize_hardware()
        self.core.break_realtime()
        delay(1 * ms)
        self.start_state()
        dp_f = self.f_cooling_DP_PGC
        dp_a = self.ampl_cooling_DP_PGC

        for i in range(self._k_n_cells):
            self.core.break_realtime()
            if self._k_type[i] < 2:
                try:
                    if self._k_dp_f[i] != dp_f or self._k_dp_a[i] != dp_a:
                        dp_f = self._k_dp_f[i]
                        dp_a = self._k_dp_a[i]
                        self.dds_cooling_DP.set(frequency=dp_f, amplitude=dp_a)
                        delay(self._k_settle)
                    self.static_cell(i)
                except RTIOUnderflow:
                    ### no record for this cell (its values never came); the node re-initialized
                    self.recover()
                    self.append_to_dataset("mbpc3_underflow_cells", i)
                    dp_f = -1.0
            else:
                j = self._k_pidx[i]
                self._tm[0] = int64(-1)
                self._tm[1] = int64(-1)
                self._tm[2] = int64(-1)
                status = 0
                try:
                    self.pulse_cell(i, j)
                except RTIOUnderflow:
                    status = 1
                    self.recover()
                    self.append_to_dataset("mbpc3_underflow_cells", i)
                self.pulse_record(i, j, status)
                dp_f = -1.0                    # the pulse cell rewrote the DP: the next static cell sets it again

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

    @kernel
    def start_state(self):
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
        delay(self._k_warmup)                  # 1 ms by default, as MBPC2

    @kernel
    def recover(self):
        """After a caught RTIOUnderflow: initialize_hardware (core.reset clears every RTIO FIFO, so no half Urukul SPI
        transaction and no stale Sampler word survives; every DDS re-initialized), then the start state again."""
        self.base.initialize_hardware()
        self.core.break_realtime()
        delay(1 * ms)
        self.start_state()

    @kernel
    def static_cell(self, i):
        """One static cell (the DP was set by the caller when it changed). The stabilizer's measurement array is copied
        right after measure(), before any other call, as MBPC2 reads it."""
        ch = self.all_beams[self._k_beam[i]]
        if self._k_dp_on[i] == 1:
            self.dds_cooling_DP.sw.on()
        else:
            self.dds_cooling_DP.sw.off()
        if self._k_repump[i] == 1:
            self.ttl_repump_switch.off()       # enable RF to the repump AOM (repump cells only)
        else:
            self.ttl_repump_switch.on()        # block RF to the repump AOM
        ch.dds_obj.set(frequency=ch.frequency, amplitude=self._k_amp[i])
        delay(0.1 * ms)
        if self._k_type[i] == 0:
            ch.dds_obj.sw.on()
        delay(ch.t_measure_delay)              # detector rise time
        self.laser_stabilizer.measure()
        delay(0.1 * ms)
        for k in range(self._n_buf):
            self._rec_static[k + 1] = self.laser_stabilizer.measurement_array[k]
        self._rec_static[0] = float(i)
        ch.dds_obj.sw.off()
        delay(0.1 * ms)
        ### back to the power feedback left
        ch.dds_obj.set(frequency=ch.frequency, amplitude=ch.amplitude)
        delay(0.1 * ms)
        self.append_to_dataset("mbpc3_meas", self._rec_static)

    @kernel
    def pulse_cell(self, i, j):
        """One C4 pulse cell: the PGC3 history with only the beam under test switched, the candidate pulse sampled on the
        beam's card, the light-off at T, the PGC3 restore group, the RO1-like pulse sampled likewise."""
        b = self._k_beam[i]
        ch = self.all_beams[b]
        sampler = self.laser_stabilizer.sampler_list[self._p_card[j]]
        beam_on = self._k_type[i] == 2
        inplane = self._p_inplane[j] == 1
        if self._p_hist[j] == 0:
            ### fresh: MOT phase (DP at the MOT setting, MOT repump on, the beam RF on at the live amplitude) ...
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
            ch.dds_obj.set(frequency=ch.frequency, amplitude=ch.amplitude)
            delay(10 * us)
            if beam_on:
                ch.dds_obj.sw.on()
            self.ttl_repump_switch.off()
            self.dds_cooling_DP.sw.on()
            delay(self._t_fresh_mot)
            ### ... then the loader's MOT-dissipation wait: DP and repump off, the beam RF on
            self.dds_cooling_DP.sw.off()
            self.ttl_repump_switch.on()
            delay(self._t_fresh_dark)
            ### PGC3 fresh-branch apply group: DP, A1..A6 amplitudes, A1-A4 set_o, 5 us, A5/A6 set_o, light on
            self.dds_cooling_DP.set_mu(self._p_dp_ftw[j], asf=self._p_dp_asf[j])
            for k in range(6):
                if k == b:
                    self.all_beams[k].dds_obj.set_mu(self._w_beam_ftw[k], asf=self._p_amp_asf[j])
                else:
                    self.all_beams[k].dds_obj.set_mu(self._w_beam_ftw[k], asf=self._w_live_asf[k])
            if beam_on and inplane:
                ch.dds_obj.sw.on()
            delay(5 * us)
            if beam_on and not inplane:
                ch.dds_obj.sw.on()
        else:
            ### reused: an RO-like pulse at the RO setting (the beam on if in-plane; A5/A6 are off in RO1 / RO2) ...
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)
            ch.dds_obj.set(frequency=ch.frequency, amplitude=ch.amplitude)
            delay(10 * us)
            if beam_on and inplane:
                ch.dds_obj.sw.on()
            self.dds_cooling_DP.sw.on()
            delay(self._t_reused_ro)
            ### ... then all RF off until the pulse
            self.dds_cooling_DP.sw.off()
            ch.dds_obj.sw.off()
            delay(self._t_reused_lead)
            ### PGC3 reused-branch apply group: DP, A1..A6 amplitudes, 5 us, A1-A4 set_o, 0.1 ms, A5/A6 set_o, light on
            self.dds_cooling_DP.set_mu(self._p_dp_ftw[j], asf=self._p_dp_asf[j])
            for k in range(6):
                if k == b:
                    self.all_beams[k].dds_obj.set_mu(self._w_beam_ftw[k], asf=self._p_amp_asf[j])
                else:
                    self.all_beams[k].dds_obj.set_mu(self._w_beam_ftw[k], asf=self._w_live_asf[k])
            delay(5 * us)
            if beam_on and inplane:
                ch.dds_obj.sw.on()
            delay(0.1 * ms)
            if beam_on and not inplane:
                ch.dds_obj.sw.on()
        ### the candidate pulse, sampled on the beam's card
        t_on = now_mu()
        self.dds_cooling_DP.sw.on()
        n = self._p_n[j]
        o0 = self._p_off0[j]
        for k in range(n):
            at_mu(t_on + self._p_offs[o0 + k])
            self._moffs[k] = now_mu() - t_on
            sampler.sample_mu(self._smp8)
            for c in range(8):
                self._raw[8 * k + c] = self._smp8[c]
        at_mu(t_on + self._p_T_mu[j])
        t_off = now_mu()
        self.dds_cooling_DP.sw.off()
        if beam_on and not inplane:
            ch.dds_obj.sw.off()                # A5/A6 off at the light-off
        ### the PGC3 restore group: DP back to the PGC setting, A1..A6 back to the live amplitudes (7 writes)
        self.dds_cooling_DP.set_mu(self._w_dp_pgc_ftw, asf=self._w_dp_pgc_asf)
        for k in range(6):
            self.all_beams[k].dds_obj.set_mu(self._w_beam_ftw[k], asf=self._w_live_asf[k])
        delay(5 * us)
        if beam_on and inplane:
            ch.dds_obj.sw.on()                 # the A1-A4 sw.on quad after the restore (no-op: already on)
        ### the RO1-like pulse 1036.304 us after the light-off: DP at the RO setting, A1-A4 on, A5/A6 off
        at_mu(t_off + self._ro_gap_mu - self._ro_dp_lead_mu)
        self.dds_cooling_DP.set_mu(self._w_dp_ro_ftw, asf=self._w_dp_ro_asf)
        at_mu(t_off + self._ro_gap_mu)
        t_ro = now_mu()
        self.dds_cooling_DP.sw.on()
        nr = self._p_r[j]
        r0 = self._p_roff0[j]
        for k in range(nr):
            at_mu(t_ro + self._p_roffs[r0 + k])
            self._moffs[n + k] = now_mu() - t_ro
            sampler.sample_mu(self._smp8)
            for c in range(8):
                self._raw[8 * (n + k) + c] = self._smp8[c]
        at_mu(t_ro + self._ro_mu)
        self.dds_cooling_DP.sw.off()
        ch.dds_obj.sw.off()
        self._tm[0] = t_on
        self._tm[1] = t_off
        self._tm[2] = t_ro

    @kernel
    def pulse_record(self, i, j, status):
        """The cell's record (after the timed part): header, measured offsets, volts (as Sampler.sample converts)."""
        n = self._p_n[j]
        nr = self._p_r[j]
        gains = self.laser_stabilizer.sampler_list[self._p_card[j]].gains
        NP = self._np_max
        NR = self._nr_max
        self._rec_pulse[0] = float(i)
        self._rec_pulse[1] = float(status)
        self._rec_pulse[2] = float(n)
        self._rec_pulse[3] = float(nr)
        self._rec_pulse[4] = float(self._tm[1] - self._tm[0])
        self._rec_pulse[5] = float(self._tm[2] - self._tm[1])
        h = 6
        for k in range(NP):
            if k < n:
                self._rec_pulse[h + k] = float(self._moffs[k])
            else:
                self._rec_pulse[h + k] = -1.0
        for k in range(NR):
            if k < nr:
                self._rec_pulse[h + NP + k] = float(self._moffs[n + k])
            else:
                self._rec_pulse[h + NP + k] = -1.0
        v0 = h + NP + NR
        for k in range(NP):
            for c in range(8):
                if k < n:
                    self._rec_pulse[v0 + 8 * k + c] = adc_mu_to_volt(self._raw[8 * k + c], (gains >> (2 * c)) & 0b11)
                else:
                    self._rec_pulse[v0 + 8 * k + c] = 0.0
        v1 = v0 + 8 * NP
        for k in range(NR):
            for c in range(8):
                if k < nr:
                    self._rec_pulse[v1 + 8 * k + c] = adc_mu_to_volt(self._raw[8 * (n + k) + c],
                                                                     (gains >> (2 * c)) & 0b11)
                else:
                    self._rec_pulse[v1 + 8 * k + c] = 0.0
        self.append_to_dataset("mbpc3_pulse", self._rec_pulse)

    def analyze(self):
        try:
            meas = np.asarray(self.get_dataset("mbpc3_meas"), dtype=float)
            pulse = self.get_dataset("mbpc3_pulse")
            print(f"MBPC3 {self.plan['tag']} ({self._node}): {meas.shape[0] if meas.ndim == 2 else 0} of "
                  f"{self.plan['n_static']} static and {len(pulse)} of {self.plan['n_pulse']} pulse cells recorded")
            if meas.ndim == 2 and meas.shape[0]:
                cells = self.plan["cells"]
                for b, ch in zip(MBPC3_BEAMS, self.all_beams):
                    rows = [r for r in meas if cells[int(r[0])]["beam"] == b and cells[int(r[0])]["kind"] == "beam"]
                    if rows:
                        v = np.asarray([r[1 + int(ch.buffer_index)] for r in rows])
                        print(f"  {b}: {len(rows)} beam cells, PD {v.min():.4f} .. {v.max():.4f} V")
        except Exception as error:   # a summary only; never fails the run
            print("MBPC3 analyze summary skipped:", type(error).__name__, error)
