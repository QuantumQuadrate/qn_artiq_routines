"""Structural guards on the Node2 cooling-optimization PGC3 block in experiment_functions.py (2026-12-06; spec
S:/n2opt/impl/spec/SPEC.md section 2 and 6.1; upgrade note documentation/upgrade_notes/pgc3_cooling_optimization.md).

science_PGC3_cooling_experiment -> _pgc3_host -> @kernel _pgc3_kernel -> load_MOT_and_FORT_until_atom_recycle_pgc3
(the PGC2 loader with the ### PGC3 statements) -> @kernel _pgc3_row_light (CPU only). The guards below compile cleanly
when broken:
  T-P1  every PGC3_* constant and _pgc3_* pure function equals the n2opt shared reference (pinned digest of their
        ast.unparse; per definition against pgc3_shared_ref.py when that file is reachable).
  T-S1  the loader copy, with its "### PGC3 NEW" statements removed and its "### PGC3 REPLACES" statements reversed, IS
        load_MOT_and_FORT_until_atom_recycle_pgc2 (docstring and signature aside); both PGC blocks have exactly the
        spec's statement sequence; nothing but the listed statements between the apply group and the restore end and
        between the PGC light-off and the FORT-off.
  T-S2  the kernel, reversed the same way and minus the PGC2 statements PGC3 drops, IS _pgc2_kernel; no confirm loop, no
        DMA, one loader call per row; the (b) path and the post-release path verbatim; per-row datasets once per row in
        the guarded block, per-point datasets once per point.
  T-S3  no assignment to the stabilizer / the deployed DP / t_PGC_after_loading / the on-chip flag, no persist=True, no
        stabilizer call; every PGC3 statement carries "### PGC3 NEW" or "### PGC3 REPLACES".
  T-H1  the host (executed with a stub kernel): every refusal (incl. stage_code mismatch, malformed stages, each refusal
        envelope, factor-table problems -> pgc3_refusal then ValueError); datasets created at the first point only;
        constants (stage text, sha256 with universal newlines); the stage file is read once per run; the init flag only
        after a completed kernel; the host point records after the kernel; the kernel inputs and their types; at a
        LATER point too: the factor-table refusal, the stage-code check and the a0 record (fix_r2, verify_tests_r2).
  T-X1  the schedule of the spec fixture: block size 479, counts per condition and control type, the pinned digest,
        row 0 of the points not constant.
  T-X2  the factor tables of the fixture at the spec's live amplitudes: no problems, identity exact, the row lookup
        within 3e-4 of the exact inversion for live moves within +-5 %, invalid entries outside the curve, a curve
        shrunk to within 5 % of the target refused.
  ROW   _pgc3_row_light (executed) == _pgc3_row_factor per beam, bit for bit, incl. the revert to the deployed recipe.

Import-safe: nothing is read at import time (the ARTIQ master's repository scan imports every .py file); numpy is
imported inside the tests that execute block code. The spec fixture is embedded where needed (no S: path is required);
the shared reference file is compared directly only when reachable.
"""

import ast
import copy
import hashlib
import json
import math
import os
import shutil
import tempfile
import unittest
import warnings
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"
_REF_CANDIDATES = (os.environ.get("PGC3_SHARED_REF", ""), "S:/n2opt/impl/spec/pgc3_shared_ref.py",
                   "C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/spec/pgc3_shared_ref.py")
_SPEC_FIXTURE_CANDIDATES = (os.environ.get("PGC3_SPEC_FIXTURE", ""), "S:/n2opt/impl/spec/fixtures/stage_example_S1.json",
                            "C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/spec/stage_example_S1.json")

ENTRY = "science_PGC3_cooling_experiment"
HOST = "_pgc3_host"
ROWL = "_pgc3_row_light"
K3 = "_pgc3_kernel"
L3 = "load_MOT_and_FORT_until_atom_recycle_pgc3"
K2 = "_pgc2_kernel"
L2 = "load_MOT_and_FORT_until_atom_recycle_pgc2"
SHARED_FUNCS = ("_pgc3_canonical", "_pgc3_design_sha256", "_pgc3_point_split", "_pgc3_parse_stage", "_pgc3_block_rows",
                "_pgc3_block_size", "_pgc3_schedule", "_pgc3_arm_tables", "_pgc3_factor_tables", "_pgc3_row_factor",
                "_pgc3_rho_of")
SHARED_CONSTS = ("PGC3_SCHEMA", "PGC3_NODE", "PGC3_POINT_STRIDE", "PGC3_MAX_POINT", "PGC3_TABLE_N", "PGC3_TABLE_CENTRE",
                 "PGC3_TABLE_STEP", "PGC3_MARGIN_STEPS", "PGC3_F_DP_MIN_HZ", "PGC3_F_DP_MAX_HZ", "PGC3_DP_CAP_FRACTION",
                 "PGC3_T_MIN_S", "PGC3_T_MAX_S", "PGC3_CAP_FRACTION", "PGC3_MAX_ARMS", "PGC3_MAX_CONDS",
                 "PGC3_MAX_REPLICATES", "PGC3_BEAMS", "PGC3_ENDPOINTS", "PGC3_BRANCHES", "PGC3_CLASSES",
                 "PGC3_ALLOWED_RELEASE_US", "PGC3_BACKGROUND_US", "PGC3_ROWS_PER_POINT_ALLOWED")
BLOCK_CONSTS = ("PGC3_CODE_VERSION", "PGC3_STAGE_PATH", "PGC3_TIMING_MU", "PGC3_ROW_DATASETS",
                "PGC3_POINT_DATASETS_KERNEL", "PGC3_POINT_DATASETS_HOST", "PGC3_FORBIDDEN_OVERRIDE_PREFIXES")
BLOCK_FUNCS = (ENTRY, HOST, ROWL, L3, K3)
#: ast.unparse of the 24 shared constants and 11 shared functions of pgc3_shared_ref.py (sha16 178765dc059c01df), in
#: the reference's order, joined by newlines: sha256[:16] (identical under Python 3.9 and 3.10)
SHARED_DIGEST = "9aa05ddeee5b9219"
#: rows [cond, ctrl, window_us, block] of local points 0..19 of the spec fixture, compact JSON: sha256[:16] (identical
#: under numpy 1.26 / artiq7 and numpy 2.0 / C:/Python39). The spec quotes 99054589d3265044 for an encoding it does not
#: define; this pin is the block's own (the schedule equals the reference's, T-P1).
SCHEDULE_DIGEST = "4d1d6a3d736686df"
SPEC_FIXTURE_DESIGN_SHA16 = "8d649ba7cb613369"
A0_SPEC = [0.04363, 0.07691, 0.06528, 0.08930, 0.02484, 0.02619]
MAX_AMPL = [0.1] + [0.17782794100389226] * 5
A_DP_MOT = 0.19952623149688797

ROW_AMP = ["self.dds_AOM_A%d.set(frequency=self.AOM_A%d_freq, amplitude=self._pgc3_a%d)" % (k, k, k) for k in range(1, 7)]
RESTORE = ["self.dds_AOM_A%d.set(frequency=self.AOM_A%d_freq, amplitude=self.stabilizer_AOM_A%d.amplitude)" % (k, k, k)
           for k in range(1, 7)]
IP_SW = ["self.dds_AOM_A%d.sw.set_o(self._pgc3_row_ip)" % k for k in range(1, 5)]
Z_SW = ["self.dds_AOM_A%d.sw.set_o(self._pgc3_row_z)" % k for k in (5, 6)]
A14_ON = ["self.dds_AOM_A%d.sw.on()" % k for k in range(1, 5)]
A14_OFF = ["self.dds_AOM_A%d.sw.off()" % k for k in range(1, 5)]
Z_OFF = ["self.dds_AOM_A5.sw.off()", "self.dds_AOM_A6.sw.off()"]
DP_ROW = "self.dds_cooling_DP.set(frequency=self._pgc3_row_f, amplitude=self._pgc3_row_a)"
DP_RESTORE = "self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)"
SLOT3 = (["delay(10 * us)"] + A14_OFF + ["delay(10 * us)", "self._pgc3_t_release = now_mu()",
                                         "if not ctrl:\n    self.dds_FORT.sw.off()", "delay_mu(self._bt_release_mu)",
                                         "if not ctrl:\n    self.dds_FORT.sw.on()"])
SLOT_IF = "if rel_a:\n" + "\n".join("    " + s.replace("\n", "\n    ") for s in SLOT3)
REUSED_PGC3 = (["_pgc3_row_light(self, arm, 1)",
                "self.zotino0.set_dac([self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, "
                "self.AY_volts_PGC], channels=self.coil_channels)",
                "delay(0.4 * ms)", DP_ROW] + ROW_AMP + ["delay(5 * us)"] + IP_SW + ["delay(0.1 * ms)"] + Z_SW
               + ["self.dds_cooling_DP.sw.on()", "self._pgc3_t_pgc_on = now_mu()", "self.ttl_repump_switch.off()",
                  "delay_mu(self._pgc3_row_t)", "self.dds_cooling_DP.sw.off()", "self.ttl_repump_switch.on()"] + Z_OFF
               + ["self._pgc3_t_pgc_off = now_mu()", DP_RESTORE] + RESTORE + ["delay(5 * us)"] + A14_ON + [SLOT_IF])
FRESH_PGC3 = (["_pgc3_row_light(self, arm, 0)", DP_ROW] + ROW_AMP + IP_SW + ["delay(5 * us)"] + Z_SW
              + ["self.ttl_repump_switch.off()", "self.dds_cooling_DP.sw.on()", "self._pgc3_t_pgc_on = now_mu()",
                 "delay_mu(self._pgc3_row_t)", "self.ttl_repump_switch.on()", "self.dds_cooling_DP.sw.off()"] + Z_OFF
              + ["self._pgc3_t_pgc_off = now_mu()", DP_RESTORE] + RESTORE + ["delay(5 * us)"] + A14_ON + [SLOT_IF])
#: "### PGC3 REPLACES" statement -> the PGC2 statement it replaces (None: replaced together with the statement before)
COMMON_REVERSE = {
    DP_ROW: "self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)",
    "delay_mu(self._pgc3_row_t)": "delay(self.t_PGC_after_loading)",
    "self._pgc3_t_pgc_off = now_mu()": "self._pgc2_t_pgc_off = now_mu()",
    "self._pgc3_t_release = now_mu()": "self._pgc2_t_release = now_mu()",
    Z_SW[1]: None,
}
for _k in range(1, 5):
    COMMON_REVERSE[ROW_AMP[_k - 1]] = ("self.dds_AOM_A%d.set(frequency=self.AOM_A%d_freq, amplitude=self.stabilizer_AOM_A%d"
                                       ".amplitude * f%d)" % (_k, _k, _k, _k))
REUSED_REVERSE = dict(COMMON_REVERSE)
REUSED_REVERSE.update({IP_SW[k]: A14_ON[k] for k in range(4)})
REUSED_REVERSE[Z_SW[0]] = ("if not self.PGC_and_RO_with_on_chip_beams:\n    self.dds_AOM_A5.sw.on()\n"
                           "    self.dds_AOM_A6.sw.on()")
FRESH_REVERSE = dict(COMMON_REVERSE)
FRESH_REVERSE[Z_SW[0]] = "if self.PGC_and_RO_with_on_chip_beams:\n    self.dds_AOM_A5.sw.off()\n    self.dds_AOM_A6.sw.off()"
KERNEL_REVERSE = {
    "cond = self._pgc3_sched_cond[self.measurement]": "arm = self._pgc2_sched_arm[self.measurement]",
    "ctype = self._pgc3_sched_ctrl[self.measurement]": "ctype = self._pgc2_sched_ctrl[self.measurement]",
    "self._bt_release_mu = self._pgc3_sched_window_mu[self.measurement]":
        "self._bt_release_mu = self._pgc2_sched_window_mu[self.measurement]",
    "endpoint = self._pgc3_cond_ep[cond]": "endpoint = self._pgc2_endpoint[arm]",
    "self._pgc3_t_ro1_end = int64(-1)": "t_ro1_end = int64(-1)",
    "load_MOT_and_FORT_until_atom_recycle_pgc3(self, arm, rel_a, is_control)":
        "load_MOT_and_FORT_until_atom_recycle_pgc2(self, f1, f2, f3, f4, rel_a, is_control)",
    "t_release = self._pgc3_t_release": "t_release = self._pgc2_t_release",
    "first_shot(self)": "if endpoint == 1:\n    first_shot(self)\nelse:\n    first_shot_dark_pgc2(self)",
    "self._pgc3_t_ro1_end = now_mu()": "t_ro1_end = now_mu()",
}
#: PGC2 kernel statements PGC3 drops (no PGC3 counterpart): the balance factors, the gate and the PGC2-only records
KERNEL_DROPPED = (["gate = 0", "gate = 1"] + ["f%d = self._pgc2_f%d[arm]" % (k, k) for k in range(1, 5)]
                  + ["self.append_to_dataset('bt_control_of_row', 1 if is_control else 0)",
                     "self.append_to_dataset('bt_gate_of_row', gate)",
                     "self.append_to_dataset('pgc2_arm_of_row', arm)",
                     "self.append_to_dataset('pgc2_ctrl_of_row', ctype)",
                     "self.append_to_dataset('pgc2_pgc_off_mu_of_row', self._pgc2_t_pgc_off)",
                     "self.append_to_dataset('pgc2_ro1_end_mu_of_row', t_ro1_end)"]
                  + ["self.append_to_dataset('pgc2_A%d_amplitude_of_point', self.stabilizer_AOM_A%d.amplitude)" % (k, k)
                     for k in range(1, 5)])
ROW_HEAD3 = ["cond = self._pgc3_sched_cond[self.measurement]",
             "ctype = self._pgc3_sched_ctrl[self.measurement]",
             "self._bt_release_mu = self._pgc3_sched_window_mu[self.measurement]",
             "is_control = ctype == 1",
             "arm = self._pgc3_cond_arm[cond]",
             "endpoint = self._pgc3_cond_ep[cond]",
             "self._pgc3_t_ro1_end = int64(-1)",
             "loads_before = self.n_atom_loaded_per_iteration",
             "fb_before = self.n_feedback_per_iteration",
             "t_release = int64(0)",
             "release_mu = int64(0)",
             "rel_a = endpoint == 0"]
ARM_A3 = ["t_release = self._pgc3_t_release", "self.SPCM0_RO1 = -1", "self.SPCM1_RO1 = -1", "self.SPCM0_OtherNode_RO1 = -1",
          "self.SPCM1_OtherNode_RO1 = -1", "self.AllSPCMs_RO1 = -1"]
PATH_B3 = (["delay(1 * ms)", "self.ttl_microwave_switch.on()", "delay(20 * us)", "self.dds_microwaves.sw.on()",
            "first_shot(self)", "self._pgc3_t_ro1_end = now_mu()", "delay(10 * us)"] + A14_OFF
           + ["delay(10 * us)", "t_release = now_mu()", "if not is_control:\n    self.dds_FORT.sw.off()",
              "delay_mu(self._bt_release_mu)", "if not is_control:\n    self.dds_FORT.sw.on()"])
LIGHT_ROW = ("[self._pgc3_l1, self._pgc3_l2, self._pgc3_l3, self._pgc3_l4, self._pgc3_l5, self._pgc3_l6, self._pgc3_a1, "
             "self._pgc3_a2, self._pgc3_a3, self._pgc3_a4, self._pgc3_a5, self._pgc3_a6, self._pgc3_row_f, self._pgc3_row_a, "
             "float(self._pgc3_row_t), 1.0 if self._pgc3_row_z else 0.0, 1.0 if self._pgc3_row_ip else 0.0]")
RECORDS3 = ["self.append_to_dataset('pgc3_cond_of_row', cond)",
            "self.append_to_dataset('pgc3_ctrl_of_row', ctype)",
            "self.append_to_dataset('bt_release_mu_of_row', release_mu)",
            "self.append_to_dataset('bt_release_start_mu_of_row', t_release)",
            "self.append_to_dataset('bt_loads_of_row', self.n_atom_loaded_per_iteration - loads_before)",
            "self.append_to_dataset('bt_level_amplitude_of_row', self.stabilizer_FORT.amplitudes[1])",
            "self.append_to_dataset('pgc3_pgc_on_mu_of_row', self._pgc3_t_pgc_on)",
            "self.append_to_dataset('pgc3_pgc_off_mu_of_row', self._pgc3_t_pgc_off)",
            "self.append_to_dataset('pgc3_ro1_end_mu_of_row', self._pgc3_t_ro1_end)",
            "self.append_to_dataset('pgc3_flag_of_row', self._pgc3_row_flag)",
            "self.append_to_dataset('pgc3_timeouts_of_row', self.n_feedback_per_iteration - fb_before)",
            "self.append_to_dataset('pgc3_light_of_row', %s)" % LIGHT_ROW,
            "self.core.break_realtime()"]
RPC_LIKE = ("append_to_dataset", "set_dataset", "print", "break_realtime", "core.reset", "mutate_dataset", "get_dataset",
            "rtio_log", "core_dma", "fetch_count", "gate_rising", "count(")


def _src(node):
    return ast.unparse(node)


def _u(stmts):
    return [_src(s) for s in stmts]


def _body_wo_doc(fn):
    body = list(fn.body)
    if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant):
        body = body[1:]
    return body


def _dump(stmts):
    return [ast.dump(s, include_attributes=False) for s in stmts]


def _stmt(text):
    return ast.parse(text).body[0]


def _is_kernel(fn):
    return any(isinstance(d, ast.Name) and d.id == "kernel" for d in fn.decorator_list)


def _norm_switch(stmt):
    """the spec's compiler fallback "if self._pgc3_row_X: dev.sw.on() else: dev.sw.off()" -> dev.sw.set_o(self._pgc3_row_X)"""
    if isinstance(stmt, ast.If) and _src(stmt.test) in ("self._pgc3_row_ip", "self._pgc3_row_z") \
            and len(stmt.body) == 1 and len(stmt.orelse) == 1:
        on, off = _src(stmt.body[0]), _src(stmt.orelse[0])
        if on.endswith(".sw.on()") and off == on[:-len("on()")] + "off()":
            return _stmt("%sset_o(%s)" % (on[:-len("on()")], _src(stmt.test)))
    return stmt


def _norm_body(stmts):
    return [_norm_switch(s) for s in stmts]


class _Reverse(ast.NodeTransformer):
    """In every statement list: drop "### PGC3 NEW" statements and map "### PGC3 REPLACES" statements to the statements
    they replace (rmap: unparsed PGC3 statement -> PGC2 statement text, or None = dropped with the statement before)."""

    def __init__(self, lines, rmap, problems):
        self.lines, self.rmap, self.problems = lines, rmap, problems

    def generic_visit(self, node):
        super().generic_visit(node)
        for field in ("body", "orelse", "finalbody"):
            seq = getattr(node, field, None)
            if not (isinstance(seq, list) and seq and isinstance(seq[0], ast.stmt)):
                continue
            out = []
            for s in seq:
                line = self.lines[s.lineno - 1]
                if "### PGC3 NEW" in line:
                    continue
                if "### PGC3 REPLACES" in line:
                    key = _src(_norm_switch(s))
                    if key not in self.rmap:
                        self.problems.append("unmapped REPLACES statement: " + key)
                        continue
                    if self.rmap[key] is not None:
                        out.extend(ast.parse(self.rmap[key]).body)
                    continue
                if "### PGC3" in line:
                    self.problems.append("a ### PGC3 statement without NEW / REPLACES: " + line.strip())
                out.append(s)
            setattr(node, field, out)
        return node


class _Channel:
    def __init__(self, amplitude, max_ampl):
        self.amplitude = amplitude
        self.max_ampl = max_ampl


class _Core:
    ref_period = 1e-9


class _FakeExp:
    """the attributes _pgc3_host reads, at the deployed values, and recording dataset calls"""

    def __init__(self, **kw):
        self.which_node = "bob"
        self.scan_variable1 = "dummy_variable"
        self.scan_variable2 = None
        self.n_measurements = 56
        self.enable_laser_feedback = True
        self.do_PGC_after_loading = True
        self.PGC_and_RO_with_on_chip_beams = True
        self.use_chopped_readout = False
        self.t_recooling_after_first_shot = 0.0
        self.monitor_magnetometer_in_end_measurement = False
        self.authoritative_overrides = {}
        self.dummy_variable = 200000.0
        self.core = _Core()
        self.f_cooling_DP_PGC = 130.0e6
        self.ampl_cooling_DP_PGC = A_DP_MOT * 0.8
        self.ampl_cooling_DP_MOT = A_DP_MOT
        self.t_PGC_after_loading = 0.001
        for k in range(6):
            setattr(self, "stabilizer_AOM_A%d" % (k + 1), _Channel(A0_SPEC[k], MAX_AMPL[k]))
        self.datasets = {}
        self.set_calls = []
        self.appends = []
        for k, v in kw.items():
            setattr(self, k, v)

    def set_dataset(self, key, value, broadcast=False, persist=False, archive=True):
        self.set_calls.append((key, broadcast, persist, archive))
        self.datasets[key] = value

    def append_to_dataset(self, key, value):
        self.appends.append((key, value))
        self.datasets[key].append(value)


class _Kernel:
    """stub for _pgc3_kernel: records the kernel inputs the host prepared; optionally raises"""

    KEYS = ("_pgc3_sched_cond", "_pgc3_sched_ctrl", "_pgc3_sched_window_mu", "_bt_release_mu", "_pgc3_n_arms",
            "_pgc3_cond_arm", "_pgc3_cond_ep", "_pgc3_dp_f", "_pgc3_dp_a", "_pgc3_z", "_pgc3_ip", "_pgc3_t_mu",
            "_pgc3_t_ref_mu", "_pgc3_mode", "_pgc3_tab", "_pgc3_a0", "_pgc3_ref_f", "_pgc3_ref_a", "_pgc3_row_f",
            "_pgc3_row_a", "_pgc3_row_z", "_pgc3_row_ip", "_pgc3_row_t", "_pgc3_row_flag", "_pgc3_t_pgc_on",
            "_pgc3_t_pgc_off", "_pgc3_t_release", "_pgc3_t_ro1_end") + tuple(
        "_pgc3_%s%d" % (p, k) for p in ("l", "a") for k in range(1, 7))

    def __init__(self, fail=None):
        self.calls = []
        self.fail = fail

    def __call__(self, exp):
        rec = {k: copy.copy(getattr(exp, k)) for k in self.KEYS}
        rec["initialized"] = getattr(exp, "_pgc3_initialized", False)
        rec["n_appends"] = len(exp.appends)
        self.calls.append(rec)
        if self.fail is not None:
            raise self.fail


class _MovingKernel(_Kernel):
    """stub kernel whose 'feedback' raises every live amplitude by 3 % (as the kernel-start / loading-timeout feedback
    can) after recording the inputs the host prepared (fix_r2, verify_tests_r2)"""

    def __call__(self, exp):
        _Kernel.__call__(self, exp)
        for b in range(6):
            ch = getattr(exp, "stabilizer_AOM_A%d" % (b + 1))
            ch.amplitude = ch.amplitude * 1.03


def _fixture_stage():
    """a compact stage in the spec's format: the spec fixture's sin^2 curve model (generated here, no file needed),
    O_A / O_B, a DP candidate with branch-specific amplitudes, a balance arm, weak-z and 3D z arms, T arms, DARK / ZONLY;
    (a) and (b) conditions; D4c; stage code 2"""
    def curve(k, lo, hi):
        n = int(round((hi - lo) / 0.0002)) + 1
        a = [round(lo + 0.0002 * i, 6) for i in range(n)]
        return {"a": a, "g": [math.sin(k * x) ** 2 for x in a]}
    beams = {"A1": curve(12.6, 0.012, 0.089)}
    for b in ("A2", "A3", "A4"):
        beams[b] = curve(10.4, 0.020, 0.150)
    for b in ("A5", "A6"):
        beams[b] = curve(10.4, 0.002, 0.150)
    one = [1.0] * 6

    def arm(aid, cls, rho_f, rho_r=None, dp=None, t=None, z=False, ip=True):
        rho_r = rho_f if rho_r is None else rho_r
        need = any(v != 1.0 for v in list(rho_f) + list(rho_r))
        return {"id": aid, "class": cls, "label": aid,
                "dp": {"mode": "deployed"} if dp is None else {"mode": "explicit", "f_hz": dp[0],
                                                                "ampl": {"fresh": dp[1], "reused": dp[2]}},
                "inplane": ip, "z": z, "rho": {"fresh": list(rho_f), "reused": list(rho_r)},
                "curve_set": "ref" if need else None,
                "t_pgc": {"mode": "deployed"} if t is None else {"mode": "explicit", "s": t}, "coords": {}}
    arms = [arm("O_A", "ref", one), arm("O_B", "ref", one), arm("DP114", "2D", one, dp=(114.0e6, 0.170, 0.168)),
            arm("BAL", "2D", [1.3, 1.3, 0.7, 0.7, 1.0, 1.0], [1.25, 1.3, 0.7, 0.7, 1.0, 1.0]),
            arm("ZW", "weakz", [1.0, 1.0, 1.0, 1.0, 0.1, 0.1], dp=(130.0e6, 0.1405, 0.1405), z=True),
            arm("Z3D", "3D", [1.0, 1.0, 1.0, 1.0, 3.45, 2.55], dp=(122.0e6, 0.15, 0.15), t=0.002, z=True),
            arm("T05", "t", one, t=0.0005), arm("DARK", "diag", one, ip=False),
            arm("ZONLY", "diag", [1.0, 1.0, 1.0, 1.0, 3.0, 3.0], z=True, ip=False)]
    conds = [{"id": "%s@%s" % (a, e), "arm": a, "endpoint": e, "release_design": "D4c", "replicates_per_block": 1}
             for a, e in (("O_A", "a"), ("O_A", "b"), ("O_B", "a"), ("DP114", "a"), ("BAL", "a"), ("BAL", "b"),
                          ("ZW", "a"), ("Z3D", "a"), ("T05", "a"), ("DARK", "a"), ("ZONLY", "a"))]
    return {"schema": "pgc3_stage_v1", "node": "Node2", "stage_id": "TEST", "stage_code": 2, "revision": 0,
            "design": {"rows_per_point": 56, "seed": 2026120600, "n_blocks_planned": 2, "arms": arms, "conditions": conds,
                       "release_designs": {"D4c": {"release_us": [4.0, 8.5, 14.0, 23.0], "release_weight": [1, 1, 1, 1],
                                                   "zero_per_replicate": 1}},
                       "background": {"window_us": 1000.0, "per_block": 4}},
            "calibration": {"max_ampl": list(MAX_AMPL), "curve_sets": {"ref": {"dp": {"f_hz": 130.0e6,
                                                                                         "ampl": A_DP_MOT * 0.8},
                                                                                  "beams": beams}}}}


def _spec_fixture_text():
    for p in _SPEC_FIXTURE_CANDIDATES:
        if p and os.path.isfile(p):
            return Path(p).read_text(encoding="utf-8")
    return None


class Pgc3StructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.src = _FUNCTIONS_PATH.read_text(encoding="utf-8")
        cls.lines = cls.src.splitlines()
        cls.tree = ast.parse(cls.src)
        cls.fn = {n.name: n for n in cls.tree.body if isinstance(n, ast.FunctionDef)}
        cls.consts = {}
        cls.const_order = []
        for n in cls.tree.body:
            if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                cls.consts[n.targets[0].id] = n
                if n.targets[0].id.startswith(("BT_", "PGCB_", "PGC2_", "PGC3_")):
                    cls.const_order.append(n)

    # ------------------------------------------------------------------ helpers
    def _ns(self, stage_path=None, kernel=None):
        """the BT / PGCB / PGC2 / PGC3 constants, the PGC3 pure functions, the host, the entry and the row helper
        (decorator stripped), executed from this file's source; PGC3_STAGE_PATH and _pgc3_kernel replaced"""
        import numpy as np
        ns = {"np": np, "math": math, "json": json, "hashlib": hashlib}
        exec(compile(ast.Module(body=list(self.const_order), type_ignores=[]), "pgc3_consts", "exec"), ns)
        for name in SHARED_FUNCS + (ENTRY, HOST, ROWL):
            node = copy.deepcopy(self.fn[name])
            node.decorator_list = []
            exec(compile(ast.Module(body=[node], type_ignores=[]), "pgc3_" + name, "exec"), ns)
        if stage_path is not None:
            ns["PGC3_STAGE_PATH"] = stage_path
        ns[K3] = kernel if kernel is not None else _Kernel()
        host = ns[HOST]

        def quiet_host(exp):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", ResourceWarning)
                return host(exp)
        ns[HOST] = quiet_host
        return ns

    def _tmp_stage(self, stage=None, text=None, newline="\r\n"):
        d = tempfile.mkdtemp(prefix="pgc3_test_")
        self.addCleanup(shutil.rmtree, d, True)
        path = os.path.join(d, "PGC3_STAGE.json")
        with open(path, "w", encoding="utf-8", newline=newline) as f:
            f.write(text if text is not None else json.dumps(stage if stage is not None else _fixture_stage(), indent=1))
        return path

    def _pgc_blocks(self, name):
        fn = self.fn[name]
        blocks = [n for n in ast.walk(fn) if isinstance(n, ast.If) and _src(n.test) == "self.do_PGC_after_loading"]
        self.assertEqual(len(blocks), 2)
        blocks.sort(key=lambda n: -n.col_offset)          # reused (deeper) first, fresh second
        return blocks

    def _loop(self, name):
        body = _body_wo_doc(self.fn[name])
        loops = [s for s in body if isinstance(s, ast.While)]
        self.assertEqual(len(loops), 1)
        return body, body.index(loops[0]), loops[0]

    def _run(self, exp, stage=None, kernel=None, text=None, newline="\r\n"):
        path = self._tmp_stage(stage, text, newline)
        k = kernel if kernel is not None else _Kernel()
        ns = self._ns(path, k)
        ns[HOST](exp)
        return ns, k, path

    def _refused(self, exp, stage=None, text=None, msg=None, refusal_written=False):
        k = _Kernel()
        path = self._tmp_stage(stage, text)
        ns = self._ns(path, k)
        with self.assertRaises(ValueError, msg=msg):
            ns[HOST](exp)
        self.assertEqual(k.calls, [], msg)
        self.assertFalse(getattr(exp, "_pgc3_initialized", False), msg)
        self.assertFalse(any(key.endswith("_of_point") for key, _ in exp.appends), msg)
        self.assertEqual("pgc3_refusal" in exp.datasets, refusal_written, msg)
        return exp

    # ------------------------------------------------------------------ names
    def test_names_once_and_registry(self):
        names = []
        for n in self.tree.body:
            if isinstance(n, ast.FunctionDef):
                names.append(n.name)
            elif isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                names.append(n.targets[0].id)
        for name in SHARED_CONSTS + BLOCK_CONSTS + SHARED_FUNCS + BLOCK_FUNCS:
            self.assertEqual(names.count(name), 1, name)
        for name in SHARED_FUNCS + (HOST, ROWL, L3, K3):
            self.assertNotIn("experiment", name)       # the GVS registry lists only the entry point
        self.assertIn("experiment", ENTRY)
        for name in SHARED_FUNCS + (ENTRY, HOST):
            self.assertFalse(_is_kernel(self.fn[name]), name)
        for name in (ROWL, L3, K3):
            self.assertTrue(_is_kernel(self.fn[name]), name)
        self.assertEqual(_u(_body_wo_doc(self.fn[ENTRY])), ["_pgc3_host(self)"])
        self.assertEqual([a.arg for a in self.fn[L3].args.args], ["self", "arm", "rel_a", "ctrl"])
        self.assertEqual([a.arg for a in self.fn[ROWL].args.args], ["self", "arm", "br"])
        self.assertEqual([a.arg for a in self.fn[K3].args.args], ["self"])
        self.assertEqual([a.arg for a in self.fn[HOST].args.args], ["self"])
        ### module-level json / hashlib for the shared functions (new names: never bound before the block)
        imports = [n for n in self.tree.body if isinstance(n, ast.Import)]
        bound = [a.asname or a.name for n in imports for a in n.names]
        self.assertEqual(bound.count("json"), 1)
        self.assertEqual(bound.count("hashlib"), 1)

    def test_block_constants(self):
        ns = self._ns()
        self.assertEqual(ns["PGC3_STAGE_PATH"],
                         "C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/stage/PGC3_STAGE.json")
        self.assertTrue(ns["PGC3_CODE_VERSION"].startswith("2026") and "pgc3" in ns["PGC3_CODE_VERSION"])
        self.assertEqual(ns["PGC3_ROW_DATASETS"], (
            "pgc3_cond_of_row", "pgc3_ctrl_of_row", "bt_release_mu_of_row", "bt_release_start_mu_of_row", "bt_loads_of_row",
            "bt_level_amplitude_of_row", "pgc3_pgc_on_mu_of_row", "pgc3_pgc_off_mu_of_row", "pgc3_ro1_end_mu_of_row",
            "pgc3_flag_of_row", "pgc3_timeouts_of_row", "pgc3_light_of_row"))
        self.assertEqual(ns["PGC3_POINT_DATASETS_KERNEL"], (
            "bt_amplitude_loading_of_point", "bt_amplitude_science_of_point", "bt_amplitude_holding_of_point",
            "bt_APD_level_V_of_point", "bt_APD_dark_V_of_point", "pgc3_live_amp_of_point", "pgc3_monitor_of_point"))
        self.assertEqual(ns["PGC3_POINT_DATASETS_HOST"], ("pgc3_point_of_point", "pgc3_a0_of_point",
                                                          "pgc3_fcentre_of_point"))
        self.assertEqual(_src(self.consts["PGC3_FORBIDDEN_OVERRIDE_PREFIXES"].value), "PGC2_FORBIDDEN_OVERRIDE_PREFIXES")
        t = ns["PGC3_TIMING_MU"]
        self.assertEqual((t["a_release_start_minus_pgc_off"], t["a_a1a4_off_minus_pgc_off"],
                          t["b_release_start_minus_ro1_end"], t["b_ro1_light_on_minus_pgc_off"],
                          t["b_ro1_end_minus_pgc_off"], t["deployed_t_mu"]),
                         (33792, 23792, 20000, 1036304, 11346304, 1000000))
        self.assertEqual(json.loads(json.dumps(t)), t)
        full = set(ns["PGC3_FORBIDDEN_OVERRIDE_PREFIXES"])
        for key in ("t_PGC", "do_PGC", "f_cooling", "p_cooling", "AOM_A", "PGC_and_RO_with_on_chip_beams", "AY", "AZ",
                    "AX", "set_point_FORT_", "best_852", "t_recooling", "use_chopped", "monitor_magnetometer"):
            self.assertIn(key, full)

    # ------------------------------------------------------------------ T-P1
    def test_shared_pure_code_equals_the_reference(self):
        parts = []
        for n in self.tree.body:
            if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name) \
                    and n.targets[0].id in SHARED_CONSTS:
                parts.append((SHARED_CONSTS.index(n.targets[0].id), 0, _src(n)))
            elif isinstance(n, ast.FunctionDef) and n.name in SHARED_FUNCS:
                parts.append((len(SHARED_CONSTS) + SHARED_FUNCS.index(n.name), 1, _src(n)))
        parts.sort()
        self.assertEqual(len(parts), len(SHARED_CONSTS) + len(SHARED_FUNCS))
        text = "\n".join(p[2] for p in parts)
        self.assertEqual(hashlib.sha256(text.encode("utf-8")).hexdigest()[:16], SHARED_DIGEST)
        ref_path = next((p for p in _REF_CANDIDATES if p and os.path.isfile(p)), None)
        if ref_path is None:
            return
        ref = ast.parse(Path(ref_path).read_text(encoding="utf-8"))
        got = {}
        for n in ref.body:
            if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) and n.targets[0].id.startswith("PGC3_"):
                got[n.targets[0].id] = _src(n)
            elif isinstance(n, ast.FunctionDef) and n.name.startswith("_pgc3_"):
                got[n.name] = _src(n)
        self.assertEqual(sorted(got), sorted(SHARED_CONSTS + SHARED_FUNCS))
        for name in SHARED_CONSTS:
            self.assertEqual(_src(self.consts[name]), got[name], name)
        for name in SHARED_FUNCS:
            self.assertEqual(_src(self.fn[name]), got[name], name)

    def test_shared_functions_use_only_json_math_hashlib_numpy(self):
        allowed = {"json", "math", "hashlib", "np"}
        for name in SHARED_FUNCS:
            for n in ast.walk(self.fn[name]):
                if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id in allowed | {"self"}:
                    self.assertNotEqual(n.value.id, "self", name)
                if isinstance(n, (ast.Import, ast.ImportFrom)):
                    self.fail("%s imports" % name)

    # ------------------------------------------------------------------ T-S1 loader
    def test_loader_copy_reverses_to_the_pgc2_loader(self):
        problems = []
        mine = copy.deepcopy(self.fn[L3])
        blocks = [n for n in ast.walk(mine) if isinstance(n, ast.If) and _src(n.test) == "self.do_PGC_after_loading"]
        self.assertEqual(len(blocks), 2)
        blocks.sort(key=lambda n: -n.col_offset)
        for blk, rmap in zip(blocks, (REUSED_REVERSE, FRESH_REVERSE)):
            holder = ast.Module(body=[blk], type_ignores=[])
            _Reverse(self.lines, rmap, problems).visit(holder)
        ### nothing outside the two PGC blocks carries a PGC3 marker
        for s in ast.walk(self.fn[L3]):
            if isinstance(s, ast.stmt) and "### PGC3" in self.lines[s.lineno - 1]:
                self.assertTrue(any(b.lineno <= s.lineno <= b.end_lineno for b in self._pgc_blocks(L3)),
                                self.lines[s.lineno - 1])
        self.assertEqual(problems, [])
        self.assertEqual(_dump(_body_wo_doc(mine)), _dump(_body_wo_doc(self.fn[L2])))

    def test_both_pgc_blocks_have_the_spec_sequence(self):
        reused, fresh = self._pgc_blocks(L3)
        self.assertEqual(_u(_norm_body(reused.body)), REUSED_PGC3)
        self.assertEqual(_u(_norm_body(fresh.body)), FRESH_PGC3)
        self.assertEqual(reused.orelse, [])
        self.assertEqual(fresh.orelse, [])
        ### the (a) slot is the PGC2 slot (stamp renamed) and the PGC block's last statement
        for blk2, blk3 in zip(self._pgc_blocks(L2), self._pgc_blocks(L3)):
            s2, s3 = blk2.body[-1], blk3.body[-1]
            self.assertEqual(_src(s3).replace("_pgc3_t_release", "_pgc2_t_release"), _src(s2))

    def test_apply_to_restore_window_is_straight_line(self):
        for blk, delays in zip(self._pgc_blocks(L3), (["delay(5 * us)", "delay(0.1 * ms)", "delay_mu(self._pgc3_row_t)",
                                                       "delay(5 * us)"],
                                                      ["delay(5 * us)", "delay_mu(self._pgc3_row_t)", "delay(5 * us)"])):
            body = _u(blk.body)
            i0 = body.index(DP_ROW)
            i1 = len(body) - 1 - body[::-1].index("delay(5 * us)")        # the restore group's delay
            window = blk.body[i0:i1 + 1]
            got = []
            for s in window:
                u = _src(s)
                self.assertFalse(any(k in u for k in RPC_LIKE), u)
                for c in ast.walk(s):
                    self.assertFalse(isinstance(c, (ast.Return, ast.Break, ast.Continue, ast.Raise, ast.While, ast.For,
                                                    ast.Try)), u)
                if u.startswith(("delay(", "delay_mu(")):
                    got.append(u)
            self.assertEqual(got, delays)
            ### the row helper (CPU only) runs before the apply group
            self.assertEqual(body[0].split("(")[0], ROWL)

    def test_nothing_between_pgc_light_off_and_fort_off(self):
        for blk in self._pgc_blocks(L3):
            body = _u(blk.body)
            i = body.index("delay_mu(self._pgc3_row_t)")
            self.assertEqual(sorted(body[i + 1:i + 3]), sorted(["self.dds_cooling_DP.sw.off()", "self.ttl_repump_switch.on()"]))
            self.assertEqual(body[i + 3:i + 5], Z_OFF)
            self.assertEqual(body[i + 5:i + 7], ["self._pgc3_t_pgc_off = now_mu()", DP_RESTORE])
            self.assertEqual(body[i + 7:i + 13], RESTORE)
            self.assertEqual(body[i + 13:i + 18], ["delay(5 * us)"] + A14_ON)
            self.assertEqual(len(body), i + 19, "the slot must be the PGC block's last statement")
            slot = blk.body[i + 18]
            self.assertEqual(_src(slot.test), "rel_a")
            self.assertEqual(slot.orelse, [])
            self.assertEqual(_u(slot.body), SLOT3)
            window = blk.body[i + 3:i + 18] + slot.body[:8]
            self.assertEqual(_src(window[-1]), "if not ctrl:\n    self.dds_FORT.sw.off()")
            for s in window:
                u = _src(s)
                self.assertFalse(any(k in u for k in RPC_LIKE), u)
                self.assertFalse(any(isinstance(c, (ast.Return, ast.Break, ast.Continue, ast.Raise, ast.While, ast.For))
                                     for c in ast.walk(s)), u)
            delays = [_src(s) for s in window if _src(s).startswith(("delay(", "delay_mu("))]
            self.assertEqual(delays, ["delay(5 * us)", "delay(10 * us)", "delay(10 * us)"])

    def test_loader_switch_and_write_counts(self):
        def count(name, prefixes):
            return sum(1 for c in ast.walk(self.fn[name]) if isinstance(c, ast.Call) and _src(c.func).startswith(prefixes))
        a14 = tuple("self.dds_AOM_A%d.set" % k for k in range(1, 5))
        a56 = ("self.dds_AOM_A5.set", "self.dds_AOM_A6.set")
        self.assertEqual(count(L3, a14), count(L2, a14))                  # 16: 2 blocks x (4 apply + 4 restore)
        self.assertEqual(count(L3, a56), count(L2, a56) + 8)              # + 2 blocks x (2 apply + 2 restore)
        self.assertEqual(count(L3, ("self.dds_cooling_DP.set",)), count(L2, ("self.dds_cooling_DP.set",)) + 2)
        fort = ("self.dds_FORT.sw.off", "self.dds_FORT.sw.on", "self.dds_FORT.set")
        self.assertEqual(count(L3, fort), count(L2, fort))
        light = ("self.dds_cooling_DP.sw.on", "self.ttl_repump_switch.off")
        self.assertEqual(count(L3, light), count(L2, light))
        n_delay = {n: sum(1 for c in ast.walk(self.fn[n]) if isinstance(c, ast.Call) and _src(c.func) == "delay")
                   for n in (L2, L3)}
        self.assertEqual(n_delay[L3], n_delay[L2] - 2)             # the two PGC times -> delay_mu(self._pgc3_row_t)
        self.assertEqual(count(L3, ("_pgc3_row_light",)), 2)

    # ------------------------------------------------------------------ T-S2 kernel
    def test_kernel_reverses_to_the_pgc2_kernel(self):
        problems = []
        mine = _Reverse(self.lines, KERNEL_REVERSE, problems).visit(copy.deepcopy(self.fn[K3]))
        self.assertEqual(problems, [])
        theirs = copy.deepcopy(self.fn[K2])

        class _Drop(ast.NodeTransformer):
            def generic_visit(self, node):
                super().generic_visit(node)
                for field in ("body", "orelse"):
                    seq = getattr(node, field, None)
                    if isinstance(seq, list) and seq and isinstance(seq[0], ast.stmt):
                        setattr(node, field, [s for s in seq if _src(s) not in KERNEL_DROPPED])
                return node
        dropped_before = sum(1 for s in ast.walk(theirs) if isinstance(s, ast.stmt) and _src(s) in KERNEL_DROPPED)
        self.assertEqual(dropped_before, len(KERNEL_DROPPED))
        theirs = _Drop().visit(theirs)
        self.assertEqual(_dump(_body_wo_doc(mine)), _dump(_body_wo_doc(theirs)))

    def test_kernel_has_no_confirm_loop_no_dma_one_load_per_row(self):
        k = self.fn[K3]
        whiles = [n for n in ast.walk(k) if isinstance(n, ast.While)]
        self.assertEqual([_src(w.test) for w in whiles], ["self.measurement < self.n_measurements"])
        text = "\n".join(_u(_body_wo_doc(k)))
        for frag in ("core_dma", "record_CW", "playback", "get_handle", "advance_if_atom_in_first_shot", "max_loading_rounds",
                     "single_atom_threshold", "bt_rejected", "n_first_shot_confirm_tries", "_bt_ctrl_period",
                     "first_shot_dark_pgc2", "load_MOT_and_FORT_until_atom_recycle_pgc2", "chopped_RO", "_pgc2_"):
            self.assertNotIn(frag, text)
        for c in ast.walk(k):
            if isinstance(c, ast.Call) and isinstance(c.func, ast.Name):
                self.assertFalse(c.func.id.startswith("record_"), _src(c))
        for n in ast.walk(k):
            if isinstance(n, ast.Attribute) and n.attr.endswith("_RO1"):
                self.assertIsInstance(n.ctx, ast.Store, _src(n))
            if isinstance(n, (ast.If, ast.While, ast.IfExp)):
                self.assertNotIn("RO1", _src(n.test))
        calls = [c for c in ast.walk(k) if isinstance(c, ast.Call) and isinstance(c.func, ast.Name)]
        self.assertEqual([_src(c) for c in calls if c.func.id.startswith("load_")],
                         ["load_MOT_and_FORT_until_atom_recycle_pgc3(self, arm, rel_a, is_control)"])
        self.assertEqual(sum(1 for c in calls if c.func.id == "first_shot"), 1)
        self.assertEqual(sum(1 for c in calls if c.func.id == "second_shot"), 1)

    def test_kernel_row_structure(self):
        _, _, loop = self._loop(K3)
        lb = loop.body
        u = _u(lb)
        self.assertEqual(u[:12], ROW_HEAD3)
        for s in lb[:12]:                          # CPU only: plain assignments, no call but int64()
            self.assertIsInstance(s, ast.Assign)
            for c in ast.walk(s):
                if isinstance(c, ast.Call):
                    self.assertEqual(_src(c.func), "int64")
        self.assertEqual(u[12:16], ["self.core.break_realtime()", "self.ttl_exc0_switch.on()", "delay(1 * ms)",
                                    "load_MOT_and_FORT_until_atom_recycle_pgc3(self, arm, rel_a, is_control)"])
        branch = lb[16]
        self.assertEqual(_src(branch.test), "rel_a")
        self.assertEqual(_u(branch.body), ARM_A3)
        self.assertEqual(_u(branch.orelse), PATH_B3, "the (b) path: the PGC2 (b) path with first_shot only")
        self.assertEqual(u[17:20], ["release_mu = self._bt_release_mu", "delay(20 * us)", "excitation_cycle = 1"])

    def test_kernel_b_path_and_post_release_path_are_pgc2s(self):
        _, _, l3 = self._loop(K3)
        _, _, l2 = self._loop(K2)
        b2 = _u(l2.body[[_src(s) for s in l2.body].index(
            "load_MOT_and_FORT_until_atom_recycle_pgc2(self, f1, f2, f3, f4, rel_a, is_control)") + 1].orelse)
        b3 = _u(l3.body[16].orelse)
        self.assertEqual(b3[:4], b2[:4])                                  # 1 ms, MW switch, 20 us, MW DDS
        self.assertEqual(b2[4], "if endpoint == 1:\n    first_shot(self)\nelse:\n    first_shot_dark_pgc2(self)")
        self.assertEqual(b3[4], "first_shot(self)")
        self.assertEqual((b2[5], b3[5]), ("t_ro1_end = now_mu()", "self._pgc3_t_ro1_end = now_mu()"))
        self.assertEqual(b3[6:], b2[6:])                                  # 10 us, A1-A4 off, 10 us, the release
        u2, u3 = _u(l2.body), _u(l3.body)
        i2, i3 = u2.index("excitation_cycle = 1") + 1, u3.index("excitation_cycle = 1") + 1
        e2, e3 = u2.index("end_measurement(self)"), u3.index("end_measurement(self)")
        self.assertEqual(_dump(l3.body[i3:e3 + 1]), _dump(l2.body[i2:e2 + 1]))     # the post-release path, verbatim
        self.assertEqual(_dump(l3.body[e3 + 2:]), _dump(l2.body[e2 + 2:]))        # after the records: verbatim

    def test_kernel_pre_loop_part_is_pgc2s(self):
        b3, i3, _ = self._loop(K3)
        b2, i2, _ = self._loop(K2)
        self.assertEqual(_dump(b3[:i3]), _dump(b2[:i2]))

    def test_every_dataset_created_at_the_first_point_and_appended_once(self):
        ns = self._ns()
        created = set(ns["PGC3_ROW_DATASETS"]) | set(ns["PGC3_POINT_DATASETS_KERNEL"]) | set(ns["PGC3_POINT_DATASETS_HOST"])
        _, _, loop = self._loop(K3)
        lb = _u(loop.body)
        i_end = lb.index("end_measurement(self)")
        guard = loop.body[i_end + 1]
        self.assertEqual(_src(guard.test), "not self.in_health_check")
        self.assertEqual(_u(guard.body), RECORDS3)
        rows = [s.value.args[0].value for s in guard.body if isinstance(s, ast.Expr)
                and _src(s.value.func) == "self.append_to_dataset"]
        self.assertEqual(tuple(rows), ns["PGC3_ROW_DATASETS"])           # once each, in the order of meaning
        in_loop = [c.args[0].value for c in ast.walk(loop) if isinstance(c, ast.Call)
                   and _src(c.func) == "self.append_to_dataset" and isinstance(c.args[0], ast.Constant)]
        self.assertEqual(sorted(x for x in in_loop if x.startswith(("bt_", "pgc3_"))), sorted(rows))
        body, i, _ = self._loop(K3)
        after = [c.args[0].value for s in body[i + 1:] for c in ast.walk(s) if isinstance(c, ast.Call)
                 and _src(c.func) == "self.append_to_dataset" and isinstance(c.args[0], ast.Constant)]
        self.assertEqual(after, ["n_feedback_per_iteration", "n_atom_loaded_per_iteration"]
                         + list(ns["PGC3_POINT_DATASETS_KERNEL"]))
        self.assertEqual(_u(body[-3:-1]), [
            "self.append_to_dataset('pgc3_live_amp_of_point', [self.stabilizer_AOM_A1.amplitude, "
            "self.stabilizer_AOM_A2.amplitude, self.stabilizer_AOM_A3.amplitude, self.stabilizer_AOM_A4.amplitude, "
            "self.stabilizer_AOM_A5.amplitude, self.stabilizer_AOM_A6.amplitude])",
            "self.append_to_dataset('pgc3_monitor_of_point', [self.stabilizer_AOM_A1.value_normalized, "
            "self.stabilizer_AOM_A2.value_normalized, self.stabilizer_AOM_A3.value_normalized, "
            "self.stabilizer_AOM_A4.value_normalized, self.stabilizer_AOM_A5.value_normalized, "
            "self.stabilizer_AOM_A6.value_normalized])"])
        hb = _u(self.fn[HOST].body)
        i_k = hb.index(K3 + "(self)")
        self.assertEqual(hb[i_k + 1], "self._pgc3_initialized = True")
        tail = [s for s in self.fn[HOST].body[i_k + 1:] if isinstance(s, ast.For)]
        self.assertEqual(len(tail), 1)
        self.assertEqual(tuple(e.elts[0].value for e in tail[0].iter.elts), ns["PGC3_POINT_DATASETS_HOST"])
        appended = set(rows) | set(after) | set(ns["PGC3_POINT_DATASETS_HOST"])
        self.assertEqual(created - appended, set())
        self.assertEqual((appended - created) - {"n_feedback_per_iteration", "n_atom_loaded_per_iteration"}, set())
        for name in (L3, ROWL, ENTRY) + SHARED_FUNCS:
            for c in ast.walk(self.fn[name]):
                if isinstance(c, ast.Call) and _src(c.func).endswith(("append_to_dataset", "set_dataset")):
                    ### the loader keeps PGC2's loading records (Atom_loading_time & co.); no bt_ / pgc3_ dataset outside
                    ### the kernel and the host, and nothing at all in the row helper, the entry and the pure functions
                    key = c.args[0].value if c.args and isinstance(c.args[0], ast.Constant) else ""
                    if name != L3 or str(key).startswith(("bt_", "pgc3_")):
                        self.fail("%s writes a dataset: %s" % (name, _src(c)))

    def test_row_helper_is_cpu_only(self):
        fn = self.fn[ROWL]
        for c in ast.walk(fn):
            if isinstance(c, ast.Call):
                self.assertIn(_src(c.func), ("int", "float", "range"), _src(c))
            if isinstance(c, (ast.Return, ast.Raise, ast.While, ast.Try, ast.With)):
                self.fail("row helper: " + _src(c))
        stores = sorted({_src(t) for n in ast.walk(fn) if isinstance(n, ast.Assign) for t in n.targets
                         if _src(t).startswith("self.")})
        self.assertEqual(stores, sorted(["self._pgc3_row_f", "self._pgc3_row_a", "self._pgc3_row_z", "self._pgc3_row_ip",
                                         "self._pgc3_row_t", "self._pgc3_row_flag"]
                                        + ["self._pgc3_%s%d" % (p, k) for p in ("l", "a") for k in range(1, 7)]))

    # ------------------------------------------------------------------ T-S3
    def test_forbidden_assignments_persist_and_stabilizer_calls_absent(self):
        forbidden = ("self.stabilizer", "self.f_cooling_DP_", "self.ampl_cooling_DP_", "self.t_PGC_after_loading",
                     "self.PGC_and_RO_with_on_chip_beams")
        for name in BLOCK_FUNCS:
            for n in ast.walk(self.fn[name]):
                if isinstance(n, (ast.Assign, ast.AugAssign, ast.AnnAssign)):
                    targets = n.targets if isinstance(n, ast.Assign) else [n.target]
                    for t in targets:
                        for tt in (t.elts if isinstance(t, ast.Tuple) else [t]):
                            self.assertFalse(_src(tt).startswith(forbidden), "%s: %s" % (name, _src(n)))
                if isinstance(n, ast.Call):
                    f = _src(n.func)
                    if f.startswith("self.stabilizer") and f.split(".")[-1] in ("run", "set_value", "feedback",
                                                                                "set_dds_to_defaults", "measure"):
                        self.fail("%s calls %s" % (name, f))
                    if f.endswith("set_dataset"):
                        for kw in n.keywords:
                            if kw.arg == "persist":
                                self.assertEqual(_src(kw.value), "False", "%s: %s" % (name, _src(n)))
                        if name == HOST:            # the new code says so explicitly (the loader's inherited calls default)
                            self.assertIn("persist", [kw.arg for kw in n.keywords], "%s: %s" % (name, _src(n)))

    def test_every_pgc3_statement_is_marked_new_or_replaces(self):
        for name in (L3, K3):
            for s in ast.walk(self.fn[name]):
                if isinstance(s, ast.stmt):
                    line = self.lines[s.lineno - 1]
                    if "### PGC3" in line and not line.lstrip().startswith("#"):
                        self.assertTrue("### PGC3 NEW" in line or "### PGC3 REPLACES" in line, line)

    # ------------------------------------------------------------------ ROW: the kernel lookup == the Python replica
    def test_row_helper_equals_row_factor_bit_for_bit(self):
        import numpy as np
        ns = self._ns()
        st = _fixture_stage()
        ref = {"f_dp_hz": 130.0e6, "a_dp": A_DP_MOT * 0.8, "a_dp_mot": A_DP_MOT, "t_ref_s": 0.001, "max_ampl": MAX_AMPL}
        stage = ns["_pgc3_parse_stage"](json.dumps(st), ref)
        tabs = ns["_pgc3_arm_tables"](stage, ref, 1e-9)
        mode, tab, centre, prob = ns["_pgc3_factor_tables"](stage, A0_SPEC, MAX_AMPL)
        self.assertEqual(prob, [])
        na = len(stage["design"]["arms"])

        class E:
            pass
        e = E()
        e._pgc3_n_arms, e._pgc3_mode, e._pgc3_tab, e._pgc3_a0 = na, mode, tab, list(A0_SPEC)
        e._pgc3_dp_f, e._pgc3_dp_a = tabs["dp_f"], tabs["dp_a"]
        e._pgc3_z, e._pgc3_ip = [np.bool_(v) for v in tabs["z"]], [np.bool_(v) for v in tabs["ip"]]
        e._pgc3_t_mu, e._pgc3_t_ref_mu = [np.int64(v) for v in tabs["t_mu"]], np.int64(tabs["t_ref_mu"])
        e._pgc3_ref_f, e._pgc3_ref_a = 130.0e6, A_DP_MOT * 0.8
        rng = np.random.RandomState(20261206)
        n_revert = n_ok = 0
        for trial in range(400):
            moves = rng.uniform(-0.18, 0.18, size=6) if trial % 4 else rng.uniform(-0.06, 0.06, size=6)
            live = [A0_SPEC[b] * (1.0 + float(moves[b])) for b in range(6)]
            for b in range(6):
                setattr(e, "stabilizer_AOM_A%d" % (b + 1), _Channel(live[b], MAX_AMPL[b]))
            for br in (0, 1):
                for arm in range(na):
                    ns[ROWL](e, arm, br)
                    exp_amp, valid = [], True
                    for b in range(6):
                        m = (br * na + arm) * 6 + b
                        a, ok = ns["_pgc3_row_factor"](mode, tab, A0_SPEC, m, live[b], b)
                        exp_amp.append(a)
                        valid = valid and ok
                    got = [getattr(e, "_pgc3_a%d" % (b + 1)) for b in range(6)]
                    self.assertEqual([getattr(e, "_pgc3_l%d" % (b + 1)) for b in range(6)], live)
                    if valid:
                        n_ok += 1
                        self.assertEqual(got, exp_amp)                         # bit for bit
                        self.assertEqual((e._pgc3_row_f, e._pgc3_row_a, bool(e._pgc3_row_z), bool(e._pgc3_row_ip),
                                          int(e._pgc3_row_t), e._pgc3_row_flag),
                                         (tabs["dp_f"][arm], tabs["dp_a"][br * na + arm], bool(tabs["z"][arm]),
                                          bool(tabs["ip"][arm]), tabs["t_mu"][arm], 0))
                    else:
                        n_revert += 1
                        self.assertEqual(got, live)                            # the deployed recipe: live exactly
                        self.assertEqual((e._pgc3_row_f, e._pgc3_row_a, bool(e._pgc3_row_z), bool(e._pgc3_row_ip),
                                          int(e._pgc3_row_t), e._pgc3_row_flag),
                                         (130.0e6, A_DP_MOT * 0.8, False, True, 1000000, 1))
        self.assertGreater(n_ok, 1000)
        self.assertGreater(n_revert, 100)

    # ------------------------------------------------------------------ T-X1 schedule
    def test_schedule_of_the_spec_fixture(self):
        """the spec fixture's schedule (stage_example_S1.json: 22 conditions x 2 + 15 x 3 replicates, D4c, 34 background
        rows, seed 2026120602): the schedule depends only on these design fields, embedded here; with the fixture file
        reachable, also its design sha256 and the same schedule from the full file"""
        ns = self._ns()
        d = {"rows_per_point": 56, "seed": 2026120602,
             "conditions": [{"release_design": "D4c", "replicates_per_block": r} for r in [2] * 22 + [3] * 15],
             "release_designs": {"D4c": {"release_us": [4.0, 8.5, 14.0, 23.0], "release_weight": [1, 1, 1, 1],
                                         "zero_per_replicate": 1}},
             "background": {"window_us": 1000.0, "per_block": 34}}
        text = _spec_fixture_text()
        if text is not None:
            st = ns["_pgc3_parse_stage"](text)
            self.assertEqual(ns["_pgc3_design_sha256"](st)[:16], SPEC_FIXTURE_DESIGN_SHA16)
            self.assertEqual([ns["_pgc3_schedule"](st["design"], p) for p in (0, 1, 7)],
                             [ns["_pgc3_schedule"](d, p) for p in (0, 1, 7)])
        self.assertEqual(ns["_pgc3_block_size"](d), 479)
        rows = [[c, t, w, b] for p in range(20) for c, t, w, b in zip(*ns["_pgc3_schedule"](d, p))]
        self.assertEqual(hashlib.sha256(json.dumps(rows, separators=(",", ":")).encode("ascii")).hexdigest()[:16],
                         SCHEDULE_DIGEST)
        blk = ns["_pgc3_block_rows"](d, 3)
        self.assertEqual(len(blk), 479)
        for c, cd in enumerate(d["conditions"]):
            rd = d["release_designs"][cd["release_design"]]
            n = cd["replicates_per_block"]
            self.assertEqual(sum(1 for x in blk if x[0] == c and x[1] == 0), n * sum(rd["release_weight"]))
            self.assertEqual(sum(1 for x in blk if x[0] == c and x[1] == 1), n * rd["zero_per_replicate"])
            for t, w in zip(rd["release_us"], rd["release_weight"]):
                self.assertEqual(sum(1 for x in blk if x[0] == c and x[1] == 0 and x[2] == t), n * w)
        self.assertEqual(sum(1 for x in blk if x[1] == 2), d["background"]["per_block"])
        self.assertTrue(all(x[2] == 1000.0 for x in blk if x[1] == 2))
        row0 = [ns["_pgc3_schedule"](d, p)[0][0] for p in range(100)]
        self.assertGreater(len(set(row0)), 10)

    def test_schedule_mechanics_on_the_embedded_stage(self):
        ns = self._ns()
        st = ns["_pgc3_parse_stage"](json.dumps(_fixture_stage()))
        d = st["design"]
        B = ns["_pgc3_block_size"](d)
        self.assertEqual(B, 11 * 5 + 4)
        c0, t0, w0, b0 = ns["_pgc3_schedule"](d, 0)
        c1, t1, w1, b1 = ns["_pgc3_schedule"](d, 1)
        flat = list(zip(c0 + c1, t0 + t1, w0 + w1))
        self.assertEqual(flat, (ns["_pgc3_block_rows"](d, 0) + ns["_pgc3_block_rows"](d, 1))[:112])
        self.assertEqual(sorted(set(b1)), [0, 1])                       # point 1 crosses the block boundary
        self.assertEqual(ns["_pgc3_schedule"](d, 7), ns["_pgc3_schedule"](d, 7))

    # ------------------------------------------------------------------ T-X2 factor tables
    def test_factor_tables_on_the_spec_fixture(self):
        import numpy as np
        text = _spec_fixture_text()
        ns = self._ns()
        st = ns["_pgc3_parse_stage"](text) if text is not None else ns["_pgc3_parse_stage"](json.dumps(_fixture_stage()))
        mode, tab, centre, prob = ns["_pgc3_factor_tables"](st, A0_SPEC, MAX_AMPL)
        self.assertEqual(prob, [])
        arms = st["design"]["arms"]
        na = len(arms)
        sets = st["calibration"]["curve_sets"]
        worst = 0.0
        for br, brn in enumerate(("fresh", "reused")):
            for k, a in enumerate(arms):
                for b in range(6):
                    m = (br * na + k) * 6 + b
                    rho = float(a["rho"][brn][b])
                    self.assertEqual(mode[m], 0 if rho == 1.0 else 1)
                    for move in np.linspace(-0.05, 0.05, 23):
                        live = A0_SPEC[b] * (1.0 + float(move))
                        amp, ok = ns["_pgc3_row_factor"](mode, tab, A0_SPEC, m, live, b)
                        self.assertTrue(ok)
                        if rho == 1.0:
                            self.assertEqual(amp, live)                     # identity: exact
                            continue
                        c = sets[a["curve_set"]]["beams"]["A%d" % (b + 1)]
                        exact = float(np.interp(rho * np.interp(live, c["a"], c["g"]), c["g"], c["a"]))
                        worst = max(worst, abs(amp / exact - 1.0))
        self.assertLess(worst, 3e-4)

    def test_factor_tables_invalid_entries_and_shrunk_curve_refusal(self):
        import numpy as np
        ns = self._ns()
        st = _fixture_stage()
        a5 = st["calibration"]["curve_sets"]["ref"]["beams"]["A5"]
        rho = 3.45
        g_live = np.interp(A0_SPEC[4], a5["a"], a5["g"])
        a_t = float(np.interp(rho * g_live, a5["g"], a5["a"]))
        ### a curve ending 12 % above the target: entries near j 30 invalid (target leaves the curve), no problem
        st1 = copy.deepcopy(st)
        cut = [i for i, x in enumerate(a5["a"]) if x <= a_t * 1.12]
        st1["calibration"]["curve_sets"]["ref"]["beams"]["A5"] = {"a": [a5["a"][i] for i in cut], "g": [a5["g"][i] for i in cut]}
        mode, tab, centre, prob = ns["_pgc3_factor_tables"](st1, A0_SPEC, MAX_AMPL)
        self.assertEqual(prob, [])
        na = len(st1["design"]["arms"])
        k = [a["id"] for a in st1["design"]["arms"]].index("Z3D")
        m = (0 * na + k) * 6 + 4
        entries = tab[m * 31:(m + 1) * 31]
        self.assertTrue(all(v >= 0.0 for v in entries[7:24]))
        self.assertTrue(any(v < 0.0 for v in entries[24:]))
        amp, ok = ns["_pgc3_row_factor"](mode, tab, A0_SPEC, m, A0_SPEC[4] * 1.145, 4)
        self.assertFalse(ok)
        ### shrunk to within 5 % of the target: a live amplitude within +-8 % maps outside -> refused
        st2 = copy.deepcopy(st)
        cut = [i for i, x in enumerate(a5["a"]) if x <= a_t * 1.05]
        st2["calibration"]["curve_sets"]["ref"]["beams"]["A5"] = {"a": [a5["a"][i] for i in cut], "g": [a5["g"][i] for i in cut]}
        mode, tab, centre, prob = ns["_pgc3_factor_tables"](st2, A0_SPEC, MAX_AMPL)
        self.assertTrue(prob and "Z3D" in prob[0] and "A5" in prob[0], prob)

    # ------------------------------------------------------------------ T-H1 host (executed with a stub kernel)
    def test_host_happy_path_and_kernel_inputs(self):
        import numpy as np
        exp = _FakeExp(dummy_variable=200003.0)
        st = _fixture_stage()
        text = json.dumps(st, indent=1)
        ns, k, path = self._run(exp, text=text)
        self.assertEqual(len(k.calls), 1)
        call = k.calls[0]
        self.assertFalse(call["initialized"])
        self.assertEqual(call["n_appends"], 0)                           # host point records after the kernel
        stage = ns["_pgc3_parse_stage"](text)
        d = stage["design"]
        c, t, w, b = ns["_pgc3_schedule"](d, 3)
        self.assertEqual((call["_pgc3_sched_cond"], call["_pgc3_sched_ctrl"]), (c, t))
        self.assertEqual([int(v) for v in call["_pgc3_sched_window_mu"]], [int(round(x * 1000)) for x in w])
        self.assertTrue(all(isinstance(v, np.int64) for v in call["_pgc3_sched_window_mu"]))
        self.assertTrue(isinstance(call["_bt_release_mu"], np.int64) and int(call["_bt_release_mu"]) == int(round(w[0] * 1000)))
        na = len(d["arms"])
        self.assertEqual(call["_pgc3_n_arms"], na)
        tabs = ns["_pgc3_arm_tables"](stage, {"f_dp_hz": 130.0e6, "a_dp": A_DP_MOT * 0.8, "a_dp_mot": A_DP_MOT,
                                               "t_ref_s": 0.001, "max_ampl": MAX_AMPL}, 1e-9)
        for key, want in (("_pgc3_cond_arm", tabs["cond_arm"]), ("_pgc3_cond_ep", tabs["cond_ep"]),
                          ("_pgc3_dp_f", tabs["dp_f"]), ("_pgc3_dp_a", tabs["dp_a"])):
            self.assertEqual(call[key], want, key)
        self.assertEqual([bool(v) for v in call["_pgc3_z"]], [bool(v) for v in tabs["z"]])
        self.assertEqual([bool(v) for v in call["_pgc3_ip"]], [bool(v) for v in tabs["ip"]])
        self.assertTrue(all(isinstance(v, np.bool_) for v in call["_pgc3_z"] + call["_pgc3_ip"]))
        self.assertTrue(all(isinstance(v, np.int64) for v in call["_pgc3_t_mu"]))
        self.assertEqual([int(v) for v in call["_pgc3_t_mu"]], tabs["t_mu"])
        self.assertTrue(isinstance(call["_pgc3_t_ref_mu"], np.int64) and int(call["_pgc3_t_ref_mu"]) == 1000000)
        mode, tab, centre, prob = ns["_pgc3_factor_tables"](stage, A0_SPEC, MAX_AMPL)
        self.assertEqual((call["_pgc3_mode"], call["_pgc3_tab"], call["_pgc3_a0"]), (mode, tab, A0_SPEC))
        self.assertTrue(all(type(v) is int for v in call["_pgc3_mode"]))
        self.assertTrue(all(type(v) is float for v in call["_pgc3_tab"] + call["_pgc3_a0"] + call["_pgc3_dp_f"]))
        self.assertEqual((call["_pgc3_ref_f"], call["_pgc3_ref_a"]), (130.0e6, A_DP_MOT * 0.8))
        for key, typ in (("_pgc3_row_f", float), ("_pgc3_row_a", float), ("_pgc3_row_z", bool), ("_pgc3_row_ip", bool),
                         ("_pgc3_row_t", np.int64), ("_pgc3_row_flag", int), ("_pgc3_t_pgc_on", np.int64),
                         ("_pgc3_t_pgc_off", np.int64), ("_pgc3_t_release", np.int64), ("_pgc3_t_ro1_end", np.int64)):
            self.assertIs(type(call[key]), typ, key)
        for p in ("l", "a"):
            for kk in range(1, 7):
                self.assertIs(type(call["_pgc3_%s%d" % (p, kk)]), float)
        self.assertTrue(exp._pgc3_initialized)
        self.assertEqual([a[0] for a in exp.appends], list(ns["PGC3_POINT_DATASETS_HOST"]))
        self.assertEqual(exp.appends[0][1], 200003)
        self.assertEqual(exp.appends[1][1], A0_SPEC)
        self.assertEqual(exp.appends[2][1], centre)
        ds = exp.datasets
        for key in ns["PGC3_ROW_DATASETS"] + ns["PGC3_POINT_DATASETS_KERNEL"]:
            self.assertEqual(ds[key], [], key)
        self.assertTrue(all(not bc and not ps and ar for _, bc, ps, ar in exp.set_calls))
        self.assertEqual(ds["pgc3_code_version"], ns["PGC3_CODE_VERSION"])
        self.assertEqual(ds["pgc3_stage_json"], text)                       # read with universal newlines (\r\n file)
        self.assertEqual(ds["pgc3_stage_sha256"], hashlib.sha256(text.encode("utf-8")).hexdigest())
        self.assertEqual(ds["pgc3_design_sha256"], ns["_pgc3_design_sha256"](stage))
        self.assertEqual((ds["pgc3_stage_id"], ds["pgc3_stage_code"], ds["pgc3_revision"]), ("TEST", 2, 0))
        self.assertEqual(ds["pgc3_conditions"], [cd["id"] for cd in d["conditions"]])
        self.assertEqual(ds["pgc3_arm_ids"], [a["id"] for a in d["arms"]])
        self.assertEqual((ds["pgc3_cond_arm"], ds["pgc3_cond_endpoint"]), (tabs["cond_arm"], tabs["cond_ep"]))
        self.assertEqual((ds["pgc3_arm_dp_f_hz"], ds["pgc3_arm_dp_ampl"]), (tabs["dp_f"], tabs["dp_a"]))
        self.assertEqual((ds["pgc3_arm_z"], ds["pgc3_arm_inplane"], ds["pgc3_arm_t_mu"], ds["pgc3_t_ref_mu"]),
                         (tabs["z"], tabs["ip"], tabs["t_mu"], 1000000))
        self.assertEqual(ds["pgc3_ref_dp"], [130.0e6, A_DP_MOT * 0.8])
        self.assertEqual(json.loads(ds["pgc3_timing_mu"]), ns["PGC3_TIMING_MU"])
        for key in ("pgc3_endpoints", "pgc3_rows_rule", "pgc3_window"):
            self.assertTrue(isinstance(ds[key], str) and len(ds[key]) > 100, key)
        for frag in ("repump", "+2.512 us", "+3.768 us", "restored"):
            self.assertIn(frag, ds["pgc3_window"])
        for frag in ("33.792", "1036.304", "20000"):
            self.assertIn(frag, ds["pgc3_endpoints"])

    def test_host_stage_read_once_per_run_and_lists_created_once(self):
        exp = _FakeExp(dummy_variable=200000.0)
        st = _fixture_stage()
        text = json.dumps(st)
        k = _Kernel()
        path = self._tmp_stage(text=text)
        ns = self._ns(path, k)
        ns[HOST](exp)
        n_set = len(exp.set_calls)
        lists = {key: exp.datasets[key] for key in ns["PGC3_ROW_DATASETS"]}
        st2 = copy.deepcopy(st)
        st2["design"]["seed"] = 7                      # a different schedule if the file were read again
        with open(path, "w", encoding="utf-8") as f:
            f.write(json.dumps(st2))
        exp.dummy_variable = 200001.0
        ns[HOST](exp)
        self.assertEqual(len(exp.set_calls), n_set)     # nothing re-created at later points
        self.assertTrue(all(exp.datasets[key] is v for key, v in lists.items()))
        self.assertEqual(exp.datasets["pgc3_stage_sha256"], hashlib.sha256(text.encode("utf-8")).hexdigest())
        d = ns["_pgc3_parse_stage"](text)["design"]
        self.assertEqual(k.calls[1]["_pgc3_sched_cond"], ns["_pgc3_schedule"](d, 1)[0])
        self.assertEqual(exp.datasets["pgc3_point_of_point"], [200000, 200001])
        self.assertEqual(len(exp.datasets["pgc3_a0_of_point"]), 2)

    def test_init_flag_only_after_a_completed_kernel_and_retry_recreates_lists(self):
        exp = _FakeExp()
        st = _fixture_stage()
        text = json.dumps(st)
        path = self._tmp_stage(text=text)
        bad = _Kernel(fail=RuntimeError("emulated RTIOUnderflow"))
        ns = self._ns(path, bad)
        with self.assertRaises(RuntimeError):
            ns[HOST](exp)
        self.assertFalse(getattr(exp, "_pgc3_initialized", False))
        self.assertEqual(exp.appends, [])
        first = list(exp.set_calls)
        exp.datasets["pgc3_cond_of_row"].append(3)       # a row the failed attempt appended
        st2 = copy.deepcopy(st)
        st2["revision"] = 5                              # the file changes between the attempts: never re-read
        with open(path, "w", encoding="utf-8") as f:
            f.write(json.dumps(st2))
        ok = _Kernel()
        ns[K3] = ok
        ns[HOST](exp)
        self.assertEqual(exp.set_calls[len(first):], first)        # the same lists and constants created again
        self.assertEqual(exp.datasets["pgc3_cond_of_row"], [])
        self.assertEqual(exp.datasets["pgc3_revision"], 0)
        self.assertTrue(exp._pgc3_initialized)
        self.assertEqual(len(ok.calls), 1)
        hb = _u(self.fn[HOST].body)
        self.assertEqual(hb[hb.index(K3 + "(self)") + 1], "self._pgc3_initialized = True")
        self.assertEqual([_src(n) for n in ast.walk(self.fn[HOST]) if isinstance(n, ast.Assign)].count(
            "self._pgc3_initialized = True"), 1)

    def test_host_refusals(self):
        cases = [
            dict(which_node="alice"), dict(which_node="Node2"), dict(which_node=None),
            dict(scan_variable1="t_FORT_drop"), dict(scan_variable2="t_FORT_drop"),
            dict(n_measurements=55), dict(n_measurements=112), dict(enable_laser_feedback=False),
            dict(do_PGC_after_loading=False), dict(PGC_and_RO_with_on_chip_beams=False), dict(use_chopped_readout=True),
            dict(t_recooling_after_first_shot=1e-6), dict(t_recooling_after_first_shot=-1e-6),
            dict(monitor_magnetometer_in_end_measurement=True),
            dict(dummy_variable=200000.5), dict(dummy_variable=-1.0), dict(dummy_variable=1.0e6),
            dict(dummy_variable=float("nan")), dict(dummy_variable=float("inf")),
            dict(dummy_variable=300000.0), dict(dummy_variable=0.0), dict(dummy_variable=899999.0),
        ]
        for kw in cases:
            self._refused(_FakeExp(**kw), msg=str(kw))
        for ok in (dict(scan_variable1=None), dict(dummy_variable=299999.0), dict(dummy_variable=200000)):
            self._run(_FakeExp(**ok))

    def test_host_refuses_forbidden_overrides(self):
        for key in ("t_PGC_after_loading_Node2", "do_PGC_after_loading", "AOM_A5_freq_Node2", "p_AOM_A5_PGC_Node2",
                    "set_point_PD5_AOM_A5_Node2", "f_cooling_DP_PGC_Node2", "p_cooling_DP_MOT_Node2", "AY_volts_PGC_Node2",
                    "AZ_bottom_volts_MOT_Node2", "AX_volts_MOT_Node2", "t_SPCM_first_shot", "single_atom_threshold",
                    "t_recooling_after_first_shot_Node2", "use_chopped_readout", "monitor_magnetometer_in_end_measurement",
                    "t_MOT_dissipation", "PGC_and_RO_with_on_chip_beams", "f_FORT_Node2", "set_point_FORT_APD_science_Node2",
                    "best_852HWP_Node2", "target_852QWP_Node2"):
            self._refused(_FakeExp(authoritative_overrides={key: 1.0}), msg=key)
        self._run(_FakeExp(authoritative_overrides={}))
        self._run(_FakeExp(authoritative_overrides=None))

    def test_host_refuses_malformed_stages_and_each_envelope(self):
        st = _fixture_stage()

        def mod(fn):
            s = copy.deepcopy(st)
            fn(s)
            return s
        arms = [a["id"] for a in st["design"]["arms"]]
        bad = {
            "not json": None,
            "schema": mod(lambda s: s.update(schema="pgc3_stage_v0")),
            "node": mod(lambda s: s.update(node="Node1")),
            "stage_code": mod(lambda s: s.update(stage_code=10)),
            "rows_per_point": mod(lambda s: s["design"].update(rows_per_point=60)),
            "f_DP low": mod(lambda s: s["design"]["arms"][arms.index("DP114")]["dp"].update(f_hz=113.0e6)),
            "f_DP high": mod(lambda s: s["design"]["arms"][arms.index("DP114")]["dp"].update(f_hz=151.0e6)),
            "DP amplitude above 0.95 x MOT": mod(lambda s: s["design"]["arms"][arms.index("DP114")]["dp"]["ampl"].update(
                reused=0.95 * A_DP_MOT + 1e-4)),
            "T short": mod(lambda s: s["design"]["arms"][arms.index("T05")]["t_pgc"].update(s=0.00049)),
            "T long": mod(lambda s: s["design"]["arms"][arms.index("Z3D")]["t_pgc"].update(s=0.00401)),
            "max_ampl": mod(lambda s: s["calibration"]["max_ampl"].__setitem__(1, 0.2)),
            "ref arm not deployed": mod(lambda s: s["design"]["arms"][0].update(z=True)),
            "z off with rho A5": mod(lambda s: s["design"]["arms"][arms.index("BAL")]["rho"]["fresh"].__setitem__(4, 1.2)),
            "in-plane off with rho A1": mod(lambda s: s["design"]["arms"][arms.index("DARK")]["rho"]["fresh"].__setitem__(
                0, 1.1)),
            "release time off grid": mod(lambda s: s["design"]["release_designs"]["D4c"]["release_us"].__setitem__(0, 5.0)),
            "background window": mod(lambda s: s["design"]["background"].update(window_us=500.0)),
            "unused arm": mod(lambda s: s["design"].update(conditions=[c for c in s["design"]["conditions"]
                                                                       if c["arm"] != "ZONLY"])),
            "no reference condition": mod(lambda s: s["design"].update(conditions=[c for c in s["design"]["conditions"]
                                                                                   if c["arm"] not in ("O_A", "O_B")])),
            "replicates 51": mod(lambda s: s["design"]["conditions"][0].update(replicates_per_block=51)),
            "endpoint c": mod(lambda s: s["design"]["conditions"][1].update(endpoint="c")),
            "65 arms": mod(lambda s: s["design"].update(arms=s["design"]["arms"] + [
                dict(s["design"]["arms"][1], id="O_X%d" % i) for i in range(56)])),
            "duplicate arm id": mod(lambda s: s["design"]["arms"][1].update(id="O_A")),
            "rho needs a curve": mod(lambda s: s["design"]["arms"][arms.index("BAL")].update(curve_set="missing")),
        }
        for name, s in bad.items():
            text = "{not json" if s is None else json.dumps(s)
            self._refused(_FakeExp(), text=text, msg=name)

    def test_host_writes_pgc3_refusal_on_factor_table_problems(self):
        st = _fixture_stage()
        exp = self._refused(_FakeExp(stabilizer_AOM_A2=_Channel(0.125, MAX_AMPL[1])), stage=st, msg="A2 live high",
                            refusal_written=True)
        msg = exp.datasets["pgc3_refusal"]
        self.assertIn("BAL", msg)
        self.assertIn("A2", msg)
        self.assertIn(("pgc3_refusal", False, False, True), exp.set_calls)
        ### a live amplitude outside a curve (A1 above the A1 curve's 0.089 end) -> refused, never clamped
        exp = self._refused(_FakeExp(stabilizer_AOM_A1=_Channel(0.088, MAX_AMPL[0])), stage=st, msg="A1 live high",
                            refusal_written=True)
        self.assertEqual(exp.stabilizer_AOM_A1.amplitude, 0.088)
        self.assertIn("A1", exp.datasets["pgc3_refusal"])

    def test_a0_and_tables_refreshed_every_point_from_the_live_amplitudes(self):
        """SPEC 2.2 step 6 (fix_r1; verify_tests_r1): per point a0 = the amplitudes the previous kernel's feedback left
        (attribute writeback) and the factor tables are rebuilt at them; a host that froze a0 at the first point (mutant
        P5) would revert every table-arm row of the run after any live move beyond the table range."""
        exp = _FakeExp(dummy_variable=200000.0)
        k = _Kernel()
        text = json.dumps(_fixture_stage())
        ns = self._ns(self._tmp_stage(text=text), k)
        ns[HOST](exp)
        moved = [a * (1.0 + d) for a, d in zip(A0_SPEC, (0.03, -0.02, 0.04, 0.01, -0.03, 0.05))]
        for b in range(6):
            getattr(exp, "stabilizer_AOM_A%d" % (b + 1)).amplitude = moved[b]
        exp.dummy_variable = 200001.0
        ns[HOST](exp)
        stage = ns["_pgc3_parse_stage"](text)
        mode, tab, centre, prob = ns["_pgc3_factor_tables"](stage, moved, MAX_AMPL)
        self.assertEqual(prob, [])
        self.assertEqual(k.calls[0]["_pgc3_a0"], list(A0_SPEC))
        self.assertEqual(k.calls[1]["_pgc3_a0"], moved)                     # a0 of point 1 = the moved live amplitudes
        self.assertEqual((k.calls[1]["_pgc3_mode"], k.calls[1]["_pgc3_tab"]), (mode, tab))   # tables rebuilt at them
        self.assertEqual(exp.datasets["pgc3_a0_of_point"], [list(A0_SPEC), moved])
        self.assertEqual(exp.datasets["pgc3_fcentre_of_point"][1], centre)

    def test_factor_problem_refused_at_a_later_point(self):
        """SPEC 2.2 step 6 at EVERY point (fix_r2; verify_tests_r2 mutant M1 `if problems and first:` passed every other
        test): a later point whose factor tables have a problem writes pgc3_refusal and raises before its kernel."""
        exp = _FakeExp(dummy_variable=200000.0)
        k = _Kernel()
        ns = self._ns(self._tmp_stage(text=json.dumps(_fixture_stage())), k)
        ns[HOST](exp)                                            # point 0 runs
        exp.stabilizer_AOM_A2.amplitude = 0.125                  # the live A2 the first-point refusal test uses
        exp.dummy_variable = 200001.0
        with self.assertRaises(ValueError):
            ns[HOST](exp)
        self.assertEqual(len(k.calls), 1)                        # no kernel at the refused point
        self.assertIn("A2", exp.datasets.get("pgc3_refusal", ""))
        self.assertEqual(exp.datasets["pgc3_point_of_point"], [200000])

    def test_stage_code_checked_at_every_point(self):
        """SPEC 2.2 step 2 at every point (fix_r2; verify_tests_r2 mutant M2 checked it at the first point only): a
        stage-code-3 point inside the stage-code-2 run is refused before its kernel."""
        exp = _FakeExp(dummy_variable=200000.0)
        k = _Kernel()
        ns = self._ns(self._tmp_stage(text=json.dumps(_fixture_stage())), k)
        ns[HOST](exp)
        exp.dummy_variable = 300001.0
        with self.assertRaises(ValueError):
            ns[HOST](exp)
        self.assertEqual(len(k.calls), 1)
        self.assertEqual(exp.datasets["pgc3_point_of_point"], [200000])

    def test_a0_record_is_the_tables_a0(self):
        """pgc3_a0_of_point records the a0 the factor tables were built at, not the amplitudes the kernel's feedback left
        (fix_r2; verify_tests_r2 mutant M10)."""
        exp = _FakeExp(dummy_variable=200000.0)
        k = _MovingKernel()
        ns = self._ns(self._tmp_stage(text=json.dumps(_fixture_stage())), k)
        ns[HOST](exp)
        self.assertEqual(k.calls[0]["_pgc3_a0"], list(A0_SPEC))
        self.assertEqual(exp.datasets["pgc3_a0_of_point"], [list(A0_SPEC)])   # not the post-kernel (moved) amplitudes

    def test_host_checks_present(self):
        u = _src(self.fn[HOST])
        for frag in ("which_node", "'bob'", "scan_variable1", "scan_variable2", "rows_per_point", "enable_laser_feedback",
                     "do_PGC_after_loading", "PGC_and_RO_with_on_chip_beams", "use_chopped_readout",
                     "t_recooling_after_first_shot", "monitor_magnetometer_in_end_measurement",
                     "PGC3_FORBIDDEN_OVERRIDE_PREFIXES", "PGC3_STAGE_PATH", "_pgc3_point_split", "_pgc3_parse_stage",
                     "_pgc3_factor_tables", "_pgc3_arm_tables", "_pgc3_schedule", "pgc3_refusal", "max_ampl",
                     "stage_code", "_pgc3_stage_text"):
            self.assertIn(frag, u)


if __name__ == "__main__":
    unittest.main()
