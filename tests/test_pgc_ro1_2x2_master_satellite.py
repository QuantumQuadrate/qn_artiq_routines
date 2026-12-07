"""Structural guards on the Node2 2 x 2 "PGC vs first readout" functions in experiment_functions.py (2026-12-05; protocol
Documents/reports/20261205_node2_pgc_ro1_2x2/PROTOCOL.md).

science_PGC_RO1_2x2_experiment (design "ab", 56-row blocks) / science_PGC_RO1_2x2_control_experiment (design "abc",
84-row blocks; amendment C1) -> _pgc2_host ->
@kernel _pgc2_kernel -> load_MOT_and_FORT_until_atom_recycle_pgc2 (the PGCB loader with the arm-(a) release slot) and
first_shot (arm b) / first_shot_dark_pgc2 (arm c). The guards below compile cleanly when broken:
  1. The loader copy, minus its ### PGC2 statements, IS load_MOT_and_FORT_until_atom_recycle_pgcb minus the fresh branch's
     post-PGC records (docstring aside); the moved records are exactly those records without their two slack delays and
     sit between the MOT light-off and the MOT-dissipation wait.
  2. In both PGC blocks the arm-(a) slot follows the restore group directly, is the block's last statement and holds only
     the prescribed statements; nothing (RPC, append, print, break_realtime, other delay) lies between the PGC light-off
     and the FORT-off; the fresh branch (and the reused one) returns right after its PGC block.
  3. The kernel: no confirm loop, no RO1 gating, no DMA; one loader call per row; nothing but the prescribed lines between
     the first shot's return and the (b) release; slot (b) has slot (a)'s structure; the pre-loop part, the post-release
     path and the per-point tail are the PGCB kernel's (minus the DMA, plus the renamed / added records).
  4. first_shot_dark_pgc2 IS first_shot with exactly its two light-on edges replaced by off writes and the chopped branch
     removed.
  5. Every PGC2 / BT row dataset is created at the run's first point and appended exactly once per row; the per-point
     ones once per point; the run constants are set.
  6. The schedule (executed): 14 rows per arm (56 for ab, 84 for abc); per arm 10 release rows (each grid time once),
     3 zero-release controls (grid windows), 1 background cell; deterministic per seed (pinned digest).
  7. The host (executed with a stub kernel): refusals (which_node, design, scan variables, n_measurements, feedback, PGC
     flags, chopped readout, recooling, magnetometer, forbidden overrides, block index, calibration, factor bounds, the
     0.9 max_ampl rule, design constancy) and the init flag set only after a completed kernel call.

Import-safe: nothing is read at import time (the ARTIQ master's repository scan imports every .py file); numpy is
imported inside the tests that execute block code.
"""

import ast
import copy
import hashlib
import math
import os
import shutil
import tempfile
import unittest
import warnings
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"

E_AB = "science_PGC_RO1_2x2_experiment"
E_BC = "science_PGC_RO1_2x2_control_experiment"
HOST = "_pgc2_host"
SCHED = "_pgc2_schedule"
K2 = "_pgc2_kernel"
L2 = "load_MOT_and_FORT_until_atom_recycle_pgc2"
F2 = "first_shot_dark_pgc2"
K_PGCB = "_pgcb_science_kernel"
L_PGCB = "load_MOT_and_FORT_until_atom_recycle_pgcb"
FIRST = "first_shot"
FACTOR = "_pgcb_factor_for"
BLOCK_CONSTS = ("PGC2_CODE_VERSION", "PGC2_CALIBRATION_PATH", "PGC2_TEST_PAIR", "PGC2_TEST_X", "PGC2_DESIGNS",
                "PGC2_RELEASE_US", "PGC2_N_CONTROLS", "PGC2_N_BACKGROUND", "PGC2_BACKGROUND_US", "PGC2_ROWS_PER_CONDITION",
                "PGC2_BLOCK_ROWS", "PGC2_SEED_BASE", "PGC2_MAX_BLOCK_INDEX", "PGC2_ROW_DATASETS",
                "PGC2_POINT_DATASETS_KERNEL", "PGC2_POINT_DATASETS_HOST", "PGC2_FORBIDDEN_OVERRIDE_PREFIXES")
BLOCK_FUNCS = (E_AB, E_BC, SCHED, HOST, L2, F2, K2)

LIGHT_OFF = ["self.dds_cooling_DP.sw.off()", "self.ttl_repump_switch.on()"]
RESTORE = ["self.dds_AOM_A%d.set(frequency=self.AOM_A%d_freq, amplitude=self.stabilizer_AOM_A%d.amplitude)" % (k, k, k)
           for k in range(1, 5)]
A14_OFF = ["self.dds_AOM_A%d.sw.off()" % k for k in range(1, 5)]
SLOT_A = (["delay(10 * us)"] + A14_OFF + ["delay(10 * us)", "self._pgc2_t_release = now_mu()",
                                          "if not ctrl:\n    self.dds_FORT.sw.off()", "delay_mu(self._bt_release_mu)",
                                          "if not ctrl:\n    self.dds_FORT.sw.on()"])
MOVED = ["self.SPCM0_FORT_science = 0",
         "self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)",
         "self.append_to_dataset('Atom_loading_time', self.atom_loading_time)",
         "self.append_to_dataset('atom_loading_wall_clock', now_mu())",
         "self.n_atom_loaded_per_iteration += 1"]
ROW_HEAD = ["arm = self._pgc2_sched_arm[self.measurement]",
            "ctype = self._pgc2_sched_ctrl[self.measurement]",
            "self._bt_release_mu = self._pgc2_sched_window_mu[self.measurement]",
            "is_control = ctype == 1",
            "endpoint = self._pgc2_endpoint[arm]",
            "t_ro1_end = int64(-1)",
            "loads_before = self.n_atom_loaded_per_iteration",
            "gate = 0",
            "t_release = int64(0)",
            "release_mu = int64(0)",
            "f1 = self._pgc2_f1[arm]",
            "f2 = self._pgc2_f2[arm]",
            "f3 = self._pgc2_f3[arm]",
            "f4 = self._pgc2_f4[arm]",
            "rel_a = endpoint == 0"]
ARM_A = ["t_release = self._pgc2_t_release", "self.SPCM0_RO1 = -1", "self.SPCM1_RO1 = -1", "self.SPCM0_OtherNode_RO1 = -1",
         "self.SPCM1_OtherNode_RO1 = -1", "self.AllSPCMs_RO1 = -1"]
PRE_RO1 = ["delay(1 * ms)", "self.ttl_microwave_switch.on()", "delay(20 * us)", "self.dds_microwaves.sw.on()"]
RO1_TO_RELEASE = (["t_ro1_end = now_mu()", "delay(10 * us)"] + A14_OFF
                  + ["delay(10 * us)", "t_release = now_mu()", "if not is_control:\n    self.dds_FORT.sw.off()",
                     "delay_mu(self._bt_release_mu)", "if not is_control:\n    self.dds_FORT.sw.on()"])
POST_RELEASE_HEAD = ["gate = 1", "release_mu = self._bt_release_mu", "delay(20 * us)", "excitation_cycle = 1"]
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


def _find_if(stmts, test_src):
    hits = [s for s in stmts if isinstance(s, ast.If) and _src(s.test) == test_src]
    return hits


class _Strip(ast.NodeTransformer):
    """drops every statement (at any depth) whose first source line carries the marker"""

    def __init__(self, lines, marker):
        self.lines = lines
        self.marker = marker

    def generic_visit(self, node):
        super().generic_visit(node)
        for field in ("body", "orelse", "finalbody"):
            seq = getattr(node, field, None)
            if isinstance(seq, list) and seq and isinstance(seq[0], ast.stmt):
                setattr(node, field, [s for s in seq if self.marker not in self.lines[s.lineno - 1]])
        return node


class _Channel:
    def __init__(self, amplitude, max_ampl=1.0):
        self.amplitude = amplitude
        self.max_ampl = max_ampl


class _Core:
    ref_period = 1e-9


class _FakeExp:
    """the attributes _pgc2_host reads, at the protocol's values, and recording dataset calls"""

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
        self.dummy_variable = 0.0
        self.core = _Core()
        for b in ("A1", "A2", "A3", "A4"):
            setattr(self, "stabilizer_AOM_" + b, _Channel(0.2, 1.0))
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
    """stub for _pgc2_kernel: records the kernel inputs the host prepared; optionally raises"""

    def __init__(self, fail=None):
        self.calls = []
        self.fail = fail

    def __call__(self, exp):
        self.calls.append({"initialized": getattr(exp, "_pgc2_initialized", False),
                           "arm": list(exp._pgc2_sched_arm), "ctrl": list(exp._pgc2_sched_ctrl),
                           "window_mu": list(exp._pgc2_sched_window_mu), "bt_release_mu": exp._bt_release_mu,
                           "f": [list(exp._pgc2_f1), list(exp._pgc2_f2), list(exp._pgc2_f3), list(exp._pgc2_f4)],
                           "endpoint": list(exp._pgc2_endpoint), "t_release": exp._pgc2_t_release,
                           "t_pgc_off": exp._pgc2_t_pgc_off, "n_appends": len(exp.appends)})
        if self.fail is not None:
            raise self.fail


_CURVE_F = [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4]
_CURVE_R = [0.398724, 0.526231, 0.669209, 0.82725, 1.0, 1.187153, 1.388437, 1.603607, 1.832443]


def _cal_text(node="Node2", beams=None):
    import json
    beams = beams if beams is not None else {b: {"factor": list(_CURVE_F), "rel": list(_CURVE_R)} for b in ("A1", "A2", "A3", "A4")}
    return json.dumps({"node": node, "synthetic": True, "beams": beams}, indent=1)


class PgcRo1StructureTests(unittest.TestCase):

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
                if n.targets[0].id.startswith(("BT_", "PGCB_", "PGC2_")):
                    cls.const_order.append(n)

    # ------------------------------------------------------------------ helpers
    def _ns(self, cal_path=None, kernel=None):
        """the block's constants (and the BT / PGCB ones they build on), _pgcb_factor_for, the schedule and the host,
        executed from this file's source; PGC2_CALIBRATION_PATH and _pgc2_kernel replaced"""
        import numpy as np
        ns = {"np": np, "math": math}
        exec(compile(ast.Module(body=list(self.const_order), type_ignores=[]), "pgc2_consts", "exec"), ns)
        for name in (FACTOR, SCHED, HOST):
            exec(compile(ast.Module(body=[self.fn[name]], type_ignores=[]), "pgc2_" + name, "exec"), ns)
        if cal_path is not None:
            ns["PGC2_CALIBRATION_PATH"] = cal_path
        ns[K2] = kernel if kernel is not None else _Kernel()
        host = ns[HOST]

        def quiet_host(exp, design):              # the host's open(...).read() leaves the close to the GC (ResourceWarning)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", ResourceWarning)
                return host(exp, design)
        ns[HOST] = quiet_host
        return ns

    def _tmp_cal(self, text, newline="\r\n"):
        d = tempfile.mkdtemp(prefix="pgc2_test_")
        self.addCleanup(shutil.rmtree, d, True)
        path = os.path.join(d, "C0_test.json")
        with open(path, "w", encoding="utf-8", newline=newline) as f:
            f.write(text)
        return path

    def _loop(self):
        body = _body_wo_doc(self.fn[K2])
        loops = [s for s in body if isinstance(s, ast.While)]
        self.assertEqual(len(loops), 1)
        return body, body.index(loops[0]), loops[0]

    def _pgcb_loop(self):
        body = _body_wo_doc(self.fn[K_PGCB])
        loops = [s for s in body if isinstance(s, ast.While)]
        self.assertEqual(len(loops), 1)
        return body, body.index(loops[0]), loops[0]

    # ------------------------------------------------------------------ names
    def test_names_once_and_registry(self):
        names = []
        for n in self.tree.body:
            if isinstance(n, ast.FunctionDef):
                names.append(n.name)
            elif isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                names.append(n.targets[0].id)
        for name in BLOCK_CONSTS + BLOCK_FUNCS:
            self.assertEqual(names.count(name), 1, name)
        for name in (SCHED, HOST, L2, F2, K2):
            self.assertNotIn("experiment", name)
        for name in (E_AB, E_BC, SCHED, HOST):
            self.assertFalse(_is_kernel(self.fn[name]), name)
        for name in (L2, F2, K2):
            self.assertTrue(_is_kernel(self.fn[name]), name)
        self.assertEqual(_u(_body_wo_doc(self.fn[E_AB])), ["_pgc2_host(self, 'ab')"])
        self.assertEqual(_u(_body_wo_doc(self.fn[E_BC])), ["_pgc2_host(self, 'abc')"])
        self.assertEqual([a.arg for a in self.fn[L2].args.args], ["self", "f1", "f2", "f3", "f4", "rel_a", "ctrl"])
        self.assertEqual([a.arg for a in self.fn[K2].args.args], ["self"])
        self.assertEqual([a.arg for a in self.fn[F2].args.args], ["self"])

    def test_constants_match_the_protocol(self):
        ns = self._ns()
        self.assertEqual(ns["PGC2_RELEASE_US"], (3.0, 4.0, 6.0, 8.5, 11.0, 14.0, 18.0, 23.0, 32.5, 50.0))
        self.assertEqual((ns["PGC2_N_CONTROLS"], ns["PGC2_N_BACKGROUND"], ns["PGC2_BACKGROUND_US"]), (3, 1, 1000.0))
        self.assertEqual((ns["PGC2_ROWS_PER_CONDITION"], ns["PGC2_BLOCK_ROWS"]), (14, {"ab": 56, "abc": 84}))
        self.assertEqual(ns["PGC2_DESIGNS"], {"ab": ((0, 0), (1, 0), (0, 1), (1, 1)),
                                              "abc": ((0, 0), (1, 0), (0, 1), (1, 1), (0, 2), (1, 2))})
        self.assertEqual((ns["PGC2_TEST_PAIR"], ns["PGC2_TEST_X"]), (("A2", "A4"), 0.30))
        self.assertEqual(ns["PGC2_ROW_DATASETS"], ("pgc2_arm_of_row", "pgc2_ctrl_of_row", "pgc2_pgc_off_mu_of_row",
                                                   "pgc2_ro1_end_mu_of_row"))
        self.assertEqual(ns["PGC2_POINT_DATASETS_KERNEL"], tuple("pgc2_A%d_amplitude_of_point" % k for k in range(1, 5)))
        self.assertEqual(ns["PGC2_POINT_DATASETS_HOST"], ("pgc2_block_of_point", "pgc2_seed_of_point"))
        n = self.consts["PGC2_FORBIDDEN_OVERRIDE_PREFIXES"].value
        self.assertIsInstance(n, ast.BinOp)
        self.assertEqual(_src(n.left), "PGCB_FORBIDDEN_OVERRIDE_PREFIXES")
        full = set(ns["PGC2_FORBIDDEN_OVERRIDE_PREFIXES"])
        self.assertLessEqual(set(ns["PGCB_FORBIDDEN_OVERRIDE_PREFIXES"]), full)
        self.assertLessEqual(set(ns["BT_FORBIDDEN_OVERRIDE_PREFIXES"]), full)
        for key in ("t_recooling", "use_chopped", "monitor_magnetometer", "t_PGC", "do_PGC", "f_cooling", "p_cooling",
                    "t_SPCM", "single_atom_threshold", "t_MOT_dissipation", "AZ", "AX", "AY", "AOM_A",
                    "PGC_and_RO_with_on_chip_beams", "max_loading_rounds", "t_atom_check_time", "t_FORT_step",
                    "monitors_for_atom_loading", "set_point_FORT_", "best_852"):
            self.assertIn(key, full)

    # ------------------------------------------------------------------ 1. loader copy
    def test_loader_copy_is_the_pgcb_loader_minus_the_moved_records(self):
        copy_ = _Strip(self.lines, "### PGC2").visit(copy.deepcopy(self.fn[L2]))
        mine = _body_wo_doc(copy_)
        orig = _body_wo_doc(copy.deepcopy(self.fn[L_PGCB]))
        fresh = orig[-1]
        self.assertEqual(_src(fresh.test), "not atom_loaded")
        tail = fresh.body[-7:]
        self.assertEqual(_u(tail), [MOVED[0], MOVED[1], MOVED[2], "delay(1 * ms)", MOVED[3], MOVED[4], "delay(10 * ms)"])
        fresh.body = fresh.body[:-7]
        self.assertEqual(_dump(mine), _dump(orig))
        ### the moved records: exactly the deployed records without the two slack delays, in their order, and nothing
        ### else carries the ### PGC2 (moved) marker
        moved = [s for s in ast.walk(self.fn[L2]) if isinstance(s, ast.stmt) and "### PGC2 (moved" in self.lines[s.lineno - 1]]
        self.assertEqual(_u(moved), MOVED)

    def test_moved_records_sit_before_the_dissipation_wait(self):
        body = _body_wo_doc(self.fn[L2])
        fresh = body[-1]
        fb = _u(fresh.body)
        i = fb.index(MOVED[0])
        self.assertEqual(sorted(fb[i - 2:i]), sorted(LIGHT_OFF))
        self.assertEqual(fb[i - 3], "delay(0.4 * ms)")
        self.assertEqual(fb[i:i + 5], MOVED)
        self.assertEqual(fb[i + 5:i + 8], ["delay(1 * ms)", "delay(self.t_MOT_dissipation)",
                                           "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])"])
        for rec in MOVED:
            self.assertEqual(sum(1 for s in ast.walk(self.fn[L2]) if isinstance(s, ast.stmt) and _src(s) == rec), 1, rec)

    # ------------------------------------------------------------------ 2. slot (a)
    def test_slot_a_follows_the_restore_group_in_both_pgc_blocks(self):
        fn = self.fn[L2]
        blocks = [n for n in ast.walk(fn) if isinstance(n, ast.If) and _src(n.test) == "self.do_PGC_after_loading"]
        self.assertEqual(len(blocks), 2)
        for blk in blocks:
            body = _u(blk.body)
            i = body.index("delay(self.t_PGC_after_loading)")
            self.assertEqual(sorted(body[i + 1:i + 3]), sorted(LIGHT_OFF))
            self.assertEqual(body[i + 3:i + 9], ["self._pgc2_t_pgc_off = now_mu()"] + RESTORE + ["delay(5 * us)"])
            self.assertEqual(len(body), i + 10, "the slot must be the PGC block's last statement")
            slot = blk.body[i + 9]
            self.assertIsInstance(slot, ast.If)
            self.assertEqual(_src(slot.test), "rel_a")
            self.assertEqual(slot.orelse, [])
            self.assertEqual(_u(slot.body), SLOT_A)
            ### the light window itself is unchanged: cooling + repump on, the PGC time, off
            self.assertEqual(sorted(body[i - 2:i]), sorted(["self.dds_cooling_DP.sw.on()", "self.ttl_repump_switch.off()"]))
            self.assertEqual(sum(1 for u in body if u == "self._pgc2_t_pgc_off = now_mu()"), 1)

    def test_nothing_between_pgc_light_off_and_fort_off(self):
        fn = self.fn[L2]
        for blk in [n for n in ast.walk(fn) if isinstance(n, ast.If) and _src(n.test) == "self.do_PGC_after_loading"]:
            i = _u(blk.body).index("delay(self.t_PGC_after_loading)")
            window = blk.body[i + 3:i + 9] + blk.body[i + 9].body[:8]       # light-off .. FORT-off
            self.assertEqual(_src(window[-1]), "if not ctrl:\n    self.dds_FORT.sw.off()")
            for s in window:
                u = _src(s)
                self.assertFalse(any(k in u for k in RPC_LIKE), u)
                self.assertFalse(any(isinstance(c, (ast.Return, ast.Break, ast.Continue, ast.Raise, ast.While, ast.For))
                                     for c in ast.walk(s)), u)
            delays = [_src(s) for s in window if _src(s).startswith(("delay(", "delay_mu("))]
            self.assertEqual(delays, ["delay(5 * us)", "delay(10 * us)", "delay(10 * us)"])

    def test_both_branches_return_right_after_their_pgc_block(self):
        body = _body_wo_doc(self.fn[L2])
        self.assertIsInstance(body[-1], ast.If)
        self.assertEqual(_src(body[-1].test), "not atom_loaded")
        self.assertEqual(body[-1].orelse, [])
        last = body[-1].body[-1]
        self.assertIsInstance(last, ast.If)
        self.assertEqual(_src(last.test), "self.do_PGC_after_loading")
        self.assertEqual(last.orelse, [])
        ### reused branch: the PGC block ends the RO2-test body and only the fresh-load test follows the outer test
        outer = _find_if(body, "self.measurement > 0")
        self.assertEqual(len(outer), 1)
        self.assertEqual(body.index(outer[0]), len(body) - 2)
        ro2 = outer[0].body[0]
        self.assertEqual(_src(ro2.test), "self.AllSPCMs_RO2 / self.t_SPCM_second_shot > self.single_atom_threshold")
        self.assertEqual(_src(ro2.body[-1].test), "self.do_PGC_after_loading")

    def test_loader_switch_and_write_counts(self):
        def count(name, prefixes):
            return sum(1 for c in ast.walk(self.fn[name]) if isinstance(c, ast.Call) and _src(c.func).startswith(prefixes))
        sets = ("self.dds_AOM_A1.set", "self.dds_AOM_A2.set", "self.dds_AOM_A3.set", "self.dds_AOM_A4.set")
        self.assertEqual(count(L2, sets), 16)          # 2 blocks x (4 apply + 4 restore), as the PGCB copy
        self.assertEqual(count(L_PGCB, sets), 16)
        self.assertEqual(count(K2, sets), 0)
        self.assertEqual(count(F2, sets), 0)
        fort = ("self.dds_FORT.sw.off", "self.dds_FORT.sw.on")
        self.assertEqual(count(L2, fort), count(L_PGCB, fort) + 4)   # + (off, on) in each of the two slots
        self.assertEqual(count(L2, ("self.dds_FORT.set",)), count(L_PGCB, ("self.dds_FORT.set",)))
        self.assertEqual(count(L2, ("self.dds_cooling_DP.sw.on", "self.ttl_repump_switch.off")),
                         count(L_PGCB, ("self.dds_cooling_DP.sw.on", "self.ttl_repump_switch.off")))

    # ------------------------------------------------------------------ 3. kernel
    def test_kernel_has_no_confirm_loop_no_ro1_gating_no_dma(self):
        k = self.fn[K2]
        whiles = [n for n in ast.walk(k) if isinstance(n, ast.While)]
        self.assertEqual([_src(w.test) for w in whiles], ["self.measurement < self.n_measurements"])
        text = "\n".join(_u(_body_wo_doc(k)))
        for frag in ("core_dma", "record_CW", "playback", "get_handle", "advance_if_atom_in_first_shot", "max_loading_rounds",
                     "single_atom_threshold", "bt_rejected", "n_first_shot_confirm_tries", "_bt_ctrl_period",
                     "load_MOT_and_FORT_until_atom_recycle_pgcb", "load_MOT_and_FORT_until_atom_recycle(", "chopped_RO"):
            self.assertNotIn(frag, text)
        for c in ast.walk(k):                     # no DMA recording helper is called (record_CW_optical_pumping & co.)
            if isinstance(c, ast.Call) and isinstance(c.func, ast.Name):
                self.assertFalse(c.func.id.startswith("record_"), _src(c))
        ### AllSPCMs_RO1 / SPCM*_RO1 are only ever written in the kernel (the -1 sentinels), never read
        for n in ast.walk(k):
            if isinstance(n, ast.Attribute) and n.attr.endswith("_RO1"):
                self.assertIsInstance(n.ctx, ast.Store, _src(n))
        for n in ast.walk(k):
            if isinstance(n, (ast.If, ast.While, ast.IfExp)):
                self.assertNotIn("RO1", _src(n.test))
        calls = [c for c in ast.walk(k) if isinstance(c, ast.Call) and isinstance(c.func, ast.Name)]
        self.assertEqual([_src(c) for c in calls if c.func.id.startswith("load_")],
                         ["load_MOT_and_FORT_until_atom_recycle_pgc2(self, f1, f2, f3, f4, rel_a, is_control)"])
        self.assertEqual(sum(1 for c in calls if c.func.id == FIRST), 1)
        self.assertEqual(sum(1 for c in calls if c.func.id == F2), 1)

    def test_kernel_row_structure(self):
        body, i, loop = self._loop()
        lb = loop.body
        u = _u(lb)
        self.assertEqual(u[:15], ROW_HEAD)
        for s in lb[:15]:                         # CPU only: plain assignments, no call but int64()
            self.assertIsInstance(s, ast.Assign)
            for c in ast.walk(s):
                if isinstance(c, ast.Call):
                    self.assertEqual(_src(c.func), "int64")
        self.assertEqual(u[15:19], ["self.core.break_realtime()", "self.ttl_exc0_switch.on()", "delay(1 * ms)",
                                    "load_MOT_and_FORT_until_atom_recycle_pgc2(self, f1, f2, f3, f4, rel_a, is_control)"])
        branch = lb[19]
        self.assertIsInstance(branch, ast.If)
        self.assertEqual(_src(branch.test), "rel_a")
        self.assertEqual(_u(branch.body), ARM_A)
        orelse = branch.orelse
        self.assertEqual(_u(orelse[:4]), PRE_RO1)
        shot = orelse[4]
        self.assertIsInstance(shot, ast.If)
        self.assertEqual(_src(shot.test), "endpoint == 1")
        self.assertEqual(_u(shot.body), ["first_shot(self)"])
        self.assertEqual(_u(shot.orelse), ["first_shot_dark_pgc2(self)"])
        self.assertEqual(_u(orelse[5:]), RO1_TO_RELEASE, "nothing but the prescribed lines between RO1 and the release")
        self.assertEqual(u[20:24], POST_RELEASE_HEAD)

    def test_slot_b_has_the_structure_of_slot_a(self):
        _, _, loop = self._loop()
        slot_b = _u(loop.body[19].orelse[6:])
        slot_a = [s.replace("ctrl", "is_control").replace("self._pgc2_t_release = now_mu()", "t_release = now_mu()")
                  for s in SLOT_A]
        self.assertEqual(slot_b, slot_a)

    def test_kernel_pre_ro1_lines_and_light_off_group_are_the_pgcb_else_path(self):
        _, _, loop = self._pgcb_loop()
        adv = _find_if(loop.body, "self.advance_if_atom_in_first_shot")
        self.assertEqual(len(adv), 1)
        els = _u(adv[0].orelse)
        self.assertEqual(els[1:5], PRE_RO1)
        self.assertEqual(els[5], "first_shot(self)")
        lb = _u(loop.body)
        j = lb.index("if self.t_recooling_after_first_shot > 0:\n    recooling_after_first_shot(self)")
        ### the PGCB light-off group; its A5/A6 branch is dead because the host demands PGC_and_RO_with_on_chip_beams
        self.assertEqual(lb[j + 1:j + 8], ["delay(10 * us)"] + A14_OFF + [
            "if not self.PGC_and_RO_with_on_chip_beams:\n    self.dds_AOM_A5.sw.off()\n    self.dds_AOM_A6.sw.off()",
            "delay(10 * us)"])

    def test_kernel_post_release_path_is_the_pgcb_path(self):
        _, _, loop = self._loop()
        mine = _Strip(self.lines, "### PGC2").visit(copy.deepcopy(loop))
        _, _, ploop = self._pgcb_loop()
        theirs = _Strip(self.lines, "### PGCB").visit(copy.deepcopy(ploop))
        mu = _u(mine.body)
        tu = _u(theirs.body)
        i = mu.index("excitation_cycle = 1") + 1
        j = max(k for k, s in enumerate(tu) if s.startswith("if self.AllSPCMs_RO1 / self.t_SPCM_first_shot")) + 1
        self.assertEqual(_dump(mine.body[i:]), _dump(theirs.body[j:]))
        self.assertEqual(mu[i], "delay(5 * us)")
        ### the release block of the PGCB kernel ends with delay(20 us); excitation_cycle += 1 -- as POST_RELEASE_HEAD
        rel = theirs.body[j - 1]
        self.assertEqual(_u(rel.body[-2:]), ["delay(20 * us)", "excitation_cycle += 1"])

    def test_kernel_pre_loop_and_tail_are_the_pgcb_kernel_without_dma(self):
        body, i, _ = self._loop()
        pbody, pi, _ = self._pgcb_loop()
        pre = [s for s in pbody[:pi] if not any(f in _src(s) for f in ("record_CW_optical_pumping", "core_dma"))]
        self.assertEqual(len(pre), pi - 2)
        self.assertEqual(_dump(body[:i]), _dump(pre))
        tail = copy.deepcopy(pbody[pi + 1:])
        for n in ast.walk(ast.Module(body=tail, type_ignores=[])):
            if isinstance(n, ast.Constant) and isinstance(n.value, str) and n.value.startswith("pgcb_"):
                n.value = "pgc2_" + n.value[5:]
        self.assertEqual(_dump(body[i + 1:]), _dump(tail))

    def test_only_the_release_pair_switches_the_fort_in_the_loop(self):
        _, _, loop = self._loop()
        fort = [c for c in ast.walk(loop) if isinstance(c, ast.Call) and _src(c.func).startswith("self.dds_FORT")]
        self.assertEqual(sorted(_src(c) for c in fort), ["self.dds_FORT.sw.off()", "self.dds_FORT.sw.on()"])

    def test_nothing_assigns_to_the_stabilizer(self):
        for name in BLOCK_FUNCS:
            for n in ast.walk(self.fn[name]):
                if isinstance(n, (ast.Assign, ast.AugAssign, ast.AnnAssign)):
                    targets = n.targets if isinstance(n, ast.Assign) else [n.target]
                    for t in targets:
                        self.assertFalse(_src(t).startswith("self.stabilizer"), f"{name}: {_src(n)}")
                if isinstance(n, ast.Call) and _src(n.func).startswith("self.stabilizer") and \
                        _src(n.func).split(".")[-1] in ("run", "set_value", "feedback", "set_dds_to_defaults"):
                    self.fail(f"{name}: calls {_src(n.func)}")

    # ------------------------------------------------------------------ 4. dark first shot
    def test_dark_copy_is_first_shot_without_its_light_on_edges(self):
        orig = _body_wo_doc(copy.deepcopy(self.fn[FIRST]))
        chopped = _find_if(orig, "self.use_chopped_readout")
        self.assertEqual(len(chopped), 1)
        k = orig.index(chopped[0])
        expected = orig[:k] + list(chopped[0].orelse) + orig[k + 1:]
        u = _u(expected)
        self.assertEqual(u.count("self.ttl_repump_switch.off()"), 1)
        self.assertEqual(u.count("self.dds_cooling_DP.sw.on()"), 1)
        i_rp, i_dp = u.index("self.ttl_repump_switch.off()"), u.index("self.dds_cooling_DP.sw.on()")
        self.assertEqual((i_dp - i_rp, u[i_dp + 1]), (1, "delay(0.1 * ms)"))
        expected[i_rp] = _stmt("self.ttl_repump_switch.on()")
        expected[i_dp] = _stmt("self.dds_cooling_DP.sw.off()")
        self.assertEqual(_dump(_body_wo_doc(self.fn[F2])), _dump(expected))
        for n in ast.walk(self.fn[F2]):
            if isinstance(n, ast.Call):
                u = _src(n)
                self.assertNotIn(u, ("self.ttl_repump_switch.off()", "self.dds_cooling_DP.sw.on()"))
                self.assertFalse(u.startswith(("self.ttl_repump_switch.pulse", "self.dds_cooling_DP.sw.pulse",
                                               "self.ttl_repump_switch.set_o", "self.dds_cooling_DP.sw.set_o")), u)
        self.assertNotIn("use_chopped_readout", "\n".join(_u(_body_wo_doc(self.fn[F2]))))

    # ------------------------------------------------------------------ 5. datasets
    def _tuple(self, name):
        n = self.consts[name].value
        self.assertIsInstance(n, ast.Tuple, name)
        return [e.value for e in n.elts]

    def test_every_row_dataset_is_created_at_the_first_point_and_appended_once_per_row(self):
        created_names = ("BT_ROW_DATASETS", "BT_POINT_DATASETS_KERNEL", "PGC2_ROW_DATASETS", "PGC2_POINT_DATASETS_KERNEL",
                         "PGC2_POINT_DATASETS_HOST")
        host = self.fn[HOST]
        init = _find_if(host.body, "not getattr(self, '_pgc2_initialized', False)")
        self.assertEqual(len(init), 1)
        loops = [s for s in init[0].body if isinstance(s, ast.For) and "set_dataset(key, []" in _src(s)]
        self.assertEqual(len(loops), 1)
        self.assertEqual(_src(loops[0].iter), " + ".join(created_names))
        created = set()
        for name in created_names:
            created |= set(self._tuple(name))
        ### per row: inside the measurement loop, once each, under end_measurement's guard right after it
        _, _, loop = self._loop()
        lb = _u(loop.body)
        i_end = lb.index("end_measurement(self)")
        guard = loop.body[i_end + 1]
        self.assertEqual(_src(guard.test), "not self.in_health_check")
        rows = [_src(s.value.args[0]).strip("'") for s in guard.body
                if isinstance(s, ast.Expr) and _src(s.value.func) == "self.append_to_dataset"]
        self.assertEqual(sorted(rows), sorted(self._tuple("BT_ROW_DATASETS") + self._tuple("PGC2_ROW_DATASETS")))
        self.assertEqual(_src(guard.body[-1]), "self.core.break_realtime()")
        in_loop = [c.args[0].value for c in ast.walk(loop) if isinstance(c, ast.Call)
                   and _src(c.func) == "self.append_to_dataset" and isinstance(c.args[0], ast.Constant)]
        self.assertEqual(sorted(x for x in in_loop if x.startswith(("bt_", "pgc2_"))), sorted(rows))
        ### per point: after the loop (kernel) and after the kernel call (host), once each
        body, i, _ = self._loop()
        after = [c.args[0].value for s in body[i + 1:] for c in ast.walk(s) if isinstance(c, ast.Call)
                 and _src(c.func) == "self.append_to_dataset" and isinstance(c.args[0], ast.Constant)]
        point_k = [x for x in after if x.startswith(("bt_", "pgc2_"))]
        self.assertEqual(sorted(point_k), sorted(self._tuple("BT_POINT_DATASETS_KERNEL") + self._tuple("PGC2_POINT_DATASETS_KERNEL")))
        hb = _u(host.body)
        i_k = hb.index(K2 + "(self)")
        tail = [s for s in host.body[i_k + 1:] if isinstance(s, ast.For)]
        self.assertEqual(len(tail), 1)
        self.assertEqual([e.elts[0].value for e in tail[0].iter.elts], self._tuple("PGC2_POINT_DATASETS_HOST"))
        appended = set(rows) | set(point_k) | set(self._tuple("PGC2_POINT_DATASETS_HOST"))
        self.assertEqual(appended - created, set())
        self.assertEqual(created - appended, set())
        ### nothing else in the block appends a bt_ / pgc2_ name
        for name in (L2, F2, SCHED, E_AB, E_BC):
            for c in ast.walk(self.fn[name]):
                if isinstance(c, ast.Call) and _src(c.func).endswith("append_to_dataset") and c.args and \
                        isinstance(c.args[0], ast.Constant):
                    self.assertFalse(str(c.args[0].value).startswith(("bt_", "pgc2_")), (name, c.args[0].value))

    def test_run_constants_are_recorded(self):
        u = _src(self.fn[HOST])
        for key in ("pgc2_code_version", "pgc2_design", "pgc2_arms_balance_endpoint", "pgc2_arm_factors_A1_A2_A3_A4",
                    "pgc2_release_us", "pgc2_background_us", "pgc2_calibration_json", "pgc2_calibration_sha256",
                    "pgc2_endpoints", "pgc2_window", "pgc2_rows_rule"):
            self.assertIn("'%s'" % key, u)

    # ------------------------------------------------------------------ 6. schedule (executed)
    def test_schedule_blocks(self):
        ns = self._ns()
        sched = ns[SCHED]
        grid = list(ns["PGC2_RELEASE_US"])
        for design in ("ab", "abc"):
            n_arms = len(ns["PGC2_DESIGNS"][design])
            n_rows = ns["PGC2_BLOCK_ROWS"][design]
            self.assertEqual(n_rows, 14 * n_arms)
            for block in list(range(0, 40)) + [99999]:
                arm, ctrl, win, seed = sched(block, design)
                self.assertEqual(seed, 20261205 + block)
                self.assertEqual((len(arm), len(ctrl), len(win)), (n_rows, n_rows, n_rows))
                self.assertEqual(sorted(set(arm)), list(range(n_arms)))
                for a in range(n_arms):
                    rows = [(c, w) for aa, c, w in zip(arm, ctrl, win) if aa == a]
                    self.assertEqual(len(rows), 14)
                    self.assertEqual(sorted(w for c, w in rows if c == 0), sorted(grid))
                    ctl = [w for c, w in rows if c == 1]
                    self.assertEqual(len(ctl), 3)
                    self.assertEqual(len(set(ctl)), 3)
                    self.assertTrue(all(w in grid for w in ctl))
                    self.assertEqual([w for c, w in rows if c == 2], [1000.0])
                self.assertEqual(sched(block, design), (arm, ctrl, win, seed))       # deterministic per seed
                self.assertNotEqual(arm, sorted(arm))                              # shuffled
            ### over 10 consecutive blocks every arm's controls take every grid window 3 times
            for a in range(n_arms):
                ctl = [w for b in range(10, 20) for aa, c, w in zip(*sched(b, design)[:3]) if aa == a and c == 1]
                self.assertEqual(sorted(ctl), sorted(grid * 3))
        self.assertNotEqual(sched(5, "ab")[0], sched(6, "ab")[0])
        self.assertNotEqual(sched(5, "abc")[0], sched(6, "abc")[0])
        self.assertEqual(sched(3.0, "ab"), sched(3, "ab"))

    def test_schedule_is_reproducible_from_the_seed(self):
        """The seeded orders of blocks 0..499 (designs ab and abc), pinned: identical under numpy 1.26 (artiq7) and 2.0
        (C:/Python39) on 12-05 (legacy RandomState stream). A change here changes every run's row order."""
        import json
        ns = self._ns()
        rows = {d: [ns[SCHED](b, d) for b in range(500)] for d in ("ab", "abc")}
        text = json.dumps({d: [[list(map(int, a)), list(map(int, c)), list(map(float, w)), int(s)] for a, c, w, s in v]
                           for d, v in rows.items()}, sort_keys=True)
        self.assertEqual(hashlib.sha256(text.encode()).hexdigest()[:16], "035d00262353a708")
        self.assertEqual(rows["ab"][0][0][:14], [3, 1, 1, 3, 0, 3, 0, 1, 2, 0, 1, 0, 1, 2])

    # ------------------------------------------------------------------ 7. host (executed with a stub kernel)
    def _run(self, exp, design="ab", cal_text=None, kernel=None, newline="\r\n"):
        path = self._tmp_cal(cal_text if cal_text is not None else _cal_text(), newline)
        k = kernel if kernel is not None else _Kernel()
        ns = self._ns(path, k)
        ns[HOST](exp, design)
        return ns, k

    def _refused(self, exp, design="ab", cal_text=None, msg=None):
        k = _Kernel()
        path = self._tmp_cal(cal_text if cal_text is not None else _cal_text())
        ns = self._ns(path, k)
        with self.assertRaises(ValueError, msg=msg):
            ns[HOST](exp, design)
        self.assertEqual(k.calls, [], msg)
        self.assertFalse(getattr(exp, "_pgc2_initialized", False), msg)
        self.assertFalse(any(key.startswith("pgc2_") and key.endswith("_of_point") for key, _ in exp.appends), msg)

    def test_host_happy_path_both_designs(self):
        import numpy as np
        f_a2 = float(np.interp(1.30, _CURVE_R, _CURVE_F))
        f_a4 = float(np.interp(0.70, _CURVE_R, _CURVE_F))
        for design, endpoints, n_rows in (("ab", [0, 0, 1, 1], 56), ("abc", [0, 0, 1, 1, 2, 2], 84)):
            n_arms = len(endpoints)
            exp = _FakeExp(dummy_variable=7.0, n_measurements=n_rows)
            text = _cal_text()
            ns, k = self._run(exp, design, text)
            self.assertEqual(len(k.calls), 1)
            call = k.calls[0]
            self.assertFalse(call["initialized"])
            self.assertEqual(call["n_appends"], 0)
            arm, ctrl, win, seed = ns[SCHED](7, design)
            self.assertEqual(len(arm), n_rows)
            self.assertEqual((call["arm"], call["ctrl"]), (arm, ctrl))
            self.assertEqual([int(v) for v in call["window_mu"]], [int(round(w * 1000)) for w in win])
            self.assertTrue(all(isinstance(v, np.int64) for v in call["window_mu"]))
            self.assertEqual(int(call["bt_release_mu"]), int(round(win[0] * 1000)))
            self.assertEqual(call["endpoint"], endpoints)
            self.assertEqual(call["f"][0], [1.0] * n_arms)
            self.assertEqual(call["f"][2], [1.0] * n_arms)
            for got, f in ((call["f"][1], f_a2), (call["f"][3], f_a4)):     # balance = arm % 2 in both designs
                for a in range(n_arms):
                    if a % 2 == 0:
                        self.assertEqual(got[a], 1.0)
                    else:
                        self.assertAlmostEqual(got[a], f, places=12)
            self.assertTrue(exp._pgc2_initialized)
            self.assertEqual(exp.appends, [("pgc2_block_of_point", 7), ("pgc2_seed_of_point", 20261212)])
            ds = exp.datasets
            for key in (ns["BT_ROW_DATASETS"] + ns["BT_POINT_DATASETS_KERNEL"] + ns["PGC2_ROW_DATASETS"]
                        + ns["PGC2_POINT_DATASETS_KERNEL"]):
                self.assertEqual(ds[key], [], key)
            self.assertTrue(all(not b and not p and a for _, b, p, a in exp.set_calls))
            self.assertEqual(ds["pgc2_code_version"], ns["PGC2_CODE_VERSION"])
            self.assertEqual(ds["pgc2_design"], design)
            self.assertEqual(ds["pgc2_arms_balance_endpoint"], [list(a) for a in ns["PGC2_DESIGNS"][design]])
            self.assertEqual(ds["pgc2_arm_factors_A1_A2_A3_A4"], [[call["f"][j][a] for j in range(4)] for a in range(n_arms)])
            for frag in ("bt_release_mu_of_row is the row's window for every row", "pgc2_ctrl_of_row", "bt_fit"):
                self.assertIn(frag, ds["pgc2_rows_rule"])
            self.assertEqual(ds["pgc2_release_us"], list(ns["PGC2_RELEASE_US"]))
            self.assertEqual(ds["pgc2_background_us"], 1000.0)
            self.assertEqual(ds["pgc2_calibration_json"], text)                 # read with universal newlines
            self.assertEqual(ds["pgc2_calibration_sha256"], hashlib.sha256(text.encode("utf-8")).hexdigest())
            for key in ("pgc2_endpoints", "pgc2_window", "pgc2_rows_rule"):
                self.assertTrue(isinstance(ds[key], str) and len(ds[key]) > 40, key)

    def test_host_second_point_reuses_the_run_lists(self):
        exp = _FakeExp(dummy_variable=0.0)
        k = _Kernel()
        path = self._tmp_cal(_cal_text())
        ns = self._ns(path, k)
        ns[HOST](exp, "ab")
        n_set = len(exp.set_calls)
        lists = {key: exp.datasets[key] for key in ns["PGC2_ROW_DATASETS"]}
        exp.dummy_variable = 1.0
        ns[HOST](exp, "ab")
        self.assertEqual(len(exp.set_calls), n_set)            # nothing re-created at later points
        self.assertTrue(all(exp.datasets[key] is v for key, v in lists.items()))
        self.assertEqual(exp.datasets["pgc2_block_of_point"], [0, 1])
        self.assertEqual(exp.datasets["pgc2_seed_of_point"], [20261205, 20261206])
        self.assertEqual(len(k.calls), 2)
        self.assertNotEqual(k.calls[0]["arm"], k.calls[1]["arm"])
        self.assertEqual(k.calls[1]["arm"], ns[SCHED](1, "ab")[0])

    def test_init_flag_only_after_a_completed_kernel_call(self):
        hb = _u(self.fn[HOST].body)
        i_kernel = hb.index(K2 + "(self)")
        self.assertEqual(hb[i_kernel + 1], "self._pgc2_initialized = True")
        inner = [_src(n) for n in ast.walk(self.fn[HOST]) if isinstance(n, ast.Assign)]
        self.assertEqual(inner.count("self._pgc2_initialized = True"), 1)
        i_check = next(i for i, u in enumerate(hb) if "max_ampl" in u)
        self.assertLess(i_check, i_kernel)
        ### executed: a failed first attempt (the GVS retries an underflow) re-creates the run lists
        exp = _FakeExp()
        path = self._tmp_cal(_cal_text())
        bad = _Kernel(fail=RuntimeError("emulated RTIOUnderflow"))
        ns = self._ns(path, bad)
        with self.assertRaises(RuntimeError):
            ns[HOST](exp, "ab")
        self.assertFalse(getattr(exp, "_pgc2_initialized", False))
        self.assertEqual(exp.appends, [])
        first = list(exp.set_calls)
        exp.datasets["pgc2_arm_of_row"].append(3)                    # a row the failed attempt appended
        ok = _Kernel()
        ns[K2] = ok
        ns[HOST](exp, "ab")
        self.assertEqual(exp.set_calls[len(first):], first)           # the same lists created again
        self.assertEqual(exp.datasets["pgc2_arm_of_row"], [])
        self.assertTrue(exp._pgc2_initialized)
        self.assertEqual(len(ok.calls), 1)

    def test_host_refusals(self):
        cases = [
            dict(which_node="alice"), dict(which_node="Node2"), dict(which_node=None),
            dict(scan_variable1="t_FORT_drop"), dict(scan_variable1="t_PGC_after_loading"), dict(scan_variable2="t_FORT_drop"),
            dict(n_measurements=55), dict(n_measurements=112), dict(enable_laser_feedback=False),
            dict(do_PGC_after_loading=False), dict(PGC_and_RO_with_on_chip_beams=False), dict(use_chopped_readout=True),
            dict(t_recooling_after_first_shot=1e-6), dict(monitor_magnetometer_in_end_measurement=True),
            dict(dummy_variable=0.5), dict(dummy_variable=-1.0), dict(dummy_variable=100000.0),
            dict(dummy_variable=float("nan")), dict(dummy_variable=float("inf")),
        ]
        for kw in cases:
            self._refused(_FakeExp(**kw), msg=str(kw))
        self._refused(_FakeExp(), design="xx", msg="design")
        self._refused(_FakeExp(), design="ba", msg="design")
        self._refused(_FakeExp(), design="bc", msg="design bc (replaced by abc in amendment C1)")
        self._refused(_FakeExp(n_measurements=84), design="ab", msg="ab needs 56")
        self._refused(_FakeExp(n_measurements=56), design="abc", msg="abc needs 84")
        for ok in (dict(scan_variable1=None), dict(dummy_variable=99999.0), dict(dummy_variable=3)):
            self._run(_FakeExp(**ok))
        self._run(_FakeExp(n_measurements=84), design="abc")

    def test_host_refuses_forbidden_overrides(self):
        for key in ("t_PGC_after_loading_Node2", "do_PGC_after_loading", "AOM_A2_freq_Node2", "p_AOM_A2_PGC_Node2",
                    "set_point_PD2_AOM_A2_Node2", "f_cooling_DP_PGC_Node2", "p_cooling_DP_RO_Node2", "AY_volts_PGC_Node2",
                    "AZ_bottom_volts_MOT_Node2", "AX_volts_MOT_Node2", "AY_volts_OP_Node2", "t_SPCM_first_shot",
                    "t_SPCM_second_shot", "single_atom_threshold", "single_atom_threshold_for_loading",
                    "t_recooling_after_first_shot_Node2", "use_chopped_readout", "monitor_magnetometer_in_end_measurement",
                    "t_MOT_dissipation", "t_atom_check_time", "max_loading_rounds", "t_FORT_step", "monitors_for_atom_loading",
                    "PGC_and_RO_with_on_chip_beams", "f_FORT_Node2", "set_point_FORT_APD_science_Node2", "p_FORT_holding_Node2",
                    "best_852HWP_Node2", "target_852QWP_Node2", "move_852HWP_by_Node2"):
            self._refused(_FakeExp(authoritative_overrides={key: 1.0}), msg=key)
        self._run(_FakeExp(authoritative_overrides={}))
        self._run(_FakeExp(authoritative_overrides=None))

    def test_host_refuses_bad_calibrations_and_factors(self):
        import json
        beams = {b: {"factor": list(_CURVE_F), "rel": list(_CURVE_R)} for b in ("A1", "A2", "A3", "A4")}
        self._refused(_FakeExp(), cal_text=_cal_text(node="Node1"), msg="node")
        no_a3 = {k: v for k, v in beams.items() if k != "A3"}
        self._refused(_FakeExp(), cal_text=_cal_text(beams=no_a3), msg="missing beam")
        steep = json.loads(json.dumps(beams))       # A2 needs factor 1.75 for 1.3 x power: above PGCB_FACTOR_MAX 1.6
        steep["A2"] = {"factor": [0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8], "rel": [0.6, 0.8, 1.0, 1.08, 1.16, 1.24, 1.32]}
        self._refused(_FakeExp(), cal_text=_cal_text(beams=steep), msg="factor > 1.6")
        short = json.loads(json.dumps(beams))       # A4 curve does not reach 0.7 x power
        short["A4"] = {"factor": [0.9, 1.0, 1.1, 1.2], "rel": [0.8, 1.0, 1.2, 1.4]}
        self._refused(_FakeExp(), cal_text=_cal_text(beams=short), msg="out of range")
        flat = json.loads(json.dumps(beams))        # non-monotonic curve
        flat["A2"] = {"factor": [0.6, 0.8, 1.0, 1.2], "rel": [0.4, 0.7, 0.6, 1.3]}
        self._refused(_FakeExp(), cal_text=_cal_text(beams=flat), msg="non-monotonic")

    def test_host_refuses_above_0p9_max_ampl_never_clamps(self):
        import numpy as np
        f_a2 = float(np.interp(1.30, _CURVE_R, _CURVE_F))
        for beam, amp, refused in (("A2", 0.9 / f_a2 + 1e-4, True), ("A2", 0.9 / f_a2 - 1e-4, False),
                                   ("A4", 0.9 + 1e-4, True), ("A4", 0.9 - 1e-4, False),
                                   ("A1", 0.9 + 1e-4, True), ("A3", 0.9 + 1e-4, True)):
            exp = _FakeExp(**{"stabilizer_AOM_" + beam: _Channel(amp, 1.0)})
            k = _Kernel()
            path = self._tmp_cal(_cal_text())
            ns = self._ns(path, k)
            if refused:
                with self.assertRaises(ValueError, msg=(beam, amp)):
                    ns[HOST](exp, "ab")
                self.assertEqual(k.calls, [])
                self.assertEqual(exp.appends, [])
                self.assertEqual(getattr(exp, "stabilizer_AOM_" + beam).amplitude, amp)     # refused, never clamped
            else:
                ns[HOST](exp, "ab")
                self.assertEqual(len(k.calls), 1)

    def test_host_design_must_stay_constant(self):
        exp = _FakeExp()
        k = _Kernel()
        path = self._tmp_cal(_cal_text())
        ns = self._ns(path, k)
        ns[HOST](exp, "ab")
        exp.dummy_variable = 1.0
        exp.n_measurements = 84                   # the abc block size, so the design check itself refuses
        with self.assertRaises(ValueError) as cm:
            ns[HOST](exp, "abc")
        self.assertIn("design must stay constant", str(cm.exception))
        self.assertEqual(len(k.calls), 1)
        self.assertEqual(exp.datasets["pgc2_block_of_point"], [0])

    def test_host_checks_present(self):
        u = _src(self.fn[HOST])
        for frag in ("which_node", "'bob'", "dummy_variable", "scan_variable1", "scan_variable2", "PGC2_BLOCK_ROWS",
                     "enable_laser_feedback", "do_PGC_after_loading", "PGC_and_RO_with_on_chip_beams", "use_chopped_readout",
                     "t_recooling_after_first_shot", "monitor_magnetometer_in_end_measurement",
                     "PGC2_FORBIDDEN_OVERRIDE_PREFIXES", "PGC2_CALIBRATION_PATH", "PGCB_FACTOR_MIN", "PGCB_FACTOR_MAX",
                     "max_ampl", "_pgc2_design", "repump"):
            self.assertIn(frag, u)


if __name__ == "__main__":
    unittest.main()
