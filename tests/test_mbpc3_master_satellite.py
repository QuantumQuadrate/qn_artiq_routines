"""Structural guards on tests/MOTBeamPowerCheck_3_master_satellite.py (MBPC3, 2026-12-06; Node2 cooling optimization
calibration tool, SPEC S:/n2opt/impl/spec/SPEC.md section 3). The guards below compile cleanly when broken:
  1. MOTBeamPowerCheck_2_master_satellite.py stays byte-identical (the pgc2 driver's hash guard).
  2. MBPC3 is import-safe: module level holds only imports, the repository path setup, constants, pure functions and the
     class (the ARTIQ master's repository scan imports every .py file).
  3. The class, its bases and its two arguments (selected_node Node1 / Node2, default Node2; plan_path, default the
     calibration plan path).
  4. The plan refusals of SPEC 3.2 (executed: the pure functions are exec'd from the file's AST): unknown schema / mode /
     beam / node, amplitude above 0.9 x max_ampl, dp_ampl above ampl_cooling_DP_MOT, dp_f outside [110, 150] MHz, T_s
     outside [0.2, 5] ms, offsets outside the window (and the 50 us end margin, 12 us spacing), > 8000 static or > 600 pulse
     cells, malformed cells; the factor resolution against the live amplitudes.
  5. The kernels: the start state and the end state are MBPC2's statements; every cell starts with break_realtime and is
     guarded by except RTIOUnderflow -> recover() (initialize_hardware); a static cell copies the stabilizer's measurement
     array right after measure() and appends once; a pulse cell samples only inside its two offset loops, places the
     light-off at the light-on + T, writes the 7-word restore group and the RO1-like pulse at the PGC3 gap, and makes no RPC
     or break_realtime; no persist=True, no feedback, no stored value written; the SPEC 3.4 datasets are written, MBPC2's
     are not.
Import-safe: nothing is read at import time.
"""

import ast
import hashlib
import json
import math
import unittest
from pathlib import Path

_REPO = Path(__file__).absolute().parent.parent
_MBPC3 = _REPO / "tests" / "MOTBeamPowerCheck_3_master_satellite.py"
_MBPC2 = _REPO / "tests" / "MOTBeamPowerCheck_2_master_satellite.py"
MBPC2_SHA256 = "8a2fc4a51240d5d2de12a34ede130facd6874cc1f3b5519f8e1cd0152b9bd23e"
CLASS = "MOTBeamPowerCheck_3_master_satellite"
A_MOT = 0.19952623149688797
MAX_AMPL = [0.1] + [0.17782794100389226] * 5
LIVE = [0.04363, 0.07691, 0.06528, 0.08930, 0.02484, 0.02619]
SPEC_DATASETS = ("mbpc3_plan_json", "mbpc3_plan_sha256", "mbpc3_mode", "mbpc3_cells", "mbpc3_live_amp", "mbpc3_live_dB",
                 "mbpc3_max_ampl", "mbpc3_ref_dp", "mbpc3_channel_map", "mbpc3_meas", "mbpc3_pulse", "mbpc3_t_start",
                 "mbpc3_t_end")


def _src(node):
    return ast.unparse(node)


def _u(stmts):
    return [_src(s) for s in stmts]


def _body(fn):
    b = list(fn.body)
    if b and isinstance(b[0], ast.Expr) and isinstance(getattr(b[0], "value", None), ast.Constant):
        b = b[1:]
    return b


class _Files:
    _cache = {}

    @classmethod
    def tree(cls, path):
        if path not in cls._cache:
            text = Path(path).read_text(encoding="utf-8")
            cls._cache[path] = (text, ast.parse(text))
        return cls._cache[path]

    @classmethod
    def klass(cls, path, name):
        return next(n for n in cls.tree(path)[1].body if isinstance(n, ast.ClassDef) and n.name == name)

    @classmethod
    def method(cls, path, klass, name):
        return next(n for n in cls.klass(path, klass).body if isinstance(n, ast.FunctionDef) and n.name == name)


def _pure():
    """The file's MBPC3_* constants and _mbpc3_* functions, exec'd from their AST source (json, math, hashlib only)."""
    text, tree = _Files.tree(_MBPC3)
    ns = {"json": json, "math": math, "hashlib": hashlib}
    for node in tree.body:
        name = None
        if isinstance(node, ast.FunctionDef):
            name = node.name
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
        if name and (name.startswith("MBPC3_") or name.startswith("_mbpc3_")):
            exec(compile(ast.Module(body=[node], type_ignores=[]), str(_MBPC3), "exec"), ns)
    return ns


def _sc(**kw):
    c = {"kind": "beam", "beam": "A2", "amp": None, "factor": 1.0, "dp_f_hz": 130e6, "dp_ampl": 0.8 * A_MOT, "dp_on": True,
         "repump": False, "tag": "t"}
    c.update(kw)
    return c


def _pc(**kw):
    c = {"kind": "beam", "beam": "A5", "history": "reused", "dp_f_hz": 130e6, "dp_ampl": 0.8 * A_MOT, "amp": None,
         "factor": 1.0, "z_style": "pgc3", "T_s": 1e-3, "pulse_offsets_us": [0.0, 20.0, 40.0, 900.0],
         "ro_offsets_us": [0.0, 100.0], "tag": "p"}
    c.update(kw)
    return c


def _plan(cells, **kw):
    p = {"schema": "mbpc3_plan_v1", "node": "Node2", "tag": "T", "seed": 1, "mode": "static", "dp_settle_ms": 1.0,
         "cells": cells}
    p.update(kw)
    return json.dumps(p)


REF = {"node": "Node2", "a_dp_mot": A_MOT, "max_ampl": MAX_AMPL}


class TestFilesAndImportSafety(unittest.TestCase):
    def test_mbpc2_byte_identical(self):
        self.assertEqual(hashlib.sha256(_MBPC2.read_bytes()).hexdigest(), MBPC2_SHA256)

    def test_import_safe_module_level(self):
        text, tree = _Files.tree(_MBPC3)
        for node in tree.body:
            if isinstance(node, (ast.Import, ast.ImportFrom, ast.FunctionDef, ast.ClassDef)):
                continue
            if isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant):
                continue
            if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call):
                self.assertTrue(_src(node).startswith("sys.path.append("), _src(node))
                continue
            if isinstance(node, ast.Assign):
                s = _src(node)
                self.assertNotIn("open(", s)
                self.assertNotIn("get_dataset", s)
                continue
            self.fail("unexpected module-level statement: %s" % _src(node)[:120])
        self.assertIn('sys.path.append(cwd + "\\\\repository\\\\qn_artiq_routines")', text)
        self.assertNotIn("\t", text)

    def test_class_arguments(self):
        k = _Files.klass(_MBPC3, CLASS)
        self.assertEqual([_src(b) for b in k.bases], ["_DatasetRedirectMixin", "EnvExperiment"])
        build = _u(_body(_Files.method(_MBPC3, CLASS, "build")))
        joined = "\n".join(build)
        self.assertIn("EnumerationValue(self.VALID_NODES, default='Node2')", joined)
        self.assertIn("StringValue(MBPC3_DEFAULT_PLAN_PATH)", joined)
        ns = _pure()
        self.assertEqual(ns["MBPC3_DEFAULT_PLAN_PATH"],
                         "C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/calibration/MBPC3_PLAN.json")
        names = [n.name for n in k.body if isinstance(n, ast.FunctionDef)]
        for m in ("build", "prepare", "run", "measure_cells", "start_state", "recover", "static_cell", "pulse_cell",
                  "pulse_record", "analyze"):
            self.assertIn(m, names)


class TestPlanRefusals(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ns = _pure()
        cls.parse = staticmethod(cls.ns["_mbpc3_parse_plan"])
        cls.resolve = staticmethod(cls.ns["_mbpc3_resolve"])

    def refused(self, text, frag):
        with self.assertRaises(ValueError) as cm:
            self.parse(text, REF)
        self.assertIn(frag, str(cm.exception))

    def test_constants(self):
        ns = self.ns
        self.assertEqual(ns["MBPC3_SCHEMA"], "mbpc3_plan_v1")
        self.assertEqual((ns["MBPC3_MAX_STATIC_CELLS"], ns["MBPC3_MAX_PULSE_CELLS"]), (8000, 600))
        self.assertEqual(ns["MBPC3_CAP_FRACTION"], 0.9)
        self.assertEqual((ns["MBPC3_DP_F_MIN_HZ"], ns["MBPC3_DP_F_MAX_HZ"]), (110.0e6, 150.0e6))
        self.assertEqual((ns["MBPC3_T_MIN_S"], ns["MBPC3_T_MAX_S"]), (0.2e-3, 5.0e-3))
        self.assertEqual(ns["MBPC3_RO_S"], 10.3e-3)
        self.assertEqual(ns["MBPC3_RO_GAP_MU"], 1036304)
        self.assertEqual(ns["MBPC3_END_MARGIN_US"], 50.0)

    def test_valid_plans_and_defaults(self):
        p = self.parse(_plan([_sc(), _sc(kind="dark", factor=None), _sc(beam="A5", amp=0.01, factor=None)]), REF)
        self.assertEqual((p["mode"], p["n_static"], p["n_pulse"], p["dp_warmup_ms"]), ("static", 3, 0, 1.0))
        p = self.parse(_plan([_pc(), _sc()], mode="pulse"), REF)
        self.assertEqual((p["n_static"], p["n_pulse"]), (1, 1))
        self.assertTrue(p["cells"][0]["pulse"] and not p["cells"][1]["pulse"])

    def test_refusals(self):
        self.refused(_plan([_sc()], schema="mbpc3_plan_v0"), "unknown schema")
        self.refused(_plan([_sc()], mode="dynamic"), "unknown mode")
        self.refused(_plan([_sc()], node="Node1"), "selected_node")
        self.refused(_plan([_sc(beam="A7")]), "unknown beam")
        self.refused(_plan([_sc(kind="glow")]), "kind")
        self.refused(_plan([_sc(beam="A4", amp=0.161, factor=None)]), "0.9 x max_ampl")
        self.refused(_plan([_sc(beam="A1", amp=0.0901, factor=None)]), "0.9 x max_ampl")
        self.refused(_plan([_sc(dp_ampl=A_MOT * 1.001)]), "dp_ampl")
        self.refused(_plan([_sc(dp_f_hz=109.9e6)]), "dp_f_hz")
        self.refused(_plan([_sc(dp_f_hz=150.1e6)]), "dp_f_hz")
        self.refused(_plan([_sc(amp=0.05)]), "exactly one of amp / factor")
        self.refused(_plan([_sc(factor=None)]), "exactly one of amp / factor")
        self.refused(_plan([_sc(dp_on="yes")]), "dp_on")
        self.refused(_plan([_pc(T_s=0.19e-3, pulse_offsets_us=[0.0])], mode="pulse"), "T_s")
        self.refused(_plan([_pc(T_s=5.1e-3)], mode="pulse"), "T_s")
        self.refused(_plan([_pc(pulse_offsets_us=[0.0, 960.0])], mode="pulse"), "end margin")      # > T - 50 us
        self.refused(_plan([_pc(pulse_offsets_us=[-1.0, 20.0])], mode="pulse"), "outside")
        self.refused(_plan([_pc(ro_offsets_us=[0.0, 10260.0])], mode="pulse"), "outside")
        self.refused(_plan([_pc(pulse_offsets_us=[0.0, 10.0])], mode="pulse"), "steps")
        self.refused(_plan([_pc(history="warm")], mode="pulse"), "history")
        self.refused(_plan([_pc(z_style="pgc2")], mode="pulse"), "z_style")
        self.refused(_plan([_pc()], mode="static"), "static plan holds")
        self.refused(_plan([_sc()], mode="pulse"), "at least one pulse cell")
        self.refused(_plan([_sc()] * 8001), "static cells > 8000")
        self.refused(_plan([_pc()] * 601, mode="pulse"), "pulse cells > 600")
        self.refused(_plan([]), "non-empty")
        with self.assertRaises(ValueError):
            self.parse("{not json", REF)

    def test_resolution(self):
        p = self.parse(_plan([_sc(beam="A2", factor=1.5), _sc(beam="A5", amp=0.03, factor=None),
                              _sc(beam="A1", kind="dark", factor=None)]), REF)
        cells = self.resolve(p, LIVE, MAX_AMPL)
        self.assertEqual([c["index"] for c in cells], [0, 1, 2])
        self.assertAlmostEqual(cells[0]["amp"], 1.5 * LIVE[1], 15)
        self.assertEqual(cells[1]["amp"], 0.03)
        self.assertEqual(cells[2]["amp"], LIVE[0])
        p = self.parse(_plan([_sc(beam="A4", factor=1.9)]), REF)
        with self.assertRaises(ValueError):
            self.resolve(p, LIVE, MAX_AMPL)                     # 1.9 x 0.0893 > 0.16: refused, never clamped
        with self.assertRaises(ValueError):
            self.resolve(self.parse(_plan([_sc()]), REF), [0.0] + LIVE[1:], MAX_AMPL)

    def test_resolution_cap_boundary(self):
        """SPEC 3.2: a resolved amplitude above 0.9 x max_ampl is refused, at the boundary (fix_r2; verify_tests_r2 mutant
        K1, a cap 5 % looser, passed test_resolution's single case 6 % above the cap): 1e-6 above refused, 1e-6 below
        accepted, for an in-plane beam (A4), A1 (max_ampl 0.1) and a z beam (A5)."""
        for beam, b in (("A4", 3), ("A1", 0), ("A5", 4)):
            cap = 0.9 * MAX_AMPL[b]
            over = cap / LIVE[b] * (1.0 + 1e-6)
            under = cap / LIVE[b] * (1.0 - 1e-6)
            with self.assertRaises(ValueError, msg=beam):
                self.resolve(self.parse(_plan([_sc(beam=beam, factor=over)]), REF), LIVE, MAX_AMPL)
            cells = self.resolve(self.parse(_plan([_sc(beam=beam, factor=under)]), REF), LIVE, MAX_AMPL)
            self.assertLessEqual(cells[0]["amp"], cap, beam)


class TestKernels(unittest.TestCase):
    def m3(self, name):
        return _Files.method(_MBPC3, CLASS, name)

    def m2(self, name):
        return _Files.method(_MBPC2, "MOTBeamPowerCheck_2_master_satellite", name)

    def test_start_and_end_state_are_mbpc2s(self):
        scan = _u(_body(self.m2("measure_scan")))
        start = _u(_body(self.m3("start_state")))
        i0 = scan.index("self.ttl_repump_switch.on()")
        i1 = scan.index("self.dds_cooling_DP.sw.on()")
        self.assertEqual(start[:-1], scan[i0:i1 + 1])
        self.assertEqual(start[-1], "delay(self._k_warmup)")
        mc = _u(_body(self.m3("measure_cells")))
        self.assertEqual(mc[:4], ["self.base.initialize_hardware()", "self.core.break_realtime()", "delay(1 * ms)",
                                  "self.start_state()"])
        end2 = scan[scan.index("self.core.break_realtime()", len(scan) - 12):]
        self.assertEqual(mc[-len(end2):], end2)
        self.assertEqual(_u(_body(self.m3("recover"))), ["self.base.initialize_hardware()", "self.core.break_realtime()",
                                                       "delay(1 * ms)", "self.start_state()"])

    def test_cell_loop_guards(self):
        loop = next(n for n in _body(self.m3("measure_cells")) if isinstance(n, ast.For))
        self.assertEqual(_src(loop.body[0]), "self.core.break_realtime()")
        trys = [n for n in ast.walk(loop) if isinstance(n, ast.Try)]
        self.assertEqual(len(trys), 2)
        for t in trys:
            self.assertEqual([_src(h.type) for h in t.handlers], ["RTIOUnderflow"])
            self.assertIn("self.recover()", _u(t.handlers[0].body))
        bodies = ["\n".join(_u(t.body)) for t in trys]
        self.assertIn("self.static_cell(i)", bodies[0])
        self.assertIn("self.pulse_cell(i, j)", bodies[1])

    def test_static_cell(self):
        body = _u(_body(self.m3("static_cell")))
        i = body.index("self.laser_stabilizer.measure()")
        self.assertEqual(body[i + 1], "delay(0.1 * ms)")
        self.assertTrue(body[i + 2].startswith("for k in range(self._n_buf):"))
        self.assertIn("self._rec_static[k + 1] = self.laser_stabilizer.measurement_array[k]", body[i + 2])
        self.assertEqual(body[i + 3], "self._rec_static[0] = float(i)")
        self.assertEqual(body[-1], "self.append_to_dataset('mbpc3_meas', self._rec_static)")
        self.assertEqual(sum(1 for s in body if "append_to_dataset" in s), 1)
        self.assertIn("if self._k_type[i] == 0:\n    ch.dds_obj.sw.on()", body)
        self.assertIn("delay(ch.t_measure_delay)", body)
        self.assertIn("ch.dds_obj.set(frequency=ch.frequency, amplitude=ch.amplitude)", body)

    def test_measurement_targets_pinned(self):
        """fix_r1 (verify_tests_r1 mutants N4 / N26 / N6, which every other guard passed): the pulse samples on the beam's
        own Sampler card, a DP change detected on frequency OR amplitude, the DP re-set after a static-cell underflow and
        after every pulse cell (incl. an underflowed one)."""
        self.assertIn("sampler = self.laser_stabilizer.sampler_list[self._p_card[j]]", _u(_body(self.m3("pulse_cell"))))
        self.assertEqual(_src(self.m3("_kernel_tables")).count("self._p_card[j] = int(ch.buffer_index) // 8"), 1)
        loop = next(n for n in _body(self.m3("measure_cells")) if isinstance(n, ast.For))
        br = next(n for n in ast.walk(loop) if isinstance(n, ast.If) and _src(n.test) == "self._k_type[i] < 2")
        static_try = next(n for n in br.body if isinstance(n, ast.Try))
        self.assertEqual(_src(static_try.body[0].test), "self._k_dp_f[i] != dp_f or self._k_dp_a[i] != dp_a")
        h = _u(static_try.handlers[0].body)
        self.assertIn("dp_f = -1.0", h[h.index("self.recover()"):])
        pulse = _u(br.orelse)
        pulse_try = next(n for n in br.orelse if isinstance(n, ast.Try))
        self.assertIn("self.recover()", _u(pulse_try.handlers[0].body))
        self.assertEqual(pulse[-1], "dp_f = -1.0")

    def test_pulse_cell(self):
        fn = self.m3("pulse_cell")
        text = _src(fn)
        self.assertEqual(text.count("sample_mu("), 2)
        loops = [n for n in ast.walk(fn) if isinstance(n, ast.For) and "sample_mu" in _src(n)]
        self.assertEqual(len(loops), 2)
        for lp in loops:
            self.assertTrue(_src(lp.body[0]).startswith("at_mu(t_on + self._p_offs[") or
                            _src(lp.body[0]).startswith("at_mu(t_ro + self._p_roffs["))
        for bad in ("break_realtime", "append_to_dataset", "set_dataset", "print(", "core.reset", "measure()"):
            self.assertNotIn(bad, text)
        body = _u(_body(fn))
        i = body.index("at_mu(t_on + self._p_T_mu[j])")
        self.assertEqual(body[i + 1:i + 3], ["t_off = now_mu()", "self.dds_cooling_DP.sw.off()"])
        self.assertIn("self.dds_cooling_DP.set_mu(self._w_dp_pgc_ftw, asf=self._w_dp_pgc_asf)", body)
        k = body.index("self.dds_cooling_DP.set_mu(self._w_dp_pgc_ftw, asf=self._w_dp_pgc_asf)")
        self.assertEqual(body[k + 1], "for k in range(6):\n    self.all_beams[k].dds_obj.set_mu(self._w_beam_ftw[k], "
                                      "asf=self._w_live_asf[k])")
        self.assertIn("at_mu(t_off + self._ro_gap_mu)", body)
        self.assertIn("at_mu(t_ro + self._ro_mu)", body)

    def test_no_persist_feedback_or_stored_writes(self):
        text, tree = _Files.tree(_MBPC3)
        self.assertNotIn("persist=True", text)
        for bad in ("update_dB_dataset", "laser_stabilizer.run(", ".feedback(", "MOT_beam_scan"):
            self.assertNotIn(bad, text)
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and _src(node.func).endswith("set_dataset"):
                kws = {k.arg: _src(k.value) for k in node.keywords}
                self.assertEqual(kws.get("broadcast"), "False", _src(node))
                self.assertEqual(kws.get("persist"), "False", _src(node))

    def test_spec_datasets_written(self):
        text, tree = _Files.tree(_MBPC3)
        for name in SPEC_DATASETS + ("mbpc3_pulse_layout", "mbpc3_underflow_cells"):
            self.assertTrue('"%s"' % name in text or "'%s'" % name in text, name)


class TestPulseHistoryPins(unittest.TestCase):
    """fix_r2 (verify_tests_r2 mutants K2, K3, K9 passed the other tests; only the emulator checker saw them, and it does
    not run at deployment): the pulse-history durations, the reused history's RO-like DP write and the pulse-cell
    underflow listing."""

    def test_history_constants_pinned(self):
        ns = _pure()
        self.assertEqual((ns["MBPC3_FRESH_MOT_S"], ns["MBPC3_FRESH_DARK_S"], ns["MBPC3_REUSED_GAP_S"]),
                         (0.100, 0.051, 17.5e-3))

    def test_reused_history_ro_like_dp_at_the_ro_setting(self):
        fn = _Files.method(_MBPC3, CLASS, "pulse_cell")
        hist = next(n for n in ast.walk(fn) if isinstance(n, ast.If) and _src(n.test) == "self._p_hist[j] == 0")
        self.assertEqual(_u(hist.orelse)[0],
                         "self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)")

    def test_pulse_underflow_listed(self):
        loop = next(n for n in _body(_Files.method(_MBPC3, CLASS, "measure_cells")) if isinstance(n, ast.For))
        trys = [n for n in ast.walk(loop) if isinstance(n, ast.Try)]
        pulse_try = next(t for t in trys if "self.pulse_cell(i, j)" in chr(10).join(_u(t.body)))
        self.assertIn("self.append_to_dataset('mbpc3_underflow_cells', i)", _u(pulse_try.handlers[0].body))


if __name__ == "__main__":
    unittest.main()
