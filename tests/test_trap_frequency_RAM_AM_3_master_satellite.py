"""Structural and executed guards on the FORT trap-frequency RAM-AM v3 functions in experiment_functions.py (2026-12-05;
upgrade note documentation/upgrade_notes/trap_frequency_RAM_AM_3.md).

v3 = v2 (trap_frequency_RAM_AM_{science,holding}_2_experiment, unchanged) plus the FORT DDS RAM re-record after every
loader feedback re-run that moved the stabilized modulation level, and per-row RAM provenance:
trap_frequency_RAM_AM_{science,holding}_3_experiment -> _trap_frequency_RAM_AM_3_host -> @kernel
_trap_frequency_RAM_AM_3_kernel -> load_until_atom_smooth_FORT_recycle_tf3 (the loader copy). The guards below compile
cleanly when broken:

  1. Names: every TF3 name defined once, in one contiguous run; entries are host functions calling the v3 host with
     levels 1 / 2; the v3 kernel calls only the loader copy, which nothing else calls.
  2. R2: the v3 host / kernel ARE the v2 host / kernel plus lines marked ### TF3 (docstrings aside), replacing only the
     listed v2 lines; the loader copy IS the loader plus one contiguous ### TF3 block (docstring prefixed).
  3. The re-record: right after the loader's feedback re-run (inside the max_tries loop, so every timeout is covered),
     conditional on amplitudes[self._tf_level] != self._tf3_a0, made of the point-start validity checks and the
     point-start RAM-load sequence (same calls, arguments and words formula; preallocated buffers), followed by the
     provenance log, self._tf3_a0 = a0 and the counter; the loader's own lines then switch the FORT back on.
  4. Every path that can change stabilizer_FORT.amplitudes is covered: in the call graph of the v3 kernel the only
     stabilizer calls are inside run_feedback_and_record_FORT_MM_power, which is called exactly twice: at the point start
     before the bake, and in the loader copy, immediately followed by the re-record (aom_feedback writes the amplitudes
     only in FeedbackChannel.feedback / __init__).
  5. The stale count compares with the baseline the RAM holds; the per-row provenance is stored before the window entry
     (no RTIO event, no RPC); every tf3_ dataset is created at the first point and appended once per point / re-record.
  6. No new ExperimentVariables (the TF3 lines read no public attribute the v2 code does not read) and no TF3 line touches
     the feedback switch, set points or amplitudes.
  7. Executed: the v3 host with a stub kernel (buffers, point index, refusals) and the loader copy with fake devices
     (one / two re-records in one attempt, no change, recycled atom, holding level, log overflow, invalid amplitude): the
     words written are amplitude_to_ram(a (1 + m s_k)) of the latest baseline, with the RF off.
  8. The TF3 source is pinned (TF3_SEGMENTS_SHA256).

Import-safe: nothing is read at import time (the ARTIQ master's repository scan imports every .py file); numpy is
imported inside the tests that execute block code.
"""

import ast
import contextlib
import copy
import difflib
import hashlib
import math
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"
_AOM_FEEDBACK_PATH = _REPO / "subroutines" / "aom_feedback.py"
_K10CR1_PATH = _REPO / "subroutines" / "k10cr1_functions.py"
_HELPERS_PATH = _REPO / "utilities" / "helper_functions.py"

SCIENCE3 = "trap_frequency_RAM_AM_science_3_experiment"
HOLDING3 = "trap_frequency_RAM_AM_holding_3_experiment"
HOST3 = "_trap_frequency_RAM_AM_3_host"
KERNEL3 = "_trap_frequency_RAM_AM_3_kernel"
LOADER3 = "load_until_atom_smooth_FORT_recycle_tf3"
HOST2 = "_trap_frequency_RAM_AM_2_host"
KERNEL2 = "_trap_frequency_RAM_AM_2_kernel"
LOADER = "load_until_atom_smooth_FORT_recycle"
FEEDBACK = "run_feedback_and_record_FORT_MM_power"
TF3_CONSTS = ("TF3_CODE_VERSION", "TF3_REBAKE_LOG_CAP", "TF3_POINT_DATASETS_KERNEL", "TF3_REBAKE_DATASETS")
TF3_FUNCS = (SCIENCE3, HOLDING3, HOST3, KERNEL3, LOADER3)
TF3_NAMES = TF3_CONSTS + TF3_FUNCS
### sha256 of the TF3 source segments (TF3_NAMES in this order, ast.get_source_segment padded, joined by "\n")
TF3_SEGMENTS_SHA256 = "81cb651e69a278fe1f7703c9e49dfc8d878679215f14307321d5cada4d72b7de"
MARK = "### TF3"

### the only v2 lines the TF3 lines replace (stripped)
KERNEL_REPLACED = ["load_until_atom_smooth_FORT_recycle(self)", "load_until_atom_smooth_FORT_recycle(self)",
                   "if self.stabilizer_FORT.amplitudes[level] != a0:"]
HOST_REPLACED = ['if not getattr(self, "_tf2_initialized", False):',
                 "for key in TF_POINT_DATASETS_HOST + TF_POINT_DATASETS_KERNEL + TF2_POINT_DATASETS_HOST + "
                 "TF2_POINT_DATASETS_KERNEL:",
                 '("tf_code_version", TF2_CODE_VERSION),', "self._tf2_initialized = True",
                 "_trap_frequency_RAM_AM_2_kernel(self)"]
REBAKE_TEST = "self.stabilizer_FORT.amplitudes[self._tf_level] != self._tf3_a0"
LOG_STATEMENTS = ["k = self._tf3_n_rebake",
                  "if k < self._tf3_rb_cap:\n"
                  "    self._tf3_rb_row[k] = self.measurement\n"
                  "    self._tf3_rb_feedback[k] = self.n_feedback_per_iteration\n"
                  "    self._tf3_rb_old[k] = self._tf3_a0\n"
                  "    self._tf3_rb_new[k] = a0\n"
                  "    self._tf3_rb_checksum[k] = chk",
                  "self._tf3_a0 = a0",
                  "self._tf3_n_rebake = k + 1"]
ROW_PROVENANCE = ["self._tf3_row_baseline[self.measurement] = self._tf3_a0",
                  "self._tf3_row_level_amplitude[self.measurement] = self.stabilizer_FORT.amplitudes[level]",
                  "self._tf3_row_ram_version[self.measurement] = self._tf3_n_rebake"]
AFTER_REBAKE = ["self.dds_microwaves.sw.on()", "self.dds_FORT.sw.on()", "delay(0.1 * ms)", "try_n = 0"]


def _src(node):
    return ast.unparse(node)


def _u(stmts):
    return [_src(s) for s in stmts]


def _is_kernel(fn):
    return any(isinstance(d, ast.Name) and d.id == "kernel" for d in fn.decorator_list)


def _call_name(node):
    if not isinstance(node, ast.Call):
        return None
    parts = []
    f = node.func
    while isinstance(f, ast.Attribute):
        parts.append(f.attr)
        f = f.value
    if isinstance(f, ast.Name):
        parts.append(f.id)
    return ".".join(reversed(parts))


def _body_wo_doc(fn):
    body = list(fn.body)
    if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant) \
            and isinstance(body[0].value.value, str):
        body = body[1:]
    return body


def _doc_free_lines(lines, fn):
    """the function's source lines (decorator to end) without its docstring"""
    start = (fn.decorator_list[0].lineno if fn.decorator_list else fn.lineno) - 1
    out = lines[start:fn.end_lineno]
    doc = fn.body[0]
    if isinstance(doc, ast.Expr) and isinstance(doc.value, ast.Constant) and isinstance(doc.value.value, str):
        out = out[:doc.lineno - 1 - start] + out[doc.end_lineno - start:]
    return out


def _strip_marker(line):
    i = line.find("  " + MARK)
    return (line[:i] if i >= 0 else line).strip()


def _diff_against(base_lines, new_lines):
    """[(tag, base_lines, new_lines)] of a line diff, equal blocks dropped"""
    sm = difflib.SequenceMatcher(None, base_lines, new_lines, autojunk=False)
    return [(tag, base_lines[i1:i2], new_lines[j1:j2]) for tag, i1, i2, j1, j2 in sm.get_opcodes() if tag != "equal"]


def _asf_hw(x):
    """amplitude_to_asf as compiled for the core device: llvm.round = half away from zero"""
    y = x * 0x3fff
    f = math.floor(y)
    code = int(f + 1 if y - f >= 0.5 else f)
    if code < 0 or code > 0x3fff:
        raise ValueError("Invalid AD9910 fractional amplitude!")
    return code


def _checksum(words):
    return sum((k + 1) * (w & 0xffffffff) for k, w in enumerate(words))


class TrapFrequencyRamAm3Tests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.src = _FUNCTIONS_PATH.read_text(encoding="utf-8")
        cls.lines = cls.src.splitlines()
        cls.tree = ast.parse(cls.src)
        cls.defs = {}
        cls.counts = {}
        cls.order = []
        for node in cls.tree.body:
            name = None
            if isinstance(node, ast.FunctionDef):
                name = node.name
            elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                name = node.targets[0].id
            if name:
                cls.counts[name] = cls.counts.get(name, 0) + 1
                cls.defs[name] = node
                cls.order.append(name)
        cls.fn = {k: v for k, v in cls.defs.items() if isinstance(v, ast.FunctionDef)}

    # ------------------------------------------------------------------------------------------------ helpers
    def _ns(self, names, extra=None):
        """the named top-level definitions (and every TF_ / TF2_ / TF3_ constant) executed from this file's source"""
        import numpy as np
        ns = {"np": np, "math": math, "kernel": (lambda f: f)}
        ns.update(extra or {})
        consts = [n for n in self.tree.body if isinstance(n, ast.Assign) and len(n.targets) == 1
                  and isinstance(n.targets[0], ast.Name) and n.targets[0].id.startswith(("TF_", "TF2_", "TF3_"))]
        exec(compile(ast.Module(body=consts, type_ignores=[]), "tf3_consts", "exec"), ns)
        for name in names:
            exec(compile(ast.Module(body=[copy.deepcopy(self.fn[name])], type_ignores=[]), "tf3_" + name, "exec"), ns)
        return ns

    def _rebake_if(self):
        hits = [n for n in ast.walk(self.fn[LOADER3]) if isinstance(n, ast.If) and _src(n.test) == REBAKE_TEST]
        self.assertEqual(len(hits), 1)
        return hits[0]

    def _kernel_load_range(self):
        """the v3 kernel's point-start RAM load: from 'n = self._tf_n_words' to the loading single tone (inclusive)"""
        body = _body_wo_doc(self.fn[KERNEL3])
        s = _u(body)
        i0 = s.index("n = self._tf_n_words")
        i1 = s.index("self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)", i0)
        return body, i0, i1

    # ------------------------------------------------------------------------------------------------ 1. names
    def test_names_once_contiguous_and_entries(self):
        for name in TF3_NAMES:
            self.assertEqual(self.counts.get(name), 1, name)
        for name in (HOST2, KERNEL2, LOADER, FEEDBACK, "trap_frequency_RAM_AM_science_2_experiment",
                     "trap_frequency_RAM_AM_holding_2_experiment"):
            self.assertEqual(self.counts.get(name), 1, name)
        idx = [self.order.index(n) for n in TF3_NAMES]
        self.assertEqual(idx, list(range(idx[0], idx[0] + len(TF3_NAMES))), "TF3 definitions not contiguous / ordered")
        self.assertGreater(idx[0], self.order.index(KERNEL2))
        for name in (SCIENCE3, HOLDING3, HOST3):
            self.assertFalse(_is_kernel(self.fn[name]), name)
        for name in (KERNEL3, LOADER3):
            self.assertTrue(_is_kernel(self.fn[name]), name)
        for name in (HOST3, KERNEL3, LOADER3):
            self.assertNotIn("experiment", name)
        self.assertEqual(_u(_body_wo_doc(self.fn[SCIENCE3])), ["_trap_frequency_RAM_AM_3_host(self, 1)"])
        self.assertEqual(_u(_body_wo_doc(self.fn[HOLDING3])), ["_trap_frequency_RAM_AM_3_host(self, 2)"])
        host_calls = [_call_name(n) for n in ast.walk(self.fn[HOST3]) if isinstance(n, ast.Call)]
        self.assertEqual(host_calls.count(KERNEL3), 1)
        self.assertNotIn(KERNEL2, host_calls)
        self.assertNotIn("_trap_frequency_RAM_AM_kernel", host_calls)
        k_calls = [_call_name(n) for n in ast.walk(self.fn[KERNEL3]) if isinstance(n, ast.Call)]
        self.assertEqual(k_calls.count(LOADER3), 2)
        self.assertNotIn(LOADER, k_calls)
        callers = sorted({name for name, fn in self.fn.items()
                          for n in ast.walk(fn) if isinstance(n, ast.Call) and _call_name(n) == LOADER3})
        self.assertEqual(callers, [KERNEL3])

    def test_constants(self):
        ns = self._ns([])
        self.assertEqual(ns["TF3_CODE_VERSION"], "20261205_trap_frequency_RAM_AM_v3")
        self.assertGreaterEqual(ns["TF3_REBAKE_LOG_CAP"], 64)
        self.assertEqual(ns["TF3_POINT_DATASETS_KERNEL"], (
            "tf3_n_rebakes_of_point", "tf3_ram_amplitude_last_of_point", "tf3_ram_checksum_of_point",
            "tf3_row_baseline_of_point", "tf3_row_level_amplitude_of_point", "tf3_row_ram_version_of_point"))
        self.assertEqual(ns["TF3_REBAKE_DATASETS"], (
            "tf3_rebake_point", "tf3_rebake_row", "tf3_rebake_feedback_count", "tf3_rebake_old_amplitude",
            "tf3_rebake_new_amplitude", "tf3_rebake_checksum"))

    def test_tf3_source_is_pinned(self):
        segments = [ast.get_source_segment(self.src, self.defs[name], padded=True) for name in TF3_NAMES]
        digest = hashlib.sha256("\n".join(segments).encode("utf-8")).hexdigest()
        self.assertEqual(digest, TF3_SEGMENTS_SHA256)

    # ------------------------------------------------------------------------------------------------ 2. R2
    def _check_marked_diff(self, v2_name, v3_name, replaced_allow):
        old = _doc_free_lines(self.lines, self.fn[v2_name])
        new = _doc_free_lines(self.lines, self.fn[v3_name])
        new = [l.replace("def %s(" % v3_name, "def %s(" % v2_name) for l in new]
        replaced = []
        for tag, a, b in _diff_against(old, new):
            self.assertNotEqual(tag, "delete", "v2 lines removed without a TF3 replacement: %r" % a)
            for line in b:
                self.assertIn(MARK, line, "unmarked new line in %s: %r" % (v3_name, line))
            if tag == "replace":
                replaced.extend(l.strip() for l in a)
        self.assertEqual(sorted(replaced), sorted(replaced_allow))
        return old, new

    def test_v3_kernel_is_v2_plus_marked_lines(self):
        self._check_marked_diff(KERNEL2, KERNEL3, KERNEL_REPLACED)

    def test_v3_host_is_v2_plus_marked_lines(self):
        self._check_marked_diff(HOST2, HOST3, HOST_REPLACED)

    def test_loader_copy_is_the_loader_plus_one_marked_block(self):
        old = _doc_free_lines(self.lines, self.fn[LOADER])
        new = _doc_free_lines(self.lines, self.fn[LOADER3])
        new = [l.replace("def %s(" % LOADER3, "def %s(" % LOADER) for l in new]
        ops = _diff_against(old, new)
        self.assertEqual([t for t, _, _ in ops], ["insert"], "the copy differs from the loader by more than one insert")
        block = ops[0][2]
        for line in block:
            self.assertIn(MARK, line)
        sm = difflib.SequenceMatcher(None, old, new, autojunk=False)
        ins = [op for op in sm.get_opcodes() if op[0] == "insert"][0]
        self.assertEqual(old[ins[1] - 2].strip(), "run_feedback_and_record_FORT_MM_power(self, record_power = False)")
        self.assertEqual(old[ins[1] - 1].strip(), "self.n_feedback_per_iteration += 1")
        doc3 = ast.get_docstring(self.fn[LOADER3], clean=False)
        doc = ast.get_docstring(self.fn[LOADER], clean=False)
        self.assertTrue(doc3.lstrip().startswith("TF3 COPY"))
        self.assertTrue(doc3.endswith(doc.lstrip("\n")), "the original description must follow verbatim")

    # ------------------------------------------------------------------------------------------------ 3. re-record
    def test_rerecord_is_the_point_start_load_sequence(self):
        rb = self._rebake_if()
        b = rb.body
        self.assertEqual(_src(b[0]), "a0 = self.stabilizer_FORT.amplitudes[self._tf_level]")
        self.assertEqual(_src(b[1]), "m = self._tf_m")
        kbody, i0, i1 = self._kernel_load_range()
        ks = _u(kbody)
        checks = [s for s in kbody if isinstance(s, ast.If) and _src(s.test) in
                  ("a0 <= 0.0", "a0 * (1.0 + m) > self.stabilizer_FORT.max_ampl")]
        self.assertEqual(len(checks), 2)
        self.assertEqual([ast.dump(x) for x in b[2:4]], [ast.dump(x) for x in checks])
        load = kbody[i0:i1 + 1]
        mine = b[4:4 + len(load)]
        self.assertEqual(len(mine), len(load))
        subst = {"ram_amp = [0.0] * n": "ram_amp = self._tf3_ram_amp", "ram_words = [0] * n": "ram_words = self._tf3_ram_words"}
        seen = set()
        for k_stmt, r_stmt in zip(load, mine):
            ks_ = _src(k_stmt)
            if ks_ in subst:
                self.assertEqual(_src(r_stmt), subst[ks_])
                seen.add(ks_)
            else:
                self.assertEqual(ast.dump(r_stmt), ast.dump(k_stmt), _src(r_stmt)[:100])
        self.assertEqual(seen, set(subst))
        # the load writes the words of a0 (1 + m s_k), RF off before the profile change, RAM disabled first
        u = _u(load)
        self.assertIn("for i in range(n):\n    ram_amp[i] = a0 * (1.0 + m * self._tf_table[i])", u)
        order = [x for x in u if x.startswith(("self.dds_FORT.", "self.core.break_realtime", "delay("))]
        self.assertEqual(order, ["self.dds_FORT.amplitude_to_ram(ram_amp, ram_words)", "self.core.break_realtime()",
                                 "delay(1 * ms)", "self.dds_FORT.sw.off()", "self.dds_FORT.set_cfr1(ram_enable=0)",
                                 "self.dds_FORT.set_profile_ram(start=0, end=n - 1, step=self._tf_step, profile=7, "
                                 "mode=TF_RAM_MODE_CONT_RAMPUP)", "self.dds_FORT.cpld.io_update.pulse_mu(8)",
                                 "self.dds_FORT.write_ram(ram_words)", "self.core.break_realtime()", "delay(1 * ms)",
                                 "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)"])
        # then the provenance log and the baseline update, nothing else (no sw.on: the loader's next lines do it)
        self.assertEqual(_u(b[4 + len(load):]), LOG_STATEMENTS)
        # the kernel's point-start load ends with the RF on and the baseline set
        self.assertEqual(ks[i1 + 1:i1 + 4], ["self.dds_FORT.sw.on()", "self._tf3_a0 = a0", "self._tf3_n_rebake = 0"])
        self.assertEqual(rb.orelse, [])

    def test_rerecord_position_inside_the_timeout_loop(self):
        rb = self._rebake_if()
        loops = [n for n in ast.walk(self.fn[LOADER3]) if isinstance(n, ast.While) and _src(n.test) == "True"]
        self.assertEqual(len(loops), 1)
        fb_ifs = [n for n in loops[0].body if isinstance(n, ast.If) and _src(n.test) == "self.enable_laser_feedback"]
        self.assertEqual(len(fb_ifs), 1)
        body = fb_ifs[0].body
        s = _u(body)
        i = s.index("run_feedback_and_record_FORT_MM_power(self, record_power=False)")
        self.assertEqual(s[i + 1], "self.n_feedback_per_iteration += 1")
        self.assertIs(body[i + 2], rb)
        self.assertEqual(s[i + 3:], AFTER_REBAKE)
        # the shim-tuning branch continues the loop before the feedback and touches no stabilizer
        shim = [n for n in loops[0].body if isinstance(n, ast.If) and "tune_shims_when_loading_is_bad" in _src(n.test)]
        self.assertEqual(len(shim), 1)
        self.assertEqual(_src(shim[0].body[-1]), "continue")
        self.assertNotIn("stabilizer", _src(shim[0]))

    # ------------------------------------------------------------------------------------------------ 4. coverage
    def test_every_amplitude_changing_path_is_covered(self):
        trees = [self.tree] + [ast.parse(p.read_text(encoding="utf-8")) for p in (_K10CR1_PATH, _HELPERS_PATH)]
        fns = {}
        for t in trees:
            for n in t.body:
                if isinstance(n, ast.FunctionDef):
                    fns.setdefault(n.name, n)
        seen, stack, sites = set(), [KERNEL3], []
        while stack:
            name = stack.pop()
            if name in seen:
                continue
            seen.add(name)
            for n in ast.walk(fns[name]):
                c = _call_name(n)
                if c in fns:
                    stack.append(c)
                if c == FEEDBACK:
                    sites.append((name, n))
        self.assertIn(LOADER3, seen)
        self.assertNotIn(LOADER, seen)
        self.assertNotIn(KERNEL2, seen)
        for name in seen:
            for n in ast.walk(fns[name]):
                c = _call_name(n) or ""
                if "stabilizer" in c:
                    self.assertEqual(name, FEEDBACK, "stabilizer call %s in %s" % (c, name))
                if c.endswith(".feedback") or c.endswith("set_dds_to_defaults"):
                    self.fail("feedback call %s in %s" % (c, name))
                if isinstance(n, (ast.Assign, ast.AugAssign, ast.AnnAssign)):
                    targets = n.targets if isinstance(n, ast.Assign) else [n.target]
                    for t in targets:
                        ts = _src(t)
                        if "stabilizer" in ts:
                            self.assertIn(ts, ("self.stabilizer_FORT.set_points[1]", "self.stabilizer_FORT.set_points[2]"),
                                          "%s writes %s" % (name, ts))
                            self.assertEqual(name, KERNEL3)
        # exactly two feedback runs: the point start (before the bake) and the loader copy (then the re-record)
        self.assertEqual(sorted(name for name, _ in sites), sorted([KERNEL3, LOADER3]))
        kbody = _body_wo_doc(self.fn[KERNEL3])
        ks = _u(kbody)
        self.assertLess(ks.index("run_feedback_and_record_FORT_MM_power(self)"), ks.index("a0 = self.stabilizer_FORT.amplitudes[level]"))
        self.assertEqual([_src(n) for name, n in sites if name == LOADER3], ["run_feedback_and_record_FORT_MM_power(self, record_power=False)"])
        fb = fns[FEEDBACK]
        self.assertEqual(sorted(c for c in (_call_name(n) for n in ast.walk(fb)) if c and "stabilizer" in c),
                         ["self.laser_stabilizer.run", "self.stabilizer_FORT.run", "self.stabilizer_FORT.run"])
        # aom_feedback: amplitudes are written only in FeedbackChannel.__init__ / feedback
        aom = ast.parse(_AOM_FEEDBACK_PATH.read_text(encoding="utf-8"))
        writers = set()
        for cls in [n for n in aom.body if isinstance(n, ast.ClassDef)]:
            for meth in [n for n in cls.body if isinstance(n, ast.FunctionDef)]:
                for n in ast.walk(meth):
                    if isinstance(n, (ast.Assign, ast.AugAssign)):
                        for t in (n.targets if isinstance(n, ast.Assign) else [n.target]):
                            ts = _src(t)
                            if ts.startswith("self.amplitudes") or ts == "self.amplitude":
                                writers.add("%s.%s" % (cls.name, meth.name))
        self.assertEqual(writers, {"FeedbackChannel.__init__", "FeedbackChannel.feedback"})

    # ------------------------------------------------------------------------------------------------ 5. rows, data
    def _row_loop(self):
        loops = [n for n in ast.walk(self.fn[KERNEL3]) if isinstance(n, ast.While)
                 and _src(n.test) == "self.measurement < self.n_measurements"]
        self.assertEqual(len(loops), 1)
        return loops[0]

    def test_stale_check_and_row_provenance_before_the_window(self):
        loop = self._row_loop()
        s = _u(loop.body)
        stale = [i for i, x in enumerate(s) if x.startswith("if self.stabilizer_FORT.amplitudes[level] != self._tf3_a0:")]
        self.assertEqual(len(stale), 1)
        i = stale[0]
        self.assertEqual(s[i + 1:i + 4], ROW_PROVENANCE)
        self.assertTrue(s[i + 4].startswith("if level == 2:"))
        self.assertEqual(s[i + 5], "delay(self._tf_dwell)")
        entry = s.index("self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)")
        exit_ = s.index("self.dds_FORT.set_cfr1(ram_enable=0)")
        self.assertEqual(s[entry + 1:exit_], ["delay_mu(self._tf_window_mu)"])
        # nothing in the row loop holds a TF3 RPC
        for n in ast.walk(loop):
            c = _call_name(n) or ""
            if c.endswith(("append_to_dataset", "set_dataset")):
                self.assertFalse(str(n.args[0].value).startswith("tf3"), _src(n))

    def test_every_tf3_dataset_created_and_appended_once(self):
        ns = self._ns([])
        point, rebake = ns["TF3_POINT_DATASETS_KERNEL"], ns["TF3_REBAKE_DATASETS"]
        host = _src(self.fn[HOST3])
        self.assertIn("+ TF3_POINT_DATASETS_KERNEL + TF3_REBAKE_DATASETS", host.replace("\n", " "))
        body = _body_wo_doc(self.fn[KERNEL3])
        top = [_src(s) for s in body if isinstance(s, ast.Expr) and _call_name(s.value) == "self.append_to_dataset"]
        appended_top = [x.split("'")[1] for x in top]
        for name in point:
            self.assertEqual(appended_top.count(name), 1, name)
        loops = [s for s in body if isinstance(s, ast.For) and _src(s.iter) == "range(min(self._tf3_n_rebake, self._tf3_rb_cap))"]
        self.assertEqual(len(loops), 1)
        inner = [x.split("'")[1] for x in _u(loops[0].body)]
        self.assertEqual(inner, list(rebake))
        every = [n.args[0].value for n in ast.walk(self.fn[KERNEL3]) if _call_name(n) == "self.append_to_dataset"
                 and isinstance(n.args[0], ast.Constant) and str(n.args[0].value).startswith("tf3_")]
        self.assertEqual(sorted(every), sorted(list(point) + list(rebake)))
        # the v2 per-point records are all still there, once
        v2 = [n.args[0].value for n in ast.walk(self.fn[KERNEL2]) if _call_name(n) == "self.append_to_dataset"
              and isinstance(n.args[0], ast.Constant)]
        v3 = [n.args[0].value for n in ast.walk(self.fn[KERNEL3]) if _call_name(n) == "self.append_to_dataset"
              and isinstance(n.args[0], ast.Constant) and not str(n.args[0].value).startswith("tf3_")]
        self.assertEqual(sorted(v2), sorted(v3))
        for key in ("tf3_checksum_rule", "tf3_rebake_rule", "tf3_rebake_log_cap"):
            self.assertIn('("%s"' % key, host.replace("'", '"'))

    # ------------------------------------------------------------------------------------------------ 6. R1
    def _marked_attrs(self, name):
        fn = self.fn[name]
        attrs = set()
        for n in ast.walk(fn):
            if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id == "self" \
                    and MARK in self.lines[n.lineno - 1]:
                attrs.add(n.attr)
        return attrs

    def test_no_new_public_attributes_and_no_feedback_switch(self):
        base = set()
        for name in (HOST2, KERNEL2, LOADER):
            for n in ast.walk(self.fn[name]):
                if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id == "self":
                    base.add(n.attr)
        for name in (HOST3, KERNEL3, LOADER3):
            new = {a for a in self._marked_attrs(name) if not a.startswith("_tf")}
            self.assertLessEqual(new, base, "%s: TF3 lines read new public attributes %s" % (name, new - base))
        for name in (HOST3, KERNEL3, LOADER3):
            fn = self.fn[name]
            start = fn.decorator_list[0].lineno if fn.decorator_list else fn.lineno
            for line in self.lines[start - 1:fn.end_lineno]:
                if MARK not in line:
                    continue
                code = _strip_marker(line)
                for word in ("enable_laser_feedback", "set_points", "set_dataset(", "persist=True"):
                    self.assertNotIn(word, code, line)
            # TF3 statements never write stabilizer state (amplitudes, set points) or a run-wide switch
            for n in ast.walk(fn):
                if isinstance(n, (ast.Assign, ast.AugAssign)) and MARK in self.lines[n.lineno - 1]:
                    for t in (n.targets if isinstance(n, ast.Assign) else [n.target]):
                        ts = _src(t)
                        self.assertNotIn("stabilizer", ts, "%s: TF3 line writes %s" % (name, ts))
                        self.assertNotIn("enable_laser_feedback", ts)
                        if ts.startswith("self.") and not ts.startswith("self._tf"):
                            self.fail("%s: TF3 line writes the public attribute %s" % (name, ts))

    # ------------------------------------------------------------------------------------------------ 7a. host executed
    def _fake_host_exp(self, **kw):
        class _Sysclk:
            sysclk = 1e9

        class _Exp:
            def __init__(self):
                self.f_Rigol_modulation = 214543.3
                self.dummy_variable = 0.065
                self.t_FORT_modulation = 0.02
                self.enable_laser_feedback = True
                self.set_point_FORT_APD_holding = 0.05
                self.n_measurements = 10
                self.scan_variable1 = "f_Rigol_modulation"
                self.dds_FORT = _Sysclk()
                self.datasets = {}
                self.appends = []

            def set_dataset(self, key, value, broadcast=False, persist=False, archive=True):
                assert not broadcast and not persist
                self.datasets[key] = value

            def append_to_dataset(self, key, value):
                self.appends.append((key, value))
                self.datasets[key].append(value)
        e = _Exp()
        for k, v in kw.items():
            setattr(e, k, v)
        return e

    def test_host_buffers_point_index_and_refusals(self):
        seen = []

        def stub_kernel(exp, fail=None):
            seen.append({"a0": exp._tf3_a0, "n_rebake": exp._tf3_n_rebake, "index": exp._tf3_point_index,
                         "ram_amp": list(exp._tf3_ram_amp), "ram_words": list(exp._tf3_ram_words),
                         "rows": list(exp._tf3_row_baseline), "rows_id": id(exp._tf3_row_baseline),
                         "rows_obj": exp._tf3_row_baseline,
                         "levels": list(exp._tf3_row_level_amplitude), "versions": list(exp._tf3_row_ram_version),
                         "cap": exp._tf3_rb_cap, "rb": tuple(list(x) for x in (
                             exp._tf3_rb_row, exp._tf3_rb_feedback, exp._tf3_rb_old, exp._tf3_rb_new,
                             exp._tf3_rb_checksum)),
                         "n_appends": len(exp.appends), "level": exp._tf_level})
            exp._tf3_row_baseline[0] = 123.0      # a later call must not see this
            exp._tf3_rb_row[0] = 7
            if stub_kernel.fail:
                raise stub_kernel.fail
        stub_kernel.fail = None
        ns = self._ns(["tf_ram_plan", "tf_ram_table", HOST3])
        ns[KERNEL3] = stub_kernel
        host = ns[HOST3]
        e = self._fake_host_exp()
        host(e, 1)
        cap = ns["TF3_REBAKE_LOG_CAP"]
        first = seen[-1]
        self.assertEqual((first["a0"], first["n_rebake"], first["index"], first["cap"], first["level"]), (0.0, 0, 0, cap, 1))
        self.assertEqual(len(first["ram_amp"]), e._tf_n_words)
        self.assertEqual(len(first["ram_words"]), e._tf_n_words)
        for key in ("rows", "levels", "versions"):
            self.assertEqual(len(first[key]), 10)
        self.assertEqual(first["levels"], [-1.0] * 10)
        self.assertEqual(first["versions"], [-1] * 10)
        for lst in first["rb"]:
            self.assertEqual(len(lst), cap)
        self.assertEqual(type(first["rb"][4][0]).__name__, "int64")
        self.assertEqual(first["n_appends"], 0)
        for key in ns["TF3_POINT_DATASETS_KERNEL"] + ns["TF3_REBAKE_DATASETS"] + ns["TF2_POINT_DATASETS_KERNEL"]:
            self.assertEqual(e.datasets[key], [], key)
        self.assertEqual(e.datasets["tf_code_version"], ns["TF3_CODE_VERSION"])
        self.assertEqual(e.datasets["tf3_rebake_log_cap"], cap)
        self.assertIn("round half away from zero", e.datasets["tf3_checksum_rule"])
        self.assertEqual(e._tf3_points_done, 1)
        self.assertEqual(len(e.datasets["tf_level_of_point"]), 1)
        # second point: fresh buffers, next index
        host(e, 1)
        second = seen[-1]
        self.assertEqual(second["index"], 1)
        self.assertEqual(second["rows"], [-1.0] * 10)
        self.assertEqual(second["rb"][0], [-1] * cap)
        self.assertIsNot(second["rows_obj"], first["rows_obj"])
        # a failed kernel (underflow) appends nothing and keeps the index; the retry gets the same index
        stub_kernel.fail = RuntimeError("RTIO underflow (stub)")
        n_before = len(e.appends)
        with self.assertRaises(RuntimeError):
            host(e, 1)
        self.assertEqual(len(e.appends), n_before)
        self.assertEqual(e._tf3_points_done, 2)
        stub_kernel.fail = None
        host(e, 1)
        self.assertEqual(seen[-1]["index"], 2)
        self.assertEqual(e._tf3_points_done, 3)
        # n_measurements must stay constant within the run
        e.n_measurements = 15
        n_calls = len(seen)
        with self.assertRaises(ValueError):
            host(e, 1)
        self.assertEqual(len(seen), n_calls)
        # the v2 refusals are kept
        for kw in ({"enable_laser_feedback": False}, {"dummy_variable": 0.5}, {"n_measurements": 12},
                   {"f_Rigol_modulation": 1e3}, {"scan_variable1": "dummy_variable"}):
            e2 = self._fake_host_exp(**kw)
            with self.assertRaises(ValueError):
                host(e2, 1)
        e3 = self._fake_host_exp(set_point_FORT_APD_holding=0.0)
        with self.assertRaises(ValueError):
            host(e3, 2)

    # ------------------------------------------------------------------------------------------------ 7b. loader executed
    def _loader_env(self, level=1, amplitudes=(0.12, 0.04, 0.015), counts=(), feedback_script=(), recycled=False,
                    cap=None, m=0.065):
        """the loader copy executed with fake devices; returns (exp, loader, rec)"""
        rec = []
        ns = self._ns(["tf_ram_plan", "tf_ram_table"])
        table = ns["tf_ram_table"](3, 48)
        clock = {"t": 0}

        def delay(x):
            clock["t"] += int(round(x * 1e9))

        class _Sw:
            def __init__(self, name):
                self.name, self.state = name, None

            def on(self):
                self.state = True
                rec.append((self.name, "on"))

            def off(self):
                self.state = False
                rec.append((self.name, "off"))

        class _Fort:
            """AD9910 model: CFR1 / profile 7 writes buffered until IO_UPDATE; RAM written over profile 7's range"""
            def __init__(self):
                self.sw = _Sw("FORT.sw")
                self.pending = {}
                self.cfr1 = 0
                self.p7 = ("tone", 0.0, 0.0)
                self.ram = {}
                self.writes = []
                fort = self

                class _IO:
                    def pulse_mu(self, t):
                        fort._update()

                class _Cpld:
                    io_update = _IO()
                self.cpld = _Cpld()

            def _update(self):
                if "cfr1" in self.pending:
                    self.cfr1 = self.pending.pop("cfr1")
                if "p7" in self.pending:
                    self.p7 = self.pending.pop("p7")
                rec.append(("FORT", "io_update", self.cfr1, self.p7[0], self.sw.state))

            def set_cfr1(self, ram_enable=0, ram_destination=0):
                self.pending["cfr1"] = ram_enable

            def set_profile_ram(self, start, end, step=1, profile=0, mode=1):
                assert profile == 7
                self.pending["p7"] = ("ram", start, end, step, mode)

            def set(self, frequency=0.0, amplitude=1.0, ram_destination=-1):
                assert ram_destination == -1
                self.pending["p7"] = ("tone", frequency, amplitude)
                self._update()
                rec.append(("FORT", "set", frequency, amplitude, self.sw.state))

            def amplitude_to_ram(self, amplitude, ram):
                for i in range(len(ram)):
                    ram[i] = _asf_hw(amplitude[i]) << 18

            def write_ram(self, data):
                assert self.p7[0] == "ram", "write_ram without an applied RAM profile"
                start, end = self.p7[1], self.p7[2]
                assert end - start + 1 == len(data)
                for i, w in enumerate(data):
                    self.ram[start + i] = w
                self.writes.append(list(data))
                rec.append(("FORT", "write_ram", len(data), self.sw.state, self.cfr1))

        class _Dev:
            def __init__(self, name):
                self.name = name
                self.sw = _Sw(name + ".sw")

            def set(self, **kw):
                rec.append((self.name, "set"))

        class _Counter:
            def __init__(self, main):
                self.main = main

            def gate_rising(self, t):
                delay(t)

            def fetch_count(self):
                if not self.main:
                    return 0
                return script["counts"].pop(0) if script["counts"] else 1000

        class _Core:
            def break_realtime(self):
                rec.append(("core", "break_realtime"))

            def mu_to_seconds(self, mu):
                return mu * 1e-9

        class _Stab:
            pass

        class _Zotino:
            def set_dac(self, *a, **k):
                rec.append(("zotino", "set_dac"))

        script = {"counts": list(counts), "feedback": list(feedback_script)}
        stab = _Stab()
        stab.amplitudes = list(amplitudes)
        stab.amplitude = amplitudes[0]
        stab.max_ampl = 0.188

        class _Exp:
            def __getattr__(self, name):
                if name.startswith("_tf"):
                    raise AttributeError(name)
                return 0.0

        e = _Exp()
        e.core = _Core()
        e.dds_FORT = _Fort()
        e.stabilizer_FORT = stab
        e.zotino0 = _Zotino()
        for name in ("dds_cooling_DP", "dds_AOM_A1", "dds_AOM_A2", "dds_AOM_A3", "dds_AOM_A4", "dds_AOM_A5",
                     "dds_AOM_A6", "dds_microwaves"):
            setattr(e, name, _Dev(name))
        e.ttl_repump_switch = _Sw("repump")
        e.ttl_SPCM0_counter = _Counter(True)
        for name in ("ttl_SPCM1_counter", "ttl_SPCM0_OtherNode_counter", "ttl_SPCM1_OtherNode_counter"):
            setattr(e, name, _Counter(False))
        e.f_FORT = 240e6
        e.t_atom_check_time = 0.01
        e.single_atom_threshold_for_loading = 40000.0
        e.single_atom_threshold = 17000.0
        e.t_SPCM_second_shot = 0.01
        e.AllSPCMs_RO2 = 1000 if recycled else 0
        e.enable_laser_feedback = True
        e.tune_shims_when_loading_is_bad = False
        e.monitors_for_atom_loading = False
        e.do_PGC_after_loading = True
        e.n_feedback_per_iteration = 2
        e.n_atom_loaded_per_iteration = 0
        e.measurement = 4
        e.datasets = {}
        e.set_dataset = lambda key, value, **kw: e.datasets.__setitem__(key, value)
        e.append_to_dataset = lambda key, value: e.datasets.setdefault(key, []).append(value)
        e.print_async = lambda *a: None
        e._tf_level = level
        e._tf_m = m
        e._tf_table = table
        e._tf_n_words = len(table)
        e._tf_step = 19
        e._tf3_a0 = amplitudes[level]
        e._tf3_n_rebake = 0
        e._tf3_ram_amp = [0.0] * len(table)
        e._tf3_ram_words = [0] * len(table)
        c = cap if cap is not None else ns["TF3_REBAKE_LOG_CAP"]
        e._tf3_rb_cap = c
        e._tf3_rb_row = [-1] * c
        e._tf3_rb_feedback = [-1] * c
        e._tf3_rb_old = [0.0] * c
        e._tf3_rb_new = [0.0] * c
        e._tf3_rb_checksum = [0] * c

        def feedback(exp, record_power=True):
            """as the real run: the FORT's three set points fed back, the FORT left in single tone at the loading
            amplitude with its RF off"""
            assert record_power is False
            new = script["feedback"].pop(0)
            if new is not None:
                stab.amplitudes = list(new)
                stab.amplitude = new[0]
            exp.dds_FORT.set(frequency=exp.f_FORT, amplitude=stab.amplitudes[0])
            exp.dds_FORT.sw.off()
            rec.append(("feedback", tuple(stab.amplitudes)))

        extra = {"delay": delay, "delay_mu": lambda t: delay(t * 1e-9), "now_mu": lambda: clock["t"],
                 "ms": 1e-3, "us": 1e-6, "parallel": contextlib.nullcontext(), "int64": int,
                 FEEDBACK: feedback, "FORT_ramp1_smoothstep": lambda exp, direction="down": rec.append(("ramp", direction)),
                 "tune_shims_for_atom_loading": lambda exp: self.fail("shim tuning"),
                 "measure_Magnetometer": lambda exp: None, "Sampler_test": lambda exp: None,
                 "measure_GRIN1": lambda exp: None}
        ns2 = self._ns([LOADER3], extra)
        return e, ns2[LOADER3], rec, table

    def _expected_words(self, a, m, table):
        return [_asf_hw(a * (1.0 + m * t)) << 18 for t in table]

    def _check_rerecord_states(self, rec):
        """every RAM write with the RF off and RAM disabled; never an IO_UPDATE applying a RAM-format profile 7 with
        the RF on; after the last write the single tone at the loading amplitude is restored before the RF comes on"""
        for r in rec:
            if r[:2] == ("FORT", "write_ram"):
                self.assertIs(r[3], False, "RAM written with the FORT RF on")
                self.assertEqual(r[4], 0, "RAM written with RAM enabled")
            if r[:2] == ("FORT", "io_update") and r[3] == "ram":
                self.assertIsNot(r[4], True, "RAM-format profile applied with the FORT RF on")

    def test_loader_one_rerecord_writes_the_new_baseline(self):
        a1 = (0.12, 0.0434, 0.0161)
        e, loader, rec, table = self._loader_env(counts=[0] * 100, feedback_script=[a1])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [self._expected_words(a1[1], 0.065, table)])
        self.assertEqual(e._tf3_a0, a1[1])
        self.assertEqual(e._tf3_n_rebake, 1)
        self.assertEqual((e._tf3_rb_row[0], e._tf3_rb_feedback[0], e._tf3_rb_old[0], e._tf3_rb_new[0]), (4, 3, 0.04, a1[1]))
        self.assertEqual(e._tf3_rb_checksum[0], _checksum(e.dds_FORT.writes[0]))
        self.assertEqual(e.n_feedback_per_iteration, 3)
        self._check_rerecord_states(rec)
        i_w = [i for i, r in enumerate(rec) if r[:2] == ("FORT", "write_ram")][0]
        after = [r for r in rec[i_w + 1:] if r[0] in ("FORT", "FORT.sw", "dds_microwaves.sw")][:3]
        self.assertEqual(after[0][:4], ("FORT", "io_update", 0, "tone"))
        self.assertEqual(after[1], ("FORT", "set", 240e6, a1[0], False))
        self.assertEqual(after[2], ("dds_microwaves.sw", "on"))
        self.assertEqual(e.dds_FORT.p7, ("tone", 240e6, a1[0]))
        self.assertEqual(e.dds_FORT.cfr1, 0)
        self.assertTrue(e.dds_FORT.sw.state)
        self.assertEqual(e.n_atom_loaded_per_iteration, 1)

    def test_loader_two_rerecords_in_one_attempt(self):
        a1, a2 = (0.12, 0.0434, 0.0161), (0.125, 0.0457, 0.0170)
        e, loader, rec, table = self._loader_env(counts=[0] * 200, feedback_script=[a1, a2])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [self._expected_words(a1[1], 0.065, table),
                                             self._expected_words(a2[1], 0.065, table)])
        self.assertEqual(e._tf3_a0, a2[1])
        self.assertEqual(e._tf3_n_rebake, 2)
        self.assertEqual(e._tf3_rb_row[:2], [4, 4])
        self.assertEqual(e._tf3_rb_feedback[:2], [3, 4])
        self.assertEqual(e._tf3_rb_old[:2], [0.04, a1[1]])
        self.assertEqual(e._tf3_rb_new[:2], [a1[1], a2[1]])
        self.assertEqual(e.dds_FORT.ram[4], self._expected_words(a2[1], 0.065, table)[4])
        self._check_rerecord_states(rec)

    def test_loader_feedback_without_change_does_not_rerecord(self):
        e, loader, rec, table = self._loader_env(counts=[0] * 100, feedback_script=[None])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [])
        self.assertEqual((e._tf3_n_rebake, e._tf3_a0, e.n_feedback_per_iteration), (0, 0.04, 3))
        # a change of another level only (science run, holding moved) does not re-record either
        e, loader, rec, table = self._loader_env(counts=[0] * 100, feedback_script=[(0.12, 0.04, 0.0170)])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [])

    def test_loader_recycled_atom_and_no_timeout_do_not_rerecord(self):
        e, loader, rec, table = self._loader_env(recycled=True, feedback_script=[(0.12, 0.05, 0.02)])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [])
        self.assertNotIn("feedback", [r[0] for r in rec])
        self.assertEqual(e.n_atom_loaded_per_iteration, 0)
        e, loader, rec, table = self._loader_env(counts=[0] * 50, feedback_script=[(0.12, 0.05, 0.02)])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [])
        self.assertEqual(e.n_atom_loaded_per_iteration, 1)

    def test_loader_holding_level_uses_amplitudes_2(self):
        a1 = (0.12, 0.0434, 0.04)            # science moved too, holding moved
        e, loader, rec, table = self._loader_env(level=2, counts=[0] * 100, feedback_script=[a1])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [self._expected_words(0.04, 0.065, table)])
        self.assertEqual((e._tf3_a0, e._tf3_rb_old[0], e._tf3_rb_new[0]), (0.04, 0.015, 0.04))
        e, loader, rec, table = self._loader_env(level=2, counts=[0] * 100, feedback_script=[(0.12, 0.05, 0.015)])
        loader(e)
        self.assertEqual(e.dds_FORT.writes, [], "a science-only change must not re-record the holding RAM")

    def test_loader_log_overflow_still_rerecords(self):
        a1, a2 = (0.12, 0.0434, 0.0161), (0.125, 0.0457, 0.0170)
        e, loader, rec, table = self._loader_env(counts=[0] * 200, feedback_script=[a1, a2], cap=1)
        loader(e)
        self.assertEqual(len(e.dds_FORT.writes), 2)
        self.assertEqual(e._tf3_n_rebake, 2)
        self.assertEqual(e._tf3_a0, a2[1])
        self.assertEqual((e._tf3_rb_new, e._tf3_rb_row), ([a1[1]], [4]))

    def test_loader_invalid_new_amplitude_raises(self):
        for bad in ((0.12, 0.0, 0.015), (0.12, 0.18, 0.015)):
            e, loader, rec, table = self._loader_env(counts=[0] * 100, feedback_script=[bad])
            with self.assertRaises(ValueError):
                loader(e)
            self.assertEqual(e.dds_FORT.writes, [])


if __name__ == "__main__":
    unittest.main()
