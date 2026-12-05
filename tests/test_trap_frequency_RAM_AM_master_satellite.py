"""Structural guards on the FORT trap-frequency RAM-AM functions in experiment_functions.py (2026-12-04).

trap_frequency_RAM_AM_science_experiment / trap_frequency_RAM_AM_holding_experiment are host entry points that call
_trap_frequency_RAM_AM_host and the kernel _trap_frequency_RAM_AM_kernel, with the pure helpers tf_ram_plan and
tf_ram_table. The mistakes pinned below COMPILE CLEANLY:

  1. A scanned or overridden FORT set point never reaches the loop unless the kernel writes
     stabilizer_FORT.set_points[1] and [2] BEFORE the feedback.
  2. set_profile_ram defaults to profile 0 while the profile pins sit at 7, and its default mode is ramp-up (one pass).
  3. Any IO_UPDATE on the FORT's Urukul board between the RAM entry and the exit restarts the playback: the only
     statement between the entry set and the exit is the window delay.
  4. The exit must apply CFR1 RAM-off and the single tone in ONE IO_UPDATE: set_cfr1(ram_enable=0) immediately
     followed by the single-tone set (the reverse order leaves the FORT dark).
  5. The RAM load blanks the FORT: its RF switch is off from before the load until after the single tone is back.
  6. A write_ram longer than ~500 words underflows on this core (CPU ~0.71 us per word against 0.536 us of timeline).
  7. The RAM table layout must not depend on which end of the profile range write_ram fills first.
  8. Every tf_* name the kernel or the host appends is created at the run's first point, or the append raises.
  9. No FORT amplitude from a p_* attribute (the feedback-corrected power stays).
 10. The helpers carry no "experiment" in their names (the GVS registry takes every such function).

Import-safe: nothing is read at import time (the ARTIQ master's repository scan imports every .py file).
"""

import ast
import math
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"

SCIENCE = "trap_frequency_RAM_AM_science_experiment"
HOLDING = "trap_frequency_RAM_AM_holding_experiment"
HOST = "_trap_frequency_RAM_AM_host"
KERNEL = "_trap_frequency_RAM_AM_kernel"
PLAN = "tf_ram_plan"
TABLE = "tf_ram_table"


def _is_kernel(fn):
    return any(isinstance(d, ast.Name) and d.id == "kernel" for d in fn.decorator_list)


def _call_name(node):
    """'self.dds_FORT.set_cfr1' for a Call node, else None."""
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


def _kw(call, name):
    for k in call.keywords:
        if k.arg == name:
            return k.value
    return None


class TrapFrequencyRamAmStructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.src = _FUNCTIONS_PATH.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.src)
        cls.fns = {}
        cls.dups = []
        for node in cls.tree.body:
            if isinstance(node, ast.FunctionDef):
                if node.name in cls.fns:
                    cls.dups.append(node.name)
                cls.fns[node.name] = node
        cls.consts = {}
        for node in cls.tree.body:
            if (isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
                    and node.targets[0].id.startswith("TF_")):
                cls.consts[node.targets[0].id] = ast.literal_eval(node.value)
        # the pure helpers, executed from their source with only math in scope
        ns = {"math": math}
        ns.update(cls.consts)
        for name in (PLAN, TABLE):
            exec(compile(ast.Module(body=[cls.fns[name]], type_ignores=[]), str(_FUNCTIONS_PATH), "exec"), ns)
        cls.plan = staticmethod(ns[PLAN])
        cls.table = staticmethod(ns[TABLE])
        cls.kernel = cls.fns[KERNEL]
        cls.calls = [n for n in ast.walk(cls.kernel) if isinstance(n, ast.Call)]

    def test_functions_exist_once_host_entries_are_not_kernels(self):
        for name in (SCIENCE, HOLDING, HOST, KERNEL, PLAN, TABLE):
            self.assertIn(name, self.fns)
            self.assertNotIn(name, self.dups)
        for name in (SCIENCE, HOLDING, HOST, PLAN, TABLE):
            self.assertFalse(_is_kernel(self.fns[name]), name)
        self.assertTrue(_is_kernel(self.kernel))
        for name in (HOST, KERNEL, PLAN, TABLE):
            self.assertNotIn("experiment", name)

    def test_set_points_written_before_the_feedback(self):
        body = self.kernel.body
        feedback = [i for i, s in enumerate(body)
                    if any(_call_name(n) == "run_feedback_and_record_FORT_MM_power" for n in ast.walk(s))]
        self.assertEqual(len(feedback), 1)
        written = {}
        for i, s in enumerate(body):
            if (isinstance(s, ast.Assign) and isinstance(s.targets[0], ast.Subscript)
                    and ast.unparse(s.targets[0].value) == "self.stabilizer_FORT.set_points"):
                written[ast.literal_eval(s.targets[0].slice)] = (i, ast.unparse(s.value))
        self.assertEqual(written[1][1], "self.set_point_FORT_APD_science")
        self.assertEqual(written[2][1], "self.set_point_FORT_APD_holding")
        self.assertLess(max(written[1][0], written[2][0]), feedback[0])

    def test_every_set_profile_ram_is_profile_7_continuous_recirculate(self):
        calls = [c for c in self.calls if _call_name(c) == "self.dds_FORT.set_profile_ram"]
        self.assertEqual(len(calls), 3)  # load, control entry, modulated entry
        for c in calls:
            self.assertEqual(ast.unparse(_kw(c, "profile")), "7")
            self.assertEqual(ast.unparse(_kw(c, "mode")), "TF_RAM_MODE_CONT_RAMPUP")
        self.assertEqual(self.consts["TF_RAM_MODE_CONT_RAMPUP"], 4)

    def _loop_body(self):
        tries = [n for n in ast.walk(self.kernel) if isinstance(n, ast.Try)]
        self.assertEqual(len(tries), 1)
        loops = [s for s in tries[0].body if isinstance(s, ast.While)]
        self.assertEqual(len(loops), 1)
        return tries[0], loops[0].body

    def test_only_the_window_delay_sits_between_entry_and_exit(self):
        _, body = self._loop_body()
        src = [ast.unparse(s) for s in body]
        entry = [i for i, s in enumerate(src) if s == "self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)"]
        self.assertEqual(len(entry), 1)
        i = entry[0]
        self.assertEqual(src[i - 1], "self.dds_FORT.set_cfr1(ram_enable=1, ram_destination=RAM_DEST_ASF)")
        self.assertTrue(src[i - 2].startswith("if is_control:"))
        self.assertEqual(src[i + 1], "delay_mu(self._tf_window_mu)")
        self.assertEqual(src[i + 2], "self.dds_FORT.set_cfr1(ram_enable=0)")
        self.assertEqual(src[i + 3],
                         "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])")
        # the entry branch holds the two set_profile_ram calls only, control first
        branch = body[i - 2]
        self.assertEqual(len(branch.body), 1)
        self.assertEqual(len(branch.orelse), 1)
        self.assertIn("start=0, end=self._tf_ctrl_end", ast.unparse(branch.body[0]))
        self.assertIn("start=self._tf_mod_start, end=self._tf_mod_end", ast.unparse(branch.orelse[0]))
        # one entry, one exit in the loop: nothing else enables or disables the RAM there
        cfr1 = [n for s in body for n in ast.walk(s) if _call_name(n) == "self.dds_FORT.set_cfr1"]
        self.assertEqual(len(cfr1), 2)

    def test_finally_restores_the_single_tone(self):
        tr, _ = self._loop_body()
        src = [ast.unparse(s) for s in tr.finalbody]
        k = src.index("self.dds_FORT.set_cfr1(ram_enable=0)")
        self.assertEqual(src[k + 1],
                         "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])")
        self.assertEqual(src[0], "self.core.break_realtime()")

    def test_ram_load_happens_with_the_FORT_switch_off(self):
        src = [ast.unparse(s) for s in self.kernel.body]
        off = src.index("self.dds_FORT.sw.off()")
        io = src.index("self.dds_FORT.cpld.io_update.pulse_mu(8)")
        wr = src.index("self.dds_FORT.write_ram(ram_words)")
        st = src.index("self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)")
        on = src.index("self.dds_FORT.sw.on()", st)
        self.assertLess(off, io)
        self.assertLess(io, wr)
        self.assertLess(wr, st)
        self.assertEqual(on, st + 1)
        self.assertNotIn("self.dds_FORT.sw.on()", src[off + 1:st])
        self.assertIn("self.AllSPCMs_RO2 = 0", src[on + 1:on + 3])
        writes = [c for c in self.calls if _call_name(c) == "self.dds_FORT.write_ram"]
        self.assertEqual(len(writes), 1)

    def test_word_budget(self):
        c = self.consts
        self.assertLessEqual(2 * c["TF_N_CONST_WORDS"] + c["TF_N_MOD_WORDS_MAX"], 384)
        self.assertGreaterEqual(c["TF_MIN_WORDS_PER_PERIOD"], 16)
        self.assertEqual(c["TF_CONTROL_SLOT"] < c["TF_CONTROL_PERIOD"], True)

    def test_ram_plan_over_the_scan_range(self):
        t = 4e-9
        f = 5e3
        while f <= 1e6:
            P, Nm, M, fa = self.plan(f, t)
            self.assertAlmostEqual(fa, P / (Nm * M * t), delta=1e-9 * fa)
            self.assertLess(abs(fa / f - 1.0), 1e-3, f)
            self.assertLessEqual(Nm, self.consts["TF_N_MOD_WORDS_MAX"])
            self.assertGreaterEqual(Nm / P, self.consts["TF_MIN_WORDS_PER_PERIOD"])
            self.assertTrue(1 <= M <= 65535)
            self.assertIsInstance(M, int)
            f *= 1.0137

    def test_ram_table_layout_is_order_agnostic(self):
        n_c = self.consts["TF_N_CONST_WORDS"]
        for P, Nm in ((1, 360), (1, 119), (3, 94), (4, 96)):
            tab = self.table(P, Nm)
            self.assertEqual(len(tab), 2 * n_c + Nm)
            self.assertEqual(tab[:n_c], [0.0] * n_c)
            self.assertEqual(tab[-n_c:], [0.0] * n_c)
            rev = tab[::-1]
            self.assertEqual(rev[:n_c], [0.0] * n_c)
            for j in range(Nm):
                self.assertAlmostEqual(rev[n_c + j], -tab[n_c + j], places=12)
            self.assertAlmostEqual(sum(tab[n_c:n_c + Nm]), 0.0, places=9)
            self.assertAlmostEqual(max(tab), math.sin(math.pi / 2), delta=1 - math.cos(math.pi * P / Nm))

    def test_every_tf_dataset_is_created_at_the_first_point(self):
        created = set(self.consts["TF_POINT_DATASETS_HOST"]) | set(self.consts["TF_POINT_DATASETS_KERNEL"])
        appended = set()
        for name in (HOST, KERNEL):
            for n in ast.walk(self.fns[name]):
                if _call_name(n) == "self.append_to_dataset" and isinstance(n.args[0], ast.Constant):
                    appended.add(n.args[0].value)
        host_keys = set()
        for n in ast.walk(self.fns[HOST]):
            if isinstance(n, ast.Tuple) and n.elts and isinstance(n.elts[0], ast.Constant) \
                    and isinstance(n.elts[0].value, str) and n.elts[0].value.startswith("tf_"):
                host_keys.add(n.elts[0].value)
        tf_appended = {a for a in appended if a.startswith("tf_")} | {k for k in host_keys if k.endswith("_of_point")}
        self.assertTrue(tf_appended)
        self.assertLessEqual(tf_appended, created)
        self.assertEqual(set(self.consts["TF_POINT_DATASETS_KERNEL"]),
                         {a for a in appended if a.startswith("tf_")})

    def test_FORT_amplitudes_never_come_from_p_attributes(self):
        for c in self.calls:
            if _call_name(c) == "self.dds_FORT.set":
                amp = _kw(c, "amplitude")
                if amp is None:
                    self.assertEqual(ast.unparse(_kw(c, "ram_destination")), "RAM_DEST_ASF")
                    continue
                text = ast.unparse(amp)
                self.assertTrue(text.startswith("self.stabilizer_FORT.") or text == "amp", text)
                self.assertNotIn(".p_", text)


if __name__ == "__main__":
    unittest.main()
