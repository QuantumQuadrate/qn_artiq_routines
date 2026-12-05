"""Structural guards on the FORT trap-frequency RAM-AM v2 functions in experiment_functions.py (2026-12-04).

v2 = v1 (trap_frequency_RAM_AM_{science,holding}_experiment, deployed 03:13 and unchanged) plus a per-point no-atom check
of the RAM path: trap_frequency_RAM_AM_{science,holding}_2_experiment -> _trap_frequency_RAM_AM_2_host ->
@kernel _trap_frequency_RAM_AM_2_kernel. The guards below compile cleanly when broken:

  1. v1 stays byte-identical (pinned hash of its source segments) and no v1 name is defined twice or redefined by v2.
  2. The v2 kernel IS the v1 kernel plus exactly the check block (before 'self.AllSPCMs_RO2 = 0') and four appends.
  3. The check's RAM entry and exit are the rows' own calls (modulated words, profile 7, continuous recirculate; RAM off
     plus the science single tone in one IO_UPDATE), and its finally block leaves single tone at loading with RAM off.
  4. Inside the check window only Sampler reads happen (any Urukul, DDS or TTL event there would restart the RAM).
  5. Every tf_ / tf2_ name the v2 host or kernel appends is created at the run's first point.
  6. The helpers carry no "experiment" in their names (the GVS registry takes every such function).

Import-safe: nothing is read at import time (the ARTIQ master's repository scan imports every .py file).
"""

import ast
import hashlib
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"

V1_NAMES = (
    "TF_RAM_MODE_CONT_RAMPUP", "TF_N_CONST_WORDS", "TF_N_MOD_WORDS_MAX", "TF_MIN_WORDS_PER_PERIOD", "TF_CONTROL_PERIOD",
    "TF_CONTROL_SLOT", "TF_DWELL_S", "TF_EXIT_LEAD_MU", "TF_CODE_VERSION", "TF_POINT_DATASETS_HOST",
    "TF_POINT_DATASETS_KERNEL", "tf_ram_plan", "tf_ram_table", "trap_frequency_RAM_AM_science_experiment",
    "trap_frequency_RAM_AM_holding_experiment", "_trap_frequency_RAM_AM_host", "_trap_frequency_RAM_AM_kernel",
)
### sha256 of the v1 source segments of V1_NAMES joined by "\n", as deployed 2026-12-04 03:13:43 (file sha 0568d73f...)
V1_SEGMENTS_SHA256 = "db6c70e534fd6aead67e0d7828303113129fe74c4774239c3265701a70acc50c"
SCIENCE2 = "trap_frequency_RAM_AM_science_2_experiment"
HOLDING2 = "trap_frequency_RAM_AM_holding_2_experiment"
HOST2 = "_trap_frequency_RAM_AM_2_host"
KERNEL2 = "_trap_frequency_RAM_AM_2_kernel"
KERNEL1 = "_trap_frequency_RAM_AM_kernel"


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


def _top_name(node):
    if isinstance(node, ast.FunctionDef):
        return node.name
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        return node.targets[0].id
    return None


def _body_wo_doc(fn):
    body = list(fn.body)
    if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant) \
            and isinstance(body[0].value.value, str):
        body = body[1:]
    return body


class TrapFrequencyRamAm2StructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.src = _FUNCTIONS_PATH.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.src)
        cls.defs = {}
        cls.counts = {}
        for node in cls.tree.body:
            name = _top_name(node)
            if name:
                cls.counts[name] = cls.counts.get(name, 0) + 1
                cls.defs[name] = node
        cls.consts = {k: ast.literal_eval(v.value) for k, v in cls.defs.items()
                      if isinstance(v, ast.Assign) and (k.startswith("TF_") or k.startswith("TF2_"))}
        cls.k2 = cls.defs[KERNEL2]
        cls.k1 = cls.defs[KERNEL1]

    def test_v1_is_unchanged_and_defined_once(self):
        segments = []
        for name in V1_NAMES:
            self.assertEqual(self.counts.get(name), 1, name)
            segments.append(ast.get_source_segment(self.src, self.defs[name], padded=True))
        digest = hashlib.sha256("\n".join(segments).encode("utf-8")).hexdigest()
        self.assertEqual(digest, V1_SEGMENTS_SHA256)

    def test_v2_functions_exist_once_host_entries_are_not_kernels(self):
        for name in (SCIENCE2, HOLDING2, HOST2, KERNEL2):
            self.assertEqual(self.counts.get(name), 1, name)
        for name in (SCIENCE2, HOLDING2, HOST2):
            self.assertFalse(_is_kernel(self.defs[name]), name)
        self.assertTrue(_is_kernel(self.k2))
        for name in (HOST2, KERNEL2):
            self.assertNotIn("experiment", name)
        self.assertEqual(ast.unparse(_body_wo_doc(self.defs[SCIENCE2])[0]), "_trap_frequency_RAM_AM_2_host(self, 1)")
        self.assertEqual(ast.unparse(_body_wo_doc(self.defs[HOLDING2])[0]), "_trap_frequency_RAM_AM_2_host(self, 2)")
        self.assertIn("_trap_frequency_RAM_AM_2_kernel(self)", ast.unparse(self.defs[HOST2]))
        self.assertNotIn("_trap_frequency_RAM_AM_kernel(self)", ast.unparse(self.defs[HOST2]))

    def _check_range(self):
        body = _body_wo_doc(self.k2)
        src = [ast.unparse(s) for s in body]
        i0 = src.index("bins = [0.0] * 16")
        i_ro2 = src.index("self.AllSPCMs_RO2 = 0")
        self.assertIsInstance(body[i0 + 4], ast.Try)
        self.assertEqual(src[i_ro2 - 1], "delay(1 * ms)")
        self.assertEqual(i_ro2 - 1, i0 + 5)
        return body, src, i0, i_ro2

    def test_v2_kernel_is_v1_plus_the_check_block_and_four_appends(self):
        body, src, i0, i_ro2 = self._check_range()
        rest = body[:i0] + body[i_ro2:]
        tail = [ast.unparse(s) for s in rest[-4:]]
        self.assertEqual(tail, ["self.append_to_dataset('tf2_APD_before_exit_V_of_point', v_before)",
                                "self.append_to_dataset('tf2_APD_after_exit_V_of_point', v_after)",
                                "self.append_to_dataset('tf2_APD_in_window_V_of_point', v_window)",
                                "self.append_to_dataset('tf2_APD_bins_V_of_point', bins)"])
        rest = rest[:-4]
        v1 = _body_wo_doc(self.k1)
        self.assertEqual(len(rest), len(v1))
        for a, b in zip(rest, v1):
            self.assertEqual(ast.dump(a), ast.dump(b), ast.unparse(a)[:120])

    def test_check_block_order_entry_exit_and_finally(self):
        body, src, i0, _ = self._check_range()
        tr = body[i0 + 4]
        s = [ast.unparse(x) for x in tr.body]
        expect = [
            "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])",
            "self.dds_FORT.sw.on()",
            "delay(1 * ms)",
        ]
        self.assertEqual(s[:3], expect)
        self.assertTrue(s[3].startswith("for i in range(TF2_N_APD_CHECK):"))
        self.assertEqual(s[4], "v_before /= TF2_N_APD_CHECK")
        self.assertEqual(s[5], "if level == 2:\n    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])")
        self.assertEqual(s[6], "delay(self._tf_dwell)")
        self.assertEqual(s[7], "self.dds_FORT.set_profile_ram(start=self._tf_mod_start, end=self._tf_mod_end, step=self._tf_step, "
                               "profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)")
        self.assertEqual(s[8], "self.dds_FORT.set_cfr1(ram_enable=1, ram_destination=RAM_DEST_ASF)")
        self.assertEqual(s[9], "self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)")
        self.assertEqual(s[10], "t_entry = now_mu()")
        self.assertTrue(s[11].startswith("for j in range(self._tf2_n_strobe):"))
        self.assertEqual(s[12], "at_mu(t_entry + self._tf2_exit_at_mu)")
        self.assertEqual(s[13], "self.dds_FORT.set_cfr1(ram_enable=0)")
        self.assertEqual(s[14], "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])")
        self.assertEqual(s[15], "delay(1 * ms)")
        self.assertTrue(s[16].startswith("for i in range(TF2_N_APD_CHECK):"))
        f = [ast.unparse(x) for x in tr.finalbody]
        self.assertEqual(f, ["self.core.break_realtime()", "delay(1 * ms)", "self.dds_FORT.set_cfr1(ram_enable=0)",
                             "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)"])
        # the rows' entry (modulated branch) and exit are the same calls
        loop = next(n for n in ast.walk(self.k2) if isinstance(n, ast.While))
        row = "\n".join(ast.unparse(x) for x in loop.body)
        for line in (s[7], s[8], s[9], s[13], s[14]):
            self.assertIn(line.replace("\n", " "), row.replace("\n", " ").replace("  ", " ")
                          .replace("step=self._tf_step,                                              profile=7", "step=self._tf_step, profile=7"))

    def test_only_sampler_reads_inside_the_check_window(self):
        body, src, i0, _ = self._check_range()
        tr = body[i0 + 4]
        strobe = tr.body[11]
        self.assertIsInstance(strobe, ast.For)
        calls = {_call_name(n) for n in ast.walk(strobe) if isinstance(n, ast.Call)}
        self.assertEqual(calls, {"at_mu", "self.sampler1.sample", "self.sampler0.sample", "range"})
        # between the entry set and the exit: only the strobe loop and the at_mu to the exit time
        i_entry = 9
        i_exit = 13
        between = tr.body[i_entry + 1:i_exit]
        self.assertEqual([type(x).__name__ for x in between], ["Assign", "For", "Expr"])

    def test_every_appended_tf_name_is_created_at_the_first_point(self):
        created = set(self.consts["TF_POINT_DATASETS_HOST"]) | set(self.consts["TF_POINT_DATASETS_KERNEL"]) \
            | set(self.consts["TF2_POINT_DATASETS_HOST"]) | set(self.consts["TF2_POINT_DATASETS_KERNEL"])
        host_src = ast.unparse(self.defs[HOST2])
        self.assertIn("TF_POINT_DATASETS_HOST + TF_POINT_DATASETS_KERNEL + TF2_POINT_DATASETS_HOST + "
                      "TF2_POINT_DATASETS_KERNEL", host_src)
        appended = set()
        for n in ast.walk(self.k2):
            if _call_name(n) == "self.append_to_dataset" and isinstance(n.args[0], ast.Constant):
                appended.add(n.args[0].value)
        for n in ast.walk(self.defs[HOST2]):
            if isinstance(n, ast.Tuple) and n.elts and isinstance(n.elts[0], ast.Constant) \
                    and isinstance(n.elts[0].value, str) and n.elts[0].value.endswith("_of_point"):
                appended.add(n.elts[0].value)
        tf = {a for a in appended if a.startswith("tf_") or a.startswith("tf2_")}
        self.assertTrue(tf)
        self.assertLessEqual(tf, created)
        self.assertEqual(set(self.consts["TF2_POINT_DATASETS_KERNEL"]),
                         {a for a in appended if a.startswith("tf2_") and a in self.consts["TF2_POINT_DATASETS_KERNEL"]})

    def test_strobe_constants(self):
        c = self.consts
        self.assertEqual(c["TF2_N_STROBE"] % c["TF2_N_BINS"], 0)
        self.assertEqual(c["TF2_N_BINS"], 16)
        self.assertGreaterEqual(c["TF2_STROBE_MIN_SPACING_MU"], 100000)
        self.assertGreaterEqual(c["TF2_STROBE_LEAD_MU"], 1000)


if __name__ == "__main__":
    unittest.main()
