"""Structural guards on the Node2 PGC beam-balance functions in experiment_functions.py (2026-12-05; protocol
Documents/reports/20261205_node2_pgc_balance/PROTOCOL.md).

science_PGC_balance_13_experiment / science_PGC_balance_24_experiment -> _pgcb_science_host -> @kernel
_pgcb_science_kernel -> load_MOT_and_FORT_until_atom_recycle_pgcb (the PGC-only copy of the step loader). The guards below
compile cleanly when broken:
  1. The loader copy, minus its ### PGCB statements, IS load_MOT_and_FORT_until_atom_recycle (docstring aside); the only
     inserted statements are, in each of its two PGC blocks, 4 apply writes + delay(5 us) directly after the PGC
     cooling-DP set and 4 restore writes + delay(5 us) directly after the PGC light-off pair (no branch or return between).
  2. The kernel copy, minus its ### PGCB statements and with the loader calls renamed, IS
     _science_release_recapture_parity_11_kernel (docstring aside).
  3. Nothing in the block assigns to self.stabilizer_* (a candidate amplitude can never be persisted by the feedback).
  4. Every pgcb_ / bt_ name the host or the kernel appends is created at the run's first point.
  5. The forbidden-override list contains the BT list and the beam, readout, loading and on-chip keys.
  6. The coarse cycle has the reference twice and a length coprime with BT_CONTROL_PERIOD (every arm gets controls).
  7. Helper names carry no "experiment"; entries are not kernels; kernels are.
  8. The calibration interpolation inverts a monotonic curve and refuses non-monotonic curves / out-of-range targets.

Import-safe: nothing is read at import time (the ARTIQ master's repository scan imports every .py file).
"""

import ast
import copy
import math
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"

E13 = "science_PGC_balance_13_experiment"
E24 = "science_PGC_balance_24_experiment"
HOST = "_pgcb_science_host"
FACTOR = "_pgcb_factor_for"
K_COPY = "_pgcb_science_kernel"
K_ORIG = "_science_release_recapture_parity_11_kernel"
L_COPY = "load_MOT_and_FORT_until_atom_recycle_pgcb"
L_ORIG = "load_MOT_and_FORT_until_atom_recycle"
BLOCK_NAMES = ("PGCB_CODE_VERSION", "PGCB_CALIBRATION_PATH", "PGCB_X_MAX", "PGCB_COARSE_FRACTIONS", "PGCB_PAIRS",
               "PGCB_FACTOR_MIN", "PGCB_FACTOR_MAX", "PGCB_ROW_DATASETS", "PGCB_ATTEMPT_DATASETS",
               "PGCB_POINT_DATASETS_KERNEL", "PGCB_FORBIDDEN_OVERRIDE_PREFIXES", E13, E24, HOST, FACTOR, K_COPY, L_COPY)
PGCB_LOCALS = {"arm", "f1", "f2", "f3", "f4"}


def _src(node):
    return ast.unparse(node)


def _is_pgcb(stmt, lines):
    """statements the block adds: those whose source line carries the ### PGCB marker, plus the marked comment groups'
    DDS writes (their marker is on the comment line above, so a DDS write to A1-A4 or delay(5 us) right after it)"""
    line = lines[stmt.lineno - 1]
    if "### PGCB" in line:
        return True
    u = _src(stmt)
    if u.startswith(("self.dds_AOM_A1.set(", "self.dds_AOM_A2.set(", "self.dds_AOM_A3.set(", "self.dds_AOM_A4.set(")) and \
            "stabilizer_AOM_A" in u:
        return True
    if isinstance(stmt, ast.Assign) and all(isinstance(t, ast.Name) and t.id in PGCB_LOCALS for t in stmt.targets):
        return True
    if isinstance(stmt, ast.Expr) and _src(stmt.value).startswith("self.append_to_dataset('pgcb_"):
        return True
    return False


class _Strip(ast.NodeTransformer):
    def __init__(self, lines):
        self.lines = lines

    def generic_visit(self, node):
        super().generic_visit(node)
        for field in ("body", "orelse", "finalbody"):
            seq = getattr(node, field, None)
            if isinstance(seq, list):
                setattr(node, field, [s for s in seq if not _is_pgcb(s, self.lines)])
        return node


class _Rename(ast.NodeTransformer):
    def visit_Call(self, node):
        self.generic_visit(node)
        if isinstance(node.func, ast.Name) and node.func.id == L_COPY:
            node.func.id = L_ORIG
            node.args = node.args[:1]
        return node


def _body_wo_doc(fn):
    body = list(fn.body)
    if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant):
        body = body[1:]
    return body


def _dump_body(stmts):
    return [ast.dump(s, include_attributes=False) for s in stmts]


class PgcBalanceStructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.src = _FUNCTIONS_PATH.read_text(encoding="utf-8")
        cls.lines = cls.src.splitlines()
        cls.tree = ast.parse(cls.src)
        cls.fn = {n.name: n for n in cls.tree.body if isinstance(n, ast.FunctionDef)}
        cls.consts = {}
        for n in cls.tree.body:
            if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                cls.consts[n.targets[0].id] = n

    def _stripped(self, name):
        fn = copy.deepcopy(self.fn[name])
        fn = _Strip(self.lines).visit(fn)
        fn = _Rename().visit(fn)
        return _body_wo_doc(fn)

    def test_names_once_and_registry(self):
        names = []
        for n in self.tree.body:
            if isinstance(n, ast.FunctionDef):
                names.append(n.name)
            elif isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                names.append(n.targets[0].id)
        for name in BLOCK_NAMES:
            self.assertEqual(names.count(name), 1, name)
        for name in (HOST, FACTOR, K_COPY, L_COPY):
            self.assertNotIn("experiment", name)
        for name in (E13, E24, HOST, FACTOR):
            self.assertFalse(any(isinstance(d, ast.Name) and d.id == "kernel" for d in self.fn[name].decorator_list))
        for name in (K_COPY, L_COPY):
            self.assertTrue(any(isinstance(d, ast.Name) and d.id == "kernel" for d in self.fn[name].decorator_list))

    def test_loader_copy_is_the_original_plus_pgc_writes(self):
        self.assertEqual(_dump_body(self._stripped(L_COPY)), _dump_body(_body_wo_doc(self.fn[L_ORIG])))
        self.assertEqual([a.arg for a in self.fn[L_COPY].args.args], ["self", "f1", "f2", "f3", "f4"])

    def test_apply_and_restore_sit_exactly_around_each_pgc_light(self):
        fn = self.fn[L_COPY]
        blocks = [n for n in ast.walk(fn) if isinstance(n, ast.If) and _src(n.test) == "self.do_PGC_after_loading"]
        self.assertEqual(len(blocks), 2)
        apply_re = ["self.dds_AOM_A%d.set(frequency=self.AOM_A%d_freq, amplitude=self.stabilizer_AOM_A%d.amplitude * f%d)"
                    % (k, k, k, k) for k in range(1, 5)]
        restore_re = ["self.dds_AOM_A%d.set(frequency=self.AOM_A%d_freq, amplitude=self.stabilizer_AOM_A%d.amplitude)"
                      % (k, k, k) for k in range(1, 5)]
        for blk in blocks:
            body = [_src(s) for s in blk.body]
            i_set = body.index("self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)")
            self.assertEqual(body[i_set + 1:i_set + 6], apply_re + ["delay(5 * us)"])
            i_pgc = body.index("delay(self.t_PGC_after_loading)")
            self.assertEqual(sorted(body[i_pgc + 1:i_pgc + 3]), sorted(["self.dds_cooling_DP.sw.off()", "self.ttl_repump_switch.on()"]))
            self.assertEqual(body[i_pgc + 3:i_pgc + 8], restore_re + ["delay(5 * us)"])
            between = blk.body[i_set + 6:i_pgc + 3]
            for s in between:
                self.assertFalse(isinstance(s, (ast.Return, ast.Break, ast.Continue, ast.Raise, ast.Try)), _src(s))
                self.assertFalse(any(isinstance(c, (ast.Return, ast.Raise)) for c in ast.walk(s)), _src(s))
            ### the light is off at both write groups: the last cooling-DP switch before the apply is .off() (or none in
            ### this block) and the restore follows the PGC light-off
            self.assertNotIn("self.dds_cooling_DP.sw.on()", body[:i_set + 6])

    def test_kernel_copy_is_the_original_plus_records(self):
        self.assertEqual(_dump_body(self._stripped(K_COPY)), _dump_body(_body_wo_doc(self.fn[K_ORIG])))
        calls = [c for c in ast.walk(self.fn[K_COPY]) if isinstance(c, ast.Call) and isinstance(c.func, ast.Name)]
        self.assertEqual(sum(1 for c in calls if c.func.id == L_COPY), 2)
        self.assertEqual(sum(1 for c in calls if c.func.id == L_ORIG), 0)
        for c in calls:
            if c.func.id == L_COPY:
                self.assertEqual([_src(a) for a in c.args], ["self", "f1", "f2", "f3", "f4"])

    def test_nothing_assigns_to_the_stabilizer(self):
        for name in (E13, E24, HOST, FACTOR, K_COPY, L_COPY):
            for n in ast.walk(self.fn[name]):
                if isinstance(n, (ast.Assign, ast.AugAssign, ast.AnnAssign)):
                    targets = n.targets if isinstance(n, ast.Assign) else [n.target]
                    for t in targets:
                        self.assertFalse(_src(t).startswith("self.stabilizer"), f"{name}: {_src(n)}")
                if isinstance(n, ast.Call) and _src(n.func).startswith("self.stabilizer") and \
                        _src(n.func).split(".")[-1] in ("run", "set_value", "feedback", "set_dds_to_defaults"):
                    self.fail(f"{name}: calls {_src(n.func)}")

    def test_every_appended_name_is_created_at_the_first_point(self):
        def tuple_values(name):
            n = self.consts[name].value
            if isinstance(n, ast.Tuple):
                return {e.value for e in n.elts}
            if isinstance(n, ast.BinOp):              # PGCB_FORBIDDEN = BT_... + (...)
                return set()
            return set()
        created = set()
        for name in ("BT_ROW_DATASETS", "BT_ATTEMPT_DATASETS", "BT_POINT_DATASETS_KERNEL", "BT_POINT_DATASETS_HOST",
                     "PGCB_ROW_DATASETS", "PGCB_ATTEMPT_DATASETS", "PGCB_POINT_DATASETS_KERNEL"):
            created |= tuple_values(name)
        appended = set()
        for name in (HOST, K_COPY):
            for c in ast.walk(self.fn[name]):
                if isinstance(c, ast.Call) and _src(c.func).endswith("append_to_dataset") and c.args and \
                        isinstance(c.args[0], ast.Constant) and str(c.args[0].value).startswith(("bt_", "pgcb_")):
                    appended.add(c.args[0].value)
        for c in ast.walk(self.fn[HOST]):           # the per-point host records are appended from a literal tuple loop
            if isinstance(c, ast.For) and isinstance(c.iter, ast.Tuple) and any(
                    isinstance(x, ast.Call) and _src(x.func).endswith("append_to_dataset") for x in ast.walk(c)):
                for e in c.iter.elts:
                    if isinstance(e, ast.Tuple) and isinstance(e.elts[0], ast.Constant):
                        appended.add(e.elts[0].value)
        self.assertTrue(appended)
        self.assertEqual(appended - created, set())
        host_src = _src(self.fn[HOST])
        for key in ("PGCB_ROW_DATASETS", "PGCB_ATTEMPT_DATASETS", "PGCB_POINT_DATASETS_KERNEL", "BT_ROW_DATASETS"):
            self.assertIn(key, host_src)

    def test_forbidden_overrides(self):
        n = self.consts["PGCB_FORBIDDEN_OVERRIDE_PREFIXES"].value
        self.assertIsInstance(n, ast.BinOp)
        self.assertEqual(_src(n.left), "BT_FORBIDDEN_OVERRIDE_PREFIXES")
        extra = {e.value for e in n.right.elts}
        for key in ("AOM_A", "PGC_and_RO_with_on_chip_beams", "t_recooling_after_first_shot", "t_SPCM_first_shot",
                    "single_atom_threshold", "max_loading_rounds", "t_MOT_dissipation", "AY_volts_MOT"):
            self.assertIn(key, extra)
        bt = {e.value for e in self.consts["BT_FORBIDDEN_OVERRIDE_PREFIXES"].value.elts}
        for key in ("p_AOM_A", "set_point_PD", "p_cooling_DP_", "f_cooling_DP_", "t_PGC_after_loading", "do_PGC_after_loading",
                    "AY_volts_PGC", "best_852", "set_point_FORT_"):
            self.assertIn(key, bt)

    def test_coarse_cycle_balanced(self):
        fr = [e.value if isinstance(e, ast.Constant) else -e.operand.value for e in self.consts["PGCB_COARSE_FRACTIONS"].value.elts]
        period = self.consts["BT_CONTROL_PERIOD"].value.value
        slot = self.consts["BT_CONTROL_SLOT"].value.value
        self.assertEqual(fr.count(0.0), 2)
        self.assertEqual(sorted(x for x in fr if x != 0.0), [-1.0, -0.5, 0.5, 1.0])
        self.assertEqual(math.gcd(len(fr), period), 1)
        n = len(fr) * period
        ctl = [i % len(fr) for i in range(n) if i % period == slot]
        self.assertEqual(sorted(ctl), list(range(len(fr))))

    def test_factor_interpolation(self):
        ns = {"math": math}
        exec(compile(ast.Module(body=[self.fn[FACTOR]], type_ignores=[]), "pgcb", "exec"), ns)
        f = ns[FACTOR]
        curve = {"factor": [0.6, 0.8, 1.0, 1.2, 1.4], "rel": [0.40, 0.66, 1.0, 1.36, 1.70]}
        self.assertAlmostEqual(f(curve, 1.0), 1.0)
        self.assertAlmostEqual(f(curve, 1.18), 1.1)
        self.assertAlmostEqual(f(curve, 0.83), 0.9)
        with self.assertRaises(ValueError):
            f(curve, 1.9)
        with self.assertRaises(ValueError):
            f({"factor": [0.6, 0.8, 1.0, 1.2], "rel": [0.4, 0.7, 0.6, 1.3]}, 1.0)

    def test_exact_write_counts(self):
        def count(name):
            return sum(1 for c in ast.walk(self.fn[name]) if isinstance(c, ast.Call) and _src(c.func).startswith(
                ("self.dds_AOM_A1.set", "self.dds_AOM_A2.set", "self.dds_AOM_A3.set", "self.dds_AOM_A4.set")))
        self.assertEqual(count(L_COPY), 16)          # 2 blocks x (4 apply + 4 restore)
        self.assertEqual(count(L_ORIG), 0)
        self.assertEqual(count(K_COPY), 0)

    def test_init_flag_after_the_kernel_and_amplitude_refusal(self):
        body = self.fn[HOST].body
        src = [_src(s) for s in body]
        i_kernel = next(i for i, u in enumerate(src) if u == K_COPY + "(self)")
        i_flag = next(i for i, u in enumerate(src) if u == "self._pgcb_initialized = True")
        self.assertEqual(i_flag, i_kernel + 1)
        inner = [_src(n) for n in ast.walk(self.fn[HOST]) if isinstance(n, ast.Assign)]
        self.assertEqual(sum(1 for u in inner if u == "self._pgcb_initialized = True"), 1)
        i_check = next(i for i, u in enumerate(src) if "max_ampl" in u)
        self.assertLess(i_check, i_kernel)
        self.assertIn("raise ValueError", src[i_check])
        self.assertIn("repump", _src(self.fn[HOST]))

    def test_host_checks(self):
        u = _src(self.fn[HOST])
        for frag in ("which_node", "'bob'", "dummy_variable", "PGCB_X_MAX", "scan_variable2", "do_PGC_after_loading",
                     "PGC_and_RO_with_on_chip_beams", "PGCB_FORBIDDEN_OVERRIDE_PREFIXES", "PGCB_CALIBRATION_PATH",
                     "PGCB_FACTOR_MIN", "_pgcb_x_max", "pgcb_calibration_sha256"):
            self.assertIn(frag, u)


if __name__ == "__main__":
    unittest.main()
