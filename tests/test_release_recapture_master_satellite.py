"""Structural guards on the baseline-temperature release-recapture functions in experiment_functions.py (2026-12-04).

science_release_recapture_parity_11_experiment, holding_release_recapture_MWRFm11_2_experiment and the separate wait
diagnostic holding_release_recapture_wait_MWRFm11_2_experiment -> _bt_release_recapture_host -> one of two kernels
(Documents/reports/20261204_baseline_temperature/PROTOCOL.md). The guards below compile cleanly when broken:

  1. Science: the kernel's measurement loop, minus its ### BT statements and the release slot, IS
     atom_photon_parity_11_AllSPCM_experiment's loop minus the excitation-attempt loop and `self.measurement -= 1`; the slot
     is the attempt's first two statements plus the excitation trace's delay(5 * us) before its FORT switch-off; the only
     FORT calls in the loop are the release switch pair.
  2. Holding: the loop from ttl_exc0_switch.on() through the m11 DDS write + 2 us IS holding_echo_DD_MWRFm11_experiment's
     A-shot prefix (MW01 on, POW 0); the next block IS its first MW+RF pi/2 (first_on, first_mu = t_half_mu); then the
     release block, delay_mu(T_mu), the exit to science, delay(2 * us), delay(0.1 * ms), second_shot -- no blow-away.
  3. Release blocks: the FORT switch pair sits inside `if not is_control`, the interval delay_mu(self._bt_release_mu) is
     played by every row (control rows wait with the FORT on), nothing else inside the interval.
  4. Every bt_ name the host or a kernel appends is created at the run's first point; no helper name contains
     "experiment" (the GVS registry takes every such function); no name of the block is defined twice in the file.

Import-safe: nothing is read at import time (the ARTIQ master's repository scan imports every .py file).
"""

import ast
import copy
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"

SCIENCE = "science_release_recapture_parity_11_experiment"
HOLDING = "holding_release_recapture_MWRFm11_2_experiment"
WAIT = "holding_release_recapture_wait_MWRFm11_2_experiment"
HOST = "_bt_release_recapture_host"
K_SCI = "_science_release_recapture_parity_11_kernel"
K_HOLD = "_holding_release_recapture_MWRFm11_2_kernel"
P11 = "atom_photon_parity_11_AllSPCM_experiment"
DD = "holding_echo_DD_MWRFm11_experiment"
HRR = "holding_release_recapture_MWRFm11_experiment"
BLOCK_NAMES = ("BT_CONTROL_PERIOD", "BT_CONTROL_SLOT", "BT_MIN_RELEASE_S", "BT_MAX_RELEASE_S", "BT_MAX_WAIT_S",
               "BT_MIN_POST_S", "BT_MAX_POST_S", "BT_CODE_VERSION", "BT_ROW_DATASETS", "BT_ATTEMPT_DATASETS",
               "BT_POINT_DATASETS_KERNEL", "BT_POINT_DATASETS_HOST", "BT_FORBIDDEN_OVERRIDE_PREFIXES",
               SCIENCE, HOLDING, WAIT, HOST, K_SCI, K_HOLD)
BT_LOCALS = {"is_control", "loads_before", "gate", "t_release", "release_mu", "a_fb0", "a_fb1", "a_fb2"}
RELEASE_BLOCK = ("if self._bt_release_mu > 0:\n    if not is_control:\n        self.dds_FORT.sw.off()\n"
                 "    delay_mu(self._bt_release_mu)\n    if not is_control:\n        self.dds_FORT.sw.on()")


def _dump(node):
    return ast.dump(node, include_attributes=False)


def _src(node):
    return ast.unparse(node)


def _loop_of(fn):
    return next(n for n in ast.walk(fn) if isinstance(n, ast.While) and _src(n.test).startswith("self.measurement"))


def _is_bt(stmt):
    """statements the block adds for records or for the release-slot bookkeeping"""
    if isinstance(stmt, ast.Assign) and all(isinstance(t, ast.Name) and t.id in BT_LOCALS for t in stmt.targets):
        return True
    if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call):
        u = _src(stmt.value)
        if u.startswith("self.append_to_dataset('bt_") or u == "delay_mu(self._bt_wait_mu)":
            return True
    if isinstance(stmt, ast.If) and ("_bt_release_mu" in _src(stmt.test) or _src(stmt.test) == "not is_control"):
        return True
    if isinstance(stmt, ast.If) and _src(stmt.test) == "not self.in_health_check" and all(
            isinstance(s, ast.Expr) and _src(s).startswith(("self.append_to_dataset('bt_", "self.core.break_realtime()"))
            for s in stmt.body):
        return True
    return False


class _Strip(ast.NodeTransformer):
    def generic_visit(self, node):
        super().generic_visit(node)
        for field in ("body", "orelse", "finalbody"):
            seq = getattr(node, field, None)
            if isinstance(seq, list):
                setattr(node, field, [s for s in seq if not _is_bt(s)])
        return node


def _prefix(body):
    """loop statements from ttl_exc0_switch.on() through the m11 DDS write and the statement after it"""
    out, on = [], False
    for k, s in enumerate(body):
        u = _src(s)
        if u.startswith("self.ttl_exc0_switch.on()"):
            on = True
        if on:
            out.append(s)
            if u.startswith("self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds"):
                out.append(body[k + 1])
                return out, k + 2
    return out, None


class ReleaseRecaptureStructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.src = _FUNCTIONS_PATH.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.src)
        cls.fn = {n.name: n for n in cls.tree.body if isinstance(n, ast.FunctionDef)}

    # ---------------------------------------------------------------------------------------------------- names
    def test_block_names_defined_once_and_helpers_not_registered(self):
        names = []
        for n in self.tree.body:
            if isinstance(n, ast.FunctionDef):
                names.append(n.name)
            elif isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                names.append(n.targets[0].id)
        for name in BLOCK_NAMES:
            self.assertEqual(names.count(name), 1, name)
        for name in (HOST, K_SCI, K_HOLD):
            self.assertNotIn("experiment", name)
        for name in (SCIENCE, HOLDING, WAIT):
            self.assertFalse(any(isinstance(d, ast.Name) and d.id == "kernel" for d in self.fn[name].decorator_list))
        for name in (K_SCI, K_HOLD):
            self.assertTrue(any(isinstance(d, ast.Name) and d.id == "kernel" for d in self.fn[name].decorator_list))

    def test_every_appended_bt_name_is_created_at_the_first_point(self):
        created = set()
        for n in self.tree.body:
            if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) and n.targets[0].id in (
                    "BT_ROW_DATASETS", "BT_ATTEMPT_DATASETS", "BT_POINT_DATASETS_KERNEL", "BT_POINT_DATASETS_HOST"):
                created |= {e.value for e in n.value.elts}
        appended = set()
        for name in (HOST, K_SCI, K_HOLD):
            for c in ast.walk(self.fn[name]):
                if isinstance(c, ast.Call) and _src(c.func).endswith("append_to_dataset") and c.args and \
                        isinstance(c.args[0], ast.Constant) and str(c.args[0].value).startswith("bt_"):
                    appended.add(c.args[0].value)
        host_tuple_keys = set()
        for c in ast.walk(self.fn[HOST]):
            if isinstance(c, ast.Tuple) and len(c.elts) == 2 and isinstance(c.elts[0], ast.Constant) and \
                    str(c.elts[0].value).startswith("bt_") and str(c.elts[0].value).endswith("_of_point"):
                host_tuple_keys.add(c.elts[0].value)
        self.assertTrue(appended)
        self.assertEqual(sorted((appended | host_tuple_keys) - created), [])

    # ---------------------------------------------------------------------------------------------------- science
    def test_science_loop_is_parity_11_minus_attempts(self):
        p11 = copy.deepcopy(_loop_of(self.fn[P11]))
        for s in ast.walk(p11):
            for field in ("body", "orelse"):
                seq = getattr(s, field, None)
                if isinstance(seq, list):
                    setattr(s, field, [x for x in seq if not isinstance(x, ast.For) and _src(x) != "self.measurement -= 1"])
        sci = copy.deepcopy(_loop_of(self.fn[K_SCI]))
        if_atom = next(s for s in sci.body if isinstance(s, ast.If) and "single_atom_threshold" in _src(s.test))
        op = next(i for i, s in enumerate(if_atom.body) if isinstance(s, ast.If) and "t_pumping" in _src(s.test))
        slot = if_atom.body[op + 1:op + 4]
        self.assertEqual([_src(s) for s in slot],
                         ["self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))",
                          "delay(5 * us)", "delay(5 * us)"])
        attempt = next(n for n in ast.walk(_loop_of(self.fn[P11])) if isinstance(n, ast.For))
        self.assertEqual([_dump(s) for s in attempt.body[:2]], [_dump(s) for s in slot[:2]])
        del if_atom.body[op + 1:op + 4]
        self.assertEqual(_dump(_Strip().visit(sci)), _dump(p11))

    def test_science_slot_ends_where_the_excitation_trace_blanks_the_FORT(self):
        rec = next(n for n in ast.walk(self.fn["record_excitation_and_photon_collection"]) if isinstance(n, ast.With))
        self.assertEqual([_src(s) for s in rec.body[:2]], ["self.ttl_exc0_switch.off()", "delay(5 * us)"])
        self.assertEqual(_src(rec.body[2].body[0].body[0]), "self.dds_FORT.sw.off()")

    def test_science_loop_touches_the_FORT_only_by_the_release_pair(self):
        loop = _loop_of(self.fn[K_SCI])
        fort = [_src(n) for n in sorted((n for n in ast.walk(loop) if isinstance(n, ast.Call)), key=lambda n: (n.lineno, n.col_offset)) if _src(n.func).startswith("self.dds_FORT")]
        self.assertEqual(fort, ["self.dds_FORT.sw.off()", "self.dds_FORT.sw.on()"])
        blocks = [s for s in ast.walk(loop) if isinstance(s, ast.If) and _src(s.test) == "self._bt_release_mu > 0"]
        self.assertEqual([_src(b) for b in blocks], [RELEASE_BLOCK])
        self.assertNotIn("self.measurement -= 1", _src(loop))
        self.assertNotIn("ttl_exc0_switch.off", _src(self.fn[K_SCI]))

    # ---------------------------------------------------------------------------------------------------- holding
    def test_holding_prefix_is_the_Hahn_A_shot_prefix(self):
        dd_body = _loop_of(self.fn[DD]).body
        ddp, _ = _prefix(dd_body)
        unwrapped = []
        for s in ddp:
            if isinstance(s, ast.If) and _src(s.test) == "mw01_on":
                unwrapped.extend(copy.deepcopy(s.body))
            else:
                unwrapped.append(copy.deepcopy(s))
        for s in unwrapped:
            for kw in getattr(getattr(s, "value", None), "keywords", []) or []:
                if kw.arg == "phase" and _src(kw.value) == "prep_turns":
                    kw.value = ast.Constant(0.0)
        ch_body = _loop_of(self.fn[K_HOLD]).body
        chp, _ = _prefix(ch_body)
        chp = [_Strip().visit(copy.deepcopy(s)) for s in chp if not _is_bt(s)]
        self.assertEqual([_dump(s) for s in chp], [_dump(s) for s in unwrapped],
                         "\n".join("%s | %s" % (_src(a)[:70], _src(b)[:70]) for a, b in zip(chp, unwrapped)
                                   if _dump(a) != _dump(b)))

    def test_holding_first_pulse_release_and_readout(self):
        ch_body = _loop_of(self.fn[K_HOLD]).body
        _, k = _prefix(ch_body)
        dd_body = _loop_of(self.fn[DD]).body
        _, j = _prefix(dd_body)
        # the Hahn first pulse: if first_on: with parallel (on); delay_mu(first_mu); if first_on: with parallel (off)
        dd_first = [copy.deepcopy(dd_body[j].body[0]), ast.parse("delay_mu(t_half_mu)").body[0],
                    copy.deepcopy(dd_body[j + 2].body[0])]
        self.assertEqual(_src(dd_body[j].test), "first_on")
        self.assertEqual(_src(dd_body[j + 1]), "delay_mu(first_mu)")
        self.assertEqual(_src(dd_body[j + 2].test), "first_on")
        self.assertEqual(_src(dd_body[j + 3]), "t1 = now_mu()")
        self.assertEqual([_dump(s) for s in ch_body[k:k + 3]], [_dump(s) for s in dd_first])
        rest = [_src(s) for s in ch_body[k + 3:]]
        self.assertEqual(rest[:6], ["delay_mu(self._bt_wait_mu)", "t_release = now_mu()", RELEASE_BLOCK,
                                    "if not is_control:\n    release_mu = self._bt_release_mu", "delay_mu(T_mu)",
                                    "t_hold_exit = now_mu()"])
        self.assertEqual(rest[6:10], ["self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])",
                                      "delay(2 * us)", "delay(0.1 * ms)", "second_shot(self)"])
        self.assertNotIn("playback_handle(ba", _src(self.fn[K_HOLD]))
        self.assertNotIn("record_chopped_blow_away", _src(self.fn[K_HOLD]))

    def test_holding_rounding_matches_the_Hahn_kernel(self):
        dd_assign = {_src(s.targets[0]): _src(s.value) for s in self.fn[DD].body if isinstance(s, ast.Assign)}
        ch_assign = {_src(s.targets[0]): _src(s.value) for s in self.fn[K_HOLD].body if isinstance(s, ast.Assign)}
        self.assertEqual(ch_assign["t_half_mu"], dd_assign["t_half_mu"])
        self.assertEqual(ch_assign["T_mu"], dd_assign["T_mu"])
        self.assertIn("self.AllSPCMs_RO2 = 0", [_src(s) for s in self.fn[K_HOLD].body])

    def test_holding_loop_touches_the_FORT_only_at_entry_release_and_exit(self):
        loop = _loop_of(self.fn[K_HOLD])
        fort = [_src(n) for n in sorted((n for n in ast.walk(loop) if isinstance(n, ast.Call)), key=lambda n: (n.lineno, n.col_offset)) if _src(n.func).startswith("self.dds_FORT")]
        self.assertEqual(fort, ["self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])",
                                "self.dds_FORT.sw.off()", "self.dds_FORT.sw.on()",
                                "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])"])

    def test_holding_setup_is_the_parent_setup_with_the_documented_edits(self):
        parent = [s for s in self.fn[HRR].body[1:] if not isinstance(s, ast.While)]
        child = [s for s in self.fn[K_HOLD].body[1:] if not isinstance(s, ast.While)]
        drop_parent = {"assert self.t_blowaway >= self.t_BA_chop_period, 't_blowaway must be >= t_BA_chop_period'",
                       "record_chopped_blow_away_dark(self)",
                       "ba_dark_dma_handle = self.core_dma.get_handle('chopped_blow_away_dark')",
                       "t_half_pi = 0.5 * self.t_MW_RF_pi_pulse"}
        drop_child = {"t_half_mu = int64(0.5 * self.t_MW_RF_pi_pulse / self.core.ref_period + 0.5)",
                      "self.AllSPCMs_RO2 = 0"}
        p = [_dump(s) for s in parent if _src(s) not in drop_parent]
        c = [_dump(s) for s in child if _src(s) not in drop_child and not _is_bt(s) and not (
            isinstance(s, ast.Expr) and _src(s).startswith("self.append_to_dataset('bt_"))]
        self.assertEqual(c, p)

    def test_wait_diagnostic_is_separate(self):
        self.assertIn("_bt_release_recapture_host(self, 2, True)", _src(self.fn[WAIT]))
        self.assertIn("_bt_release_recapture_host(self, 2, False)", _src(self.fn[HOLDING]))
        self.assertIn("_bt_release_recapture_host(self, 1, False)", _src(self.fn[SCIENCE]))
        self.assertIn("wait_s = float(self.dummy_variable) if wait_diag else 0.0", _src(self.fn[HOST]))


if __name__ == "__main__":
    unittest.main()
