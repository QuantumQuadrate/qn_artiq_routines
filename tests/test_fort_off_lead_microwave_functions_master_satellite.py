"""Structural guards on microwave_Rabi_2_FORT_off_lead{1,3,5}_experiment and their shared body
_microwave_Rabi_2_FORT_off_window in experiment_functions.py.

Added 2026-12-01 for the FORT turn-off delay test (documentation/upgrade_notes/microwave_FORT_off_lead.md); follows
tests/test_fort_off_microwave_functions_master_satellite.py (which keeps guarding the deployed
microwave_Rabi_2_FORT_off_experiment, unchanged).

The body is microwave_Rabi_2_FORT_off_experiment with exactly three edits:
  1. the FORT RF switch-off moves EARLIER (lead 1, 3 or 5 us before the MW opens) while the MW-open instant stays the
     deployed one (same delay sum and the same single FORT set between the OP DMA and the MW edge);
  2. the FORT comes back at MW-open + max(t_microwave_pulse + 1 us, t_FORT_drop);
  3. the deployed function's separate t_FORT_drop release after the pulse is gone (t_FORT_drop sets the window).

AST checks only: nothing is imported from the repository and no kernel runs. Import-safe.
"""

import ast
import copy
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"

DEPLOYED = "microwave_Rabi_2_FORT_off_experiment"
BODY = "_microwave_Rabi_2_FORT_off_window"
WRAPPERS = {"microwave_Rabi_2_FORT_off_lead1_experiment": 1,
            "microwave_Rabi_2_FORT_off_lead3_experiment": 3,
            "microwave_Rabi_2_FORT_off_lead5_experiment": 5}

MW_OPEN = "self.ttl_microwave_switch.off"    # active low: off() lets the microwaves through
MW_CLOSE = "self.ttl_microwave_switch.on"
FORT_OFF = "self.dds_FORT.sw.off"
FORT_ON = "self.dds_FORT.sw.on"
FORT_SET = "self.dds_FORT.set"
NON_ADVANCING = frozenset({MW_OPEN, MW_CLOSE, FORT_OFF, FORT_ON})
#: timeline advance of one dds_FORT.set (AD9910: 3 SPI words at div 2 = 1.248 us + IO_UPDATE), see the deployed
#: function's docstring; identical for every set call, so it only enters the FORT-off lead, not the MW-open instant
SET_ADVANCE_S = 1.256e-6
_UNITS = {"s": 1.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9}


def _dotted(node):
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
        return ".".join(reversed(parts))
    return None


def _call_name(node):
    return _dotted(node.func) if isinstance(node, ast.Call) else None


def _stmt_call(statement):
    return _call_name(statement.value) if isinstance(statement, ast.Expr) else None


def _strip_docstring(function):
    first = function.body[0]
    if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
        function.body = function.body[1:]


def _measurement_loop(function):
    for node in ast.walk(function):
        if (isinstance(node, ast.While) and isinstance(node.test, ast.Compare)
                and _dotted(node.test.left) == "self.measurement"):
            return node
    raise AssertionError(f"{function.name}: no `while self.measurement < ...` loop")


def _loop_index(function, predicate):
    body = _measurement_loop(function).body
    hits = [i for i, statement in enumerate(body) if predicate(statement)]
    if len(hits) != 1:
        raise AssertionError(f"{function.name}: {len(hits)} matching statements in the loop body")
    return hits[0]


def _is_mw_block(statement):
    return isinstance(statement, ast.If) and ast.unparse(statement.test) == "self.t_microwave_pulse > 0.0"


def _is_gap(statement):
    """The OP-gap statement: `delay(10*us)` in the deployed function, the lead-5 `if` in the body."""
    if _stmt_call(statement) == "delay" and ast.unparse(statement) == "delay(10 * us)":
        return True
    return isinstance(statement, ast.If) and "lead_us == 5" in ast.unparse(statement.test)


def _literal_delay_s(statement):
    if _stmt_call(statement) != "delay":
        return None
    arg = statement.value.args[0]
    if (isinstance(arg, ast.BinOp) and isinstance(arg.op, ast.Mult) and isinstance(arg.left, ast.Constant)
            and isinstance(arg.right, ast.Name) and arg.right.id in _UNITS):
        return float(arg.left.value) * _UNITS[arg.right.id]
    return None


def _branch(block, lead):
    """Statements of the MW block for one lead (the lead branch of the first `if`, then the common tail)."""
    first = block.body[0]
    assert isinstance(first, ast.If), "the MW block must open with the lead branch"
    chain, node = {}, first
    while True:
        test = ast.unparse(node.test)
        chain[int(test.split("==")[1])] = node.body
        if len(node.orelse) == 1 and isinstance(node.orelse[0], ast.If):
            node = node.orelse[0]
            continue
        chain["else"] = node.orelse
        break
    head = chain.get(lead, chain["else"])
    return list(head) + list(block.body[1:])


def _gap_statements(gap, lead):
    if isinstance(gap, ast.If):
        return list(gap.body) if lead == 5 else list(gap.orelse)
    return [gap]


def _timeline(statements):
    """[(seconds since the first statement, call name)] for switch calls, FORT sets and the MW edges; dds sets
    advance SET_ADVANCE_S; `if` statements must not appear before the MW close."""
    t, out = 0.0, []
    for statement in statements:
        seconds = _literal_delay_s(statement)
        name = _stmt_call(statement)
        if seconds is not None:
            t += seconds
        elif name == FORT_SET:
            out.append((t, name))
            t += SET_ADVANCE_S
        elif name in NON_ADVANCING:
            out.append((t, name))
        elif isinstance(statement, ast.If):
            out.append((t, "if:" + ast.unparse(statement.test)))
        else:
            out.append((t, "other:" + ast.unparse(statement)))
    return out


class FORTOffLeadFunctionStructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tree = ast.parse(_FUNCTIONS_PATH.read_text(encoding="utf-8"))
        cls.names = [node.name for node in cls.tree.body if isinstance(node, ast.FunctionDef)]
        cls.functions = {node.name: node for node in cls.tree.body if isinstance(node, ast.FunctionDef)}

    def function(self, name):
        self.assertIn(name, self.functions, f"{name} is missing from subroutines/experiment_functions.py")
        return copy.deepcopy(self.functions[name])

    def mw_and_gap(self, function):
        loop = _measurement_loop(function).body
        return loop[_loop_index(function, _is_gap)], loop[_loop_index(function, _is_mw_block)]

    # ------------------------------------------------------------------ layout
    def test_wrappers_are_registered_kernels_that_only_call_the_body_with_their_lead(self):
        for name, lead in WRAPPERS.items():
            with self.subTest(wrapper=name):
                wrapper = self.function(name)
                self.assertEqual(self.names.count(name), 1)
                self.assertIn("kernel", [_dotted(d) for d in wrapper.decorator_list])
                self.assertIn("experiment", name, "GVS registers module-level functions containing 'experiment'")
                self.assertEqual([arg.arg for arg in wrapper.args.args], ["self"])
                _strip_docstring(wrapper)
                self.assertEqual([ast.unparse(s) for s in wrapper.body], [f"{BODY}(self, {lead})"])
                self.assertGreater(self.names.index(name), self.names.index(DEPLOYED), "appended: nothing moves")

    def test_body_is_a_kernel_with_a_lead_argument_and_is_not_registered(self):
        body = self.function(BODY)
        self.assertEqual(self.names.count(BODY), 1)
        self.assertIn("kernel", [_dotted(d) for d in body.decorator_list])
        self.assertEqual([arg.arg for arg in body.args.args], ["self", "lead_us"])
        self.assertNotIn("experiment", BODY)

    def test_body_is_the_deployed_function_outside_the_gap_and_the_MW_block(self):
        deployed, body = self.function(DEPLOYED), self.function(BODY)
        loop_d, loop_b = _measurement_loop(deployed).body, _measurement_loop(body).body
        gd, md = _loop_index(deployed, _is_gap), _loop_index(deployed, _is_mw_block)
        gb, mb = _loop_index(body, _is_gap), _loop_index(body, _is_mw_block)
        # the deployed function's separate t_FORT_drop release (right after its MW block) is the ONLY statement removed
        release = loop_d[md + 1]
        self.assertEqual(ast.unparse(release.test), "self.t_FORT_drop > 0")
        rest_d = [ast.dump(s) for i, s in enumerate(loop_d) if i not in (gd, md, md + 1)]
        rest_b = [ast.dump(s) for i, s in enumerate(loop_b) if i not in (gb, mb)]
        self.assertEqual(rest_b, rest_d, "outside the gap and the MW block the loop body is the deployed one")
        for function in (deployed, body):
            _strip_docstring(function)
            function.name = "kernel"
            function.args = ast.arguments(posonlyargs=[], args=[], kwonlyargs=[], kw_defaults=[], defaults=[])
            _measurement_loop(function).body = []
        self.assertEqual(ast.dump(body), ast.dump(deployed), "outside the measurement loop nothing differs")

    # ------------------------------------------------------------ timestamps
    def test_MW_open_instant_is_the_deployed_one_for_every_lead(self):
        dg, dm = self.mw_and_gap(self.function(DEPLOYED))
        bg, bm = self.mw_and_gap(self.function(BODY))
        deployed = _timeline([dg] + list(dm.body))
        t_open_deployed = [t for t, n in deployed if n == MW_OPEN][0]
        for lead in (1, 3, 5):
            with self.subTest(lead=lead):
                line = _timeline(_gap_statements(bg, lead) + _branch(bm, lead))
                t_open = [t for t, n in line if n == MW_OPEN][0]
                self.assertAlmostEqual(t_open, t_open_deployed, places=12)
                sets_before = [n for t, n in line if n == FORT_SET and t < t_open]
                self.assertEqual(len(sets_before), 1, "exactly one FORT set before the MW edge, as deployed")

    def test_FORT_off_lead_is_1_3_5_us_and_happens_once(self):
        bg, bm = self.mw_and_gap(self.function(BODY))
        for lead in (1, 3, 5):
            with self.subTest(lead=lead):
                line = _timeline(_gap_statements(bg, lead) + _branch(bm, lead))
                offs = [t for t, n in line if n == FORT_OFF]
                t_open = [t for t, n in line if n == MW_OPEN][0]
                self.assertEqual(len(offs), 1)
                self.assertAlmostEqual(t_open - offs[0], lead * 1e-6, places=12)
                # no FORT amplitude write before the release except the single science set; science only
                for statement in _branch(bm, lead):
                    if _stmt_call(statement) == FORT_SET:
                        self.assertEqual(ast.unparse(statement.value.keywords[1].value), "self.stabilizer_FORT.amplitudes[1]")

    def test_FORT_restore_is_max_of_pulse_plus_1us_and_t_FORT_drop(self):
        _, bm = self.mw_and_gap(self.function(BODY))
        tail = [ast.unparse(s) for s in bm.body[1:]]
        self.assertEqual(tail, [
            "self.ttl_microwave_switch.off()",
            "delay(self.t_microwave_pulse)",
            "self.ttl_microwave_switch.on()",
            "delay(1 * us)",
            "if self.t_FORT_drop > self.t_microwave_pulse + 1 * us:\n    delay(self.t_FORT_drop - self.t_microwave_pulse - 1 * us)",
            "self.dds_FORT.sw.on()",
            "delay(1 * us)",
            "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])",
            "delay(2 * us)",
        ])

    def test_zero_pulse_switches_no_FORT(self):
        body = self.function(BODY)
        bg, mw = self.mw_and_gap(body)
        self.assertEqual(ast.unparse(bg.test), "self.t_microwave_pulse > 0.0 and lead_us == 5")
        self.assertEqual([ast.unparse(s) for s in bg.orelse], ["delay(10 * us)"])
        inside = {id(node) for node in ast.walk(mw)} | {id(node) for node in ast.walk(bg)}
        outside = [ast.unparse(node) for node in ast.walk(body)
                   if _call_name(node) in (FORT_OFF, FORT_ON) and id(node) not in inside]
        deployed = self.function(DEPLOYED)
        dg, dm = self.mw_and_gap(deployed)
        release = _measurement_loop(deployed).body[_loop_index(deployed, _is_mw_block) + 1]
        inside_d = {id(n) for n in ast.walk(dm)} | {id(n) for n in ast.walk(release)}
        outside_d = [ast.unparse(node) for node in ast.walk(deployed)
                     if _call_name(node) in (FORT_OFF, FORT_ON) and id(node) not in inside_d]
        self.assertEqual(outside, outside_d, "no FORT switching anywhere else")

    # ------------------------------------------------------- SED lane budget
    def test_every_switch_call_is_followed_by_a_delay(self):
        bg, bm = self.mw_and_gap(self.function(BODY))
        for lead in (1, 3, 5):
            statements = _gap_statements(bg, lead) + _branch(bm, lead)
            for index, statement in enumerate(statements):
                if _stmt_call(statement) in NON_ADVANCING:
                    nxt = statements[index + 1] if index + 1 < len(statements) else None
                    with self.subTest(lead=lead, statement=ast.unparse(statement)):
                        self.assertTrue(nxt is not None and _stmt_call(nxt) == "delay")

    # ------------------------------------------------ nothing new is needed
    def test_no_new_attribute_DMA_name_or_dataset(self):
        deployed, body = self.function(DEPLOYED), self.function(BODY)
        _strip_docstring(deployed)
        _strip_docstring(body)
        attrs = lambda f: {n.attr for n in ast.walk(f) if isinstance(n, ast.Attribute)  # noqa: E731
                           and isinstance(n.value, ast.Name) and n.value.id == "self"}
        strings = lambda f: sorted(n.value for n in ast.walk(f)  # noqa: E731
                                   if isinstance(n, ast.Constant) and isinstance(n.value, str))
        self.assertLessEqual(attrs(body), attrs(deployed), "a new self.<name> would be a new ExperimentVariable")
        self.assertEqual(strings(body), strings(deployed))


if __name__ == "__main__":
    unittest.main()
