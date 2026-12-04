"""Structural guards on microwave_Rabi_2_FORT_off_experiment in experiment_functions.py.

Added 2026-11-30 with the FORT-OFF spectroscopy campaign; follows the AST style of
tests/test_holding_coherence_functions_master_satellite.py.

microwave_Rabi_2_FORT_off_experiment is microwave_Rabi_2_experiment plus exactly three changes, all inside the
`if self.t_microwave_pulse > 0.0:` block:
  1. the pre-pulse FORT set writes amplitudes[1] (science) instead of amplitudes[2] (holding) - same SPI
     transaction, same IO_UPDATE time;
  2. dds_FORT.sw.off() 1 us before ttl_microwave_switch.off() (the parent's delay(2 * us) split 1 + 1 us);
  3. dds_FORT.sw.on() 1 us after ttl_microwave_switch.on() (the parent's second delay(2 * us) split 1 + 1 us).

Pinned below, all of which COMPILE CLEANLY and so are invisible to the offline compile check:
  * everything outside the MW block is the parent's AST (loading, confirm loop, OP DMA, coil timeline, blow-away,
    readout, datasets);
  * the MW-open edge and every later event keep the parent's timestamps (same delay sums, same number of FORT
    set calls);
  * the FORT is dark across the whole pulse, comes back at science, and never moves anywhere else;
  * no two switch events share a timestamp in the block (8-lane SED rule, dds-switch-delay-rule);
  * no new attribute (ExperimentVariable), DMA name or dataset;
  * t_microwave_pulse == 0 plays no FORT switch (the function then equals the parent).

AST checks only: nothing is imported from the repository and no kernel runs. Import-safe (the ARTIQ master's
repository scan imports every .py file of the repository).
"""

import ast
import copy
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"

PARENT = "microwave_Rabi_2_experiment"
CHILD = "microwave_Rabi_2_FORT_off_experiment"

MW_OPEN = "self.ttl_microwave_switch.off"    # active low: off() lets the microwaves through
MW_CLOSE = "self.ttl_microwave_switch.on"
FORT_OFF = "self.dds_FORT.sw.off"
FORT_ON = "self.dds_FORT.sw.on"
FORT_SET = "self.dds_FORT.set"

PARENT_MW_BLOCK = [
    "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])",
    "delay(2 * us)",
    "self.ttl_microwave_switch.off()",
    "delay(self.t_microwave_pulse)",
    "self.ttl_microwave_switch.on()",
    "delay(2 * us)",
    "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])",
    "delay(2 * us)",
]
CHILD_MW_BLOCK = [
    "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])",
    "delay(1 * us)",
    "self.dds_FORT.sw.off()",
    "delay(1 * us)",
    "self.ttl_microwave_switch.off()",
    "delay(self.t_microwave_pulse)",
    "self.ttl_microwave_switch.on()",
    "delay(1 * us)",
    "self.dds_FORT.sw.on()",
    "delay(1 * us)",
    "self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])",
    "delay(2 * us)",
]
#: calls that put an event on the timeline WITHOUT advancing it (dds.set and zotino writes advance by their SPI time)
NON_ADVANCING = frozenset({MW_OPEN, MW_CLOSE, FORT_OFF, FORT_ON})
_UNITS = {"s": 1.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9}


def _dotted(node):
    """'self.a.b' for a Name/Attribute chain, else None."""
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
    if (isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant)
            and isinstance(first.value.value, str)):
        function.body = function.body[1:]


def _measurement_loop(function):
    for node in ast.walk(function):
        if (isinstance(node, ast.While) and isinstance(node.test, ast.Compare)
                and _dotted(node.test.left) == "self.measurement"):
            return node
    raise AssertionError(f"{function.name}: no `while self.measurement < ...` loop")


def _mw_block(function):
    """The `if self.t_microwave_pulse > 0.0:` statement of the measurement loop (exactly one)."""
    blocks = [statement for statement in _measurement_loop(function).body
              if isinstance(statement, ast.If)
              and ast.unparse(statement.test) == "self.t_microwave_pulse > 0.0"]
    if len(blocks) != 1:
        raise AssertionError(f"{function.name}: {len(blocks)} MW blocks in the loop body")
    return blocks[0]


def _literal_delay_s(statement):
    """Seconds of a `delay(<number> * <unit>)` statement, None for anything else."""
    if _stmt_call(statement) != "delay":
        return None
    arg = statement.value.args[0]
    if (isinstance(arg, ast.BinOp) and isinstance(arg.op, ast.Mult)
            and isinstance(arg.left, ast.Constant) and isinstance(arg.right, ast.Name)
            and arg.right.id in _UNITS):
        return float(arg.left.value) * _UNITS[arg.right.id]
    return None


def _delay_between(body, first_call, second_call):
    """Sum of literal delays strictly between the first statement calling first_call and the next calling
    second_call; fails on any other timeline-advancing statement in between."""
    names = [_stmt_call(statement) for statement in body]
    i = names.index(first_call)
    j = names.index(second_call, i + 1)
    total = 0.0
    for statement in body[i + 1:j]:
        seconds = _literal_delay_s(statement)
        if seconds is None:
            if _stmt_call(statement) in NON_ADVANCING:
                continue
            raise AssertionError("unexpected statement between %s and %s: %s"
                                 % (first_call, second_call, ast.unparse(statement)))
        total += seconds
    return total


def _self_attributes(function):
    return {node.attr for node in ast.walk(function)
            if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id == "self"}


def _string_constants(function):
    return sorted(node.value for node in ast.walk(function)
                  if isinstance(node, ast.Constant) and isinstance(node.value, str))


class FORTOffMicrowaveFunctionStructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tree = ast.parse(_FUNCTIONS_PATH.read_text(encoding="utf-8"))
        cls.names = [node.name for node in cls.tree.body if isinstance(node, ast.FunctionDef)]
        cls.functions = {node.name: node for node in cls.tree.body if isinstance(node, ast.FunctionDef)}

    def function(self, name):
        self.assertIn(name, self.functions, f"{name} is missing from subroutines/experiment_functions.py")
        return copy.deepcopy(self.functions[name])

    # ------------------------------------------------------------------ layout
    def test_exists_once_is_a_kernel_registered_and_after_its_parent(self):
        child = self.function(CHILD)
        self.assertEqual(self.names.count(CHILD), 1, f"{CHILD} is defined more than once")
        self.assertEqual(self.names.count(PARENT), 1, f"{PARENT} is defined more than once")
        self.assertIn("kernel", [_dotted(d) for d in child.decorator_list])
        # GeneralVariableScan_master_satellite_mixin.build_experiment_function_registry takes every
        # module-level function whose name contains "experiment"
        self.assertIn("experiment", CHILD)
        self.assertGreater(self.names.index(CHILD), self.names.index(PARENT),
                           "appended after the parent: no existing function moves")
        self.assertEqual([arg.arg for arg in child.args.args], ["self"])

    # ------------------------------------------------------- parent + 3 changes
    def test_parent_MW_block_is_the_one_this_child_was_derived_from(self):
        block = _mw_block(self.function(PARENT))
        self.assertEqual([ast.unparse(statement) for statement in block.body], PARENT_MW_BLOCK)
        self.assertEqual(block.orelse, [])

    def test_child_MW_block_is_the_parent_block_with_exactly_three_changes(self):
        block = _mw_block(self.function(CHILD))
        self.assertEqual([ast.unparse(statement) for statement in block.body], CHILD_MW_BLOCK)
        self.assertEqual(block.orelse, [])

    def test_child_is_the_parent_outside_the_MW_block(self):
        parent, child = self.function(PARENT), self.function(CHILD)
        for function in (parent, child):
            _strip_docstring(function)
            function.name = "kernel"
        _mw_block(child).body = copy.deepcopy(_mw_block(parent).body)
        self.assertEqual(ast.dump(child), ast.dump(parent),
                         "outside its MW block the child must be the parent, statement for statement")

    # ------------------------------------------------------------ timestamps
    def test_MW_edges_and_everything_after_keep_the_parent_timestamps(self):
        parent_block = _mw_block(self.function(PARENT)).body
        child_block = _mw_block(self.function(CHILD)).body
        for first, second in ((FORT_SET, MW_OPEN), (MW_CLOSE, FORT_SET)):
            with self.subTest(between=(first, second)):
                self.assertAlmostEqual(_delay_between(child_block, first, second),
                                       _delay_between(parent_block, first, second), places=12)
        # same FORT set calls (each one SPI transaction of the same length, same IO_UPDATE timing)
        sets = lambda body: [ast.unparse(s.value.func) for s in body if _stmt_call(s) == FORT_SET]
        self.assertEqual(sets(child_block), sets(parent_block))
        tail = lambda body: [ast.unparse(s) for s in body[[_stmt_call(x) for x in body].index(FORT_SET, 1):]]
        self.assertEqual(tail(child_block)[1:], tail(parent_block)[1:], "same closing delay after the last set")

    # ------------------------------------------------------------- FORT dark
    def test_FORT_is_dark_across_the_whole_pulse_and_comes_back_at_science(self):
        body = _mw_block(self.function(CHILD)).body
        calls = [_stmt_call(statement) for statement in body]
        self.assertEqual(calls.count(FORT_OFF), 1)
        self.assertEqual(calls.count(FORT_ON), 1)
        self.assertLess(calls.index(FORT_OFF), calls.index(MW_OPEN))
        self.assertGreater(calls.index(FORT_ON), calls.index(MW_CLOSE))
        lead = _delay_between(body, FORT_OFF, MW_OPEN)
        lag = _delay_between(body, MW_CLOSE, FORT_ON)
        for name, margin in (("lead", lead), ("lag", lag)):
            with self.subTest(margin=name):
                # >= 0.5 us: Urukul sw path ~150 ns + AOM ~100 ns + MW switch ~0.42 us turn-on lag;
                # <= 2 us: never longer than the parent's own gap (survival falls ~3-5 %/us near 10 us)
                self.assertGreaterEqual(margin, 0.5e-6)
                self.assertLessEqual(margin, 2e-6)
        # no FORT amplitude write while the RF is off; the write before the release keeps SCIENCE
        between = body[calls.index(FORT_OFF):calls.index(FORT_ON)]
        self.assertFalse([s for s in between if _stmt_call(s) == FORT_SET])
        first_set = body[calls.index(FORT_SET)]
        self.assertEqual(ast.unparse(first_set.value.keywords[1].value), "self.stabilizer_FORT.amplitudes[1]")

    def test_FORT_switch_moves_nowhere_else_than_in_the_parent(self):
        def fort_switches_outside_block(function):
            block = _mw_block(function)
            inside = {id(node) for node in ast.walk(block)}
            return [ast.unparse(node) for node in ast.walk(function)
                    if _call_name(node) in (FORT_OFF, FORT_ON) and id(node) not in inside]
        self.assertEqual(fort_switches_outside_block(self.function(CHILD)),
                         fort_switches_outside_block(self.function(PARENT)))

    def test_zero_pulse_plays_no_extra_event(self):
        """The two added FORT switch calls sit inside `if self.t_microwave_pulse > 0.0:` only, so with
        t_microwave_pulse == 0 the child plays exactly the parent's events."""
        child, parent = self.function(CHILD), self.function(PARENT)
        is_switch = lambda node: _call_name(node) in (FORT_OFF, FORT_ON)
        inside = {id(node) for node in ast.walk(_mw_block(child)) if is_switch(node)}
        added = [node for node in ast.walk(child) if is_switch(node)]
        parent_count = sum(1 for node in ast.walk(parent) if is_switch(node))
        parent_inside = sum(1 for node in ast.walk(_mw_block(parent)) if is_switch(node))
        self.assertEqual(parent_inside, 0, "the parent never switches the FORT in its MW block")
        self.assertEqual(len(added), parent_count + 2)
        self.assertEqual(len(inside), 2)

    # ------------------------------------------------------- SED lane budget
    def test_no_two_switch_events_share_a_timestamp_in_the_MW_block(self):
        body = _mw_block(self.function(CHILD)).body
        for index, statement in enumerate(body):
            if _stmt_call(statement) in NON_ADVANCING:
                nxt = body[index + 1] if index + 1 < len(body) else None
                self.assertTrue(nxt is not None and _stmt_call(nxt) == "delay",
                                f"{ast.unparse(statement)} must be followed by a delay")

    # ------------------------------------------------ nothing new is needed
    def test_no_new_attribute_DMA_name_or_dataset(self):
        parent, child = self.function(PARENT), self.function(CHILD)
        _strip_docstring(parent)
        _strip_docstring(child)
        self.assertLessEqual(_self_attributes(child), _self_attributes(parent),
                             "a new self.<name> would be a new ExperimentVariable or Base attribute")
        self.assertEqual(_string_constants(child), _string_constants(parent),
                         "same DMA names and the same appended dataset names")

    def test_FORT_amplitudes_come_from_the_stabilizer_never_from_p_attributes(self):
        for node in ast.walk(self.function(CHILD)):
            if _call_name(node) != FORT_SET:
                continue
            keywords = {keyword.arg: keyword.value for keyword in node.keywords}
            self.assertIn("amplitude", keywords)
            self.assertTrue(ast.unparse(keywords["amplitude"]).startswith("self.stabilizer_FORT.amplitudes["))


if __name__ == "__main__":
    unittest.main()
