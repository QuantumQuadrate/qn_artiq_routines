"""Structural guards on the Node1 holding-power study in experiment_functions.py.

holding_survival_MWRFm11_experiment (Stage A), holding_Ramsey_echo_MWRFm11_experiment
(Stage B) and their DMA recorder record_chopped_blow_away_dark.

holding_release_recapture_MWRFm11_experiment (2026-11-25), the Ramsey-entry
release-and-recapture thermometer, sits after Stage B and is Stage A plus
exactly three changes: the MW01 pi played, one FORT release block at the
instant R where Stage B's first MW+RF pulse starts, and one assert.

AST checks only: the module imports ARTIQ and no kernel runs here. The mistakes
pinned below COMPILE CLEANLY, so the offline compile cannot see them either:

  1. A scanned or overridden holding set point never reaches the FORT loop unless
     the kernel writes stabilizer_FORT.set_points[2] BEFORE the feedback (the
     stabilizer copies the stored value when it is built at prepare).
  2. t_MW_RF_pulse is stored 0.0 and the parent Ramsey then plays no pulse at all,
     silently. The new functions read t_MW_RF_pi_pulse only.
  3. A survival control that opens a drive is no control. In Stage B every switch
     of the MW (ttl_microwave_switch) or the RF (dds_MW_RF.sw) inside the
     measurement loop sits in an `if drive:` body, and no delay does, so a control
     runs its coherent twin's timeline. Outside the loop only the switch-OFF calls
     inherited from the parent appear. Stage A switches neither inside the loop and
     has no call anywhere that could open a drive.
  4. The dark blow-away is the light one minus the light: identical except for the
     DMA name and the two switch calls of the light branch.
  5. Every appended holding_* name is seeded in Base, or the first append raises
     "Cannot mutate nonexistent dataset" in the middle of a run.
  6. No FORT amplitude from a p_* attribute (the feedback-corrected power stays).
  7. The release kernel stays Stage A plus exactly those three changes: a stray
     delay, a moved release, a second FORT switch or the light blow-away all
     compile cleanly and silently change the thermometer.
  8. The light blow-away's two branches hold switch calls only, after one shared
     A6 set, so blowaway_light_off moves no event (light off once put nine events
     on one timestamp and the ninth, a FORT chop, was dropped).

Import-safe: nothing is read at import time (the ARTIQ master's repository scan
imports every .py file of the repository).
"""

import ast
import copy
import types
import unittest
from pathlib import Path


_REPO = Path(__file__).absolute().parent.parent
_FUNCTIONS_PATH = _REPO / "subroutines" / "experiment_functions.py"
_BASE_PATH = _REPO / "utilities" / "BaseExperiment_master_satellite.py"

PARENT = "microwave_Ramsey_MWRFm11_experiment"
STAGE_A = "holding_survival_MWRFm11_experiment"
STAGE_B = "holding_Ramsey_echo_MWRFm11_experiment"
LIGHT_BA = "record_chopped_blow_away"
DARK_BA = "record_chopped_blow_away_dark"
RELEASE = "holding_release_recapture_MWRFm11_experiment"

ROW_NAMES = frozenset({
    "holding_shot_type_of_row", "holding_phase_turns_of_row",
    "holding_dark_time_of_row", "holding_exposure_of_row",
    "holding_entry_mu_of_row",
})
POINT_NAMES = frozenset({
    "holding_set_point_V", "holding_APD_V", "holding_APD_dark_V",
    "holding_amplitude",
})
INT_SERIES = frozenset({"holding_shot_type_of_row", "holding_entry_mu_of_row"})
FLOAT_SERIES = (ROW_NAMES | POINT_NAMES) - INT_SERIES

MW = "self.ttl_microwave_switch"
RF = "self.dds_MW_RF.sw"
DRIVE_SWITCH_CALLS = frozenset({MW + ".on", MW + ".off", RF + ".on", RF + ".off"})
# the calls that let a drive through (ttl_microwave_switch is active low)
DRIVE_OPENING_CALLS = frozenset({MW + ".off", RF + ".on"})
TIMING_CALLS = frozenset({"delay", "delay_mu", "at_mu"})

# The shot cycle of the design, per k = measurement % 20:
# 0 Ramsey, 1 echo, 2 control Ramsey-timed, 3 control echo-timed;
# j = final-pulse phase index (phase_turns = j / 8), None for controls.
EXPECTED_SHOT_TYPE = [0, 1, 0, 1, 2, 0, 1, 0, 1, 3, 0, 1, 0, 1, 2, 0, 1, 0, 1, 3]
EXPECTED_J = [0, 0, 1, 1, None, 2, 2, 3, 3, None,
              4, 4, 5, 5, None, 6, 6, 7, 7, None]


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


def _subscript_index(subscript):
    index = subscript.slice
    if isinstance(index, getattr(ast, "Index", ())):  # Python < 3.9
        index = index.value
    return index.value if isinstance(index, ast.Constant) else None


def _base_of(node):
    """self.x.y for self.x.y[...] or self.x.y."""
    if isinstance(node, ast.Subscript):
        node = node.value
    return _dotted(node)


def _is_name(node, name):
    return isinstance(node, ast.Name) and node.id == name


def _walk_with_ifs(node, stack=()):
    """Yield (node, stack) for every node; stack = ((If, 'body'|'orelse'), ...)."""
    yield node, stack
    if isinstance(node, ast.If):
        yield from _walk_with_ifs(node.test, stack)
        for child in node.body:
            yield from _walk_with_ifs(child, stack + ((node, "body"),))
        for child in node.orelse:
            yield from _walk_with_ifs(child, stack + ((node, "orelse"),))
    else:
        for child in ast.iter_child_nodes(node):
            yield from _walk_with_ifs(child, stack)


def _in_drive_body(stack):
    return any(branch == "body" and _is_name(if_node.test, "drive")
               for if_node, branch in stack)


def _in_drive_orelse(stack):
    return any(branch == "orelse" and _is_name(if_node.test, "drive")
               for if_node, branch in stack)


def _measurement_loop(function):
    for node in ast.walk(function):
        if (isinstance(node, ast.While) and isinstance(node.test, ast.Compare)
                and _dotted(node.test.left) == "self.measurement"):
            return node
    raise AssertionError(f"{function.name}: no `while self.measurement < ...` loop")


def _strip_docstring(function):
    first = function.body[0]
    if (isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant)
            and isinstance(first.value.value, str)):
        function.body = function.body[1:]


def _appended_names(node, prefix="holding_"):
    names = []
    for call in ast.walk(node):
        if _call_name(call) == "self.append_to_dataset":
            key = call.args[0]
            if isinstance(key, ast.Constant) and str(key.value).startswith(prefix):
                names.append(key.value)
    return names


class HoldingCoherenceFunctionStructureTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tree = ast.parse(_FUNCTIONS_PATH.read_text(encoding="utf-8"))
        cls.names = [node.name for node in cls.tree.body
                     if isinstance(node, ast.FunctionDef)]
        cls.functions = {node.name: node for node in cls.tree.body
                         if isinstance(node, ast.FunctionDef)}
        cls.base_tree = ast.parse(_BASE_PATH.read_text(encoding="utf-8"))

    def function(self, name):
        self.assertIn(name, self.functions,
                      f"{name} is missing from subroutines/experiment_functions.py")
        return self.functions[name]

    def base_method(self, name):
        for node in ast.walk(self.base_tree):
            if isinstance(node, ast.FunctionDef) and node.name == name:
                return node
        self.fail(f"Base has no method {name}")

    # ------------------------------------------------------------------ layout
    def test_functions_exist_once_are_kernels_and_follow_their_parents(self):
        for name in (STAGE_A, STAGE_B, DARK_BA):
            function = self.function(name)
            self.assertEqual(self.names.count(name), 1,
                             f"{name} is defined more than once")
            self.assertIn("kernel", [_dotted(d) for d in function.decorator_list], name)
        # the GVS registry takes every function whose name contains "experiment"
        self.assertIn("experiment", STAGE_A)
        self.assertIn("experiment", STAGE_B)
        self.assertNotIn("experiment", DARK_BA)
        self.assertEqual(self.names.index(DARK_BA), self.names.index(LIGHT_BA) + 1)
        self.assertEqual(self.names.index(STAGE_A), self.names.index(PARENT) + 1)
        self.assertEqual(self.names.index(STAGE_B), self.names.index(STAGE_A) + 1)

    def test_kernel_asserts_come_first_and_cover_the_timeline(self):
        required = {
            "t_delay_between_shots", "t_MW_RF_pi_pulse", "t_microwave_01_pulse",
            "t_pumping", "t_blowaway", "t_BA_chop_period", "enable_laser_feedback",
            "set_point_FORT_APD_holding",
        }
        for name, extra in ((STAGE_A, set()),
                            (STAGE_B, {"blowaway_light_off", "n_measurements"})):
            with self.subTest(function=name):
                function = copy.deepcopy(self.function(name))
                _strip_docstring(function)
                asserts = [statement for statement in function.body
                           if isinstance(statement, ast.Assert)]
                asserted = {node.attr for statement in asserts
                            for node in ast.walk(statement.test)
                            if isinstance(node, ast.Attribute)}
                self.assertLessEqual(required | extra, asserted)
                reset = next(index for index, statement in enumerate(function.body)
                             if isinstance(statement, ast.Expr)
                             and _call_name(statement.value) == "self.core.reset")
                self.assertTrue(all(isinstance(statement, ast.Assert)
                                    for statement in function.body[:reset]),
                                "asserts first, before any RTIO activity")
                self.assertEqual(len(asserts), reset)

    # ------------------------------------------------------- holding set point
    def test_holding_set_point_is_written_once_before_the_feedback(self):
        for name in (STAGE_A, STAGE_B):
            with self.subTest(function=name):
                function = self.function(name)
                writes = [node for node in ast.walk(function)
                          if isinstance(node, ast.Assign)
                          and any(isinstance(target, ast.Subscript)
                                  and _base_of(target) == "self.stabilizer_FORT.set_points"
                                  for target in node.targets)]
                self.assertEqual(len(writes), 1, "exactly one set_points write")
                write = writes[0]
                self.assertEqual(_subscript_index(write.targets[0]), 2,
                                 "only the holding set point [2] is written")
                self.assertEqual(_dotted(write.value), "self.set_point_FORT_APD_holding")
                self.assertIn(write, function.body, "unconditional, at the top level")
                feedback = [node.lineno for node in ast.walk(function)
                            if _call_name(node) == "run_feedback_and_record_FORT_MM_power"]
                self.assertTrue(feedback)
                self.assertLess(write.lineno, min(feedback))
                body = [statement for statement in function.body
                        if not isinstance(statement, ast.Assert)]
                reset_index = next(index for index, statement in enumerate(body)
                                   if isinstance(statement, ast.Expr)
                                   and _call_name(statement.value) == "self.core.reset")
                self.assertIs(body[reset_index + 2], write,
                              "first statement after core.reset(); delay(1 * ms)")

    def test_FORT_amplitudes_come_from_the_stabilizer_never_from_p_attributes(self):
        for name in (STAGE_A, STAGE_B, DARK_BA):
            for node in ast.walk(self.function(name)):
                if _call_name(node) != "self.dds_FORT.set":
                    continue
                keywords = {keyword.arg: keyword.value for keyword in node.keywords}
                self.assertIn("amplitude", keywords, f"{name}:{node.lineno}")
                amplitude = keywords["amplitude"]
                attributes = {n.attr for n in ast.walk(amplitude)
                              if isinstance(n, ast.Attribute)}
                self.assertFalse({a for a in attributes if a.startswith("p_")},
                                 f"{name}:{node.lineno}: FORT set from a p_* attribute")
                self.assertTrue(str(_base_of(amplitude)).startswith("self.stabilizer_FORT."),
                                f"{name}:{node.lineno}")

    # ----------------------------------------------------------- pulse lengths
    def test_pulses_use_the_pi_time_never_t_MW_RF_pulse(self):
        for name in (STAGE_A, STAGE_B, DARK_BA):
            attributes = {node.attr for node in ast.walk(self.function(name))
                          if isinstance(node, ast.Attribute)}
            self.assertNotIn("t_MW_RF_pulse", attributes, name)
            if name != DARK_BA:
                self.assertIn("t_MW_RF_pi_pulse", attributes, name)

    # ----------------------------------------------------------------- drives
    def test_stage_b_switches_drives_only_inside_if_drive_and_never_delays_there(self):
        function = self.function(STAGE_B)
        loop_ids = {id(node) for node in ast.walk(_measurement_loop(function))}
        switches_in_loop = 0
        for node, stack in _walk_with_ifs(function):
            name = _call_name(node)
            if name in DRIVE_SWITCH_CALLS:
                if id(node) in loop_ids:
                    switches_in_loop += 1
                    self.assertTrue(_in_drive_body(stack),
                                    f"line {node.lineno}: {name}() outside `if drive:`")
                else:
                    self.assertNotIn(name, DRIVE_OPENING_CALLS,
                                     f"line {node.lineno}: {name}() opens a drive")
            if name in TIMING_CALLS:
                self.assertFalse(_in_drive_body(stack) or _in_drive_orelse(stack),
                                 f"line {node.lineno}: {name} under `if drive:` would "
                                 f"give the controls another timeline")
        # MW01 on/off (2) + pulse 1, echo pi, final pulse (4 each)
        self.assertEqual(switches_in_loop, 14)

    def test_stage_b_plays_the_light_blow_away_only_for_driven_shots(self):
        function = self.function(STAGE_B)
        handles = {}
        for node in ast.walk(function):
            if isinstance(node, ast.Assign) and _call_name(node.value) == "self.core_dma.get_handle":
                handles[node.targets[0].id] = node.value.args[0].value
        self.assertEqual(handles, {"ba_dma_handle": "chopped_blow_away",
                                   "ba_dark_dma_handle": "chopped_blow_away_dark",
                                   "CW_OP_handle": "CW_optical_pumping"})
        plays = {}
        for node, stack in _walk_with_ifs(_measurement_loop(function)):
            if _call_name(node) == "self.core_dma.playback_handle":
                plays[node.args[0].id] = stack
        self.assertTrue(_in_drive_body(plays["ba_dma_handle"]))
        self.assertTrue(_in_drive_orelse(plays["ba_dark_dma_handle"]))
        self.assertFalse(_in_drive_body(plays["CW_OP_handle"])
                         or _in_drive_orelse(plays["CW_OP_handle"]))

    def test_stage_a_never_opens_a_drive_and_plays_only_the_dark_blow_away(self):
        function = self.function(STAGE_A)
        for node in ast.walk(_measurement_loop(function)):
            self.assertNotIn(_call_name(node), DRIVE_SWITCH_CALLS,
                             f"line {getattr(node, 'lineno', '?')}")
        for node in ast.walk(function):
            self.assertNotIn(_call_name(node), DRIVE_OPENING_CALLS,
                             f"line {getattr(node, 'lineno', '?')}")
        self.assertNotIn("drive", {node.id for node in ast.walk(function)
                                   if isinstance(node, ast.Name)})
        handles = {node.value.args[0].value for node in ast.walk(function)
                   if isinstance(node, ast.Assign)
                   and _call_name(node.value) == "self.core_dma.get_handle"}
        self.assertEqual(handles, {"chopped_blow_away_dark", "CW_optical_pumping"})
        called = {_call_name(node) for node in ast.walk(function)}
        self.assertIn(DARK_BA, called)
        self.assertNotIn(LIGHT_BA, called)

    def test_dark_blow_away_is_the_light_one_without_the_light(self):
        light = copy.deepcopy(self.function(LIGHT_BA))
        dark = copy.deepcopy(self.function(DARK_BA))
        for function in (light, dark):
            _strip_docstring(function)
            function.name = "recorder"

        class Darken(ast.NodeTransformer):
            """The light recorder with blowaway_light_off False, light switched off."""

            def visit_If(self, node):
                self.generic_visit(node)
                if _dotted(node.test) != "self.blowaway_light_off":
                    return node
                for statement in node.orelse:
                    for call in ast.walk(statement):
                        if _call_name(call) in ("self.dds_AOM_A6.sw.on",
                                                "self.dds_cooling_DP.sw.on"):
                            call.func.attr = "off"
                return node.orelse

            def visit_Constant(self, node):
                if node.value == "chopped_blow_away":
                    node.value = "chopped_blow_away_dark"
                return node

        self.assertEqual(ast.dump(Darken().visit(light)), ast.dump(dark))

    def test_light_blow_away_branches_differ_only_in_switch_calls(self):
        """One A6 set before the light branch and switch calls only inside it, so blowaway_light_off moves
        no event. 2026-11-25: the light-off branch skipped the set, nine events shared one timestamp and
        the SED dropped the first FORT chop (RTIO sequence error on the FORT switch, once per shot)."""
        recording = next(statement for statement in self.function(LIGHT_BA).body
                         if isinstance(statement, ast.With))
        index, branch = next((index, statement) for index, statement in enumerate(recording.body)
                             if isinstance(statement, ast.If)
                             and _dotted(statement.test) == "self.blowaway_light_off")
        self.assertEqual(_call_name(recording.body[index - 1].value), "self.dds_AOM_A6.set")
        for statements in (branch.body, branch.orelse):
            self.assertEqual(len(statements), 2)
            for statement in statements:
                self.assertIsInstance(statement, ast.Expr)
                name = _call_name(statement.value)
                self.assertTrue(name.startswith("self.dds_") and name.endswith((".sw.on", ".sw.off")), name)

    # ---------------------------------------------------------------- phases
    def test_phases_are_continuous_turns_on_the_MW_DDS_and_the_RF_is_never_reset(self):
        for name in (STAGE_A, STAGE_B):
            with self.subTest(function=name):
                function = self.function(name)
                names = {node.id for node in ast.walk(function) if isinstance(node, ast.Name)}
                self.assertNotIn("PHASE_MODE_ABSOLUTE", names)
                self.assertNotIn("PHASE_MODE_TRACKING", names)
                calls = [node for node in ast.walk(function) if isinstance(node, ast.Call)]
                self.assertFalse([call for call in calls
                                  if _call_name(call) == "self.dds_MW_RF.set"])
                phase_writes = 0
                for call in calls:
                    if _call_name(call) != "self.dds_microwaves.set":
                        continue
                    self.assertFalse(call.args, "keywords only: phase is set()'s 2nd positional")
                    keywords = {keyword.arg: keyword.value for keyword in call.keywords}
                    if "phase" in keywords:
                        phase_writes += 1
                        self.assertEqual(_dotted(keywords.get("phase_mode")),
                                         "PHASE_MODE_CONTINUOUS")
                        phase = keywords["phase"]
                        if isinstance(phase, ast.Constant):
                            self.assertTrue(0.0 <= phase.value < 1.0, "turns, not degrees")
                        else:
                            self.assertTrue(_is_name(phase, "phase_turns"))
                self.assertEqual(phase_writes, 2 if name == STAGE_A else 4)
                modes = {(_call_name(call), _dotted(call.args[0])) for call in calls
                         if str(_call_name(call)).endswith(".set_phase_mode")}
                self.assertEqual(modes, {
                    ("self.dds_microwaves.set_phase_mode", "PHASE_MODE_CONTINUOUS"),
                    ("self.dds_MW_RF.set_phase_mode", "PHASE_MODE_CONTINUOUS"),
                })

    def test_dark_intervals_are_anchored_to_the_preceding_pulse_end(self):
        for name, expected in ((STAGE_A, ["t_end + T_mu"]),
                               (STAGE_B, ["t_end + T_half_mu", "t_end + T_half_mu",
                                          "t_end + T_mu"])):
            with self.subTest(function=name):
                loop = _measurement_loop(self.function(name))
                anchors = sorted(ast.unparse(call.args[0]) for call in ast.walk(loop)
                                 if _call_name(call) == "at_mu")
                self.assertEqual(anchors, sorted(expected))

    def test_holding_entry_and_exit_are_read_at_the_FORT_set_calls(self):
        for name in (STAGE_A, STAGE_B):
            with self.subTest(function=name):
                body = _measurement_loop(self.function(name)).body
                for variable, index in (("t_hold_entry", 2), ("t_hold_exit", 1)):
                    position = next(i for i, statement in enumerate(body)
                                    if isinstance(statement, ast.Assign)
                                    and _is_name(statement.targets[0], variable))
                    self.assertEqual(_call_name(body[position].value), "now_mu")
                    following = body[position + 1]
                    self.assertEqual(_call_name(following.value), "self.dds_FORT.set")
                    amplitude = {k.arg: k.value for k in following.value.keywords}["amplitude"]
                    self.assertEqual(_base_of(amplitude), "self.stabilizer_FORT.amplitudes")
                    self.assertEqual(_subscript_index(amplitude), index)

    # ------------------------------------------------------------- shot cycle
    def test_stage_b_shot_cycle_matches_the_design_table(self):
        loop = _measurement_loop(self.function(STAGE_B))
        cycle = []
        for statement in loop.body:
            if (isinstance(statement, ast.Expr)
                    and _call_name(statement.value) == "self.ttl_exc0_switch.on"):
                break
            cycle.append(statement)
        code = compile(ast.Module(body=cycle, type_ignores=[]), "<shot cycle>", "exec")
        per_cycle = {0: set(), 1: set()}
        controls = []
        for measurement in range(40):
            scope = {"self": types.SimpleNamespace(measurement=measurement),
                     "dark_time_echo_s": "echo", "dark_time_Ramsey_s": "Ramsey"}
            exec(code, scope)
            k = measurement % 20
            shot_type, j = EXPECTED_SHOT_TYPE[k], EXPECTED_J[k]
            self.assertEqual(scope["shot_type"], shot_type, f"k={k}")
            self.assertEqual(scope["drive"], shot_type in (0, 1), f"k={k}")
            self.assertEqual(scope["echo"], shot_type in (1, 3), f"k={k}")
            self.assertEqual(scope["dark_time_s"], "echo" if shot_type in (1, 3) else "Ramsey")
            if j is None:
                self.assertEqual(scope["phase_turns"], 0.0, f"k={k}")
                controls.append(shot_type)
            else:
                self.assertEqual(scope["phase_turns"], j * 0.125, f"k={k}")
                per_cycle[shot_type].add(scope["phase_turns"])
        eight_phases = {j * 0.125 for j in range(8)}
        self.assertEqual(per_cycle, {0: eight_phases, 1: eight_phases})
        self.assertEqual(sorted(controls), [2, 2, 2, 2, 3, 3, 3, 3])

    # -------------------------------------------------------------- datasets
    def test_rows_are_appended_right_after_end_measurement_under_its_guard(self):
        guard_test = ast.dump(ast.parse("not self.in_health_check", mode="eval").body)
        for name in (STAGE_A, STAGE_B):
            with self.subTest(function=name):
                body = _measurement_loop(self.function(name)).body
                index = next(i for i, statement in enumerate(body)
                             if isinstance(statement, ast.Expr)
                             and _call_name(statement.value) == "end_measurement")
                guard = body[index + 1]
                self.assertIsInstance(guard, ast.If)
                self.assertEqual(ast.dump(guard.test), guard_test)
                appended = _appended_names(guard)
                self.assertEqual(sorted(appended), sorted(ROW_NAMES))
                self.assertEqual(len(_appended_names(_measurement_loop(self.function(name)))),
                                 len(ROW_NAMES), "each row name appended exactly once per shot")
                if name == STAGE_A:
                    values = {call.args[0].value: call.args[1] for call in ast.walk(guard)
                              if _call_name(call) == "self.append_to_dataset"}
                    self.assertEqual(values["holding_shot_type_of_row"].value, 2)
                    self.assertEqual(values["holding_phase_turns_of_row"].value, 0.0)

    def test_every_appended_holding_name_is_seeded_in_base(self):
        for name in (STAGE_A, STAGE_B):
            appended = _appended_names(self.function(name))
            self.assertEqual(set(appended), ROW_NAMES | POINT_NAMES, name)
            self.assertEqual(len(appended), len(ROW_NAMES | POINT_NAMES), name)
        seeds = {}
        for node in ast.walk(self.base_method("initialize_result_state")):
            if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                    and isinstance(node.targets[0], ast.Name) \
                    and node.targets[0].id in ("integer_series", "float_series"):
                seeds[node.targets[0].id] = {
                    constant.value for constant in ast.walk(node.value)
                    if isinstance(constant, ast.Constant) and isinstance(constant.value, str)}
        self.assertLessEqual(INT_SERIES, seeds["integer_series"])
        self.assertLessEqual(FLOAT_SERIES, seeds["float_series"])
        self.assertFalse((ROW_NAMES | POINT_NAMES) & seeds["integer_series"] & seeds["float_series"])
        # seeded once per run, never per scan point: a per-point reset would cut
        # the rows off the AllSPCMs_RO1/RO2 rows they belong to
        reset = self.base_method("reset_result_state_for_scan_point")
        strings = {node.value for node in ast.walk(reset)
                   if isinstance(node, ast.Constant) and isinstance(node.value, str)}
        self.assertFalse({value for value in strings if value.startswith("holding_")})

    # ------------------------------------- release-and-recapture (Stage A copy)
    def _release_loop_body(self):
        return _measurement_loop(self.function(RELEASE)).body

    def _index_of_assign(self, body, variable):
        return next(i for i, statement in enumerate(body)
                    if isinstance(statement, ast.Assign)
                    and _is_name(statement.targets[0], variable))

    def _release_block_index(self, body):
        blocks = [i for i, statement in enumerate(body)
                  if isinstance(statement, ast.If)
                  and "t_FORT_drop" in ast.unparse(statement.test)]
        self.assertEqual(len(blocks), 1, "exactly one release block in the loop body")
        return blocks[0]

    def test_release_kernel_exists_once_is_a_kernel_and_follows_stage_b(self):
        function = self.function(RELEASE)
        self.assertEqual(self.names.count(RELEASE), 1, f"{RELEASE} is defined more than once")
        self.assertIn("kernel", [_dotted(d) for d in function.decorator_list])
        self.assertIn("experiment", RELEASE)  # the GVS registry takes it
        # inserted AFTER Stage B: Stage A and Stage B keep their places (and line numbers)
        self.assertEqual(self.names.index(RELEASE), self.names.index(STAGE_B) + 1)

    def test_release_kernel_is_stage_a_plus_exactly_its_three_changes(self):
        """Stage A's AST once the extra assert, the MW01 switch pair and the release block go."""
        stage_a = copy.deepcopy(self.function(STAGE_A))
        release = copy.deepcopy(self.function(RELEASE))
        for function in (stage_a, release):
            _strip_docstring(function)
            function.name = "kernel"
        extra = [statement for statement in release.body
                 if isinstance(statement, ast.Assert)
                 and "t_FORT_drop" in {node.attr for node in ast.walk(statement.test)
                                       if isinstance(node, ast.Attribute)}]
        self.assertEqual(len(extra), 1)
        release.body.remove(extra[0])
        loop = _measurement_loop(release)
        mw01 = [statement for statement in loop.body
                if isinstance(statement, ast.Expr)
                and _call_name(statement.value) in (MW + ".off", MW + ".on")]
        self.assertEqual(len(mw01), 2, "the MW01 off/on pair, unconditional in the loop body")
        removed = mw01 + [loop.body[self._release_block_index(loop.body)]]
        for statement in removed:
            loop.body.remove(statement)
        self.assertEqual(ast.dump(release), ast.dump(stage_a))

    def test_release_kernel_plays_the_MW01_pi_right_after_the_holding_entry(self):
        body = self._release_loop_body()
        entry = self._index_of_assign(body, "t_hold_entry")
        expected = [
            "t_hold_entry = now_mu()",
            "self.dds_FORT.set(frequency=self.f_FORT, "
            "amplitude=self.stabilizer_FORT.amplitudes[2])",
            "delay(2 * us)",
            "self.ttl_microwave_switch.off()",
            "delay(self.t_microwave_01_pulse)",
            "self.ttl_microwave_switch.on()",
            "self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, "
            "amplitude=dB_to_V(self.p_microwaves), phase=0.0, "
            "phase_mode=PHASE_MODE_CONTINUOUS)",
            "delay(2 * us)",
        ]
        found = [ast.unparse(statement) for statement in body[entry:entry + len(expected)]]
        self.assertEqual(found, expected)
        # the MW01 off() is the only drive-opening call of the function: no MW+RF pulse
        opening = [node for node in ast.walk(self.function(RELEASE))
                   if _call_name(node) in DRIVE_OPENING_CALLS]
        self.assertEqual([_call_name(node) for node in opening], [MW + ".off"])
        self.assertIs(opening[0], body[entry + 3].value)
        switches = [node for node in ast.walk(_measurement_loop(self.function(RELEASE)))
                    if _call_name(node) in DRIVE_SWITCH_CALLS]
        self.assertEqual(len(switches), 2, "MW01 off/on only; dds_MW_RF.sw never in the loop")

    def test_release_block_sits_at_R_before_the_first_slot_and_moves_only_the_FORT(self):
        body = self._release_loop_body()
        i = self._release_block_index(body)
        block = body[i]
        self.assertEqual(ast.unparse(block.test), "self.t_FORT_drop > 0")
        self.assertEqual([ast.unparse(statement) for statement in block.body],
                         ["self.dds_FORT.sw.off()", "delay(self.t_FORT_drop)",
                          "self.dds_FORT.sw.on()"])
        self.assertEqual(block.orelse, [])
        # R: right after the m11 DDS write + 2 us (where Stage B opens the MW+RF
        # switches), right before the first pi/2 slot, whose end anchors the dark time
        self.assertEqual(_call_name(body[i - 2].value), "self.dds_microwaves.set")
        self.assertEqual(ast.unparse(body[i - 1]), "delay(2 * us)")
        self.assertEqual(ast.unparse(body[i + 1]), "delay(t_half_pi)")
        self.assertEqual(ast.unparse(body[i + 2]), "t_end = now_mu()")
        entry = self._index_of_assign(body, "t_hold_entry")
        exit_ = self._index_of_assign(body, "t_hold_exit")
        mw01_on = next(k for k, statement in enumerate(body)
                       if isinstance(statement, ast.Expr)
                       and _call_name(statement.value) == MW + ".on")
        self.assertLess(entry, mw01_on)
        self.assertLess(mw01_on, i)
        self.assertLess(i, exit_)
        # the trap comes back at the HOLDING amplitude: no FORT set between the
        # entry set and the exit set
        between = [node for statement in body[entry + 2:exit_ + 1]
                   for node in ast.walk(statement)
                   if _call_name(node) == "self.dds_FORT.set"]
        self.assertEqual(between, [])
        # and the release is the only FORT switch in the loop
        fort_switch = [node for node in ast.walk(_measurement_loop(self.function(RELEASE)))
                       if str(_call_name(node)).startswith("self.dds_FORT.sw.")]
        self.assertEqual(len(fort_switch), 2)

    def test_release_kernel_plays_only_the_dark_blow_away(self):
        function = copy.deepcopy(self.function(RELEASE))
        _strip_docstring(function)
        handles = {}
        for node in ast.walk(function):
            if (isinstance(node, ast.Assign)
                    and _call_name(node.value) == "self.core_dma.get_handle"):
                handles[node.targets[0].id] = node.value.args[0].value
        self.assertEqual(handles, {"ba_dark_dma_handle": "chopped_blow_away_dark",
                                   "CW_OP_handle": "CW_optical_pumping"})
        called = {_call_name(node) for node in ast.walk(function)}
        self.assertIn(DARK_BA, called)
        self.assertNotIn(LIGHT_BA, called)
        # never the state-selective (light) blow-away trace, no drive/control switching
        strings = {node.value for node in ast.walk(function)
                   if isinstance(node, ast.Constant) and isinstance(node.value, str)}
        self.assertNotIn("chopped_blow_away", strings)
        plays = sorted(node.args[0].id for node in ast.walk(_measurement_loop(function))
                       if _call_name(node) == "self.core_dma.playback_handle")
        self.assertEqual(plays, ["CW_OP_handle", "ba_dark_dma_handle"])
        names = {node.id for node in ast.walk(function) if isinstance(node, ast.Name)}
        self.assertNotIn("drive", names)
        attributes = {node.attr for node in ast.walk(function)
                      if isinstance(node, ast.Attribute)}
        self.assertNotIn("blowaway_light_off", attributes)

    def test_release_kernel_asserts_come_first_and_add_only_t_FORT_drop(self):
        function = copy.deepcopy(self.function(RELEASE))
        _strip_docstring(function)
        reset = next(index for index, statement in enumerate(function.body)
                     if isinstance(statement, ast.Expr)
                     and _call_name(statement.value) == "self.core.reset")
        self.assertTrue(all(isinstance(statement, ast.Assert)
                            for statement in function.body[:reset]),
                        "asserts first, before any RTIO activity")
        asserts = [statement for statement in function.body
                   if isinstance(statement, ast.Assert)]
        self.assertEqual(len(asserts), reset)
        asserted = {node.attr for statement in asserts for node in ast.walk(statement.test)
                    if isinstance(node, ast.Attribute)}
        self.assertLessEqual({
            "t_delay_between_shots", "t_MW_RF_pi_pulse", "t_microwave_01_pulse",
            "t_pumping", "t_blowaway", "t_BA_chop_period", "enable_laser_feedback",
            "set_point_FORT_APD_holding", "t_FORT_drop",
        }, asserted)
        stage_a = copy.deepcopy(self.function(STAGE_A))
        _strip_docstring(stage_a)
        kept = [ast.dump(statement) for statement in stage_a.body
                if isinstance(statement, ast.Assert)]
        self.assertEqual([ast.dump(statement) for statement in asserts[:-1]], kept,
                         "Stage A's asserts kept, in order")
        self.assertEqual(ast.unparse(asserts[-1].test), "self.t_FORT_drop >= 0.0 and self.t_FORT_drop <= 200 * us")

    def test_release_kernel_writes_the_holding_set_point_once_before_the_feedback(self):
        function = self.function(RELEASE)
        writes = [node for node in ast.walk(function)
                  if isinstance(node, ast.Assign)
                  and any(isinstance(target, ast.Subscript)
                          and _base_of(target) == "self.stabilizer_FORT.set_points"
                          for target in node.targets)]
        self.assertEqual(len(writes), 1, "exactly one set_points write")
        write = writes[0]
        self.assertEqual(_subscript_index(write.targets[0]), 2, "only the holding set point [2]")
        self.assertEqual(_dotted(write.value), "self.set_point_FORT_APD_holding")
        self.assertIn(write, function.body, "unconditional, at the top level")
        feedback = [node.lineno for node in ast.walk(function)
                    if _call_name(node) == "run_feedback_and_record_FORT_MM_power"]
        self.assertTrue(feedback)
        self.assertLess(write.lineno, min(feedback))
        body = [statement for statement in function.body
                if not isinstance(statement, ast.Assert)]
        reset_index = next(index for index, statement in enumerate(body)
                           if isinstance(statement, ast.Expr)
                           and _call_name(statement.value) == "self.core.reset")
        self.assertIs(body[reset_index + 2], write,
                      "first statement after core.reset(); delay(1 * ms)")

    def test_release_kernel_appends_stage_a_datasets_only(self):
        """t_FORT_drop gets no dataset of its own: holding_exposure_of_row includes the release."""
        def appended(name):
            return sorted(call.args[0].value for call in ast.walk(self.function(name))
                          if _call_name(call) == "self.append_to_dataset")
        self.assertEqual(appended(RELEASE), appended(STAGE_A))
        body = self._release_loop_body()
        guard = body[next(i for i, statement in enumerate(body)
                          if isinstance(statement, ast.Expr)
                          and _call_name(statement.value) == "end_measurement") + 1]
        values = {call.args[0].value: ast.unparse(call.args[1]) for call in ast.walk(guard)
                  if _call_name(call) == "self.append_to_dataset"}
        self.assertEqual(values["holding_shot_type_of_row"], "2")
        self.assertEqual(values["holding_exposure_of_row"],
                         "self.core.mu_to_seconds(t_hold_exit - t_hold_entry)")


if __name__ == "__main__":
    unittest.main()
