"""Structural guards on subroutines/experiment_functions_two_nodes.py.

AST checks rather than behavioural ones, because the mistakes they catch
COMPILE CLEANLY and run against the wrong hardware, so neither the
hardware-free suite nor the offline compile sweep can see them.

In two-node mode EVERY device names its node -- Base publishes no bare device
aliases, so a bare device name cannot compile. The invariants worth pinning:

  1. A VALUE-CARRYING call must name a node. set(), set_mu(), set_att() and
     set_dac() each carry a frequency, amplitude or voltage, and the two nodes
     disagree about nearly all of them -- f_FORT 245 vs 240 MHz, every coil
     voltage.

  2. A bare name must be one Base actually publishes. The allowed set is
     DERIVED by building a real two-node Base, so it cannot drift: since no
     device aliases are published, any bare device name fails here.

  3. RAW physical names stay out. self.ttl0, self.sampler0 and self.zotino0 all
     RESOLVE in two-node mode and silently point at the master, because
     bind_physical_device calls setattr_device(unified_name) before applying
     the presentation name and Node1's unified names equal the standalone ones.

  4. At most four timeline events may share a timestamp. The SED has 8 FIFOs
     and DISCARDS the overflow with no exception, so this one is about events
     that never happen rather than events that happen wrongly.

  5. The two readouts must switch identical beams, or the retention ratio they
     form is meaningless.

Import-order note: this module imports the two-node functions, which import
artiq names. test_base_experiment_master_satellite installs a minimal stub
lacking TFloat and friends, so load order cannot be relied on; this file
widens the shared stub itself.
"""

import ast
import copy
import difflib
import sys
import types
import unittest
from pathlib import Path


_STUB_MARKER = "_qn_hardware_free_stub"


def _identity_decorator(function=None, **kwargs):
    if function is not None:
        return function
    return lambda decorated: decorated


def _artiq_experiment_stub_or_none():
    """Return the artiq.experiment stub to (re)configure, or None.

    Never shadows a real artiq installation: the ARTIQ repository scan imports
    test files inside a live worker.
    """
    existing_artiq = sys.modules.get("artiq")
    if existing_artiq is not None:
        if getattr(existing_artiq, _STUB_MARKER, False):
            return sys.modules["artiq.experiment"]
        return None
    try:
        import artiq  # noqa: F401
    except ImportError:
        artiq_module = types.ModuleType("artiq")
        setattr(artiq_module, _STUB_MARKER, True)
        experiment_module = types.ModuleType("artiq.experiment")
        artiq_module.experiment = experiment_module
        sys.modules["artiq"] = artiq_module
        sys.modules["artiq.experiment"] = experiment_module
        return experiment_module
    return None


_experiment_stub = _artiq_experiment_stub_or_none()
if _experiment_stub is not None:
    _stub_exports = {
        # the GVS health check catches it around scheduler.pause()
        "TerminationRequested": type(
            "TerminationRequested", (Exception,), {}),
        "EnvExperiment": object,
        "kernel": _identity_decorator,
        "rpc": _identity_decorator,
        "delay": lambda duration: None,
        "delay_mu": lambda duration: None,
        "at_mu": lambda timestamp: None,
        "now_mu": lambda: 0,
        "parallel": None,
        "sequential": None,
        "NumberValue": lambda value, **kwargs: value,
        "BooleanValue": lambda value=False, **kwargs: value,
        "StringValue": lambda value, **kwargs: value,
        "EnumerationValue": lambda values, **kwargs: tuple(values)[0],
        "TBool": bool,
        "TFloat": float,
        "TInt32": int,
        "TInt64": int,
        "TStr": str,
        "MHz": 1e6,
        "kHz": 1e3,
        "ms": 1e-3,
        "us": 1e-6,
        "ns": 1e-9,
        "s": 1.0,
        "V": 1.0,
    }
    for _name, _value in _stub_exports.items():
        if not hasattr(_experiment_stub, _name):
            setattr(_experiment_stub, _name, _value)

    # The two-node functions import the AD9910 phase modes (parity mapping),
    # and the GVS mixin the RTIOUnderflow exception. Same block the GVS,
    # optimizer and microwave test modules carry; setdefault so whichever
    # test module loads first wins and the others extend rather than clobber.
    _coredevice = types.ModuleType("artiq.coredevice")
    _exceptions = types.ModuleType("artiq.coredevice.exceptions")

    class _RTIOUnderflow(Exception):
        pass

    _exceptions.RTIOUnderflow = _RTIOUnderflow
    _ad9910 = types.ModuleType("artiq.coredevice.ad9910")
    for _constant in (
        "PHASE_MODE_ABSOLUTE",
        "PHASE_MODE_CONTINUOUS",
        "PHASE_MODE_TRACKING",
        "RAM_DEST_ASF",
        "RAM_MODE_RAMPUP",
    ):
        setattr(_ad9910, _constant, 0)
    _urukul = types.ModuleType("artiq.coredevice.urukul")
    _urukul.CFG_MASK_NU = 0
    sys.modules.setdefault("artiq.coredevice", _coredevice)
    sys.modules.setdefault("artiq.coredevice.exceptions", _exceptions)
    sys.modules.setdefault("artiq.coredevice.ad9910", _ad9910)
    sys.modules.setdefault("artiq.coredevice.urukul", _urukul)
    if hasattr(_experiment_stub, "__all__"):
        _experiment_stub.__all__ = sorted(
            set(_experiment_stub.__all__) | set(_stub_exports)
        )


from GeneralVariableScan_master_satellite_mixin import (  # noqa: E402
    build_two_node_function_registry,
)
from utilities.BaseExperiment_master_satellite import (  # noqa: E402
    BaseExperimentMasterSatellite,
)


_MODULE_PATH = Path("subroutines/experiment_functions_two_nodes.py")

#: Calls that carry a per-node value and therefore must name a node.
_VALUE_CARRYING_CALLS = ("set", "set_mu", "set_att", "set_dac")

#: Raw physical device names. Each RESOLVES in two-node mode and points at a
#: specific crate while reading as node-neutral.
_RAW_DEVICE_PREFIXES = ("ttl", "sampler", "zotino", "urukul", "spi_")

#: Non-device bare names the file legitimately reads: run-global state, host
#: result scalars and buffers, and the dataset helpers.
_ALLOWED_NON_DEVICE = {
    "core", "core_dma", "scheduler",
    "measurement", "measurements_progress", "n_measurements",
    "two_atom_threshold", "two_atom_threshold_for_loading",
    "t_Node2_rtio_offset_mu", "t_Node2_excitation_delay_mu",
    "max_atom_check_tries_two_node", "max_loading_rounds",
    "n_alternating_RO_windows_per_node",
    "t_alternating_RO_window", "t_alternating_RO_pad",
    "atom_loading_time", "atom_loading_time_list",
    "n_atom_loaded_per_iteration", "n_feedback_per_iteration",
    "in_health_check",
    "AllSPCMs_RO1", "AllSPCMs_RO2",
    "AllSPCMs_RO1_list", "AllSPCMs_RO2_list",
    "AllSPCMs_alternating_RO_Node1", "AllSPCMs_alternating_RO_Node2",
    "print_async", "append_to_dataset", "set_dataset", "get_dataset",
    "write_results",
}


def _self_attributes(node):
    """Every attribute read off `self`, with its line number."""
    return [
        (item.attr, item.lineno)
        for item in ast.walk(node)
        if isinstance(item, ast.Attribute)
        and isinstance(item.value, ast.Name)
        and item.value.id == "self"
    ]


#: The atom-atom entry points. The original names run the earlier sequences,
#: the _2 names the 2026-11-11 block (independent maintenance intervals and a
#: per-herald cycle log). Until 2026-11-14 that block redefined the original
#: names, and Python keeps the last definition. ZZ_3 (2026-11-16) is ZZ_2 with
#: a parity_11 coil reset between excitation cycles.
_ATOM_ATOM_ENTRY_POINTS = (
    "Two_nodes_atom_atom_ZZ_experiment",
    "Two_nodes_atom_atom_ZZ_2_experiment",
    "Two_nodes_atom_atom_ZZ_3_experiment",
    "Two_nodes_atom_atom_parity_experiment",
    "Two_nodes_atom_atom_parity_2_experiment",
    "Two_nodes_atom_atom_parity_3_experiment",
    # parity_3 with Node1's phase programmable, and its one-click local phase scan (2026-11-26)
    "Two_nodes_atom_atom_parity_4_experiment",
    "Two_nodes_atom_atom_local_phase_experiment",
    # the local scan with an optional preparation-only cycle, the Node2 Stage 1 pilot (2026-11-30)
    "Two_nodes_atom_atom_local_phase_2_experiment",
)


def _is_kernel(function):
    return any(isinstance(decorator, ast.Name) and decorator.id == "kernel"
               for decorator in function.decorator_list)


def _functions_run_by(tree):
    """Each top-level function -> the module functions it RUNS: itself and,
    for a host wrapper (no @kernel), the module functions it calls by name.

    Some entry points are host wrappers around a private kernel
    (Two_nodes_atom_atom_ZZ_2_experiment -> _run_atom_atom_ZZ_with_cycle_log,
    the parity entries -> _run_atom_atom_phase_scan_latest_ZZ and _ZZ_2), so
    what such an entry point writes is what its kernel writes.
    """
    functions = {node.name: node for node in tree.body
                 if isinstance(node, ast.FunctionDef)}
    run = {}
    for name, node in functions.items():
        run[name] = {name}
        if not _is_kernel(node):
            run[name] |= {item.func.id for item in ast.walk(node)
                          if isinstance(item, ast.Call)
                          and isinstance(item.func, ast.Name)
                          and item.func.id in functions}
    return run


class ExperimentFunctionsTwoNodesStructureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = _MODULE_PATH.read_text(encoding="utf-8")
        cls.tree = ast.parse(cls.source)
        cls.self_attributes = _self_attributes(cls.tree)

        # DERIVED, not hand-listed: actually build a two-node Base against the
        # hardware-free fake and collect every attribute it ends up with. That
        # is by construction the set of names a two-node kernel can reach, so
        # the guard cannot drift out of date as Base grows -- and if Base ever
        # stops publishing one of them, this test fails for the right reason
        # rather than silently widening.
        import test_base_experiment_master_satellite as base_tests

        experiment = base_tests.FakeExperiment()
        base = BaseExperimentMasterSatellite(experiment, "two_nodes")
        base.build()
        base.prepare()
        base.initialize_result_state()

        cls.published_bare = {
            name for name in vars(experiment)
            if not name.endswith(("_Node1", "_Node2"))
        } | _ALLOWED_NON_DEVICE
        # the two-node sequence settings, read bare from <x>_two_nodes
        cls.two_node_settings = set(base.two_node_shared_variable_map)

    def test_module_touches_self_attributes_at_all(self):
        """Guard the guard: if the walk finds nothing, the rest proves nothing."""
        self.assertGreater(len(self.self_attributes), 100)

    def test_value_carrying_calls_always_name_a_node(self):
        """set()/set_mu()/set_att()/set_dac() must target a _NodeX device.

        This is THE invariant of the broadcast design. A bare .set() would
        carry one frequency to two crates that disagree about it. The
        broadcast objects have no set() so the compiler already refuses, but
        set_dac on the Zotinos is not covered by that -- the Zotinos are not
        broadcast -- and this catches both in one place.
        """
        offenders = []
        for node in ast.walk(self.tree):
            if not isinstance(node, ast.Call):
                continue
            func = node.func
            if not isinstance(func, ast.Attribute):
                continue
            if func.attr not in _VALUE_CARRYING_CALLS:
                continue
            target = func.value
            # self.<device>.set(...)
            if not (isinstance(target, ast.Attribute)
                    and isinstance(target.value, ast.Name)
                    and target.value.id == "self"):
                continue
            if not target.attr.endswith(("_Node1", "_Node2")):
                offenders.append(
                    f"{_MODULE_PATH}:{func.lineno}: "
                    f"self.{target.attr}.{func.attr}(...)"
                )
        self.assertEqual(
            offenders, [],
            "These carry a per-node value but address a bare (broadcast) "
            "device. The two nodes disagree about nearly every frequency, "
            "amplitude and coil voltage, so each must name its node:\n  "
            + "\n  ".join(offenders),
        )

    def test_two_node_sequence_settings_are_never_read_per_node(self):
        """self.t_pumping, never self.t_pumping_Node1, for the ten settings.

        In two_nodes mode Base still loads both nodes' per-node copies
        (t_photon_collection_time_Node1 = 100 ns, _Node2 = 200 ns), so a read
        of one compiles and runs -- with the single-node value, ignoring
        t_photon_collection_time_two_nodes and every two-node override of
        it (those resolve to _two_nodes). Nothing else would catch that.
        """
        self.assertTrue(self.two_node_settings)
        offenders = []
        for name, line in self.self_attributes:
            for tail in ("_Node1", "_Node2"):
                if (name.endswith(tail)
                        and name[:-len(tail)] in self.two_node_settings):
                    offenders.append(f"{_MODULE_PATH}:{line}: self.{name}")
        self.assertEqual(
            offenders, [],
            "Two-node sequence settings are read bare (Base publishes them "
            "from <name>_two_nodes):\n  " + "\n  ".join(offenders),
        )

    def test_bare_names_are_ones_base_actually_publishes(self):
        """A bare name must be a broadcast alias, a shared detector, or a
        shared setting (a plain global, or a <x>_two_nodes one) -- not a
        per-node name someone forgot to suffix."""
        offenders = []
        for name, line in self.self_attributes:
            if name.endswith(("_Node1", "_Node2")) or name.startswith("_"):
                continue
            if name in self.published_bare:
                continue
            offenders.append(f"{_MODULE_PATH}:{line}: self.{name}")
        self.assertEqual(
            offenders, [],
            "Not published bare in two-node mode. Either suffix it with the "
            "node, or, if both nodes share one value, declare it in "
            "ExperimentVariables_master_satellite_global.py: as a plain "
            "global, or as <name>_two_nodes for a two-node sequence "
            "setting:\n  " + "\n  ".join(offenders),
        )

    def test_no_raw_physical_device_names(self):
        """self.ttl0 / self.sampler0 / self.zotino0 resolve -- to the MASTER."""
        offenders = []
        for name, line in self.self_attributes:
            if name.endswith(("_Node1", "_Node2")):
                continue
            for prefix in _RAW_DEVICE_PREFIXES:
                if not name.startswith(prefix):
                    continue
                tail = name[len(prefix):]
                if tail and (tail[0].isdigit() or prefix == "spi_"):
                    offenders.append(f"{_MODULE_PATH}:{line}: self.{name}")
        self.assertEqual(
            offenders, [],
            "Raw physical device names silently address one crate. Use the "
            "broadcast alias, or a _NodeX name:\n  " + "\n  ".join(offenders),
        )

    def test_registry_contains_exactly_the_intended_experiments(self):
        """The registry matches on the substring "experiment", so a helper
        that picked it up would appear in the dashboard as runnable."""
        registry = build_two_node_function_registry()
        self.assertEqual(
            set(registry),
            {
                "master_satellite_namespace_sanity_experiment",
                # Both advance criteria live here now, selected by the
                # global advance_if_atom_in_first_shot. There is no separate
                # _2_ entry point since 2026-10-12.
                "Two_nodes_atom_loading_experiment",
                # Both shots node-resolved, for per-node retention.
                "Two_nodes_alternating_retention_experiment",
                # Port of the standalone Two_node_single_photon_2_experiment.
                "Two_nodes_HOM_experiment",
                # Two-photon herald, then each node's atom read out: ZZ, and
                # the four-point phase scan (parity).
                "Two_nodes_atom_atom_ZZ_experiment",
                "Two_nodes_atom_atom_parity_experiment",
                # The 2026-11-11 versions of the two. A new version gets a
                # suffix rather than redefining a name (user, 2026-11-14).
                "Two_nodes_atom_atom_ZZ_2_experiment",
                "Two_nodes_atom_atom_parity_2_experiment",
                # ZZ_2 with a parity_11 coil reset between cycles (2026-11-16).
                "Two_nodes_atom_atom_ZZ_3_experiment",
                # parity_2 with ZZ_3's coil reset (2026-11-17).
                "Two_nodes_atom_atom_parity_3_experiment",
                # parity_3 with Node1's phase programmable, and its one-click
                # local phase scan (2026-11-26).
                "Two_nodes_atom_atom_parity_4_experiment",
                "Two_nodes_atom_atom_local_phase_experiment",
                # The local scan with an optional preparation-only cycle, the
                # Node2 Stage 1 pilot (2026-11-30).
                "Two_nodes_atom_atom_local_phase_2_experiment",
            },
        )
        module_functions = [
            node.name for node in self.tree.body
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
        ]
        for name in module_functions:
            if name in registry or name.startswith("_"):
                continue
            self.assertNotIn(
                "experiment", name,
                f"{name} would be picked up by the registry; rename it or "
                f"make it private.",
            )

    def test_no_function_is_defined_twice(self):
        """Python keeps the LAST of two same-named top-level definitions, so a
        pasted new version silently runs under the old name and the old
        version becomes unreachable. It did from 2026-11-11 to 11-14 for the
        atom-atom ZZ and parity entries. A new version gets a suffix instead
        (user, 2026-11-14: Two_nodes_atom_atom_ZZ_2_experiment).
        """
        names = [node.name for node in self.tree.body
                 if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                                      ast.ClassDef))]
        self.assertEqual(
            sorted({name for name in names if names.count(name) > 1}), [])

    def test_atom_atom_versions_run_their_own_kernels(self):
        """The original names run the earlier sequences, the _2 names the
        2026-11-11 block, and each parity wrapper calls its OWN kernel: a host
        wrapper looks the kernel up by name when it runs, so a wrong name
        would compile and silently run the other version. The h5 tells the
        versions apart by atomic_parity_code_version (parity) and
        atom_atom_cycle_log_version (written by the _2 entries and ZZ_3).
        """
        functions = {node.name: node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)}
        run = _functions_run_by(self.tree)
        expected = {
            # a kernel itself, called directly by GVS
            "Two_nodes_atom_atom_ZZ_experiment": set(),
            "Two_nodes_atom_atom_ZZ_2_experiment":
                {"_run_atom_atom_ZZ_with_cycle_log"},
            "Two_nodes_atom_atom_ZZ_3_experiment":
                {"_run_atom_atom_ZZ_3_with_cycle_log"},
            "Two_nodes_atom_atom_parity_experiment":
                {"_run_atom_atom_phase_scan_latest_ZZ"},
            "Two_nodes_atom_atom_parity_2_experiment":
                {"_run_atom_atom_phase_scan_latest_ZZ_2"},
            "Two_nodes_atom_atom_parity_3_experiment":
                {"_run_atom_atom_phase_scan_latest_ZZ_3"},
            # parity_4 runs parity_3's kernel; the local scan its one-click copy (2026-11-26)
            "Two_nodes_atom_atom_parity_4_experiment":
                {"_run_atom_atom_phase_scan_latest_ZZ_3"},
            "Two_nodes_atom_atom_local_phase_experiment":
                {"_run_atom_atom_local_phase_scan_ZZ_3"},
            # its preparation-cycle copy (2026-11-30)
            "Two_nodes_atom_atom_local_phase_2_experiment":
                {"_run_atom_atom_local_phase_scan_ZZ_3_2"},
        }
        self.assertEqual(set(expected), set(_ATOM_ATOM_ENTRY_POINTS))
        for entry_point, kernels in expected.items():
            self.assertEqual(run[entry_point] - {entry_point}, kernels,
                             entry_point)
            self.assertEqual(_is_kernel(functions[entry_point]), not kernels,
                             entry_point)
            for kernel_name in kernels:
                self.assertTrue(_is_kernel(functions[kernel_name]), kernel_name)

        def strings(name):
            return {item.value for item in ast.walk(functions[name])
                    if isinstance(item, ast.Constant)
                    and isinstance(item.value, str)}

        self.assertIn("20261110_latest_ZZ_append_only_v1",
                      strings("Two_nodes_atom_atom_parity_experiment"))
        self.assertIn("20261111_independent_maintenance_cycle_log_v2",
                      strings("Two_nodes_atom_atom_parity_2_experiment"))
        for entry_point in _ATOM_ATOM_ENTRY_POINTS:
            self.assertEqual(
                "atom_atom_cycle_log_version" in strings(entry_point),
                entry_point.endswith(("_2_experiment", "_3_experiment", "_4_experiment"))
                or entry_point == "Two_nodes_atom_atom_local_phase_experiment", entry_point)
        self.assertIn("coil_reset_every_cycle_then_periodic_recool_then_check_then_recool_if_passed",
                      strings("Two_nodes_atom_atom_ZZ_3_experiment"))
        self.assertIn("coil_reset_every_cycle_then_periodic_recool_then_check_then_recool_if_passed",
                      strings("Two_nodes_atom_atom_parity_3_experiment"))
        self.assertIn("20261117_parity_3_coil_reset_v1",
                      strings("Two_nodes_atom_atom_parity_3_experiment"))
        self.assertIn("20261126_parity_4_node1_phase_v1",
                      strings("Two_nodes_atom_atom_parity_4_experiment"))
        self.assertIn("20261126_local_phase_one_click_v1",
                      strings("Two_nodes_atom_atom_local_phase_experiment"))
        self.assertIn("20261130_local_phase_prep_cycle_v1",
                      strings("Two_nodes_atom_atom_local_phase_2_experiment"))

    def test_zz_3_resets_the_coils_after_every_non_herald_cycle(self):
        """Two_nodes_atom_atom_ZZ_3_experiment (2026-11-16) is ZZ_2 with a
        parity_11 coil reset (user: "modify ZZ experiment so that it mimics
        what parity11 does - to reset the coils"). In its excitation-cycle loop
        the PGC coils are loaded after EVERY non-herald cycle (ZZ_2: only when
        a recool or a check is due), after 1 ms more at the OP field and before
        a dark wait that brings the PGC dwell to ZZ_3_COIL_RESET_DWELL; the
        rest of the loop is ZZ_2's, statement for statement.
        """
        functions = {node.name: node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)}

        def cycle_loop(name):
            return next(node for node in ast.walk(functions[name])
                        if isinstance(node, ast.For)
                        and isinstance(node.target, ast.Name)
                        and node.target.id == "excitation_cycle").body

        def calls(statements, function_name):
            return [index for index, statement in enumerate(statements)
                    if isinstance(statement, ast.Expr)
                    and isinstance(statement.value, ast.Call)
                    and isinstance(statement.value.func, ast.Name)
                    and statement.value.func.id == function_name]

        def dumps(statements):
            return [ast.dump(statement) for statement in statements]

        prepare = "_atom_atom_prepare_PGC_field_both_nodes"
        zz2 = cycle_loop("_run_atom_atom_ZZ_with_cycle_log")
        zz3 = cycle_loop("_run_atom_atom_ZZ_3_with_cycle_log")
        # ZZ_2: the PGC coils only under `if recooling_due or atom_check_due`
        self.assertEqual(calls(zz2, prepare), [])
        zz2_if = next(index for index, statement in enumerate(zz2)
                      if isinstance(statement, ast.If)
                      and ast.unparse(statement.test) == "recooling_due or atom_check_due")
        # ZZ_3: once, unconditionally, after break_realtime and 1 ms at the OP field
        (index,) = calls(zz3, prepare)
        self.assertEqual(ast.unparse(zz3[index - 2]), "self.core.break_realtime()")
        self.assertEqual(ast.unparse(zz3[index - 1]), "delay(1 * ms)")
        # ... then the dark wait (four statements), before the recool and the check
        wait = "\n".join(ast.unparse(statement) for statement in zz3[index + 1:index + 5])
        self.assertTrue(wait.startswith("t_coil_reset_wait = ZZ_3_COIL_RESET_DWELL - 0.4 * ms"), wait)
        self.assertTrue(wait.endswith("if t_coil_reset_wait > 0.0:\n    delay(t_coil_reset_wait)"), wait)
        # everything else in the loop is ZZ_2's
        self.assertEqual(dumps(zz3[:index - 2]), dumps(zz2[:zz2_if]))
        # the wait's '- 0.4 * ms' is the helper's own settle: it must stay its last statement
        self.assertEqual(ast.unparse(functions[prepare].body[-1]), "delay(0.4 * ms)")
        self.assertEqual(dumps(zz3[index + 5:]), dumps(zz2[zz2_if + 1:]))
        # the dwell: parity_11's second-shot coil load -> next O.P. in RID 41301, in s
        (dwell,) = [ast.literal_eval(node.value) for node in self.tree.body
                    if isinstance(node, ast.Assign)
                    and [getattr(target, "id", None) for target in node.targets]
                    == ["ZZ_3_COIL_RESET_DWELL"]]
        self.assertAlmostEqual(dwell, 42.9e-3)

    def test_parity_3_resets_the_coils_after_every_non_herald_cycle(self):
        """Two_nodes_atom_atom_parity_3_experiment (2026-11-17) is parity_2 with
        ZZ_3's coil reset (user: "make another version so that it follows how it
        is being done in ZZ_3"): its excitation-cycle loop differs from
        parity_2's exactly as ZZ_3's differs from ZZ_2's, statement for statement.
        """
        functions = {node.name: node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)}

        def cycle_loop(name):
            return [ast.unparse(statement) for statement in next(
                node for node in ast.walk(functions[name])
                if isinstance(node, ast.For)
                and isinstance(node.target, ast.Name)
                and node.target.id == "excitation_cycle").body]

        def change(old, new):
            return [line for line in difflib.unified_diff(
                cycle_loop(old), cycle_loop(new), lineterm="", n=0)
                if not line.startswith(("---", "+++", "@@"))]

        zz = change("_run_atom_atom_ZZ_with_cycle_log", "_run_atom_atom_ZZ_3_with_cycle_log")
        parity = change("_run_atom_atom_phase_scan_latest_ZZ_2", "_run_atom_atom_phase_scan_latest_ZZ_3")
        self.assertTrue(zz)
        self.assertEqual(parity, zz)
        self.assertIn("+t_coil_reset_wait = ZZ_3_COIL_RESET_DWELL - 0.4 * ms", parity)

        # ... and over the WHOLE kernel (docstrings and print_async aside), so
        # parity_3 keeps parity_2's phase mapping and per-herald phase records
        def whole(name):
            function = copy.deepcopy(functions[name])
            function.name = "kernel"
            for node in ast.walk(function):
                if isinstance(getattr(node, "body", None), list):
                    node.body = [statement for statement in node.body
                                 if not (isinstance(statement, ast.Expr)
                                         and isinstance(statement.value, ast.Constant)
                                         and isinstance(statement.value.value, str))
                                 and not ast.unparse(statement).startswith("self.print_async(")] or [ast.Pass()]
            return ast.unparse(function).split("\n")

        def whole_change(old, new):
            return [line for line in difflib.unified_diff(whole(old), whole(new), lineterm="", n=0)
                    if not line.startswith(("---", "+++", "@@"))]

        self.assertEqual(whole_change("_run_atom_atom_phase_scan_latest_ZZ_2", "_run_atom_atom_phase_scan_latest_ZZ_3"),
                         whole_change("_run_atom_atom_ZZ_with_cycle_log", "_run_atom_atom_ZZ_3_with_cycle_log"))

    def test_parity_4_and_the_local_phase_scan_change_parity_3_only_as_documented(self):
        """Two_nodes_atom_atom_parity_4_experiment and
        Two_nodes_atom_atom_local_phase_experiment (2026-11-26, user: "build the
        parity_3 variant"): parity_4 runs parity_3's kernel itself; the local
        scan's kernel is parity_3's with exactly two statements changed (a
        one-click herald, the mapping at that click + the lead); both wrappers
        are parity_3's with the phase decode, the version records and, for the
        local scan, the one-excited-node check.
        """
        functions = {node.name: node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)}
        p3, p3_kernel = "Two_nodes_atom_atom_parity_3_experiment", "_run_atom_atom_phase_scan_latest_ZZ_3"
        p4, local = "Two_nodes_atom_atom_parity_4_experiment", "Two_nodes_atom_atom_local_phase_experiment"
        local_kernel = "_run_atom_atom_local_phase_scan_ZZ_3"

        def whole(name):
            function = copy.deepcopy(functions[name])
            function.name = "f"
            for node in ast.walk(function):
                if isinstance(getattr(node, "body", None), list):
                    node.body = [statement for statement in node.body
                                 if not (isinstance(statement, ast.Expr)
                                         and isinstance(statement.value, ast.Constant)
                                         and isinstance(statement.value.value, str))
                                 and not ast.unparse(statement).startswith("self.print_async(")] or [ast.Pass()]
            return [line.strip() for line in ast.unparse(function).split("\n")]

        def change(old, new):
            """Changed lines, the for-loop headers (the record tuples, compared below) and raise messages aside."""
            return sorted(line for line in difflib.unified_diff(whole(old), whole(new), lineterm="", n=0)
                          if not line.startswith(("---", "+++", "@@", "-for ", "+for ", "-raise ", "+raise ")))

        def records(name):
            """key -> value source of the (key, value) records the wrapper's loop writes."""
            loop = next(node for node in ast.walk(functions[name])
                        if isinstance(node, ast.For) and isinstance(node.target, ast.Tuple)
                        and isinstance(node.iter, ast.Tuple))
            return {element.elts[0].value: ast.unparse(element.elts[1]) for element in loop.iter.elts}

        # the local kernel: two statements, both on the herald path
        self.assertEqual(
            sorted(line for line in difflib.unified_diff(whole(p3_kernel), whole(local_kernel), lineterm="", n=0)
                   if not line.startswith(("---", "+++", "@@"))),
            sorted(["-if n_clicked == 2:", "-at_mu(click_sum_mu // 2 + mapping_lead_mu)",
                    "+if n_clicked == 1:", "+at_mu(click_sum_mu + mapping_lead_mu)"]))

        # parity_4 runs parity_3's kernel; the local scan its own
        run = _functions_run_by(self.tree)
        self.assertEqual(run[p4] - {p4}, {p3_kernel})
        self.assertEqual(run[local] - {local}, {local_kernel})

        decode = ["-phase2 = float(self.dummy_variable)",
                  "-if not math.isfinite(phase2) or not 0.0 <= phase2 < 1.0:",
                  "-self._atom_atom_phase_Node1 = 0.0",
                  "+value = float(self.dummy_variable)",
                  "+if not math.isfinite(value) or not 0.0 <= value < 1000.0:",
                  "+milliturns_Node1 = math.floor(value)",
                  "+phase1 = milliturns_Node1 / 1000.0",
                  "+phase2 = round(value - milliturns_Node1, 12)",
                  "+self._atom_atom_phase_Node1 = phase1"]
        self.assertEqual(change(p3, p4), sorted(decode))
        self.assertEqual(change(p3, local), sorted(decode + [
            "+excited = [node for node in ('Node1', 'Node2') if float(getattr(self, 'p_GRIN2_excitation_' + node))"
            " > LOCAL_PHASE_EXCITATION_OFF_DB]",
            "+if len(excited) != 1:",
            "-_run_atom_atom_phase_scan_latest_ZZ_3(self)",
            "+_run_atom_atom_local_phase_scan_ZZ_3(self)"]))

        # the records: parity_3's, with the documented values
        base = records(p3)
        common = {
            "phase_MW_RF_turns_Node1": "phase1",
            "atomic_parity_phase_source": "'dummy_variable_1000xNode1_plus_Node2_in_turns'",
            "atomic_parity_base_commit": "'d6cb5ee84787ed1315a26d78f895fe28f072bcf3'",
        }
        for name, changed in (
                (p4, dict(common, atomic_parity_code_version="'20261126_parity_4_node1_phase_v1'",
                          atomic_parity_mode="'atom_atom_two_click_herald'", atom_atom_herald_clicks="2",
                          atom_atom_mapping_reference="'mean_of_the_two_herald_clicks'")),
                (local, dict(common, atomic_parity_code_version="'20261126_local_phase_one_click_v1'",
                             atomic_parity_basis="'local_equatorial_phase_scan'",
                             atomic_parity_mode="'local_one_click_herald'", atomic_parity_excited_node="excited[0]",
                             atom_atom_herald_clicks="1", atom_atom_mapping_reference="'herald_click'"))):
            new = records(name)
            self.assertEqual(set(base) - set(new), set(), name)
            self.assertEqual({key: value for key, value in new.items() if base.get(key) != value}, changed, name)
        threshold = next(ast.literal_eval(node.value) for node in self.tree.body
                         if isinstance(node, ast.Assign)
                         and [target.id for target in node.targets] == ["LOCAL_PHASE_EXCITATION_OFF_DB"])
        self.assertEqual(threshold, -100.0)

    def test_local_phase_2_changes_the_local_kernel_only_as_documented(self):
        """Two_nodes_atom_atom_local_phase_2_experiment (2026-11-30, the Node2
        Stage 1 pilot; user: "Implement only what Stage 1 needs"): its kernel
        is the local scan's with the preparation-cycle statements and records
        only (the moved GRIN2 RF switch, the longer loop, no herald in a
        preparation cycle, excitation-cycle counts, three per-pass records),
        and the wrapper writes the local scan's records with the documented
        values changed and two condition records added."""
        functions = {node.name: node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)}
        local, local_kernel = "Two_nodes_atom_atom_local_phase_experiment", "_run_atom_atom_local_phase_scan_ZZ_3"
        local_2, kernel_2 = "Two_nodes_atom_atom_local_phase_2_experiment", "_run_atom_atom_local_phase_scan_ZZ_3_2"

        def whole(name):
            function = copy.deepcopy(functions[name])
            function.name = "f"
            for node in ast.walk(function):
                if isinstance(getattr(node, "body", None), list):
                    node.body = [statement for statement in node.body
                                 if not (isinstance(statement, ast.Expr)
                                         and isinstance(statement.value, ast.Constant)
                                         and isinstance(statement.value.value, str))
                                 and not ast.unparse(statement).startswith("self.print_async(")] or [ast.Pass()]
            return [line.strip() for line in ast.unparse(function).split("\n")]

        self.assertEqual(
            sorted(line for line in difflib.unified_diff(whole(local_kernel), whole(kernel_2), lineterm="", n=0)
                   if not line.startswith(("---", "+++", "@@"))),
            sorted(['+AllSPCMs_RO_atom_check_array = [0] * max(1, int((max_excitation_cycles + n_prep) / atom_check_every_n))', '+for excitation_cycle in range(max_excitation_cycles + n_prep):', '+if n_clicked == 1 and (not prep_cycle):', '+if n_prep < 0:', '+if not (n_prep > 0 and prep_gate_Node1):', '+if not (n_prep > 0 and prep_gate_Node2):', '+if prep_cycle and excitation_cycle == n_prep - 1:', '+if prep_gate_Node1:', '+if prep_gate_Node2:', '+n_prep = self._local_phase_prep_cycles', '+prep_cycle = excitation_cycle < n_prep', '+prep_gate_Node1 = self._local_phase_prep_gate_Node1', '+prep_gate_Node2 = self._local_phase_prep_gate_Node2', "+raise ValueError('_local_phase_prep_cycles must not be negative.')", "+self.append_to_dataset('excitation_cycle_of_row', excitation_cycle - n_prep)", "+self.append_to_dataset('local_phase_pass_checks_passed', n_passed_atom_checks)", "+self.append_to_dataset('local_phase_pass_heralded', 1 if heralded else 0)", "+self.append_to_dataset('local_phase_pass_prep_cycles', n_prep)", "+self.append_to_dataset('n_excitation_cycles', excitation_cycle - n_prep)", '+self.core.break_realtime()', '+self.dds_GRIN2_Node1.sw.on()', '+self.dds_GRIN2_Node2.sw.on()', '-AllSPCMs_RO_atom_check_array = [0] * max(1, int(max_excitation_cycles / atom_check_every_n))', '-for excitation_cycle in range(max_excitation_cycles):', '-if n_clicked == 1:', "-self.append_to_dataset('excitation_cycle_of_row', excitation_cycle)", "-self.append_to_dataset('n_excitation_cycles', excitation_cycle)", '-self.core.break_realtime()']))
        run = _functions_run_by(self.tree)
        self.assertEqual(run[local_2] - {local_2}, {kernel_2})

        def records(name):
            """key -> value source of the (key, value) records loop that writes the code version."""
            loop = next(node for node in ast.walk(functions[name])
                        if isinstance(node, ast.For) and isinstance(node.target, ast.Tuple)
                        and isinstance(node.iter, ast.Tuple)
                        and "atomic_parity_code_version" in ast.unparse(node.iter))
            return {element.elts[0].value: ast.unparse(element.elts[1]) for element in loop.iter.elts}

        base, new = records(local), records(local_2)
        self.assertEqual(set(base) - set(new), set())
        self.assertEqual({key: value for key, value in new.items() if base.get(key) != value}, {
            "atomic_parity_basis": "'local_Z_readout' if z_readout else 'local_equatorial_phase_scan'",
            "atomic_parity_phase_source": "'dummy_variable_1000xcondition_plus_excited_node_phase_in_turns'",
            "atomic_parity_code_version": "'20261130_local_phase_prep_cycle_v1'",
            "atomic_parity_excited_node": "excited_node",
            "local_phase_condition_encoding":
                "'dummy_variable = 1000 x condition + excited-node phase (turns); 0 A/X, 1 B/X, 2 A/Z, 3 B/Z'",
            "local_phase_prep_cycle_definition":
                "\"complete cycle with the excited node's GRIN2 RF off: OP, excitation trace and photon reads (no "
                "herald), 1 ms at the OP field, coil reset dwell, recool, atom check, recool\"",
        })

    def test_local_phase_2_wrapper_decodes_the_condition_and_writes_its_records(self):
        """The wrapper runs on the host, so neither the compile check nor the
        AST guards see what it does: per condition it hands the kernel the
        preparation-cycle count, the gated (excited) node, the analysis
        pulses and phases; it restores the stored pulses; it writes one row
        per new herald and one per scan point; an underflow trims the kernel's
        per-herald and per-pass arrays to the point's start and writes no
        rows; a misaligned array refuses the next point."""
        from subroutines import experiment_functions_two_nodes as module

        heralds_per_point = 2
        seen = []

        def fake_kernel(experiment, underflow=False):
            seen.append({key: getattr(experiment, key) for key in (
                "_local_phase_prep_cycles", "_local_phase_prep_gate_Node1", "_local_phase_prep_gate_Node2",
                "t_MW_RF_pulse_Node1", "t_MW_RF_pulse_Node2", "_atom_atom_phase_Node1", "_atom_atom_phase_Node2")})
            data = experiment.datasets
            for _ in range(heralds_per_point):
                data["parity_angle_780_HWP_Node1"].append(-0.6)
                for key in ("excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row",
                            "parity_MW_RF_phase_turns_Node1", "parity_MW_RF_phase_turns_Node2",
                            "parity_MW_RF_pulse_s_Node1", "parity_MW_RF_pulse_s_Node2",
                            "parity_MW_RF_pi_pulse_s_Node1", "parity_MW_RF_pi_pulse_s_Node2"):
                    data[key].append(0)
            for key in ("local_phase_pass_prep_cycles", "local_phase_pass_heralded",
                        "local_phase_pass_checks_passed"):
                data[key].extend([0, 0, 0])
            if underflow:
                raise module._AtomAtomPhaseRTIOUnderflow("injected")

        class Fake:
            def __init__(self):
                self.datasets = {"parity_angle_780_HWP_Node1": []}
                self.scan_variable1, self.scan_variable2 = "dummy_variable", None
                self.p_GRIN2_excitation_Node1, self.p_GRIN2_excitation_Node2 = -150.0, -8.0
                self.t_MW_RF_pi_pulse_Node1, self.t_MW_RF_pi_pulse_Node2 = 224.7e-6, 90.9e-6
                self.t_MW_RF_pulse_Node1 = self.t_MW_RF_pulse_Node2 = 0.0
                self.atom_check_every_n = self.recool_every_n_OP = 1
                self.t_recooling = 0.6e-3
                self.t_start_MW_mapping_mu_Node1, self.t_start_MW_mapping_mu_Node2 = 10000, 12000
                self.f_microwaves_11_dds_Node2, self.f_microwaves_m11_dds_Node2 = 339230000.0, 331939000.0
                self.f_MW_RF_dds_Node2, self.t_microwave_11_pulse_Node2 = 2738000.0, 8.1e-6
                self.enable_Catch_UnderFlow = True
                self.core = types.SimpleNamespace(seconds_to_mu=lambda seconds: int(seconds // 1e-9))

            def get_dataset(self, key, default=KeyError, archive=True):
                if key in self.datasets:
                    return self.datasets[key]
                if default is KeyError:
                    raise KeyError(key)
                return default

            def set_dataset(self, key, value, **kwargs):
                self.datasets[key] = list(value) if isinstance(value, list) else value

            def append_to_dataset(self, key, value):
                self.datasets[key].append(value)

        experiment = Fake()
        original = module._run_atom_atom_local_phase_scan_ZZ_3_2
        module._run_atom_atom_local_phase_scan_ZZ_3_2 = fake_kernel
        try:
            for dummy in (0.25, 1000.5, 2000.0, 3000.75):
                experiment.dummy_variable = dummy
                module.Two_nodes_atom_atom_local_phase_2_experiment(experiment)
            pi1, pi2 = 224.7e-6, 90.9e-6
            self.assertEqual([(s["_local_phase_prep_cycles"], s["_local_phase_prep_gate_Node1"],
                               s["_local_phase_prep_gate_Node2"]) for s in seen], [(0, False, True), (1, False, True),
                                                                                   (0, False, True), (1, False, True)])
            self.assertEqual([(s["t_MW_RF_pulse_Node1"], s["t_MW_RF_pulse_Node2"]) for s in seen],
                             [(0.5 * pi1, 0.5 * pi2), (0.5 * pi1, 0.5 * pi2), (0.5 * pi1, 0.0), (0.5 * pi1, 0.0)])
            self.assertEqual([(s["_atom_atom_phase_Node1"], s["_atom_atom_phase_Node2"]) for s in seen],
                             [(0.0, 0.25), (0.0, 0.5), (0.0, 0.0), (0.0, 0.75)])
            self.assertEqual((experiment.t_MW_RF_pulse_Node1, experiment.t_MW_RF_pulse_Node2), (0.0, 0.0))
            data = experiment.datasets
            self.assertEqual(data["local_phase_condition_of_row"], [0, 0, 1, 1, 2, 2, 3, 3])
            self.assertEqual(data["local_phase_prep_cycles_of_row"], [0, 0, 1, 1, 0, 0, 1, 1])
            self.assertEqual(data["local_phase_readout_Z_of_row"], [0, 0, 0, 0, 1, 1, 1, 1])
            self.assertEqual(set(data["local_phase_lead_mu_Node1_of_row"]), {10000})
            self.assertEqual(set(data["local_phase_lead_mu_Node2_of_row"]), {12000})
            self.assertEqual(set(data["local_phase_playback_lead_mu_of_row"]), {10000})
            self.assertEqual(set(data["local_phase_f11_Hz_of_row"]), {339230000.0})
            self.assertEqual(set(data["local_phase_t_MW11_s_of_row"]), {8.1e-6})
            self.assertEqual(data["local_phase_point_condition"], [0, 1, 2, 3])
            self.assertEqual(data["local_phase_point_heralds"], [2, 2, 2, 2])
            self.assertEqual(len(data["local_phase_pass_heralded"]), 12)
            self.assertEqual(data["atomic_parity_code_version"], "20261130_local_phase_prep_cycle_v1")

            # an underflow: the kernel's arrays go back to the point's start, no host rows, pulses restored
            module._run_atom_atom_local_phase_scan_ZZ_3_2 = lambda e: fake_kernel(e, underflow=True)
            experiment.dummy_variable = 1000.0
            with self.assertRaises(module._AtomAtomPhaseRTIOUnderflow):
                module.Two_nodes_atom_atom_local_phase_2_experiment(experiment)
            self.assertEqual(len(data["excitation_cycle_of_row"]), 8)
            self.assertEqual(len(data["local_phase_pass_heralded"]), 12)
            self.assertEqual(len(data["local_phase_condition_of_row"]), 8)
            self.assertEqual(data["local_phase_point_condition"], [0, 1, 2, 3])
            self.assertEqual((experiment.t_MW_RF_pulse_Node1, experiment.t_MW_RF_pulse_Node2), (0.0, 0.0))

            del data["parity_angle_780_HWP_Node1"][8:]  # the GVS rolls its herald arrays back itself

            # refusals before the kernel
            calls = len(seen)
            for dummy in (999.5, 4000.0, -0.1, float("nan")):
                experiment.dummy_variable = dummy
                with self.assertRaises(ValueError):
                    module.Two_nodes_atom_atom_local_phase_2_experiment(experiment)
            data["local_phase_condition_of_row"].pop()
            experiment.dummy_variable = 0.0
            with self.assertRaisesRegex(ValueError, "local_phase_condition_of_row"):
                module.Two_nodes_atom_atom_local_phase_2_experiment(experiment)
            self.assertEqual(len(seen), calls)
        finally:
            module._run_atom_atom_local_phase_scan_ZZ_3_2 = original

    def test_every_gate_is_matched_by_exactly_one_fetch_per_counter(self):
        """Each gate_rising pushes one total; each fetch_count pops one.

        Fetching twice for one gate reads a total that is not there; fetching
        too few leaves the FIFO filling. Both compile cleanly.
        """
        for node in self.tree.body:
            if not isinstance(node, ast.FunctionDef):
                continue
            gates = fetches = 0
            for inner in ast.walk(node):
                if not isinstance(inner, ast.Call):
                    continue
                func = inner.func
                if not isinstance(func, ast.Attribute):
                    continue
                target = func.value
                if not (isinstance(target, ast.Attribute)
                        and target.attr.endswith("_counter")):
                    continue
                if func.attr.startswith("gate_rising"):
                    gates += 1
                elif func.attr == "fetch_count":
                    fetches += 1
            if gates == 0 and fetches == 0:
                continue
            self.assertEqual(
                gates, fetches,
                f"{node.name} opens {gates} counter gate(s) but performs "
                f"{fetches} fetch_count call(s). Each gate must be read "
                f"exactly once -- an edge counter is drained by reading it.",
            )

    # artiq/gateware/rtio/sed/core.py: lane_count=8.
    SED_LANE_COUNT = 8
    # Lab rule: group timeline events in fours, so there is 2x headroom on the
    # 8 FIFOs rather than the zero margin an 8-event group would have.
    MAX_EVENTS_PER_TIMESTAMP = 4

    def test_no_run_of_switch_events_shares_a_timestamp(self):
        """Consecutive switch calls with no delay between them are DROPPED.

        Every .sw.on()/.off() is one rtio_output. From the SED design note,
        artiq/gateware/rtio/sed/__init__.py:

            "When an event is submitted, it is written into the current FIFO
             if its timestamp is strictly increasing. Otherwise, the current
             FIFO number is incremented by one (and wraps around, if the
             current FIFO was the last) and the event is written there, unless
             that FIFO already contains an event with a greater timestamp. In
             that case, an asynchronous error is reported."

            "The maximum number of simultaneous events (on different
             channels), and the maximum number of active timeline 'rewinds',
             are equal to the number of FIFOs."

        So the budget is 8, and SIMULTANEOUS EVENTS AND REWINDS SHARE IT. Past
        8, do_write stays 0 and the event is silently discarded: no exception,
        just an "RTIO sequence error involving channel ..." line in the core
        log and a switch that never moved.

        This guard counts straight-line runs of switch events only. Rewinds --
        a backward at_mu, or each statement after the first inside `with
        parallel:` -- draw on the same 8. The file's largest `with parallel:`
        gates four counters, so there is headroom, but a future change that
        adds rewinds next to a long run can still exceed the budget without
        tripping this test.

        Observed on hardware 2026-10-07 (RID 38676): the loader turned on both
        repumps, both cooling DPs and all twelve fiber AOMs at one timestamp --
        16 events. Events 9-16 were dropped, so A3/A4/A5/A6 never switched on
        EITHER node and the MOT ran on two of six beams. The log named
        0x01002f = ttl_urukul4_sw1 = dds_AOM_A6_Node2, the 16th and last event.

        Two-node mode is where this bites: the legacy two-node code ran one
        kernel per crate, so each issued only 8. Merging them onto one timeline
        doubled every switching point.

        The rule, from the lab owner: at least 5 us between consecutive switch
        events. That also clears the separate slack-erosion failure, since the
        cursor then advances 5 us per event against ~0.7 us of submission cost.
        """
        def is_event(stmt):
            """Anything that puts an event on the timeline without advancing it."""
            if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call):
                func = stmt.value.func
                if isinstance(func, ast.Attribute):
                    if func.attr in ("on", "off") and not stmt.value.args:
                        return True
                    # dds.set / zotino.set_dac / dds.set_att count too: they are
                    # timeline events like any other.
                    if func.attr in ("set", "set_dac", "set_att"):
                        return True
            return False

        def advances_cursor(stmt):
            # NOT ast.With: `with parallel:` restarts every branch at the
            # block's entry time, so each branch's FIRST event shares one
            # timestamp with every other branch's first event. Treating the
            # block as opaque would hide exactly the collision this guard
            # exists to find. Handled explicitly in walk() instead.
            if False:
                return True
            if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call):
                func = stmt.value.func
                name = (
                    func.id if isinstance(func, ast.Name)
                    else getattr(func, "attr", "")
                )
                # at_mu COUNTS as advancing. That is an assumption, and it
                # holds because every at_mu left in this file targets a
                # computed FORWARD offset (the alternating readout's window
                # grid). What would break it is the no-op pattern -- capture
                # `x = now_mu()` while the cursor still sits on an event's
                # timestamp, then at_mu(x) -- which separates nothing. The
                # per-node stages that used to do exactly that now use
                # `with parallel` instead, and
                # test_no_now_mu_anchor_captures_a_live_timestamp keeps it so.
                return name in ("delay", "delay_mu", "at_mu", "break_realtime")
            return False

        def is_parallel_block(stmt):
            """True only for `with parallel:`.

            Every OTHER `with` in a kernel is an ordinary context manager whose
            body runs sequentially -- `with self.core_dma.record(...)` is the
            one in this file, and `with sequential:` would be another. The
            branch-collision model below is correct only for `parallel`:
            applied to a DMA recording it counts every top-level statement in
            the trace as sharing the block's entry timestamp, which reported
            all 52 events of record_CW_optical_pumping_both_nodes as one
            timestamp. Until that function existed every `with` here was
            `with parallel`, so the distinction had never mattered.
            """
            for item in stmt.items:
                expr = item.context_expr
                if isinstance(expr, ast.Name) and expr.id == "parallel":
                    return True
            return False

        def first_statements(stmts):
            """Statements that can execute first -- an unguarded `if` may be
            skipped, so it falls through to whatever follows it."""
            reachable = []
            for stmt in stmts:
                if isinstance(stmt, ast.If):
                    reachable += first_statements(stmt.body)
                    if stmt.orelse:
                        reachable += first_statements(stmt.orelse)
                        break
                    continue
                reachable.append(stmt)
                break
            return reachable

        def first_statements_that_are_events(stmts):
            """Branch-entry statements that put an event on the timeline.

            In a `with parallel:` block each top-level statement is its own
            branch and every branch restarts at the block's entry time, so
            these all land on ONE timestamp.
            """
            return [
                stmt
                for branch in stmts
                for stmt in first_statements([branch])
                if is_event(stmt)
            ]

        offenders = []

        def walk(stmts, counts, function_name):
            """Propagate the running event count along every path."""
            for stmt in stmts:
                if advances_cursor(stmt):
                    counts = {0}
                    continue
                if is_event(stmt):
                    counts = {c + 1 for c in counts}
                    worst = max(counts)
                    if worst > self.MAX_EVENTS_PER_TIMESTAMP:
                        offenders.append((function_name, stmt.lineno, worst))
                    continue
                if isinstance(stmt, ast.If):
                    taken = walk(stmt.body, set(counts), function_name)
                    if stmt.orelse:
                        counts = taken | walk(
                            stmt.orelse, set(counts), function_name
                        )
                    else:
                        counts = taken | counts
                    continue
                if isinstance(stmt, ast.With):
                    if not is_parallel_block(stmt):
                        # Ordinary context manager: the body is sequential, so
                        # just carry the running count through it.
                        counts = walk(stmt.body, set(counts), function_name)
                        continue
                    # Every branch starts at the block's entry timestamp, so
                    # their first events collide with each other and with
                    # whatever already shares that timestamp.
                    entry = max(counts)
                    starters = len(first_statements_that_are_events(stmt.body))
                    if entry + starters > self.MAX_EVENTS_PER_TIMESTAMP:
                        offenders.append(
                            (function_name, stmt.lineno, entry + starters)
                        )
                    outgoing = set()
                    for branch in stmt.body:
                        outgoing |= walk([branch], set(counts), function_name)
                    counts = outgoing or {0}
                    continue
                if isinstance(stmt, (ast.For, ast.While)):
                    exits = walk(stmt.body, set(counts), function_name)
                    # a second pass with the loop's own exit counts, so a
                    # group that straddles the back-edge is seen
                    walk(stmt.body, set(exits), function_name)
                    counts = exits | counts
            return counts

        for node in self.tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                walk(node.body, {0}, node.name)

        self.assertFalse(
            offenders,
            "more than "
            + str(self.MAX_EVENTS_PER_TIMESTAMP)
            + " timeline events share one timestamp (function, line, count): "
            + repr(offenders)
            + f". The gateware DISCARDS silently past {self.SED_LANE_COUNT}. "
            f"Put delay(5 * us) after every "
            f"{self.MAX_EVENTS_PER_TIMESTAMP}.",
        )

    def test_the_two_readouts_set_up_identical_optics(self):
        """RO1 and RO2 must leave the beams in the same state.

        Retention is RO2 compared against RO1, so any beam that is on for one
        shot and off for the other does not merely add noise -- it makes the
        ratio meaningless.

        Found on hardware 2026-10-07 from "readout1 and readout2 have different
        fluorescence distribution": PGC_and_RO_with_on_chip_beams is True on
        both nodes, second_shot had an `else` turning A5/A6 OFF, and first_shot
        had no `else` at all -- so A5/A6 kept the ON state the loader left them
        in. The first readout ran on six beams and the second on four. The same
        asymmetry is still present in the single-node original.

        Compares the per-node-suffix-stripped action shapes, so it checks the
        STRUCTURE (which device, which branch condition) rather than literal
        text.
        """
        functions = {
            node.name: node for node in self.tree.body
            if isinstance(node, ast.FunctionDef)
        }

        def optical_actions(function):
            actions = []

            def walk(stmts, conditions):
                for stmt in stmts:
                    if isinstance(stmt, ast.If):
                        test = ast.unparse(stmt.test)
                        walk(stmt.body, conditions + [test])
                        if stmt.orelse:
                            walk(stmt.orelse, conditions + ["NOT " + test])
                        continue
                    if isinstance(stmt, ast.With):
                        walk(stmt.body, conditions)
                        continue
                    if (isinstance(stmt, ast.Expr)
                            and isinstance(stmt.value, ast.Call)
                            and isinstance(stmt.value.func, ast.Attribute)):
                        func = stmt.value.func
                        if func.attr in ("on", "off"):
                            target = ast.unparse(func.value)
                            actions.append((
                                (target + "." + func.attr).replace(
                                    "_Node1", "_N").replace("_Node2", "_N"),
                                tuple(
                                    c.replace("_Node1", "_N").replace(
                                        "_Node2", "_N")
                                    for c in conditions
                                ),
                            ))

            walk(function.body, [])
            counts = {}
            for action in actions:
                counts[action] = counts.get(action, 0) + 1
            return counts

        first = optical_actions(functions["first_shot"])
        second = optical_actions(functions["second_shot"])

        only_first = {k: v for k, v in first.items() if second.get(k) != v}
        only_second = {k: v for k, v in second.items() if first.get(k) != v}

        self.assertEqual(
            (only_first, only_second), ({}, {}),
            "first_shot and second_shot switch different beams, so RO1 and RO2 "
            "are not comparable and the retention ratio is meaningless. "
            f"only in first_shot: {only_first}; only in second_shot: "
            f"{only_second}",
        )

    def test_no_now_mu_anchor_captures_a_live_timestamp(self):
        """`x = now_mu()` must not sit on an event's timestamp.

        The pattern that breaks the same-timestamp guard is: emit an event,
        capture `x = now_mu()` while the cursor is still ON that event's
        timestamp, then at_mu(x) -- which separates nothing, so every event
        placed at that anchor piles onto the original. It reads like clean
        anchored code and the guard's "at_mu advances" assumption hides it.

        Found by an audit on 2026-10-07 as a 3-event pile-up in the loader's
        PGC block. The fix was structural rather than a pad: `with parallel`
        gives a common start and a resync past the longest branch for free, so
        the per-node stages need no anchor at all.

        Allowed: a capture preceded by something that ADVANCES the cursor, so
        the anchor lands on fresh time.
        """
        def is_event(stmt):
            return (
                isinstance(stmt, ast.Expr)
                and isinstance(stmt.value, ast.Call)
                and isinstance(stmt.value.func, ast.Attribute)
                and stmt.value.func.attr in ("on", "off", "set", "set_dac",
                                             "set_att")
            )

        def is_now_mu_capture(stmt):
            return (
                isinstance(stmt, ast.Assign)
                and isinstance(stmt.value, ast.Call)
                and isinstance(stmt.value.func, ast.Name)
                and stmt.value.func.id == "now_mu"
            )

        offenders = []

        def scan(stmts, function_name):
            previous = None
            for stmt in stmts:
                if is_now_mu_capture(stmt) and previous is not None:
                    if is_event(previous):
                        offenders.append((function_name, stmt.lineno))
                for attribute in ("body", "orelse", "finalbody"):
                    inner = getattr(stmt, attribute, None)
                    if isinstance(inner, list) and inner:
                        scan(inner, function_name)
                previous = stmt

        for node in self.tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                scan(node.body, node.name)

        self.assertFalse(
            offenders,
            "now_mu() captured while the cursor still sits on an event's "
            f"timestamp (function, line): {offenders}. Every at_mu to that "
            f"anchor piles onto that event. Put a delay before the capture, "
            f"or use `with parallel` and drop the anchor.",
        )

    def test_every_confirm_loop_records_its_first_shot_alive_time(self):
        """Each confirm loop writes Atom_loading_time_first_shot_alive, and the
        applet is asked for by exactly the entry points that run one (a host
        wrapper's loop lives in the kernel it calls), the ZZ entries excepted.

        A confirm loop is recognised by its n_first_shot_confirm_tries append.
        A new one that forgets the time would leave the applet showing the
        previous run's times; a name missing from FIRST_SHOT_ALIVE_EXPERIMENTS
        would never open it.
        """
        import applets_master_satellite as applets

        def appends(node, name):
            return any(
                isinstance(item, ast.Call)
                and isinstance(item.func, ast.Attribute)
                and item.func.attr == "append_to_dataset"
                and item.args
                and isinstance(item.args[0], ast.Constant)
                and item.args[0].value == name
                for item in ast.walk(node)
            )

        functions = [node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)]
        confirm = {node.name for node in functions
                   if appends(node, "n_first_shot_confirm_tries")}
        timed = {node.name for node in functions
                 if appends(node, "Atom_loading_time_first_shot_alive")}
        self.assertTrue(confirm, "found no confirm loop at all")
        self.assertEqual(timed, confirm)
        run = _functions_run_by(self.tree)
        entry_points = {name for name in build_two_node_function_registry()
                        if run[name] & confirm}
        # Every confirm loop is run by some entry point.
        self.assertEqual(
            confirm - set().union(*(run[name] for name in entry_points)),
            set())
        # Not in the list, as before the 2026-11-14 _2 rename: the ZZ entries
        # write the time but never asked for the applet. Adding them changes
        # which applets a ZZ run opens; decide that deliberately.
        # The Node2 Stage 1 pilot's entry point (2026-11-30) runs with
        # create_applets off and leaves applets_master_satellite unchanged.
        without_applet = {"Two_nodes_atom_atom_ZZ_experiment",
                          "Two_nodes_atom_atom_ZZ_2_experiment",
                          "Two_nodes_atom_atom_ZZ_3_experiment",
                          "Two_nodes_atom_atom_local_phase_2_experiment"}
        self.assertLessEqual(without_applet, entry_points)
        self.assertEqual(set(applets.FIRST_SHOT_ALIVE_EXPERIMENTS),
                         entry_points - without_applet)

    def test_parity_passes_per_point_feed_the_retention_applet(self):
        """The atom-atom runs (ZZ and parity, original and _2) count heralds
        in n_measurements but write the shots once per pass, so they record
        each scan point's passes, and the two-node retention applet groups
        the shots by them.

        Only those entry points (through the kernel a host wrapper calls)
        append n_passes_per_iteration; in every other two-node experiment it
        stays at its seed and the applet groups by n_measurements, as those
        write one shot per measurement.
        """
        import applets_master_satellite as applets

        def appends(node, name):
            return any(
                isinstance(item, ast.Call)
                and isinstance(item.func, ast.Attribute)
                and item.func.attr == "append_to_dataset"
                and item.args
                and isinstance(item.args[0], ast.Constant)
                and item.args[0].value == name
                for item in ast.walk(node)
            )

        functions = [node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)]
        writers = {node.name for node in functions
                   if appends(node, "n_passes_per_iteration")}
        run = _functions_run_by(self.tree)
        self.assertEqual(
            {name for name in build_two_node_function_registry()
             if run[name] & writers},
            set(_ATOM_ATOM_ENTRY_POINTS),
        )
        retention = next(spec for spec in applets.TWO_NODE_APPLET_SPECS
                         if spec.title == "retention and loading AllSPCMs")
        self.assertIn(("--passes_per_point", "n_passes_per_iteration"),
                      retention.options)
        self.assertIn("two_atom_threshold", retention.args)

    def test_any_click_ends_the_cycles_excitation_attempts(self):
        """In HOM and parity, the attempt loop stops at the first attempt with
        a click on any SPCM (user, 2026-10-29): both nodes' atom-photon
        entanglement must come from the same attempt, so a later attempt may
        only follow one with no click at all.

        Pinned structurally: the `for excitation_attempt` loop holds a
        `break` under an `if` that tests the click times (HOM) or n_clicked
        (atom-atom), and in every atom-atom entry point (ZZ and parity,
        original and _2, through the kernel a host wrapper calls) that break
        comes after the herald's.
        """
        def attempt_loop(function_name):
            function = next(node for node in self.tree.body
                            if isinstance(node, ast.FunctionDef)
                            and node.name == function_name)
            return next((node for node in ast.walk(function)
                         if isinstance(node, ast.For)
                         and isinstance(node.target, ast.Name)
                         and node.target.id == "excitation_attempt"), None)

        def breaking_ifs(loop):
            """The ifs in the loop whose own body breaks, with the names
            their test reads."""
            return [(node, {item.id for item in ast.walk(node.test)
                            if isinstance(item, ast.Name)})
                    for node in ast.walk(loop)
                    if isinstance(node, ast.If)
                    and any(isinstance(item, ast.Break) for item in node.body)]

        clicks = {"SPCM0_click_time", "SPCM1_click_time",
                  "SPCM0_OtherNode_click_time", "SPCM1_OtherNode_click_time"}
        hom = breaking_ifs(attempt_loop("Two_nodes_HOM_experiment"))
        self.assertTrue(any(clicks <= tested for _, tested in hom),
                        [tested for _, tested in hom])

        def on_n_clicked(parity, op):
            def compares(test):
                # the herald test may carry a further conjunct
                # (local_phase_2, 2026-11-30: `and not prep_cycle`)
                if isinstance(test, ast.BoolOp) and isinstance(test.op, ast.And):
                    test = test.values[0]
                return (isinstance(test, ast.Compare)
                        and isinstance(test.left, ast.Name)
                        and test.left.id == "n_clicked"
                        and isinstance(test.ops[0], op))
            return [node for node, _ in parity if compares(node.test)]

        run = _functions_run_by(self.tree)
        for entry_point in _ATOM_ATOM_ENTRY_POINTS:
            loops = [loop for loop in map(attempt_loop, sorted(run[entry_point]))
                     if loop is not None]
            self.assertEqual(len(loops), 1, entry_point)
            parity = breaking_ifs(loops[0])
            herald = on_n_clicked(parity, ast.Eq)
            any_click = on_n_clicked(parity, ast.Gt)
            self.assertEqual(len(herald), 1, entry_point)
            self.assertEqual(len(any_click), 1, entry_point)
            self.assertLess(herald[0].lineno, any_click[0].lineno, entry_point)

    def test_photon_rows_record_their_excitation_attempt(self):
        """HOM (per photon row) and the atom-atom runs (per herald) write each
        row's attempt within its cycle beside its t1, so the analysis can keep
        the first attempt only (2026-10-29). Pinned: exactly those entry
        points (HOM, and ZZ and parity, original and _2, through the kernel a
        host wrapper calls) run an excitation_attempt_of_row append, each
        writer as often as reference_tStamps_t1, and the HOM row index stores
        the loop's excitation_attempt.
        """
        def appends(node, name):
            return sum(
                1 for item in ast.walk(node)
                if isinstance(item, ast.Call)
                and isinstance(item.func, ast.Attribute)
                and item.func.attr == "append_to_dataset"
                and item.args
                and isinstance(item.args[0], ast.Constant)
                and item.args[0].value == name)

        functions = {node.name: node for node in self.tree.body
                     if isinstance(node, ast.FunctionDef)}
        writers = {name for name, node in functions.items()
                   if appends(node, "excitation_attempt_of_row")}
        run = _functions_run_by(self.tree)
        self.assertEqual(
            {name for name in build_two_node_function_registry()
             if run[name] & writers},
            {"Two_nodes_HOM_experiment"} | set(_ATOM_ATOM_ENTRY_POINTS))
        for name in writers:
            self.assertEqual(appends(functions[name], "excitation_attempt_of_row"),
                             appends(functions[name], "reference_tStamps_t1"), name)
        stored = [item for item in ast.walk(functions["Two_nodes_HOM_experiment"])
                  if isinstance(item, ast.Assign)
                  and isinstance(item.targets[0], ast.Subscript)
                  and isinstance(item.targets[0].value, ast.Name)
                  and item.targets[0].value.id == "attempt_of_row"
                  and isinstance(item.value, ast.Name)
                  and item.value.id == "excitation_attempt"]
        self.assertEqual(len(stored), 1)

    def test_every_amplitude_index_read_is_an_index_fed_back(self):
        """A setpoint index the sequence READS must be one feedback WRITES.

        FeedbackChannel.amplitudes is np.zeros(len(set_points)) with only [0]
        seeded (aom_feedback.py:106), and run(setpoint_index=N) writes ONLY
        amplitudes[N]. An index that is never fed back therefore stays 0.0 --
        and 0.0 read back as a dds amplitude turns the FORT OFF rather than
        raising, so nothing anywhere complains.

        Found on 2026-10-07: the interleaved two-node feedback paired one node
        with one index (Node1 at 2, Node2 at 1) instead of running each node at
        both, so stabilizer_FORT_Node1.amplitudes[1] stayed 0.0 while
        first_shot, second_shot and two_node_alternating_shot all read exactly
        that index. Node1's FORT would have been commanded to zero amplitude at
        every readout.
        """
        # indices written: stabilizer_<x>_<Node>.run(setpoint_index=N), with a
        # bare run() meaning index 0
        written = {}
        # indices read: self.stabilizer_<x>_<Node>.amplitudes[N]
        read = {}

        for inner in ast.walk(self.tree):
            if isinstance(inner, ast.Call):
                func = inner.func
                if (isinstance(func, ast.Attribute) and func.attr == "run"
                        and isinstance(func.value, ast.Attribute)
                        and func.value.attr.startswith("stabilizer_")):
                    channel = func.value.attr
                    index = 0
                    for keyword in inner.keywords:
                        if keyword.arg == "setpoint_index":
                            self.assertIsInstance(
                                keyword.value, ast.Constant,
                                f"{channel}.run() setpoint_index must be a "
                                f"literal for this guard to reason about it",
                            )
                            index = keyword.value.value
                    written.setdefault(channel, set()).add(index)
            if isinstance(inner, ast.Subscript):
                value = inner.value
                if (isinstance(value, ast.Attribute)
                        and value.attr == "amplitudes"
                        and isinstance(value.value, ast.Attribute)
                        and value.value.attr.startswith("stabilizer_")):
                    if isinstance(inner.slice, ast.Constant):
                        read.setdefault(value.value.attr, set()).add(
                            inner.slice.value
                        )

        self.assertTrue(read, "no amplitudes[...] reads found; guard is inert")

        for channel, indices in sorted(read.items()):
            # laser_stabilizer_<Node>.run() also feeds back the FORT channel at
            # index 0, so index 0 is always available.
            fed_back = written.get(channel, set()) | {0}
            missing = sorted(indices - fed_back)
            self.assertFalse(
                missing,
                f"{channel}.amplitudes{missing} is read by the sequence but "
                f"never written: run() is only called at setpoint_index "
                f"{sorted(written.get(channel, set()))}. Those entries are "
                f"still np.zeros, so the dds would be set to amplitude 0.0.",
            )

    def test_gating_always_uses_all_four_canonical_detectors(self):
        """All four SPCMs see both nodes, so a gate must open all four.

        Forgetting one reads a quarter low and still runs. Counting gates use
        the four *_counter devices; photon-timestamp gates (the excitation
        trace) use the four TTL inputs themselves. Either way it is the whole
        set of four, never a mix.
        """
        counters = {
            "ttl_SPCM0_counter", "ttl_SPCM1_counter",
            "ttl_SPCM0_OtherNode_counter", "ttl_SPCM1_OtherNode_counter",
        }
        timestamp_inputs = {
            "ttl_SPCM0", "ttl_SPCM1",
            "ttl_SPCM0_OtherNode", "ttl_SPCM1_OtherNode",
        }
        for node in self.tree.body:
            if not isinstance(node, ast.FunctionDef):
                continue
            gated = {
                func.value.attr
                for func in (
                    item.func for item in ast.walk(node)
                    if isinstance(item, ast.Call)
                )
                if isinstance(func, ast.Attribute)
                and func.attr.startswith("gate_rising")
                and isinstance(func.value, ast.Attribute)
            }
            if not gated:
                continue
            self.assertIn(
                gated, (counters, timestamp_inputs),
                f"{node.name} gates {sorted(gated)}; it must gate all four "
                f"canonical detectors.",
            )

    def test_sanity_attributes_are_all_reachable_concepts(self):
        """The sanity list must name only things two-node mode really has."""
        from subroutines import experiment_functions_two_nodes as module
        for name in module.MASTER_SATELLITE_SANITY_ATTRIBUTES:
            if name in self.published_bare:
                continue
            self.assertTrue(
                name.endswith(("_Node1", "_Node2")),
                f"{name} is neither node-suffixed nor published bare, so the "
                f"sanity check would look for something that cannot exist.",
            )

    def test_waveplate_helper_moves_each_nodes_780_plates_to_its_targets(self):
        """set_780_waveplates_both_nodes runs on the host, so neither the
        compile check nor the AST guards see it: each node's two 780 plates go
        to that node's targets, in that node's device units."""
        from subroutines import experiment_functions_two_nodes as module

        moves = []

        class FakeView:
            def __init__(self, node):
                self.node = node

            def move_to(self, position, axis):
                moves.append((self.node, axis, position))

        experiment = types.SimpleNamespace(
            k10cr1_ndsp_Node1=FakeView("Node1"),
            k10cr1_ndsp_Node2=FakeView("Node2"),
            deg_to_pos_Node1=1000.0, deg_to_pos_Node2=2000.0,
            target_780_HWP_Node1=10.0, target_780_QWP_Node1=20.5,
            target_780_HWP_Node2=30.0, target_780_QWP_Node2=210.0,
        )
        module.set_780_waveplates_both_nodes(experiment)
        self.assertEqual(
            moves,
            [
                ("Node1", "780_HWP", 10000),
                ("Node1", "780_QWP", 20500),
                ("Node2", "780_HWP", 60000),
                ("Node2", "780_QWP", 420000),
            ],
        )


if __name__ == "__main__":
    unittest.main()
