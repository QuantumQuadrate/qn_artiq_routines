"""Base hardware orchestration for the master-satellite architecture."""

import json
import logging
from pathlib import Path

import numpy as np
from artiq.experiment import kernel, delay, ms, rpc, us

from utilities.conversions import dB_to_V

# Must stay a module-level import, exactly as the standalone BaseExperiment
# does it. subroutines/aom_feedback.py captures os.getcwd() at import time and
# builds its feedback_channels.json path from it; the ARTIQ worker chdirs into
# the run's results directory before prepare() runs, so importing it lazily
# from prepare_laser_stabilizer() captures the results directory instead and
# the config file is not found.
from subroutines.aom_feedback import AOMPowerStabilizer

from ExperimentVariables_master_satellite_Node1 import NODE1_VARIABLES
from ExperimentVariables_master_satellite_Node2 import NODE2_VARIABLES
from ExperimentVariables_master_satellite_global import (
    MASTER_SATELLITE_VARIABLES,
)
from utilities.DeviceAliases_master_satellite import (
    DeviceAliasesMasterSatellite,
)


def merge_per_node_override_dictionaries(
    experiment,
    active_nodes,
    resolve_target,
    eval_globals,
    argument_prefix="override_ExperimentVariables",
    global_variable_names=None,
):
    """Merge the global and per-node experiment-variable override dictionaries.

    An experiment declares one override field per node --
    override_ExperimentVariables_Node1 and _Node2 -- and only the running
    node's is read. That is the whole point: both can stay populated, so
    switching nodes needs no editing of either.

    The idle node's dictionary is NOT EVALUATED, let alone resolved. Both
    steps would raise, for two separate reasons:
    resolve_experiment_variable_target rejects the other node's names on
    purpose, and in single_node mode the other node's attributes are never
    loaded at all, since _load_experiment_variables walks active_nodes only.
    So an entry written as {'f_FORT_Node2': self.f_FORT_Node2} fails inside
    eval, before resolution is ever reached.

    Names may be written BARE or already suffixed, in either mode: the owning
    node is handed to resolve_experiment_variable_target, so {'t_FORT_drop': ...}
    in override_ExperimentVariables_Node1 means t_FORT_drop_Node1 and
    {'t_FORT_drop_Node1': ...} means the same thing. This is why two_nodes mode
    accepts a bare name here while still rejecting one for a scan variable:
    the field names the node, so nothing is ambiguous.

    THE GLOBAL FIELD (since 2026-10-29; the GVS passes global_variable_names,
    the microwave optimizer does not). f"{argument_prefix}_global" holds what
    both nodes share: the master-satellite globals (two_atom_threshold,
    t_delay_between_shots, ...) and, in two_nodes mode, the two-node sequence
    settings written bare ({'t_pumping': ...} means t_pumping_two_nodes there;
    see BaseExperimentMasterSatellite.TWO_NODES_SUFFIX). It is read in both
    modes, and every entry must resolve to a global: a per-node variable
    there raises and names the node fields instead. Unlike the old shared
    override_ExperimentVariables (removed 2026-10-01), it cannot silently do
    nothing -- it holds only names no node field owns.

    A global in a node's field still works, so a submission saved before the
    global field existed runs unchanged, but it is reported with a warning:
    the global field is where it belongs. Without global_variable_names (the
    microwave optimizer) a node's field takes globals silently, as before.

    eval_globals is the CALLING MODULE's globals(), so override text keeps
    being evaluated in the namespace it always was -- entries like
    {'t_FORT_drop': 5*us} depend on the units and numpy names each
    experiment file imports.

    A target named by two of these fields raises rather than letting
    declaration order silently pick a winner.
    """
    merged = {}
    provenance = {}

    def evaluate(argument_name):
        expression = getattr(experiment, argument_name, None)
        # A cleared field, or one an older submission does not carry,
        # means "no overrides", not a syntax error.
        if expression is None or not str(expression).strip():
            return {}

        try:
            overrides = eval(expression, eval_globals, {"self": experiment})
        except Exception as error:
            raise ValueError(
                f"Could not evaluate {argument_name} {expression!r}: {error}"
            ) from error

        if not isinstance(overrides, dict):
            raise ValueError(
                f"{argument_name} must evaluate to a dictionary."
            )
        return overrides

    def add(target, value, source):
        if target in merged:
            raise ValueError(
                f"Experiment variable {target!r} is overridden twice: "
                f"once via {provenance[target]} and again via "
                f"{source}. Remove one of them."
            )
        merged[target] = value
        provenance[target] = source

    node_fields = f"{argument_prefix}_" + " or _".join(active_nodes)
    if global_variable_names is not None:
        argument_name = f"{argument_prefix}_global"
        for name, value in evaluate(argument_name).items():
            # No owning node: a bare name is either a global (or, in
            # two_nodes, a two-node sequence setting) or an error.
            try:
                target = resolve_target(str(name))
            except ValueError as error:
                raise ValueError(
                    f"{argument_name}: {name!r} is not a global ({error}). "
                    f"Per-node variables go in {node_fields}."
                ) from error
            if target not in global_variable_names:
                raise ValueError(
                    f"{argument_name}: {name!r} is the per-node variable "
                    f"{target!r}. Per-node variables go in {node_fields}."
                )
            add(target, value, f"{name!r} in {argument_name}")

    misplaced = []
    for node in active_nodes:
        argument_name = f"{argument_prefix}_{node}"
        for name, value in evaluate(argument_name).items():
            # The owning node is passed so a BARE node-specific name resolves
            # against this dictionary's node. In single_node that was already
            # the behaviour, via the compatibility map; in two_nodes a bare
            # name used to raise "ambiguous", which it is not here -- the
            # field itself says which node the entry belongs to.
            target = resolve_target(str(name), node)
            if (global_variable_names is not None
                    and target in global_variable_names):
                misplaced.append(f"{name!r} in {argument_name}")
            add(target, value, f"{name!r} in {argument_name}")

    if misplaced:
        logging.warning(
            "Shared (global) variables given in a node's override field: "
            "%s. They are applied, but belong in %s_global.",
            ", ".join(misplaced), argument_prefix,
        )

    return merged


class BaseExperimentMasterSatellite:
    """Expose and initialize master-satellite hardware for one or two nodes.

    Device resolution is delegated to :class:`DeviceAliasesMasterSatellite`.
    This class owns logical presentation, the fixed shared-SPCM policy, and the
    lifecycle of the one canonical core.
    """

    VALID_MODES = ("single_node", "two_nodes")
    VALID_NODES = ("Node1", "Node2")
    #: A global named <x>_two_nodes is what a two_nodes run reads as the bare
    #: self.<x>, the way a single_node run reads self.<x> from <x>_NodeX
    #: (compatibility_variable_map, refresh_compatibility_variables). So the
    #: two-node sequence reads plain names, like single-node code, and a
    #: two-node run cannot disturb the per-node values single-node experiments
    #: use. These globals are loaded only in two_nodes mode, and in two_nodes
    #: mode the bare name resolves to them while the per-node names are
    #: rejected (resolve_experiment_variable_target).
    #:
    #: Settings that are one value in BOTH modes are plain globals instead
    #: (t_delay_between_shots, enable_laser_feedback, ...), declared once in
    #: ExperimentVariables_master_satellite_global.py.
    TWO_NODES_SUFFIX = "_two_nodes"
    NODE_LEGACY_NAMES = {"Node1": "alice", "Node2": "bob"}
    SATELLITE_DESTINATION = 1

    DDS_ALIASES = (
        "dds_FORT",
        "dds_cooling_DP",
        "dds_GRIN2",
        "dds_MW_RF",
        "dds_microwaves",
        "dds_GRIN1",
        "dds_AOM_A1",
        "dds_AOM_A2",
        "dds_AOM_A3",
        "dds_AOM_A4",
        "dds_AOM_A5",
        "dds_AOM_A6",
    )

    CPLDS = ("urukul0_cpld", "urukul1_cpld", "urukul2_cpld")
    # Every Urukul channel of one node, in standalone naming. Used to reach
    # the OTHER node's RF switches without going through the DDS alias
    # machinery, which needs per-node defaults that single-node mode
    # deliberately does not load for the unselected node.
    URUKUL_CHANNELS = tuple(
        f"urukul{card}_ch{channel}"
        for card in range(3)
        for channel in range(4)
    )
    SAMPLERS = ("sampler0", "sampler1", "sampler2")
    ZOTINOS = ("zotino0",)
    TTLS = tuple(f"ttl{i}" for i in range(16))
    EDGE_COUNTERS = (
        "ttl0_counter",
        "ttl1_counter",
        "ttl2_counter",
        "ttl3_counter",
        "ttl8_counter",
        "ttl9_counter",
        "ttl10_counter",
        "ttl11_counter",
    )

    # The standalone two-node handshake cables were removed on 2026-10-19:
    # Node1 ttl10, ttl11, ttl12, ttl15 and Node2 ttl9, ttl10, ttl15 (unified
    # ttl25, ttl26, ttl31) were left with nothing connected. Node1 ttl15 has
    # since become Node1's ttl_D1_pumping_switch (below). The legacy handshake
    # aliases stay so old code still builds, but each now points at its
    # node's dummy TTL, a channel with nothing connected:
    #   Node1: dummy input ttl3, dummy output ttl12
    #   Node2: dummy input ttl8, dummy output ttl15 (unified ttl24, ttl31)
    # Inputs go to the dummy input and outputs to the dummy output. Each
    # node's dummies are its own, so no alias reaches across DRTIO.
    NODE_TTL_ALIASES = {
        "Node1": {
            "ttl_microwave_switch": "ttl4",
            "ttl_repump_switch": "ttl5",
            "ttl_exc0_switch": "ttl6",
            "ttl_pumping_repump_switch": "ttl7",

            "ttl_GRIN2_switch": "ttl13",
            "ttl_GRIN1_switch": "ttl14",
            "ttl_D1_pumping_switch": "ttl15",

            ########## dummy
            "ttl_node2_input1": "ttl3",
            "ttl_node1_output1": "ttl12",
            "ttl_node1_output2": "ttl12",
        },
        "Node2": {
            "ttl_microwave_switch": "ttl4",
            "ttl_repump_switch": "ttl5",
            "ttl_exc0_switch": "ttl6",
            "ttl_pumping_repump_switch": "ttl7",

            "ttl_D1_pumping_switch": "ttl12",
            "ttl_GRIN2_switch": "ttl13",
            "ttl_GRIN1_switch": "ttl14",

            ########## dummy
            "ttl_node1_input1": "ttl8",
            "ttl_node1_input2": "ttl8",
            "ttl_node2_output1": "ttl15",
        },
    }

    # Dummy aliases are retained only for legacy single-node presentation.
    # They follow the same per-node dummies. Node2's two outputs used to sit
    # on ttl5, its real repump switch. Node1's ttl_D1_pumping_switch is no longer a
    # dummy (NODE_TTL_ALIASES): an entry here would override it in
    # single-node mode.
    COMPATIBILITY_DUMMY_TTL_ALIASES = {
        "Node1": {
            "ttl_node2_output1": "ttl12",
            "ttl_node1_input1": "ttl3",
            "ttl_node1_input2": "ttl3",
        },
        "Node2": {
            "ttl_node2_input1": "ttl8",
            "ttl_node1_output1": "ttl15",
            "ttl_node1_output2": "ttl15",
        },
    }

    SPCM_DEVICES = {
        "SPCM_H1": ("ttl0", "ttl0_counter"),
        "SPCM_V1": ("ttl1", "ttl1_counter"),
        "SPCM_H2": ("ttl8", "ttl8_counter"),
        "SPCM_V2": ("ttl9", "ttl9_counter"),
    }

    LEGACY_SPCM_ALIASES = {
        "ttl_SPCM0": "SPCM_H1",
        "ttl_SPCM1": "SPCM_V1",
        "ttl_SPCM0_OtherNode": "SPCM_H2",
        "ttl_SPCM1_OtherNode": "SPCM_V2",
    }

    SINGLE_NODE_WIRING_METADATA = {
        "Node1": {
            "coil_names": ["AZ bottom", "AZ top", "AX", "AY"],
            "AZ_bottom_Zotino_channel": 0,
            "AZ_top_Zotino_channel": 1,
            "AX_Zotino_channel": 13,
            "AY_Zotino_channel": 14,
            "coil_channels": [0, 1, 13, 14],
            "UV_trig_channel": [8],
            "Osc_trig_channel": [10],
            "FORT_MM_sampler_ch": 7,
            "GRIN1_sampler_ch": 4,
            "Magnetometer_X_ch": 1,
            "Magnetometer_Y_ch": 2,
            "Magnetometer_Z_ch": 3,
        },
        "Node2": {
            "coil_names": ["AZ bottom", "AZ top", "AX", "AY"],
            "AZ_bottom_Zotino_channel": 0,
            "AZ_top_Zotino_channel": 1,
            "AX_Zotino_channel": 2,
            "AY_Zotino_channel": 3,
            "coil_channels": [0, 1, 2, 3],
            "UV_trig_channel": [8],
            "Osc_trig_channel": [10],
            "FORT_MM_sampler_ch": 7,
            "GRIN1_sampler_ch": 4,
            "Magnetometer_X_ch": 1,
            "Magnetometer_Y_ch": 2,
            "Magnetometer_Z_ch": 3,
        },
    }

    #: Per-detector readout scalars the reused experiment_functions read and
    #: write. A class constant rather than a local because the per-iteration
    #: display datasets below are derived from it, and those are needed in two
    #: places that must not drift apart.
    DETECTOR_RESULT_NAMES = (
        "SPCM0_RO1", "SPCM0_RO2", "SPCM1_RO1", "SPCM1_RO2",
        "SPCM0_OtherNode_RO1", "SPCM0_OtherNode_RO2",
        "SPCM1_OtherNode_RO1", "SPCM1_OtherNode_RO2",
    )

    #: The non-detector per-iteration display datasets, appended to the
    #: derived per-detector ones by current_iteration_dataset_names().
    CURRENT_ITERATION_EXTRA_NAMES = (
        "AllSPCMs_RO1_current_iteration",
        "AllSPCMs_RO2_current_iteration",
        "AllSPCMs_alternating_RO_Node1_current_iteration",
        "AllSPCMs_alternating_RO_Node2_current_iteration",
        "AllSPCMs_alternating_RO_alice_current_iteration",
        "AllSPCMs_alternating_RO_bob_current_iteration",
        # The four per-node readout histograms: two shots x two nodes.
        "AllSPCMs_alternating_RO1_Node1_current_iteration",
        "AllSPCMs_alternating_RO1_Node2_current_iteration",
        "AllSPCMs_alternating_RO2_Node1_current_iteration",
        "AllSPCMs_alternating_RO2_Node2_current_iteration",
        "test_dataset",
    )

    MAGNETOMETER_RESULT_DATASETS = (
        "Magnetometer_Zero_X",
        "Magnetometer_Zero_Y",
        "Magnetometer_Zero_Z",
        "Magnetometer_OP_X",
        "Magnetometer_OP_Y",
        "Magnetometer_OP_Z",
        "Magnetometer_MOT_X",
        "Magnetometer_MOT_Y",
        "Magnetometer_MOT_Z",
    )

    # Legacy FORT-polarization helpers and routines address these transient
    # monitors and persistent waveplate calibrations by their standalone
    # names; single-node mode stores them node-suffixed.
    POLARIZATION_RESULT_DATASETS = (
        "FORT_MM_monitor",
        "FORT_APD_monitor",
        "HWP_angle",
        "QWP_angle",
        "best_852HWP_to_max",
        "best_852QWP_to_max",
        "best_852_power",
        "best_852_power_ref",
    )

    # Microwave scans persist these resonance/pi-pulse calibrations and
    # health-check fidelities by their standalone names; single-node mode
    # stores them node-suffixed so Node1 and Node2 results stay separate.
    MICROWAVE_CALIBRATION_DATASETS = (
        "f_microwaves_00_dds",
        "f_microwaves_01_dds",
        "f_microwaves_11_dds",
        "f_microwaves_m10_dds",
        "f_microwaves_m11_dds",
        "t_microwave_00_pulse",
        "t_microwave_01_pulse",
        "t_microwave_11_pulse",
        "t_microwave_m10_pulse",
        "t_MW_RF_pulse",
        "t_MW_RF_pi_pulse",
        "health_check_uw_freq00",
        "health_check_uw_freq01",
        "health_check_uw_freq11",
        "health_check_uw_freqm10",
        "health_check_uw_freqm11",
    )

    #: The four MOT coils, in the order a loader writes them to a node's
    #: coil_channels. A two_nodes run loads with <coil>_NodeX, or with
    #: <coil>_for_two_nodes_NodeX when the global TWO_NODE_MOT_COIL_FLAG is
    #: on; _compute_two_node_MOT_coils publishes the chosen four as
    #: MOT_coil_volts_NodeX.
    MOT_COIL_VOLT_VARIABLES = (
        "AZ_bottom_volts_MOT",
        "AZ_top_volts_MOT",
        "AX_volts_MOT",
        "AY_volts_MOT",
    )
    TWO_NODE_MOT_COIL_FLAG = "override_coils_with_two_nodes_setting"

    # The shim-tuning path inside the reused atom-loading functions writes
    # MOT coil calibrations by their standalone names.
    COIL_CALIBRATION_DATASETS = (
        "AZ_bottom_volts_MOT",
        "AZ_top_volts_MOT",
        "AX_volts_MOT",
        "AY_volts_MOT",
    )

    def __init__(
        self,
        experiment,
        experiment_mode=None,
        which_node=None,
        satellite_wait_attempts=100,
        satellite_ready_poll_interval=100 * ms,
    ):
        self.experiment = experiment
        self.experiment_mode = None
        self.which_node = None
        self.active_nodes = self.VALID_NODES
        self.node2_active = True
        self._execution_configured = False
        if experiment_mode is not None:
            self._set_execution_configuration(experiment_mode, which_node)
        elif which_node is not None:
            raise ValueError(
                "which_node cannot be supplied before experiment_mode is "
                "configured."
            )

        if satellite_wait_attempts < 1:
            raise ValueError("satellite_wait_attempts must be positive.")

        self.satellite_wait_attempts = int(satellite_wait_attempts)
        self.satellite_ready_poll_interval = satellite_ready_poll_interval

        self.node_resolvers = {}
        self.shared_spcm_resolver = None
        self.compatibility_variable_map = {}
        self.feedback_dataset_map = {}
        self._single_node_redirect_names = frozenset(
            self.MAGNETOMETER_RESULT_DATASETS
            + self.POLARIZATION_RESULT_DATASETS
            + self.MICROWAVE_CALIBRATION_DATASETS
            + self.COIL_CALIBRATION_DATASETS
        )
        self.global_variable_names = frozenset(
            variable.name for variable in MASTER_SATELLITE_VARIABLES
        )
        # bare name -> <bare>_two_nodes; see TWO_NODES_SUFFIX
        self.two_node_shared_variable_map = {
            variable.name[:-len(self.TWO_NODES_SUFFIX)]: variable.name
            for variable in MASTER_SATELLITE_VARIABLES
            if variable.name.endswith(self.TWO_NODES_SUFFIX)
        }
        self.node_variable_names = {
            node: frozenset(
                variable.name
                for variable in self._node_variable_definitions(node)
            )
            for node in self.VALID_NODES
        }
        self.unsuffixed_node_variable_names = frozenset(
            variable.name[:-len(f"_{node}")]
            for node in self.VALID_NODES
            for variable in self._node_variable_definitions(node)
        )
        self._built = False
        self._prepared = False

        self._cplds_node1 = []
        self._cplds_node2 = []
        self._samplers_node1 = []
        self._samplers_node2 = []
        self._zotinos_node1 = []
        self._zotinos_node2 = []
        self._dds_node1 = []
        self._dds_node2 = []
        self._dds_frequencies_node1 = []
        self._dds_frequencies_node2 = []
        self._dds_powers_node1 = []
        self._dds_powers_node2 = []
        self._ttl_inputs_node1 = []
        self._ttl_inputs_node2 = []
        self._ttl_outputs_node1 = []
        self._ttl_outputs_node2 = []
        self._ttl_safe_on_node1 = []
        self._ttl_safe_on_node2 = []
        self._ttl_safe_off_node1 = []
        self._ttl_safe_off_node2 = []
        self._spcm_inputs = []

        # The node NOT selected in single_node mode. Its devices stay bound
        # but leave the initialization lifecycle, so force_other_node_off()
        # keeps its own references in order to drive that node safe.
        self._other_node = None
        self._other_node_is_satellite = False
        self._other_node_cplds = []
        self._other_node_zotinos = []
        self._other_node_gate_on = []
        self._other_node_gate_off = []
        self._other_node_dds_switches = []

    def _set_execution_configuration(self, experiment_mode, which_node):
        if experiment_mode not in self.VALID_MODES:
            raise ValueError(
                f"Unsupported master-satellite experiment_mode "
                f"{experiment_mode!r}; expected 'single_node' or 'two_nodes'."
            )
        if experiment_mode == "single_node":
            if which_node not in self.VALID_NODES:
                raise ValueError(
                    f"single_node mode requires which_node 'Node1' or "
                    f"'Node2', got {which_node!r}."
                )
            active_nodes = (which_node,)
        else:
            if which_node is not None:
                raise ValueError(
                    "which_node must be omitted in two_nodes mode."
                )
            active_nodes = self.VALID_NODES

        self.experiment_mode = experiment_mode
        self.which_node = which_node
        self.active_nodes = active_nodes
        self.node2_active = "Node2" in active_nodes
        self._execution_configured = True

    def configure_execution(self, experiment_mode, which_node=None):
        """Apply real submitted mode arguments after repository examination.

        An unconfigured Base binds a suffixed Node1/Node2 device superset in
        ``build()``.  This method then loads only the execution-relevant
        authoritative variables and publishes mode-specific presentation.
        """
        if self._prepared:
            raise RuntimeError("Cannot configure execution after prepare().")
        if self._execution_configured:
            if (
                self.experiment_mode != experiment_mode
                or self.which_node != which_node
            ):
                raise RuntimeError(
                    "Base execution mode is already configured as "
                    f"{self.experiment_mode!r}/{self.which_node!r}."
                )
            return

        self._set_execution_configuration(experiment_mode, which_node)
        if not self._built:
            return

        self._load_experiment_variables()
        if self.experiment_mode == "single_node":
            other_node = (
                "Node2" if self.which_node == "Node1" else "Node1"
            )
            self._deactivate_node_hardware_groups(other_node)
            self._bind_other_node_dds_switches(other_node)
            self._publish_single_node_physical_presentations()
            self._bind_node_ttl_aliases(self.which_node)
            self._publish_shared_spcm_compatibility()
        self._publish_resolver_attributes()
        self._install_wiring_metadata()

    def _deactivate_node_hardware_groups(self, node):
        """Keep bound devices registered but exclude a node from lifecycle.

        Excluding a node means "do not INITIALIZE it"; nothing here emits a
        hardware operation, which is why the unselected node used to keep
        whatever output state the previous run left it in. The cleared lists
        are retained under _other_node_* so force_other_node_off() can drive
        that node safe when an experiment asks for it.
        """
        suffix = node.lower()
        self._other_node = node
        self._other_node_is_satellite = node == "Node2"
        self._other_node_cplds = list(getattr(self, f"_cplds_{suffix}"))
        self._other_node_zotinos = list(getattr(self, f"_zotinos_{suffix}"))
        self._other_node_gate_on = list(
            getattr(self, f"_ttl_safe_on_{suffix}")
        )
        self._other_node_gate_off = list(
            getattr(self, f"_ttl_safe_off_{suffix}")
        )
        for storage_name in (
            "_cplds",
            "_samplers",
            "_zotinos",
            "_ttl_inputs",
            "_ttl_outputs",
            "_ttl_safe_on",
            "_ttl_safe_off",
        ):
            setattr(self, f"{storage_name}_{suffix}", [])

    def _bind_other_node_dds_switches(self, node):
        """Bind the unselected node's twelve Urukul RF switches.

        An AD9910's ``sw`` is an independent TTLOut resolved at construction
        (artiq/coredevice/ad9910.py binds sw_device with a plain dmgr.get), so
        obtaining these switch objects costs no SPI traffic at all. The DDS
        channels are bound as PHYSICAL devices rather than through bind_dds,
        because the alias route resolves f_*/p_* defaults that single_node
        mode deliberately does not load for the other node.

        Attribute names are explicitly node-suffixed instead of going through
        _presentation_name, which returns the BARE name in single_node mode
        and would publish the other node's devices straight over the selected
        node's own urukul0_ch0/... attributes.
        """
        resolver = self.node_resolvers.get(node)
        if resolver is None:
            # An experiment that configured its execution mode BEFORE build()
            # bound only the selected node, so there is nothing to reach and
            # force_other_node_off() stays a no-op. AOMsCoils relies on that.
            return
        switches = []
        for standalone_name in self.URUKUL_CHANNELS:
            device = resolver.bind_physical_device(
                standalone_name,
                self._default_attribute_name(node, standalone_name),
            )
            # A channel only has .sw when its device_db entry declares
            # sw_device. Every channel in this system does, but skipping
            # rather than raising keeps a device_db quirk from breaking
            # prepare() for every single-node experiment over what is a
            # safety convenience.
            switch = getattr(device, "sw", None)
            if switch is not None:
                switches.append(switch)
        self._other_node_dds_switches = switches

    def result_name_tag(self):
        """Node token for result FILENAMES -- not for dataset names.

        ARTIQ's own <rid>-<class>.h5 carries no node, because none of the
        master-satellite class names mention one, so the write_results name
        is the only place a run's node can appear. That is what makes results
        sortable by node in the Analysis notebooks, which find files by
        substring (h5_data_utilities walks the results tree and matches on
        name fragments rather than reconstructing exact filenames).

        Built from which_node rather than from each experiment's own GUI
        argument, because those are spelled inconsistently across the stack:
        MicrowaveScanOptimizer uses Node1/Node2, FORT_Polarization_Optimizer
        uses node1/node2.

        Deliberately NOT _presentation_name below, which returns the BARE
        name in single_node mode -- here single-node is precisely the case
        that needs the tag.
        """
        if self.experiment_mode == "single_node":
            return self.which_node
        return "TwoNodes"

    def _presentation_name(self, base_name, node):
        if self.experiment_mode == "single_node":
            return base_name
        return f"{base_name}_{node}"

    @staticmethod
    def _default_attribute_name(node, standalone_name):
        return f"{standalone_name}_{node}"

    def _make_resolver(self, node):
        return DeviceAliasesMasterSatellite(
            self.experiment,
            node,
            default_attribute_name_resolver=(
                lambda name, node=node: self._default_attribute_name(node, name)
            ),
        )

    def build(self):
        """Register and expose master-satellite physical devices."""
        if self._built:
            raise RuntimeError("BaseExperimentMasterSatellite.build() called twice.")

        if self._execution_configured:
            self._load_experiment_variables()

        for device_name in ("core", "core_dma", "scheduler"):
            self.experiment.setattr_device(device_name)

        @rpc(flags={"async"})
        def print_async(*x):
            """print asynchronously so we don't block the RTIO counter."""
            print(*x)

        self.experiment.print_async = print_async

        def write_results_wrapper(kwargs={}):
            # Deferred import: write_h5 needs h5py and coredevice modules
            # that the hardware-free test environment does not provide.
            from utilities.write_h5 import write_results

            write_results(experiment=self.experiment, **kwargs)

        self.experiment.write_results = write_results_wrapper

        nodes_to_bind = (
            self.active_nodes if self._execution_configured else self.VALID_NODES
        )
        for node in nodes_to_bind:
            resolver = self._make_resolver(node)
            self.node_resolvers[node] = resolver
            self._bind_node_physical_devices(node, resolver)
            self._bind_node_ttl_aliases(node)

        if "Node1" in self.node_resolvers:
            self.shared_spcm_resolver = self.node_resolvers["Node1"]
        else:
            # A Node2-only experiment still has access to shared master-local
            # SPCM hardware without constructing or initializing Node1 DDSes.
            self.shared_spcm_resolver = self._make_resolver("Node1")

        self._bind_shared_spcms()
        self._publish_resolver_attributes()
        self._install_wiring_metadata()
        self._built = True

    def _publish_single_node_physical_presentations(self):
        """Project the selected suffixed device superset to legacy names."""
        node = self.which_node
        for standalone_name in (
            self.CPLDS
            + self.SAMPLERS
            + self.ZOTINOS
            + self.TTLS
            + self.EDGE_COUNTERS
        ):
            setattr(
                self.experiment,
                standalone_name,
                getattr(self.experiment, f"{standalone_name}_{node}"),
            )

    def _install_wiring_metadata(self):
        """Expose the fixed wiring metadata, and the run-global dataset names.

        Two different kinds of thing live here, and they are published
        differently:

        * PER-NODE WIRING -- coil channels, Zotino channel assignments, the
          sampler channels a monitor reads. These go through
          _presentation_name, so single_node mode gets the bare names it
          always had and two_nodes mode gets coil_channels_Node1 /
          coil_channels_Node2. Two-node code must say which crate it means,
          and the two nodes genuinely differ: Node1's coils are Zotino
          channels [0, 1, 13, 14], Node2's are [0, 1, 2, 3].

          The alternative -- hardcoding those two lists into the two-node
          experiment file -- would duplicate the wiring table, which is
          precisely the mechanism by which Node2 silently gets Node1's
          channels. MonitorMagnetometer_master_satellite already reads
          SINGLE_NODE_WIRING_METADATA per node for the same reason.

        * RUN-GLOBAL DATASET NAMES -- measurements_progress and the
          *_rate_dataset / scan_* name strings. These are unsuffixed in both
          modes: they name run state, not one node's hardware, and
          plan_claude_detail.md section 6.9 already fixes that policy
          for measurements_progress.

        Was _install_single_node_wiring_metadata, which returned immediately
        outside single_node mode and so left two-node code with no coil
        channels at all.
        """
        for node in self.active_nodes:
            for name, value in self.SINGLE_NODE_WIRING_METADATA[node].items():
                # Copy lists so experiment code cannot mutate the class
                # constant.
                setattr(
                    self.experiment,
                    self._presentation_name(name, node),
                    list(value) if isinstance(value, list) else value,
                )

        self.experiment.measurements_progress = "measurements_progress"
        # Fixed legacy dataset-name attributes used by the reused scan code.
        self.experiment.SPCM0_rate_dataset = "SPCM0_counts_per_s"
        self.experiment.SPCM1_rate_dataset = "SPCM1_counts_per_s"
        # The other node's detectors and the combined rate, same names the
        # standalone Base publishes. The canonical SPCMs are master-local on
        # both nodes, so all four counters are readable whichever node runs.
        self.experiment.SPCM0_OtherNode_rate_dataset = (
            "SPCM0_OtherNode_counts_per_s"
        )
        self.experiment.SPCM1_OtherNode_rate_dataset = (
            "SPCM1_OtherNode_counts_per_s"
        )
        self.experiment.AllSPCMs_rate_dataset = "AllSPCMs_counts_per_s"
        self.experiment.scan_var_dataset = "scan_variables"
        self.experiment.scan_sequence1_dataset = "scan_sequence1"
        self.experiment.scan_sequence2_dataset = "scan_sequence2"

    def initialize_result_datasets(self):
        """Create the transient results, once per run.

        The per-scan-point ones through reset_result_state_for_scan_point,
        plus the node's Magnetometer_*_NodeX series, which are seeded here and
        nowhere else. They are never cleared between scan points, so the h5
        keeps every sample of the run, like Magnetometer_TEST_* (seeded once in
        initialize_result_state) and the standalone Base (user, 2026-10-23).
        Until then reset_result_state_for_scan_point cleared them, and a
        scan's h5 held only its last scan point -- RID 39317.

        The magnetometer seeding is single_node-only. In two_nodes mode
        resolve_result_dataset_name is the identity function, so both nodes
        would resolve to one unsuffixed Magnetometer_MOT_X and whichever wrote
        last would win -- and the two-node loader deliberately samples no
        magnetometers anyway (measure_Magnetometer is alice-flavoured and
        measure_GRIN1's sampler channel is a Node2 placeholder, so neither is
        carried into the two-node path).
        """
        self.reset_result_state_for_scan_point()

        if self.experiment_mode != "single_node":
            return

        for legacy_dataset_name in self.MAGNETOMETER_RESULT_DATASETS:
            dataset_name = self.resolve_result_dataset_name(
                legacy_dataset_name
            )
            self.experiment.set_dataset(
                dataset_name,
                [0.0],
                broadcast=True,
                persist=False,
            )
        # Legend for the magnetometer applets
        # (applets_master_satellite.MAGNETOMETER_APPLET_SPECS):
        # plot_xy_multichannel.py takes its trace labels from a dataset.
        self.experiment.set_dataset(
            "magnetometer_axis_labels",
            ["X", "Y", "Z"],
            broadcast=True,
            persist=False,
        )

    def resolve_result_dataset_name(self, name):
        """Resolve hard-coded legacy result names for the selected node."""
        if self.experiment_mode == "single_node":
            if name in self._single_node_redirect_names:
                return f"{name}_{self.which_node}"
            resolved_feedback_name = self.feedback_dataset_map.get(name)
            if resolved_feedback_name is not None:
                return resolved_feedback_name
        return name

    @classmethod
    def current_iteration_dataset_names(cls):
        """The per-iteration display datasets, in ONE place.

        Shared by initialize_result_state, which seeds them, and
        reset_result_state_for_scan_point, which clears them between scan
        points. Two copies of this list would drift, and the failure is
        silent: a histogram that keeps accumulating looks like a physics
        result rather than a stale dataset.
        """
        return [
            f"{name}_current_iteration" for name in cls.DETECTOR_RESULT_NAMES
        ] + list(cls.CURRENT_ITERATION_EXTRA_NAMES)

    def reset_result_state_for_scan_point(self):
        """Clear transient per-scan-point results.

        This method deliberately does not read ExperimentVariables, touch the
        core, bind devices, or reset any variable-dependent cached state.

        The progress reset runs in BOTH modes -- measurements_progress names
        run-global state and the applet reading it does not care which mode
        produced it.

        THE PER-ITERATION DISPLAY DATASETS ARE CLEARED HERE, in both modes.
        Without this they are seeded once by initialize_result_state and then
        appended to for the whole run, so every "_current_iteration" histogram
        shows the accumulated total and its "iteration N" title is a lie --
        plot_hist_autosize.py uses --iteration only to label the plot, never
        to slice the data. The standalone stack has always done this in
        GeneralVariableScan.reset_datasets (":198"), and
        MicrowaveScanOptimizer_master_satellite keeps its own copy (":424"),
        but the master-satellite GVS mixin had no equivalent: it calls this
        method once per scan point (_execute_scan_point, ":518") and nothing
        else clears them.

        The magnetometer series are NOT cleared here: they collect the whole
        run. initialize_result_datasets seeds them once (user, 2026-10-23).
        """
        self.experiment.set_dataset(
            self.experiment.measurements_progress,
            0.0,
            broadcast=True,
            persist=False,
        )

        for dataset_name in self.current_iteration_dataset_names():
            self.experiment.set_dataset(
                dataset_name,
                [0],
                broadcast=True,
                persist=False,
            )

    @staticmethod
    def _node_variable_definitions(node):
        return {
            "Node1": NODE1_VARIABLES,
            "Node2": NODE2_VARIABLES,
        }[node]

    def _load_experiment_variables(self):
        """Load authoritative datasets without creating or modifying them."""
        missing_by_owner = {}

        for node in self.active_nodes:
            missing = self._load_variable_definitions(
                self._node_variable_definitions(node)
            )
            if missing:
                missing_by_owner[
                    f"ExperimentVariables_master_satellite_{node}.py"
                ] = missing

        missing_globals = self._load_variable_definitions(
            self._active_global_definitions()
        )
        if missing_globals:
            missing_by_owner[
                "ExperimentVariables_master_satellite_global.py"
            ] = missing_globals

        if missing_by_owner:
            self._raise_missing_datasets(missing_by_owner)

        if self.experiment_mode == "single_node":
            suffix = f"_{self.which_node}"
            self.compatibility_variable_map = {
                variable.name[:-len(suffix)]: variable.name
                for variable in self._node_variable_definitions(
                    self.which_node
                )
            }
            self.refresh_compatibility_variables()
        else:
            self.compatibility_variable_map = dict(
                self.two_node_shared_variable_map
            )
            self.refresh_compatibility_variables()

    def _active_global_definitions(self):
        """The globals this mode loads: <x>_two_nodes only in two_nodes.

        Keeping them out of single_node means a missing or de-persisted
        two-node setting can only ever stop a two-node run, never AOMsCoils
        or a single-node scan.
        """
        if self.experiment_mode == "two_nodes":
            return MASTER_SATELLITE_VARIABLES
        return tuple(
            variable for variable in MASTER_SATELLITE_VARIABLES
            if not variable.name.endswith(self.TWO_NODES_SUFFIX)
        )

    def _load_variable_definitions(self, definitions):
        missing = []
        for variable in definitions:
            try:
                value = self.experiment.get_dataset(variable.name)
            except KeyError:
                missing.append(variable.name)
                continue
            setattr(self.experiment, variable.name, value)
        return missing

    def refresh_compatibility_variables(self):
        """Refresh the bare attributes from their authoritative values.

        single_node: <x> from <x>_NodeX for the running node. two_nodes: <x>
        from the global <x>_two_nodes (TWO_NODES_SUFFIX).

        This method only copies in-memory experiment attributes. It never
        reads, creates, or writes persistent datasets: the bare per-node
        datasets in the DB belong to the standalone stack and are not these.
        """
        for compatibility_name, authoritative_name in (
            self.compatibility_variable_map.items()
        ):
            try:
                value = getattr(self.experiment, authoritative_name)
            except AttributeError as error:
                raise RuntimeError(
                    "Missing authoritative master-satellite experiment "
                    f"attribute {authoritative_name!r}."
                ) from error
            setattr(self.experiment, compatibility_name, value)

    def resolve_experiment_variable_target(self, name, node=None):
        """Resolve a GVS-facing name to its authoritative attribute name.

        ``node``, when given, is the node that OWNS the name: the per-node
        override dictionary the entry was written in. It makes a bare
        node-specific name unambiguous, so override_ExperimentVariables_Node1
        may say {'t_FORT_drop': 1*us} and mean t_FORT_drop_Node1 even in
        two_nodes mode (a two-node sequence setting such as t_pumping is the
        exception: there it means t_pumping_two_nodes, see TWO_NODES_SUFFIX).
        A scan variable passes no node -- the field it comes
        from names no node either, so there is nothing to disambiguate it with
        and the ambiguity error below is still the right answer there.

        Globals are resolved before this, so naming n_measurements in a node's
        dictionary keeps working and still returns the bare global name.
        """
        if not isinstance(name, str) or not name:
            raise ValueError(
                "Experiment-variable target name must be a non-empty string."
            )

        if name in self.global_variable_names:
            if (name.endswith(self.TWO_NODES_SUFFIX)
                    and self.experiment_mode == "single_node"):
                raise ValueError(
                    f"{name!r} is read only by two_nodes runs; in "
                    f"single_node mode use "
                    f"{name[:-len(self.TWO_NODES_SUFFIX)]!r} (the "
                    f"running node's value)."
                )
            return name

        if self.experiment_mode == "two_nodes":
            # A two-node sequence setting: the bare name, from either node's
            # dictionary or as a scan variable, is the one shared value.
            if name in self.two_node_shared_variable_map:
                return self.two_node_shared_variable_map[name]
            for valid_node in self.VALID_NODES:
                tail = f"_{valid_node}"
                bare = name[:-len(tail)] if name.endswith(tail) else None
                if bare in self.two_node_shared_variable_map:
                    raise ValueError(
                        f"{name!r} is not read in two_nodes mode: the "
                        f"two-node sequence reads one shared {bare!r} "
                        f"({self.two_node_shared_variable_map[bare]!r}). "
                        f"Write {bare!r} instead, in "
                        f"override_ExperimentVariables_global (or as the "
                        f"scan variable)."
                    )

        if node is not None:
            if node not in self.VALID_NODES:
                raise ValueError(
                    f"Unknown owning node {node!r}; expected one of "
                    f"{', '.join(self.VALID_NODES)}."
                )
            owned_names = self.node_variable_names[node]
            # Already spelled out, e.g. {'t_pumping_Node1': ...}.
            if name in owned_names:
                return name
            # Bare, e.g. {'t_pumping': ...} in that node's dictionary.
            suffixed_name = f"{name}_{node}"
            if suffixed_name in owned_names:
                return suffixed_name
            # Anything else falls through, so the wrong node's name and an
            # unknown name keep producing the specific errors below.

        if self.experiment_mode == "single_node":
            selected_names = self.node_variable_names[self.which_node]
            if name in selected_names:
                return name

            other_node = "Node2" if self.which_node == "Node1" else "Node1"
            if name in self.node_variable_names[other_node]:
                raise ValueError(
                    f"Experiment-variable target {name!r} belongs to "
                    f"{other_node}, but single_node mode selected "
                    f"{self.which_node}."
                )

            try:
                return self.compatibility_variable_map[name]
            except KeyError:
                raise ValueError(
                    f"Unknown experiment-variable target {name!r} for "
                    f"single_node {self.which_node}."
                ) from None

        for node in self.VALID_NODES:
            if name in self.node_variable_names[node]:
                return name

        if name in self.unsuffixed_node_variable_names:
            raise ValueError(
                f"Ambiguous node-specific experiment-variable target "
                f"{name!r} in two_nodes mode; use {name + '_Node1'!r} or "
                f"{name + '_Node2'!r}."
            )

        raise ValueError(
            f"Unknown experiment-variable target {name!r} in two_nodes mode."
        )

    def refresh_variable_dependent_state(self):
        """Refresh cached DDS defaults from current authoritative attributes."""
        if not self._prepared:
            raise RuntimeError(
                "prepare() must be called before refreshing variable-dependent "
                "state."
            )

        for node in self.active_nodes:
            resolver = self.node_resolvers[node]
            frequencies = []
            powers = []
            for binding in resolver.dds_bindings:
                frequency_name = binding["frequency_attribute"]
                power_name = binding["power_attribute"]
                try:
                    frequencies.append(
                        getattr(self.experiment, frequency_name)
                    )
                    powers.append(getattr(self.experiment, power_name))
                except AttributeError as error:
                    raise RuntimeError(
                        f"Missing authoritative DDS variable while refreshing "
                        f"{node} alias {binding['logical_alias']!r}: {error}"
                    ) from error

            resolver.dds_frequencies[:] = frequencies
            resolver.dds_powers[:] = powers

        for node in self.active_nodes:
            self._compute_derived_amplitudes(node)

        if self.experiment_mode == "two_nodes":
            # The flag and both coil sets can be overridden or scanned.
            self._compute_two_node_MOT_coils()
            # The alternating exposure is derived from two scannable
            # variables, so a scan over either would otherwise leave the
            # applets scaling histograms by a stale value.
            self.experiment.set_dataset(
                "t_alternating_RO_exposure",
                (int(self.experiment.n_alternating_RO_windows_per_node)
                 * float(self.experiment.t_alternating_RO_window)),
                broadcast=True,
            )

    def reload_experiment_variables(self):
        """Reload active authoritative/global datasets without side effects."""
        if not self._built or not self._prepared:
            raise RuntimeError(
                "build() and prepare() must complete before reloading "
                "master-satellite experiment variables."
            )

        values = {}
        missing_by_owner = {}
        for node in self.active_nodes:
            node_values, missing = self._read_variable_definitions(
                self._node_variable_definitions(node)
            )
            values.update(node_values)
            if missing:
                missing_by_owner[
                    f"ExperimentVariables_master_satellite_{node}.py"
                ] = missing

        global_values, missing_globals = self._read_variable_definitions(
            self._active_global_definitions()
        )
        values.update(global_values)
        if missing_globals:
            missing_by_owner[
                "ExperimentVariables_master_satellite_global.py"
            ] = missing_globals

        if missing_by_owner:
            self._raise_missing_datasets(missing_by_owner)

        for name, value in values.items():
            setattr(self.experiment, name, value)

        self.refresh_compatibility_variables()
        self.refresh_variable_dependent_state()

    def _read_variable_definitions(self, definitions):
        values = {}
        missing = []
        for variable in definitions:
            try:
                values[variable.name] = self.experiment.get_dataset(
                    variable.name
                )
            except KeyError:
                missing.append(variable.name)
        return values, missing

    @staticmethod
    def _raise_missing_datasets(missing_by_owner):
        details = []
        for owner, names in missing_by_owner.items():
            details.append(f"{owner}: {', '.join(names)}")
        raise RuntimeError(
            "Missing required master-satellite persistent datasets. "
            "Run the indicated ExperimentVariables initializer(s): "
            + "; ".join(details)
        )

    def _bind_node_physical_devices(self, node, resolver):
        groups = (
            (self.CPLDS, "_cplds"),
            (self.SAMPLERS, "_samplers"),
            (self.ZOTINOS, "_zotinos"),
            (self.TTLS, None),
            (self.EDGE_COUNTERS, None),
        )
        for standalone_names, storage_prefix in groups:
            bound_devices = []
            for standalone_name in standalone_names:
                presentation_name = self._presentation_name(
                    standalone_name, node
                )
                device = resolver.bind_physical_device(
                    standalone_name, presentation_name
                )
                bound_devices.append(device)
            if storage_prefix is not None:
                setattr(
                    self,
                    f"{storage_prefix}_{node.lower()}",
                    bound_devices,
                )

        # Node1 ttl10, ttl11 and Node2 ttl9, ttl10 are unused since 2026-10-19
        # (see NODE_TTL_ALIASES) and are left out of these groups. Node1 ttl15
        # is ttl_D1_pumping_switch and is blocked at init, like Node2's ttl12.
        # Node1's input group holds its dummy input instead of ttl11: an
        # empty group cannot be type-inferred by the kernel compiler.
        input_names = {
            "Node1": ("ttl3",),
            "Node2": ("ttl0", "ttl1", "ttl2", "ttl3", "ttl8"),
        }[node]
        output_names = {
            "Node1": (
                "ttl4", "ttl5", "ttl6", "ttl7", "ttl12", "ttl13", "ttl14", "ttl15"
            ),
            "Node2": (
                "ttl4", "ttl5", "ttl6", "ttl7", "ttl12", "ttl13", "ttl14", "ttl15"
            ),
        }[node]
        safe_on_names = {
            "Node1": ("ttl4", "ttl5", "ttl6", "ttl7", "ttl13", "ttl14", "ttl15"),
            "Node2": ("ttl4", "ttl5", "ttl6", "ttl7", "ttl12", "ttl13", "ttl14"),
        }[node]
        safe_off_names = {
            "Node1": ("ttl12",),
            "Node2": ("ttl15",),
        }[node]

        def references(names):
            return [
                getattr(self.experiment, self._presentation_name(name, node))
                for name in names
            ]

        suffix = node.lower()
        setattr(self, f"_ttl_inputs_{suffix}", references(input_names))
        setattr(self, f"_ttl_outputs_{suffix}", references(output_names))
        setattr(self, f"_ttl_safe_on_{suffix}", references(safe_on_names))
        setattr(self, f"_ttl_safe_off_{suffix}", references(safe_off_names))

    def _bind_node_ttl_aliases(self, node):
        mappings = dict(self.NODE_TTL_ALIASES[node])
        if self.experiment_mode == "single_node":
            mappings.update(self.COMPATIBILITY_DUMMY_TTL_ALIASES[node])

        for logical_name, standalone_name in mappings.items():
            physical_attribute = self._presentation_name(standalone_name, node)
            logical_attribute = self._presentation_name(logical_name, node)
            setattr(
                self.experiment,
                logical_attribute,
                getattr(self.experiment, physical_attribute),
            )

    def _bind_shared_spcms(self):
        # Raw TTL names retain ordinary per-node translation. Canonical SPCMs
        # are a separate detector-identity policy and ALWAYS resolve through
        # the Node1/master physical map. In particular, Node2 ttl0/1/8/9 are
        # not active SPCMs, and deprecated code using those raw names is not
        # rerouted here.
        for canonical_name, (ttl_name, counter_name) in self.SPCM_DEVICES.items():
            ttl_device = self.shared_spcm_resolver.bind_physical_device(
                ttl_name, canonical_name
            )
            counter_device = self.shared_spcm_resolver.bind_physical_device(
                counter_name, f"{canonical_name}_counter"
            )
            self._spcm_inputs.append(ttl_device)

        if self.experiment_mode == "single_node":
            self._publish_shared_spcm_compatibility()

    def _publish_shared_spcm_compatibility(self):
        """Publish fixed legacy SPCM aliases after mode configuration."""
        for legacy_name, canonical_name in self.LEGACY_SPCM_ALIASES.items():
            setattr(
                self.experiment,
                legacy_name,
                getattr(self.experiment, canonical_name),
            )
            setattr(
                self.experiment,
                f"{legacy_name}_counter",
                getattr(self.experiment, f"{canonical_name}_counter"),
            )

        if self.which_node == "Node2":
            # setattr_device("ttl0"), etc. necessarily creates the low-level
            # master attribute while canonical SPCMs are captured. Restore the
            # ordinary Node2 raw-TTL presentation afterward; the canonical and
            # legacy SPCM aliases above retain their master-local references.
            node2_resolver = self.node_resolvers["Node2"]
            for ttl_name, counter_name in self.SPCM_DEVICES.values():
                for standalone_name in (ttl_name, counter_name):
                    unified_name = node2_resolver.resolve_physical_name(
                        standalone_name
                    )
                    setattr(
                        self.experiment,
                        standalone_name,
                        getattr(self.experiment, unified_name),
                    )

    def _publish_resolver_attributes(self):
        if self.experiment_mode == "single_node":
            resolver = self.node_resolvers[self.which_node]
            self.experiment.named_devices = resolver
            # One controller owns all eight waveplate rotators; reused
            # single-node code addresses axes by their bare standalone names,
            # which this proxy resolves to the selected node's nicknames.
            self.experiment.k10cr1_ndsp = _NodeAxisK10CR1Proxy(
                self.experiment, self.which_node
            )
        else:
            self.experiment.named_devices_Node1 = self.node_resolvers["Node1"]
            self.experiment.named_devices_Node2 = self.node_resolvers["Node2"]
            # The same lazy controller view, once per node, so a two-node
            # sequence names the node in the device as it does everywhere
            # else: k10cr1_ndsp_Node2.move_to(pos, "780_HWP") moves
            # 780_HWP_Node2. Nothing connects until a rotator is moved.
            self.experiment.k10cr1_ndsp_Node1 = _NodeAxisK10CR1Proxy(
                self.experiment, "Node1"
            )
            self.experiment.k10cr1_ndsp_Node2 = _NodeAxisK10CR1Proxy(
                self.experiment, "Node2"
            )

    def prepare(self):
        """Bind DDS aliases after suffixed authoritative variables exist."""
        if not self._built:
            raise RuntimeError("build() must be called before prepare().")
        if not self._execution_configured:
            raise RuntimeError(
                "configure_execution() must be called with submitted mode "
                "arguments before prepare()."
            )
        if self._prepared:
            raise RuntimeError("BaseExperimentMasterSatellite.prepare() called twice.")

        for node in self.active_nodes:
            resolver = self.node_resolvers[node]
            self.refresh_compatibility_variables()
            for logical_alias in self.DDS_ALIASES:
                resolver.bind_dds(
                    logical_alias,
                    self._presentation_name(logical_alias, node),
                )

            suffix = node.lower()
            setattr(self, f"_dds_{suffix}", resolver.dds_list)
            setattr(
                self,
                f"_dds_frequencies_{suffix}",
                resolver.dds_frequencies,
            )
            setattr(self, f"_dds_powers_{suffix}", resolver.dds_powers)

            all_dds_attribute = self._presentation_name("all_dds_channels", node)
            setattr(self.experiment, all_dds_attribute, list(resolver.dds_list))

        self._prepared = True
        for node in self.active_nodes:
            self._compute_derived_amplitudes(node)

        if self.experiment_mode == "two_nodes":
            self._compute_two_node_MOT_coils()
            self._publish_broadcast_aliases()

    def two_node_MOT_coil_names(self, node, use_two_node_coils):
        """The four MOT coil variables of one node, in loader order.

        <coil>_for_two_nodes_<node> when use_two_node_coils, else <coil>_<node>.
        """
        tag = "_for_two_nodes" if use_two_node_coils else ""
        return [f"{name}{tag}_{node}" for name in self.MOT_COIL_VOLT_VARIABLES]

    def _compute_two_node_MOT_coils(self):
        """Publish MOT_coil_volts_NodeX, the MOT coils two-node loading writes.

        The global TWO_NODE_MOT_COIL_FLAG chooses each node's two-node set
        (<coil>_for_two_nodes_NodeX) over its single-node set (<coil>_NodeX).
        Derived like the RF amplitudes: recomputed by
        refresh_variable_dependent_state after every override and scan point,
        so a run may override or scan the flag or either set. Nothing is
        written to the dataset DB; the h5 archives the flag and both sets.
        """
        use_two_node_coils = bool(
            getattr(self.experiment, self.TWO_NODE_MOT_COIL_FLAG)
        )
        for node in self.active_nodes:
            setattr(
                self.experiment,
                f"MOT_coil_volts_{node}",
                [float(getattr(self.experiment, name))
                 for name in self.two_node_MOT_coil_names(
                     node, use_two_node_coils)],
            )

    def check_single_node_MOT_coil_targets(self, targets):
        """Refuse a single-node run that sets the flag or a two-node coil.

        Only two_nodes runs read TWO_NODE_MOT_COIL_FLAG and the
        <coil>_for_two_nodes_NodeX set; a single_node run loads with
        <coil>_NodeX, so setting them would do nothing.
        """
        two_node_only = {self.TWO_NODE_MOT_COIL_FLAG} | {
            name
            for node in self.VALID_NODES
            for name in self.two_node_MOT_coil_names(node, True)
        }
        named = sorted(set(targets) & two_node_only)
        if named:
            raise ValueError(
                f"{', '.join(named)} would not be used: only two_nodes runs "
                f"read {self.TWO_NODE_MOT_COIL_FLAG} and the "
                f"<coil>_for_two_nodes_NodeX coils; a single_node run loads "
                f"with <coil>_NodeX."
            )

    def check_two_node_MOT_coil_targets(self, targets, use_two_node_coils):
        """Refuse a two-node run that sets a MOT coil its loader will not read.

        targets: the variables the run overrides or scans. With the flag on
        the loader reads <coil>_for_two_nodes_NodeX, so setting <coil>_NodeX
        would do nothing, and the other way round with it off.
        """
        unused = {
            name
            for node in self.VALID_NODES
            for name in self.two_node_MOT_coil_names(
                node, not use_two_node_coils)
        }
        named = sorted(set(targets) & unused)
        if named:
            used = self.two_node_MOT_coil_names("Node1", use_two_node_coils)[0]
            raise ValueError(
                f"{', '.join(named)} would not be used: "
                f"{self.TWO_NODE_MOT_COIL_FLAG} is {bool(use_two_node_coils)} "
                f"for this run, so two-node loading reads the other coil set "
                f"(e.g. {used}). Set those instead, or change "
                f"{self.TWO_NODE_MOT_COIL_FLAG}."
            )

    def _publish_broadcast_aliases(self):
        """Publish bare names that act on BOTH crates at once.

        Two-node runs were historically "the same code running on both nodes":
        each standalone crate ran its own kernel against its own copy of the
        variables, so a line reading `self.dds_AOM_A1.sw.off()` turned off A1
        on whichever node was executing it. Under one kernel the faithful
        equivalent is for that same line to turn off BOTH nodes' A1, which is
        what these aliases do. The sequence code then reads as it always did.

        SWITCHING ONLY, and that restriction is the point. A broadcast .set()
        would have to send ONE frequency to both crates, and the two nodes
        disagree on nearly every setting that matters -- f_FORT is 245 vs 240
        MHz, f_cooling_DP_RO is 120.37 vs 130 MHz, every coil voltage differs.
        Silently giving Node2 Node1's frequency is the worst available
        outcome, so the broadcast objects simply have no set(): a
        value-carrying call on a bare name fails to COMPILE and has to be
        written per node. Loud beats wrong.

        The same reasoning applies even more strongly to durations.
        t_PGC_after_loading is 0.6 ms on Node1 and 1.0 ms on Node2, and
        t_recooling_after_first_shot is 0 and 1.0 ms -- so the two nodes'
        sequences are different LENGTHS. One kernel cannot delay() two amounts
        at once; those stages have to be placed from a common t0 with at_mu.
        No alias can paper over that.

        The canonical SPCMs are deliberately NOT broadcast: all four are
        master-local and all four already see both nodes' fluorescence through
        the beamsplitter fan-out, so ttl_SPCM0_counter and friends resolve to
        the single real counter exactly as in single-node mode.
        """
        experiment = self.experiment

        # NO BARE DEVICE ALIASES. Every device in a two-node sequence names its
        # node, so `self.dds_FORT` simply does not exist here and a bare device
        # name fails to COMPILE.
        #
        # This used to publish broadcast objects -- one AD9910/TTLOut-shaped
        # wrapper per logical alias that fanned .sw.on() out to both crates --
        # so the sequence could keep the single-node line it always had. The
        # sequence did read more like the legacy code. The cost was higher: a
        # bare device name became LEGAL throughout the stack, so reaching for
        # one by mistake silently drove both crates instead of raising.
        # aom_feedback.py did exactly that, and laser_stabilizer_Node2.run()
        # spent an unknown number of runs driving NODE1's repump, cooling DP
        # and all six fiber AOMs. It was found only because an unrelated
        # RTIOUnderflow printed a stack through _BroadcastTTLOut.on().
        #
        # Two sequential per-node writes land at the same now_mu, which is what
        # the broadcast methods did internally, so nothing about the hardware
        # timing changed when the sequence was made explicit -- only what a
        # mistake costs.

        # Shared master-local detectors, same bare names single-node code uses.
        self._publish_shared_spcm_compatibility()

        # which_node has no meaning here, but end_measurement's magnetometer
        # branch mentions it, and the ARTIQ compiler types every branch it can
        # reach whether or not it executes. Publishing the master's legacy name
        # lets that function be imported unchanged; the branch itself is dead
        # because monitor_magnetometer_in_end_measurement gates it and the
        # two-node sequence samples no magnetometers.
        experiment.which_node = self.NODE_LEGACY_NAMES["Node1"]

    def _compute_derived_amplitudes(self, node):
        """Recompute one node's in-memory RF amplitudes.

        Mirrors the standalone BaseExperiment: absolute amplitudes from the
        dBm calibrations, and the fractional RO/PGC/blowaway/OP levels from
        them. In-memory only; scans and overrides recompute these through
        refresh_variable_dependent_state().

        Every name goes through _presentation_name, so single_node mode gets
        the bare names it always had and two_nodes mode gets ampl_*_Node1 and
        ampl_*_Node2. The inputs exist suffixed on both nodes already.

        two_nodes mode NEEDS these, and not merely for convenience. The
        obvious alternative for a readout amplitude is the stabilizer's
        science setpoint, as first_shot uses
        (subroutines/experiment_functions.py: self.stabilizer_FORT.amplitudes[1]).
        That is unavailable two ways over: prepare_laser_stabilizer refuses
        outside single_node, and FeedbackChannel.amplitudes is
        np.zeros(len(set_points)) with only [0] seeded
        (subroutines/aom_feedback.py), so amplitudes[1] reads 0.0 until
        feedback has run at least once -- an open-loop two-node run reaching
        for it would turn the FORT OFF. ampl_FORT_loading * p_FORT_RO, which
        this computes, is the open-loop equivalent.
        """
        experiment = self.experiment

        def source(base_name):
            return getattr(experiment, self._presentation_name(base_name, node))

        def publish(base_name, value):
            setattr(experiment, self._presentation_name(base_name, node), value)

        publish("ampl_FORT_loading", dB_to_V(source("p_FORT_loading")))
        publish("ampl_cooling_DP_MOT", dB_to_V(source("p_cooling_DP_MOT")))
        publish("ampl_MW_RF_dds", dB_to_V(source("p_MW_RF_dds")))
        publish("ampl_excitation", dB_to_V(source("p_excitation")))
        publish("ampl_microwaves", dB_to_V(source("p_microwaves")))
        for fiber_index in range(1, 7):
            publish(
                f"ampl_AOM_A{fiber_index}",
                dB_to_V(source(f"p_AOM_A{fiber_index}")),
            )

        ampl_FORT_loading = source("ampl_FORT_loading")
        publish("ampl_FORT_RO", ampl_FORT_loading * source("p_FORT_RO"))
        publish("ampl_FORT_PGC", ampl_FORT_loading * source("p_FORT_PGC"))
        publish(
            "ampl_FORT_blowaway",
            ampl_FORT_loading * source("p_FORT_blowaway"),
        )
        publish("ampl_FORT_OP", ampl_FORT_loading * source("p_FORT_OP"))

        ampl_cooling_DP_MOT = source("ampl_cooling_DP_MOT")
        publish(
            "ampl_cooling_DP_RO",
            ampl_cooling_DP_MOT * source("p_cooling_DP_RO"),
        )
        publish(
            "ampl_cooling_DP_PGC",
            ampl_cooling_DP_MOT * source("p_cooling_DP_PGC"),
        )

    def initialize_result_state(self):
        """Create the datasets and buffers the reused atom-physics code needs.

        The set was traced from the microwave experiment chain
        (load_MOT_and_FORT_until_atom, end_measurement, record_chopped_*,
        health checks): every dataset those functions append to must exist,
        plus the per-measurement accumulator lists the standalone Base built
        in prepare. Broadcast, never persisted -- with exactly one exception,
        n_measurements, explained where it is written below.

        Runs in BOTH execution modes, and the names it seeds are the same
        unsuffixed ones in both. That is not laziness: a two-node run loads one
        atom per trap and reads them out through one gate of the four
        master-local SPCMs, so its results describe the JOINT measurement and
        there is no per-node quantity to suffix. A two-node-specific copy of
        this method would therefore be a copy, not a variant.

        Was initialize_single_node_result_state, which refused outside
        single_node mode and so blocked any two-node sequence from compiling.

        The seeded set is deliberately NOT trimmed for two-node mode. The
        compiler types kernel attribute access from the host object, so a
        missing host scalar fails to COMPILE, not merely to run (see the
        comment on the scalars below). Seeding a name a two-node run never
        touches costs one set_dataset; omitting one the kernel mentions costs
        a dashboard crash.
        """
        if not self._prepared:
            raise RuntimeError(
                "prepare() must complete before initializing result state."
            )

        experiment = self.experiment

        # The one persisted write in this method, and the one dataset here that
        # is not a result.
        #
        # Applets can only read broadcast DATASETS, and three of the five
        # inputs to "retention and loading AllSPCMs" are read that way:
        # AllSPCMs_RO1/RO2 are seeded below, single_atom_threshold and
        # t_SPCM_first_shot are persistent variables (per node, or
        # t_SPCM_first_shot_two_nodes in two_nodes mode) -- and
        # n_measurements was nothing at all. The master-satellite stack kept it
        # as an experiment ATTRIBUTE only (it reaches an h5 through `archive`,
        # never `datasets`), where the standalone Base broadcasts it in
        # initialize_datasets. So plot_retention_and_loading.py raised KeyError
        # on data["n_measurements"], its bare `except:` called self.clear(),
        # and the applet sat there blank.
        #
        # It had been running on borrowed time: a stale PERSISTENT
        # n_measurements in dataset_db.pyon was answering the subscription.
        # That copy disappeared on 2026-10-05 -- the standalone Base writes
        # set_dataset("n_measurements", ..., broadcast=True) with no
        # persist=True, so any standalone run on this master clears the global's
        # persist flag and the next flush drops it from the file -- and the
        # applet went dark. _load_experiment_variables needs the name to exist
        # too, so that same deletion would have broken EVERY master-satellite
        # experiment at the next master restart.
        #
        # persist=True therefore, against this method's rule: it both keeps the
        # declared global present in dataset_db.pyon and gives the applet the
        # value that actually ran. Writing the submitted GUI value over the
        # stored default costs nothing, because every master-satellite
        # experiment that reads n_measurements declares it as a GUI argument
        # (GeneralVariableScan does so in its mixin's build) and overwrites the
        # loaded value for the run regardless -- the stored one is a default
        # that is never consumed.
        experiment.set_dataset(
            "n_measurements",
            experiment.n_measurements,
            broadcast=True,
            persist=True,
        )

        detector_names = self.DETECTOR_RESULT_NAMES

        # Host-side scalars the reused experiment_functions read and write.
        # The ARTIQ compiler types kernel attribute access from the host
        # object, so every one of these must EXIST before compilation or the
        # kernel fails to compile (not merely to run) with "host object does
        # not have an attribute". This mirrors the standalone
        # BaseExperiment block; Rigol_modulation_volts is deliberately omitted
        # because Rigol is out of scope for master-satellite and no
        # experiment function references it.
        integer_scalars = (
            list(detector_names)
            + [f"{name}_in_health_check" for name in detector_names]
            + [
                "AllSPCMs_RO1", "AllSPCMs_RO2",
                "AllSPCMs_RO1_in_health_check",
                "AllSPCMs_RO2_in_health_check",
                "AllSPCMs_parity_RO",
                # TWO vocabularies on purpose. The two-node sequence writes
                # _Node1/_Node2; experiment_functions.py -- which single-node
                # mode uses -- still writes the legacy _alice/_bob. Seeding
                # only one set makes the other path raise KeyError on its
                # first append. Seeding is one set_dataset; omitting is a
                # crash mid-run.
                "AllSPCMs_alternating_RO_Node1",
                "AllSPCMs_alternating_RO_Node2",
                "AllSPCMs_alternating_RO_alice",
                "AllSPCMs_alternating_RO_bob",
                # Per-node FIRST and SECOND shots, written by
                # alternating_first_shot / alternating_second_shot. Four
                # numbers, so retention can be computed per node instead of
                # from a joint sum that cannot tell one bright trap from two.
                #
                # NOT named AllSPCMs_RO1_NodeX: that strips to the existing
                # joint AllSPCMs_RO1 in ms_archive_and_datasets_to_locals and
                # collides with it. The "alternating" infix keeps the stripped
                # form (AllSPCMs_alternating_RO1) a name nothing else writes.
                # AllSPCMs_RO1_NodeX stays reserved for a node-resolving
                # version of the ordinary shots.
                "AllSPCMs_alternating_RO1_Node1",
                "AllSPCMs_alternating_RO1_Node2",
                "AllSPCMs_alternating_RO2_Node1",
                "AllSPCMs_alternating_RO2_Node2",
                "SPCM0_test_RO", "SPCM1_test_RO",
                "SPCM0_OtherNode_test_RO", "SPCM1_OtherNode_test_RO",
                "AllSPCMs_test_RO",
                "SPCM0_FORT_science",
                "measurement",
                "n_feedback_per_iteration",
                "n_atom_loaded_per_iteration",
            ]
        )
        for scalar_name in integer_scalars:
            setattr(experiment, scalar_name, 0)

        experiment.atom_loading_time = 0.0
        experiment.atom_loading_time_other_node = 0.0
        experiment.in_health_check = False

        experiment.FORT_step_size = 1
        experiment.FORT_total_points = 1
        experiment.FORT_amplitudes_list = [0]

        # DMA handle placeholders; the tuple shape is what the ARTIQ DMA API
        # returns and what the legacy readout code expects.
        experiment.ro_dma_handle = (np.int32(0), np.int64(0), np.int32(0))
        experiment.ro_dma_handle2 = (np.int32(0), np.int64(0), np.int32(0))
        integer_series = (
            list(detector_names)
            + [f"{name}_in_health_check" for name in detector_names]
            + [
                "AllSPCMs_RO1", "AllSPCMs_RO2",
                "AllSPCMs_RO1_in_health_check",
                "AllSPCMs_RO2_in_health_check",
                "AllSPCMs_alternating_RO_Node1",
                "AllSPCMs_alternating_RO_Node2",
                "AllSPCMs_alternating_RO_alice",
                "AllSPCMs_alternating_RO_bob",
                # Per-node first and second shots; see the naming note beside
                # these in integer_scalars above.
                "AllSPCMs_alternating_RO1_Node1",
                "AllSPCMs_alternating_RO1_Node2",
                "AllSPCMs_alternating_RO2_Node1",
                "AllSPCMs_alternating_RO2_Node2",
                # Each node's readout after the parity mapping and blow-away,
                # one entry per herald, written by Two_nodes_atom_atom_parity
                # _experiment. The "alternating" infix for the same reason as
                # the shots above: it is the alternating readout, and the
                # stripped name collides with nothing.
                "AllSPCMs_alternating_parity_RO_Node1",
                "AllSPCMs_alternating_parity_RO_Node2",
                "AllSPCMs_RO_atom_check",
                "AllSPCMs_atom_check_in_loading",
                # Per-node counterparts, written by
                # load_until_atom_in_both_nodes_alternating_shot_recycle.
                # The joint one above is still written alongside them, so a
                # run using the alternating check stays comparable with every
                # run taken before it existed.
                "AllSPCMs_alternating_RO_atom_check_in_loading_Node1",
                "AllSPCMs_alternating_RO_atom_check_in_loading_Node2",
                "n_feedback_per_iteration",
                "n_atom_loaded_per_iteration",
                # One entry per scan point of
                # Two_nodes_atom_atom_parity_experiment: the passes it took.
                # Its n_measurements counts heralds while the shots are
                # written once per pass, so the retention-and-loading applet
                # groups the shots by this. Stays at its seed in every other
                # experiment, and the applet then groups by n_measurements.
                "n_passes_per_iteration",
                # One entry per saved photon row of Two_nodes_HOM_experiment
                # and per herald of Two_nodes_atom_atom_parity_experiment,
                # beside reference_tStamps_t1: that attempt within its
                # excitation cycle, 0 = the first. Lets the analysis keep the
                # first attempt only (2026-10-29).
                "excitation_attempt_of_row",
                # One entry per herald of atom_photon_parity_12_AllSPCM_experiment,
                # beside excitation_attempt_of_row: the heralding excitation
                # cycle, 0 = the first after the first shot (2026-11-12).
                # Two_nodes_atom_atom_ZZ_experiment resets it to [] (no seed).
                "excitation_cycle_of_row",
                # One entry per KEPT measurement of
                # Two_nodes_atom_loading_2_experiment: how many
                # load-plus-first-shot attempts that measurement needed.
                # Loading probability is 1 / mean(this) -- the measurement the
                # confirm loop would otherwise destroy, since it makes
                # n_atom_loaded_per_iteration count loads across attempts
                # rather than measurements.
                "n_first_shot_confirm_tries",
                # One entry per measurement of holding_survival_MWRFm11_experiment
                # and holding_Ramsey_echo_MWRFm11_experiment, appended beside
                # AllSPCMs_RO1/RO2 under the same in_health_check guard, so row
                # i matches row i of the shots: the shot type, 0 Ramsey, 1 echo,
                # 2 / 3 survival control Ramsey- / echo-timed (2026-11-24).
                "holding_shot_type_of_row",
                # The same rows: now_mu() at the holding-entry FORT set call,
                # RTIO machine units.
                "holding_entry_mu_of_row",
            ]
        )
        for dataset_name in integer_series:
            experiment.set_dataset(dataset_name, [0], broadcast=True)

        # Per-iteration display datasets. The standalone GeneralVariableScan
        # seeds these itself (see its initialize_datasets); they are NOT
        # node-suffixed because the applets plot them under these exact names.
        # end_measurement and the readout subroutines append to them, so they
        # must exist or append_to_dataset raises KeyError.
        for dataset_name in self.current_iteration_dataset_names():
            experiment.set_dataset(dataset_name, [0], broadcast=True)

        # Remaining append targets the standalone BaseExperiment seeds. These
        # were found by diffing the standalone seeding surface against what
        # this method creates: any of them reached by a reused experiment
        # function raises "Cannot mutate nonexistent dataset" otherwise.
        # Initial values mirror standalone exactly, because the shape matters
        # (e.g. the tStamps datasets hold pairs).
        standalone_float_series = (
            "Atom_loading_time_other_node", "time_without_atom_other_node",
            "MOT1_end_monitor", "MOT2_end_monitor", "MOT3_end_monitor",
            "MOT4_end_monitor", "MOT5_end_monitor", "MOT6_end_monitor",
            "REPUMP1_monitor", "REPUMP2_monitor", "REPUMP3_monitor",
            "REPUMP4_monitor", "REPUMP5_monitor", "REPUMP6_monitor",
            "PUMPING_REPUMP1_monitor", "PUMPING_REPUMP2_monitor",
            "Magnetometer_Mag690_Zero_X", "Magnetometer_Mag690_Zero_Y",
            "Magnetometer_Mag690_Zero_Z",
            "SPCM0_SinglePhoton_reduced_tStamps",
            "SPCM1_SinglePhoton_reduced_tStamps",
            "SPCM0_OtherNode_SinglePhoton_reduced_tStamps",
            "SPCM1_OtherNode_SinglePhoton_reduced_tStamps",
            "reference_tStamps_t1", "sync_time_took",
            "zotino_test1_offset_monitor", "zotino_test2_offset_monitor",
            "zotino_test3_offset_monitor", "zotino_test4_offset_monitor",
            "zotino_test5_offset_monitor", "zotino_test6_offset_monitor",
            "zotino_test7_offset_monitor", "zotino_test8_offset_monitor",
        )
        for dataset_name in standalone_float_series:
            experiment.set_dataset(dataset_name, [0.0], broadcast=True)

        standalone_integer_series = (
            "AllSPCMs_parity_RO",
            "SPCM0_SinglePhoton", "SPCM1_SinglePhoton",
            "SPCM0_OtherNode_SinglePhoton", "SPCM1_OtherNode_SinglePhoton",
            "SPCM0_SinglePhoton_parity", "SPCM1_SinglePhoton_parity",
            "SPCM0_OtherNode_SinglePhoton_parity",
            "SPCM1_OtherNode_SinglePhoton_parity",
            "n_excitation_cycles", "n_photon_events",
        )
        for dataset_name in standalone_integer_series:
            experiment.set_dataset(dataset_name, [0], broadcast=True)

        for dataset_name in (
            "SPCM0_SinglePhoton_tStamps", "SPCM1_SinglePhoton_tStamps",
            "SPCM0_OtherNode_SinglePhoton_tStamps",
            "SPCM1_OtherNode_SinglePhoton_tStamps",
        ):
            experiment.set_dataset(dataset_name, [[0.0, 0.0]], broadcast=True)

        for dataset_name in ("angle_780_HWP", "angle_780_QWP"):
            experiment.set_dataset(dataset_name, [], broadcast=True)

        # Per herald, per node: Two_nodes_atom_atom_parity_experiment. Not
        # angle_780_HWP_NodeX, which the single-node loader would strip onto
        # angle_780_HWP above and report as a collision in every file.
        for dataset_name in ("parity_angle_780_HWP_Node1",
                             "parity_angle_780_HWP_Node2",
                             "parity_angle_780_QWP_Node1",
                             "parity_angle_780_QWP_Node2"):
            experiment.set_dataset(dataset_name, [], broadcast=True)

        experiment.set_dataset("iteration", 0, broadcast=True)

        float_series = (
            "SPCM0_FORT_science",
            "FORT_MM_science_volts",
            "Atom_loading_time",
            # One entry per KEPT measurement while advance_if_atom_in_first_shot
            # is on: seconds from the first load attempt to the first shot that
            # saw the atoms, rejected attempts included (Atom_loading_time has
            # each load's MOT time only). Written by the two-node confirm loops,
            # plotted by FIRST_SHOT_ALIVE_APPLET_SPECS.
            "Atom_loading_time_first_shot_alive",
            "time_without_atom",
            "atom_loading_wall_clock",
            "GRIN1_D1_monitor",
            "GRIN1_EXC_monitor",
            "Magnetometer_TEST_X",
            "Magnetometer_TEST_Y",
            "Magnetometer_TEST_Z",
            "Sampler0_test",
            "Sampler1_test",
            "Sampler2_test",
            # One entry per measurement of the two holding-power experiments,
            # beside holding_shot_type_of_row: the final-pulse phase in turns,
            # the programmed dark time and the programmed holding exposure
            # (holding-entry to holding-exit FORT set call), both in s.
            "holding_phase_turns_of_row",
            "holding_dark_time_of_row",
            "holding_exposure_of_row",
            # One entry per scan point of the same experiments, after the
            # feedback: the holding set point used (FORT APD V), the FORT APD
            # at the holding amplitude and with the FORT RF off (200 averages
            # each), and the holding DDS amplitude the feedback landed on.
            "holding_set_point_V",
            "holding_APD_V",
            "holding_APD_dark_V",
            "holding_amplitude",
        )
        for dataset_name in float_series:
            experiment.set_dataset(dataset_name, [0.0], broadcast=True)

        # record_FORT_MM_power / record_FORT_APD_power (k10cr1_functions.py)
        # append to these without creating them, so the caller must.
        #
        # Seed UNCONDITIONALLY. It is tempting to create them only when
        # absent, but that does not work: DatasetManager.get() falls through
        # to the master's database, while append_to_dataset() resolves via
        # _get_mutation_target(), which consults only THIS worker's local and
        # broadcaster dicts. A dataset left over in the master from an earlier
        # run therefore satisfies get() while append_to_dataset() still raises
        # KeyError. Every other dataset here is seeded unconditionally for the
        # same reason.
        #
        # Per NODE, not once. These are per-node measurements and the applets
        # read FORT_MM_monitor_Node1 / _Node2 (applets_master_satellite.py
        # :321). Single-node mode gets the suffix from the redirection map, so
        # _presentation_name returns the bare name there and set_dataset
        # rewrites it exactly as before. Two-node mode has an EMPTY redirection
        # map -- resolve_result_dataset_name is the identity -- so seeding the
        # bare name there created FORT_MM_monitor and left both suffixed names
        # absent, and record_FORT_powers_both_nodes (which writes the suffixed
        # names explicitly, because it measures both crates in one call) died
        # with "Cannot mutate nonexistent dataset 'FORT_MM_monitor_Node1'".
        for monitor_name in ("FORT_MM_monitor", "FORT_APD_monitor"):
            for node in self.active_nodes:
                experiment.set_dataset(
                    self._presentation_name(monitor_name, node),
                    [],
                    broadcast=True,
                )

        experiment.set_dataset("photocount_bins", [50], broadcast=True)

        # The alternating stages' per-node counting time, DERIVED and
        # broadcast rather than declared -- no ExperimentVariable, so no
        # initializer to run. The histogram applets convert a counts/s
        # threshold with cutoff = t_exposure * threshold, so they need the
        # time the counts were actually accumulated over.
        #
        # It is NOT t_SPCM_first_shot and NOT t_atom_check_time. Both happen
        # to equal 10 ms today by arithmetic coincidence, and the coincidence
        # breaks the moment anyone scans n_alternating_RO_windows_per_node or
        # t_alternating_RO_window -- at which point a histogram would be
        # scaled by the wrong exposure and a threshold read off it would be
        # wrong without looking wrong. (t_atom_check_time is the loading
        # check's gate, t_atom_check_time_two_nodes here, not this exposure.)
        if self.experiment_mode == "two_nodes":
            experiment.set_dataset(
                "t_alternating_RO_exposure",
                (int(experiment.n_alternating_RO_windows_per_node)
                 * float(experiment.t_alternating_RO_window)),
                broadcast=True,
            )

        n_measurements = int(experiment.n_measurements)
        for list_name in (
            "SPCM0_RO1_list", "SPCM0_RO2_list",
            "SPCM1_RO1_list", "SPCM1_RO2_list",
            "SPCM0_OtherNode_RO1_list", "SPCM0_OtherNode_RO2_list",
            "SPCM1_OtherNode_RO1_list", "SPCM1_OtherNode_RO2_list",
            "AllSPCMs_RO1_list", "AllSPCMs_RO2_list",
        ):
            setattr(experiment, list_name, [0] * n_measurements)
        experiment.atom_loading_time_list = [0.0] * n_measurements
        experiment.atom_loading_time_other_node_list = [0.0] * n_measurements

    def _feedback_channel_dataset_names(self):
        """List the selected node's feedback dataset names from its config."""
        config_path = (
            Path(__file__).resolve().parent
            / "config"
            / self.NODE_LEGACY_NAMES[self.which_node]
            / "feedback_channels.json"
        )
        with config_path.open() as config_file:
            stabilizer_dict = json.load(config_file)

        dataset_names = []
        for feedback_channels in stabilizer_dict.values():
            for channel_parameters in feedback_channels.values():
                dataset_names.append(channel_parameters["dataset"])
                dataset_names.append(channel_parameters["power_dataset"])
                dataset_names.append(
                    channel_parameters["power_dataset"] + "_history"
                )
        return dataset_names

    def prepare_laser_stabilizer(self, stabilizer_factory=None):
        """Build the selected node's AOMPowerStabilizer with suffixed persistence.

        Every dataset subroutines/aom_feedback.py touches goes through the
        experiment object, so this method installs a name map that routes
        those reads and writes to the node-suffixed authoritative datasets
        before construction. The stabilizer itself sees the ordinary projected
        legacy namespace (samplers, DDS aliases, set points, dds_defaults,
        which_node).

        In SINGLE-node mode that projection is bare, so aom_feedback behaves
        exactly as it does standalone and this path is unchanged. Two-node
        mode cannot use the map -- it is one dict on the experiment and two
        stabilizers need two suffixes at once -- so aom_feedback itself takes
        a node_suffix; see prepare_laser_stabilizers_both_nodes.
        """
        if not self._prepared:
            raise RuntimeError(
                "prepare() must complete before preparing the laser "
                "stabilizer."
            )
        if self.experiment_mode == "two_nodes":
            return self.prepare_laser_stabilizers_both_nodes(
                stabilizer_factory
            )

        suffix = f"_{self.which_node}"
        self.feedback_dataset_map = {
            name: f"{name}{suffix}"
            for name in self._feedback_channel_dataset_names()
        }
        self.feedback_dataset_map["feedbackchannels"] = (
            f"feedbackchannels{suffix}"
        )

        if stabilizer_factory is None:
            stabilizer_factory = AOMPowerStabilizer

        experiment = self.experiment
        # Present the resolver's DDS default-variable names the same way the
        # standalone DeviceAliases does for the stabilizer.
        experiment.dds_defaults = (
            self.node_resolvers[self.which_node].dds_defaults
        )
        fast_feedback_dds_names = eval(experiment.fast_feedback_dds_list)
        experiment.laser_stabilizer = stabilizer_factory(
            experiment=experiment,
            dds_names=fast_feedback_dds_names,
            iterations=experiment.aom_feedback_iterations,
            averages=experiment.aom_feedback_averages,
            leave_AOMs_on=False,
            leave_MOT_AOMs_on=True,
        )

        channels = experiment.laser_stabilizer.all_channels
        experiment.set_dataset(
            "feedbackchannels",
            [
                self.resolve_result_dataset_name(channel.dB_dataset)
                for channel in channels
            ],
            broadcast=True,
            persist=True,
        )
        experiment.initial_RF_dB_values = np.zeros(len(channels))
        for channel_index, channel in enumerate(channels):
            experiment.initial_RF_dB_values[channel_index] = (
                experiment.get_dataset(channel.dB_dataset, archive=False)
            )
            try:
                experiment.append_to_dataset(
                    channel.dB_history_dataset,
                    float(experiment.initial_RF_dB_values[channel_index]),
                )
            except KeyError:
                experiment.set_dataset(
                    channel.dB_history_dataset,
                    [float(experiment.initial_RF_dB_values[channel_index])],
                    broadcast=True,
                )
        return experiment.laser_stabilizer

    def prepare_laser_stabilizers_both_nodes(self, stabilizer_factory=None):
        """Build ONE AOMPowerStabilizer per crate, for a two-node run.

        Two-node feedback works the way single-node feedback does, and writes
        the SAME per-node datasets -- p_AOM_A1_Node1, p_AOM_A1_history_Node1,
        FORT_monitor_Node2 and so on -- so every applet and every analysis
        notebook keeps working unchanged. That is the whole requirement;
        nothing here invents a two-node dataset vocabulary. (Until 2026-10-20
        the histories came out p_AOM_A1_Node1_history, which no applet plots.)

        It cannot go through feedback_dataset_map the way single-node does,
        because that map is one dict on the experiment and two stabilizers
        need two different suffixes at the same time. Instead each stabilizer
        is constructed with node_suffix, and aom_feedback appends it to every
        device, set-point, default and dataset name it looks up. So the map
        stays empty here and resolve_result_dataset_name keeps passing names
        through untouched.

        Publishes laser_stabilizer_Node1 / _Node2 and, via aom_feedback,
        stabilizer_FORT_Node1, stabilizer_AOM_A1_Node2 and the rest.
        """
        if stabilizer_factory is None:
            stabilizer_factory = AOMPowerStabilizer

        experiment = self.experiment
        stabilizers = {}

        for node in self.active_nodes:
            suffix = f"_{node}"
            # aom_feedback reads dds_defaults[ch_name] for the bare channel
            # name and then suffixes the VARIABLE it names, so one shared map
            # of bare channel -> bare variable names serves both nodes.
            experiment.dds_defaults = self.node_resolvers[node].dds_defaults

            fast_feedback_dds_names = eval(
                getattr(experiment, f"fast_feedback_dds_list{suffix}")
            )
            stabilizer = stabilizer_factory(
                experiment=experiment,
                dds_names=fast_feedback_dds_names,
                iterations=getattr(
                    experiment, f"aom_feedback_iterations{suffix}"
                ),
                averages=getattr(
                    experiment, f"aom_feedback_averages{suffix}"
                ),
                leave_AOMs_on=False,
                leave_MOT_AOMs_on=True,
                node_suffix=suffix,
                config_node=self.NODE_LEGACY_NAMES[node],
            )
            setattr(experiment, f"laser_stabilizer{suffix}", stabilizer)
            stabilizers[node] = stabilizer

            channels = stabilizer.all_channels
            experiment.set_dataset(
                f"feedbackchannels{suffix}",
                [channel.dB_dataset for channel in channels],
                broadcast=True,
                persist=True,
            )
            initial = np.zeros(len(channels))
            for index, channel in enumerate(channels):
                initial[index] = experiment.get_dataset(
                    channel.dB_dataset, archive=False
                )
                try:
                    experiment.append_to_dataset(
                        channel.dB_history_dataset, float(initial[index])
                    )
                except KeyError:
                    experiment.set_dataset(
                        channel.dB_history_dataset,
                        [float(initial[index])],
                        broadcast=True,
                    )
            setattr(experiment, f"initial_RF_dB_values{suffix}", initial)

        return stabilizers

    @kernel
    def _wait_for_satellite(self):
        ready = False
        for _ in range(self.satellite_wait_attempts):
            if self.experiment.core.get_rtio_destination_status(
                self.SATELLITE_DESTINATION
            ):
                ready = True
                break
            delay(self.satellite_ready_poll_interval)
        if not ready:
            raise RuntimeError("DRTIO destination 1 did not become available.")
        self.experiment.core.break_realtime()

    @kernel
    def initialize_hardware(
        self,
        turn_off_dds_channels=True,
        turn_off_zotinos=True,
        initialize_spcms=True,
        reset_core=True,
    ):
        """Initialize active hardware with ordered access and optional reset."""
        if not self._prepared:
            raise RuntimeError("prepare() must be called before initialize_hardware().")

        # This is the only core reset owned by the master-satellite base.
        # Node-local manual controls may omit it to preserve outputs already
        # established on the other node through the shared RTIO fabric.
        if reset_core:
            self.experiment.core.reset()

        if self.node2_active:
            self._wait_for_satellite()
        else:
            self.experiment.core.break_realtime()

        if initialize_spcms:
            for spcm in self._spcm_inputs:
                spcm.input()
        self.experiment.core.break_realtime()

        self._initialize_cplds(self._cplds_node1)
        self._initialize_cplds(self._cplds_node2)

        self._initialize_dds_group(
            self._dds_node1,
            self._dds_frequencies_node1,
            self._dds_powers_node1,
            turn_off_dds_channels,
        )
        self._initialize_dds_group(
            self._dds_node2,
            self._dds_frequencies_node2,
            self._dds_powers_node2,
            turn_off_dds_channels,
        )

        self._configure_ttl_group(
            self._ttl_inputs_node1,
            self._ttl_outputs_node1,
            self._ttl_safe_on_node1,
            self._ttl_safe_off_node1,
        )
        self._configure_ttl_group(
            self._ttl_inputs_node2,
            self._ttl_outputs_node2,
            self._ttl_safe_on_node2,
            self._ttl_safe_off_node2,
        )

        self._initialize_sampler_group(self._samplers_node1)
        self._initialize_sampler_group(self._samplers_node2)

        self._initialize_zotino_group(
            self._zotinos_node1, turn_off_zotinos
        )
        self._initialize_zotino_group(
            self._zotinos_node2, turn_off_zotinos
        )
        self.experiment.core.break_realtime()

    @kernel
    def _initialize_cplds(self, cplds):
        for cpld in cplds:
            self.experiment.core.break_realtime()
            cpld.init()
            delay(1 * ms)

    @kernel
    def _initialize_dds_group(
        self, devices, frequencies, powers, turn_off_outputs
    ):
        for i in range(len(devices)):
            self.experiment.core.break_realtime()
            devices[i].init()
            if turn_off_outputs:
                # Establish the safe switch state before changing attenuation
                # or profile data.  This is important for deterministic manual
                # hardware bring-up after a previous experiment left an output
                # enabled.
                devices[i].sw.off()
            devices[i].set_att(0.0)
            amplitude = (2 * 50 * 10 ** (powers[i] / 10 - 3)) ** 0.5
            devices[i].set(
                frequency=frequencies[i], amplitude=amplitude
            )
            delay(1 * ms)

    @kernel
    def _configure_ttl_group(self, inputs, outputs, safe_on, safe_off):
        # Each loop needs its OWN variable name: `inputs` holds TTLInOut and
        # the other three hold TTLOut, and the ARTIQ compiler's inference is
        # monomorphic, so reusing one name across the loops makes it try to
        # unify list(elt=TTLInOut) with list(elt=TTLOut) and fail to compile.
        for ttl_input in inputs:
            ttl_input.input()
        for ttl_output in outputs:
            ttl_output.output()
        for ttl_safe_on in safe_on:
            ttl_safe_on.on()
            delay(1 * ms)
        for ttl_safe_off in safe_off:
            ttl_safe_off.off()
            delay(1 * ms)
        self.experiment.core.break_realtime()

    @kernel
    def _initialize_sampler_group(self, samplers):
        """Init every sampler in the group and latch a known PGIA gain.

        Sampler.init() configures the two SPI channels and NOTHING else -- it
        never writes the PGIA shift register -- so without an explicit write a
        sampler keeps whatever gain the previous experiment latched. Node2's
        samplers used to get no write at all (the old configure_node1_gains
        flag was False for them), so they inherited state across runs. That is
        the bug being closed here: determinism, not scale.

        Gain code 0 is gain x1, and that is deliberately what every channel
        already runs at, so this write changes no measured voltage:
        set_gain_mu packs a TWO-bit field --
            gains &= ~(0b11 << channel*2);  gains |= gain << channel*2
        -- so the standalone idiom set_gain_mu(channel, 8) wrote 0b1000 into
        the NEXT channel's field, which the next iteration's mask then
        cleared. After all eight channels bits 0-15 were zero, and the PGIA
        transfer is 16 bits wide, so the word actually sent was 0x0000: gain
        x1 on every channel, on both nodes. Every PD setpoint and dB value in
        utilities/config/*/feedback_channels.json was therefore calibrated at
        x1.

        Do NOT "fix" that 8 to a valid 3 to get the gain the name suggests.
        Valid codes are 0, 1, 2, 3 for gains 1, 10, 100, 1000, so 3 would
        multiply every Node1 photodiode reading by 1000 and invalidate the
        entire feedback calibration. Changing the gain is a separate decision
        with a recalibration attached.
        """
        for sampler in samplers:
            self.experiment.core.break_realtime()
            sampler.init()
        for sampler in samplers:
            self.experiment.core.break_realtime()
            for channel in range(8):
                sampler.set_gain_mu(channel, 0)
                delay(100 * us)

    @kernel
    def _initialize_zotino_group(self, zotinos, turn_off_outputs):
        for zotino in zotinos:
            self.experiment.core.break_realtime()
            zotino.init()
            if turn_off_outputs:
                for channel in range(16):
                    zotino.write_dac(channel, 0.0)
                    zotino.load()
                    delay(1 * ms)

    @kernel
    def force_other_node_off(self):
        """Drive the node that is NOT selected into a dark, de-energised state.

        single_node mode removes the other node from the initialization
        lifecycle (see _deactivate_node_hardware_groups), which means "do not
        initialize it" -- so its beams and coils keep whatever state the
        previous run left them in. This drives them off explicitly: RF
        switches open, active-low optical gates blocked, every Zotino channel
        at 0 V.

        Why the CPLDs are initialized here even though we only want things
        OFF: a Urukul's RF switch is the CPLD configuration-register bit
        logically OR-ed with the sw TTL (see cfg_sw in
        artiq/coredevice/urukul.py), and that register's HARDWARE state is not
        carried between experiments while the driver's mirror is re-seeded
        from the device_db default of 0x0. Dropping the sw TTL is therefore
        not sufficient on a crate this run never initialized: a bit left set
        in the CPLD would hold the beam on regardless of the TTL. cpld.init()
        writes the 0x0 mirror out, clearing all four switches. CPLD init does
        NOT run the AD9910 SYNC window search, so sync calibration is
        untouched.

        Call this ONCE per run, not per scan point: it costs three CPLD
        inits, twelve TTL writes, and a Zotino init plus sixteen DAC writes,
        all over remote SPI when the other node is the satellite.
        core.reset() can only drive TTL PHYs low and cannot change a Zotino's
        held output, so the state established here survives the
        per-scan-point initialize_hardware() calls that follow.
        """
        if len(self._other_node_dds_switches) == 0:
            return

        # node2_active is False whenever Node1 is selected, so
        # initialize_hardware() skipped the readiness wait. Writes to
        # destination 1 still need the DRTIO link up.
        if self._other_node_is_satellite:
            self._wait_for_satellite()
        else:
            self.experiment.core.break_realtime()

        self._initialize_cplds(self._other_node_cplds)

        for dds_switch in self._other_node_dds_switches:
            dds_switch.off()
            delay(1 * ms)

        # These gates are ACTIVE LOW: on() blocks the AOM, off() passes it.
        # Each loop needs its own variable name; see _configure_ttl_group.
        for gate_to_block in self._other_node_gate_on:
            gate_to_block.on()
            delay(1 * ms)
        for gate_to_clear in self._other_node_gate_off:
            gate_to_clear.off()
            delay(1 * ms)

        for zotino in self._other_node_zotinos:
            self.experiment.core.break_realtime()
            zotino.init()
            for channel in range(16):
                zotino.write_dac(channel, 0.0)
                zotino.load()
                delay(1 * ms)

        self.experiment.core.break_realtime()


class _NodeAxisK10CR1Proxy:
    """Lazy, node-aware view of the k10cr1_ndsp waveplate controller.

    The unified controller owns all eight rotators with node-suffixed axis
    nicknames (780_HWP_Node1, ..., 852_QWP_Node2). Reused single-node code
    addresses axes by their standalone bare names ('852_HWP', ...), so every
    method argument matching a bare axis name is resolved to the selected
    node's axis; already-suffixed names and non-axis arguments pass through
    unchanged (every k10cr1_driver method takes the axis as a plain string,
    in varying positions, so resolution is argument-position independent).

    The underlying sipyco client opens its TCP connection when the device is
    created, so it is fetched only on the first actual call - experiments
    that never rotate never connect, and repository examination never sees
    the device at all.
    """

    BARE_AXIS_NAMES = ("780_HWP", "780_QWP", "852_HWP", "852_QWP")

    def __init__(self, experiment, node):
        self._experiment = experiment
        self._node = node
        self._client = None

    def _resolve_axis(self, value):
        if isinstance(value, str) and value in self.BARE_AXIS_NAMES:
            return f"{value}_{self._node}"
        return value

    def _get_client(self):
        if self._client is None:
            try:
                self._client = self._experiment.get_device("k10cr1_ndsp")
            except Exception as error:
                raise RuntimeError(
                    "Unable to reach the k10cr1_ndsp waveplate controller: "
                    f"{error}. Check that the unified device database has "
                    "the k10cr1_ndsp entry (then run artiq_client "
                    "scan-devices) and that the rotator server is running."
                ) from error
        return self._client

    def __getattr__(self, method_name):
        def forward(*args, **kwargs):
            client_method = getattr(self._get_client(), method_name)
            resolved_args = tuple(
                self._resolve_axis(argument) for argument in args
            )
            resolved_kwargs = {
                key: self._resolve_axis(value)
                for key, value in kwargs.items()
            }
            return client_method(*resolved_args, **resolved_kwargs)

        return forward


class _DatasetRedirectMixin:
    """Route legacy hard-coded dataset names through Base resolution.

    Reused single-node code addresses magnetometer results and laser-feedback
    datasets by their standalone names. These overrides translate exactly the
    names Base knows about (see resolve_result_dataset_name) and pass every
    other name through unchanged. This mixin deliberately does not inherit
    EnvExperiment and expects the experiment to hold its Base as self.base.
    """

    def set_dataset(self, key, value, **kwargs):
        return super().set_dataset(
            self.base.resolve_result_dataset_name(key), value, **kwargs
        )

    def get_dataset(self, key, *args, **kwargs):
        return super().get_dataset(
            self.base.resolve_result_dataset_name(key), *args, **kwargs
        )

    @rpc(flags={"async"})
    def append_to_dataset(self, key, value):
        super().append_to_dataset(
            self.base.resolve_result_dataset_name(key), value
        )
