"""Two-node experiments for the master-satellite system.

HOW TO READ THIS FILE
---------------------
Same shape as section 4 of experiment_functions.py, deliberately. A two-node
run has always been "the same code running on both nodes"; under one DRTIO
kernel that becomes two explicit lines, and EVERY DEVICE NAMES ITS NODE:

    self.dds_AOM_A1_Node1.sw.off()      turn A1 off on Node1
    self.dds_AOM_A1_Node2.sw.off()      ... and on Node2

There is no bare `self.dds_AOM_A1` in two-node mode. That is the whole
convention, and it is enforced rather than remembered: Base publishes no bare
device aliases here, so a bare device name fails to COMPILE instead of
resolving to something.

An earlier version of this file did have bare names, published as broadcast
objects that fanned out to both crates. It read more like the legacy code, and
it cost more than it saved: a bare name became LEGAL everywhere in the stack,
including in shared modules. That is exactly how laser_stabilizer_Node2.run()
came to drive NODE1's repump -- aom_feedback.py reached for the bare
self.exp.ttl_repump_switch and got a broadcast object instead of an error, and
the bug surfaced only because an unrelated RTIOUnderflow happened to print the
stack. Two sequential writes land at the same now_mu anyway, so the explicit
pair is not just safer, it is the same hardware behaviour.

The four SPCMs are the one deliberate exception, and they are not a broadcast:
all four are master-local and all four already see both nodes' fluorescence
through the beamsplitter fan-out, so ttl_SPCM0_counter is the single real
counter, exactly as in single-node mode.

THREE PLACES TWO NODES CANNOT SHARE ONE LINE AT ALL
---------------------------------------------------
Beyond naming, these need genuinely different code per node:

1. VALUES. The nodes disagree about nearly every setting that matters --
   f_FORT 245 vs 240 MHz, f_cooling_DP_RO 120.37 vs 130 MHz, every coil
   voltage, every ampl_* (they derive from per-node dBm calibrations).

2. DURATIONS. t_PGC_after_loading is 0.6 ms on Node1 and 1.0 ms on Node2;
   t_recooling_after_first_shot is 0.0 and 1.0 ms; t_FORT_drop is per node
   too. The two nodes' sequences are different LENGTHS. Two independent
   kernels could each just delay() its own amount; one kernel cannot. Those
   stages are placed from a common t0 with at_mu and then resynced, which is
   the only place the code stops being a single linear list of steps.

3. BRANCHES on a per-node flag. do_PGC_after_loading gates a stage whose
   duration already differs, and PGC_and_RO_with_on_chip_beams selects A5/A6,
   which are a per-node AOM pair. Each node's branch is written out, so one
   node can take a stage the other skips.

SHARED SETTINGS are read bare, and that is about values rather than devices.
Two kinds, both declared in ExperimentVariables_master_satellite_global.py:
  * one value for both nodes in every mode (t_delay_between_shots,
    t_MOT_dissipation, enable_laser_feedback): one interval on the one shared
    timeline, or a run-wide switch, so there is only one value to have;
  * the two-node sequence settings (the joint gates t_SPCM_first_shot,
    t_SPCM_second_shot and t_atom_check_time -- ONE gate of all four
    master-local SPCMs each -- and n_excitation_attempts, t_pumping,
    t_photon_collection_time, ...): Base publishes self.<x> from the global
    <x>_two_nodes in two_nodes mode, leaving the per-node values single-node
    experiments use alone. See BaseExperimentMasterSatellite.TWO_NODES_SUFFIX.

WHAT IS COPIED FROM experiment_functions.py
-------------------------------------------
first_shot, second_shot, the loader and end_measurement are all COPIED into
this file, not imported. The single-node originals cannot be called here: they
reach for self.coil_channels, bare self.ampl_*, and which_node-flavoured
branches, none of which exist in two-node mode. end_measurement is a near
copy -- only the dead magnetometer branch is dropped -- but it is still a copy,
so a fix to the original does NOT propagate here. Check both when changing
either.

FEEDBACK
--------
Works as it does in standalone, per node, writing the SAME per-node datasets
(p_AOM_A1_Node1, FORT_monitor_Node2, ...), so the applets and the analysis
notebooks are unchanged. Base builds one AOMPowerStabilizer per crate and
publishes laser_stabilizer_Node1/_Node2 and stabilizer_FORT_Node1/_Node2.
"""

from artiq.experiment import *

import numpy as np

### The kernel version, as in experiment_functions.py. Needed since the first
### recording that sets a DDS from a dBm value (record_CW_optical_pumping_both
### _nodes) -- which nothing called until Two_nodes_HOM_experiment, so the
### missing import never surfaced.
from utilities.conversions import dB_to_V_kernel as dB_to_V

### Microwave and MW_RF phase modes of the parity mapping, as in
### experiment_functions.py (Two_nodes_atom_atom_parity_experiment)
from artiq.coredevice.ad9910 import PHASE_MODE_ABSOLUTE, PHASE_MODE_CONTINUOUS
from artiq.coredevice.exceptions import RTIOUnderflow as _AtomAtomPhaseRTIOUnderflow


MASTER_SATELLITE_SANITY_ATTRIBUTES = (
    "core",
    "dds_FORT_Node1",
    "dds_FORT_Node2",
    "sampler0_Node1",
    "sampler0_Node2",
    "zotino0_Node1",
    "zotino0_Node2",
    "SPCM_H1",
    "SPCM_V1",
    "SPCM_H2",
    "SPCM_V2",
    "SPCM_H1_counter",
    "SPCM_V1_counter",
    "SPCM_H2_counter",
    "SPCM_V2_counter",
    "f_FORT_Node1",
    "f_FORT_Node2",
    "ttl_repump_switch_Node1",
    "ttl_repump_switch_Node2",
)


def master_satellite_namespace_sanity_experiment(self):
    """Validate the initial two-node namespace without touching hardware.

    This deliberately performs only host-side attribute inspection. Device
    initialization, core reset, DRTIO readiness, TTL direction, and output
    state remain responsibilities of BaseExperimentMasterSatellite.
    """
    missing = [
        name
        for name in MASTER_SATELLITE_SANITY_ATTRIBUTES
        if not hasattr(self, name)
    ]
    if missing:
        raise RuntimeError(
            "Master-satellite namespace sanity check failed; missing "
            "attribute(s): " + ", ".join(missing)
        )
    return True


#####################################################

@kernel
def record_FORT_powers_both_nodes(self):
    """
    Record each node's FORT MM and APD powers into its own dataset.

    Two-node version of record_FORT_MM_power / record_FORT_APD_power from
    k10cr1_functions.py. Those cannot be imported: each reads one node's
    sampler and appends to ONE FORT_MM_monitor / FORT_APD_monitor, and the
    APD one branches on which_node to choose sampler1 vs sampler0. Here both
    nodes are measured into the per-node datasets a single-node run writes,
    so the FORT monitor applets keep working.

    Wiring, from the single-node functions: MM is sampler1 ch7 on BOTH nodes
    ("Node1 & Node2 both have FORT_MM connected at Sampler1. ch7"); APD is
    sampler1 ch6 on Node1 and sampler0 ch6 on Node2.
    """
    measurement_buf = np.array([0.0] * 8)
    avgs = 200

    ### FORT MM -- sampler1 ch7 on both nodes
    mm_node1 = 0.0
    mm_node2 = 0.0
    for i in range(avgs):
        self.sampler1_Node1.sample(measurement_buf)
        mm_node1 += measurement_buf[self.FORT_MM_sampler_ch_Node1]
        delay(0.1 * ms)
        self.sampler1_Node2.sample(measurement_buf)
        mm_node2 += measurement_buf[self.FORT_MM_sampler_ch_Node2]
        delay(0.1 * ms)
    self.append_to_dataset("FORT_MM_monitor_Node1", mm_node1 / avgs)
    self.append_to_dataset("FORT_MM_monitor_Node2", mm_node2 / avgs)
    delay(0.1 * ms)

    ### FORT APD -- ch6, on sampler1 for Node1 and sampler0 for Node2
    apd_node1 = 0.0
    apd_node2 = 0.0
    for i in range(avgs):
        self.sampler1_Node1.sample(measurement_buf)
        apd_node1 += measurement_buf[6]
        delay(0.1 * ms)
        self.sampler0_Node2.sample(measurement_buf)
        apd_node2 += measurement_buf[6]
        delay(0.1 * ms)
    self.append_to_dataset("FORT_APD_monitor_Node1", apd_node1 / avgs)
    self.append_to_dataset("FORT_APD_monitor_Node2", apd_node2 / avgs)
    delay(0.1 * ms)

    self.core.break_realtime()

@kernel
def record_CW_optical_pumping_both_nodes(self):
    """Record ONE DMA trace that optically pumps both nodes together.

    Ported from record_CW_optical_pumping_node1 (now in
    experiment_functions_obsolete.py) and record_CW_optical_pumping_node2 (now
    record_CW_optical_pumping in experiment_functions.py), merged rather than
    replayed side by side.

    WHY ONE TRACE AND NOT TWO PLAYED IN PARALLEL. core_dma.playback_handle
    ends with delay_mu(advance_mu), so two handles played sequentially run back
    to back, and inside a `with parallel` the DMA engine submits ALL of trace 1
    and then restarts trace 2 at the block origin -- one rewind spanning an
    entire trace, which the SED has to absorb across its 8 lanes
    (gateware/rtio/sed/__init__.py:30 and ":50"). One trace whose timestamps
    only increase has no rewind at all, and every stage boundary becomes a
    single timestamp that both nodes share. The DMA reader is a plain
    sequential memory stream with no sorting (gateware/rtio/dma.py), so record
    order IS playback order; a `with parallel` INSIDE the recording would
    reintroduce the same rewind, which is why there is none below. (The lanes
    are per crate: the master's SED sees only Node1's events and the
    satellite's SED only Node2's, so a rewind costs lanes only on a crate whose
    OWN events go backwards -- gateware/rtio/cri.py routes each write to one
    destination.)

    It reaches both crates because the master's DMA CRI is fanned out to the
    local RTIO core and every DRTIO destination
    (gateware/targets/kasli.py:394-396), and DRTIO costs nothing per event
    (measured 2026-09-10, RID 38429: 713 mu master vs 711 mu satellite).

    WHAT "PARALLEL" MEANS HERE. Both nodes' events for the same step are
    emitted at the SAME timestamp, in groups of at most four, with 5 us
    between groups. Four per timestamp is the house rule, well inside the 8
    SED lanes beyond which events are silently discarded. The pumping window
    opens and closes on one timestamp for both nodes, and both Zotinos latch
    on one timestamp, so the stages really are simultaneous.

    STAGE DURATIONS ARE SHARED: t_pumping, t_depumping and t_OP_coil_relax_time
    are the two-node settings (t_pumping_two_nodes etc., read here under the
    bare names), one value for both nodes, since both nodes' stages open and
    close on the same timestamps.

    NO t_Node2_rtio_offset_mu CORRECTION, deliberately. That cancels the
    electrical skew between the two crates' output pins and only matters where
    a window is microseconds wide -- the alternating readout, which validates
    |offset| < t_alternating_RO_pad for exactly that reason. Every stage here
    is 30 us or longer, and this file's loading and PGC sequences do not apply
    it either.

    THE NODES ARE WIRED ALIKE since the 2026-10-20 Node1 rewire: on each, D1
    comes from an external source gated by ttl_D1_pumping_switch_NodeX and
    reaches the atom through the GRIN1 AOM, so dds_GRIN1_NodeX runs at the D1
    pumping tone and ttl_GRIN1_switch_NodeX opens with the D1 gate. Both nodes
    deliver the pumping repump through fiber AOMs A5/A6 only: Node1's A1-A4
    were dropped here on 2026-10-23, following the single-node
    record_CW_optical_pumping after the user's 2026-10-21 test on Node1.
    """
    ### The shared two-node settings (t_OP_coil_relax_time_two_nodes etc.)
    t_coil_relax = self.t_OP_coil_relax_time
    t_pumping = self.t_pumping
    t_depumping = self.t_depumping

    with self.core_dma.record("CW_optical_pumping_both_nodes"):
        ### Turn off unused light. Eight events, so two groups.
        self.ttl_repump_switch_Node1.on()
        self.ttl_repump_switch_Node2.on()
        self.ttl_exc0_switch_Node1.on()
        self.ttl_exc0_switch_Node2.on()
        delay(5 * us)
        self.dds_cooling_DP_Node1.sw.off()
        self.dds_cooling_DP_Node2.sw.off()
        ### make sure both dedicated D1 gates start closed
        self.ttl_D1_pumping_switch_Node1.on()
        self.ttl_D1_pumping_switch_Node2.on()
        delay(5 * us)

        ### Configure the pumping-repump delivery AOMs. The four-per-group rule
        ### covers set() as well as the switches -- within a node these share a
        ### Urukul SPI bus, and the lab rule names dds.set explicitly.
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=dB_to_V(-5.0))
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=dB_to_V(-5.0))
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=dB_to_V(-5.0))
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=dB_to_V(-5.0))
        delay(5 * us)

        ### ... and switch them on. A5/A6 fire on both nodes at one timestamp.
        self.dds_AOM_A5_Node1.sw.on()
        self.dds_AOM_A6_Node1.sw.on()
        self.dds_AOM_A5_Node2.sw.on()
        self.dds_AOM_A6_Node2.sw.on()
        delay(5 * us)

        ### Program both nodes' coil DACs forward in time, then LOAD both at
        ### ONE timestamp. load() is the atomic update, so the shift-register
        ### writes stay sequential while the coils still move together -- and
        ### these two load() pulses are the thing to put on a scope to prove
        ### this function does what it claims. Separate Zotinos on separate
        ### crates, so the eight writes contend for nothing.
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[0], self.AZ_bottom_volts_OP_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[1], -self.AZ_bottom_volts_OP_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[2], self.AX_volts_OP_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[3], self.AY_volts_OP_Node1)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[0], self.AZ_bottom_volts_OP_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[1], -self.AZ_bottom_volts_OP_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[2], self.AX_volts_OP_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[3], self.AY_volts_OP_Node2)
        delay(1.5 * us)
        self.zotino0_Node1.load()
        self.zotino0_Node2.load()

        ### Physical coil-relaxation time, shared by both nodes
        delay(t_coil_relax)

        ### Both nodes' D1 reaches the atom through GRIN1, so the GRIN1 tone
        ### must be up before the gates open.
        self.dds_GRIN1_Node1.set(frequency=self.f_GRIN1_D1_pumping_Node1,
                                 amplitude=dB_to_V(self.p_GRIN1_D1_pumping_Node1))
        self.dds_GRIN1_Node2.set(frequency=self.f_GRIN1_D1_pumping_Node2,
                                 amplitude=dB_to_V(self.p_GRIN1_D1_pumping_Node2))
        self.dds_GRIN1_Node1.sw.on()
        self.dds_GRIN1_Node2.sw.on()
        delay(2 * us)

        ### Pumping repump on, 5 us AHEAD of the D1 light rather than with it,
        ### so that the pumping start below gets a timestamp to itself. The
        ### repump only has to be on; it does not define the window.
        self.ttl_pumping_repump_switch_Node1.off()
        self.ttl_pumping_repump_switch_Node2.off()
        delay(5 * us)

        ### OPTICAL PUMPING STARTS HERE -- one timestamp, both nodes
        self.ttl_D1_pumping_switch_Node1.off()
        self.ttl_D1_pumping_switch_Node2.off()
        self.ttl_GRIN1_switch_Node1.off()
        self.ttl_GRIN1_switch_Node2.off()

        delay(t_pumping)

        ### ... AND ENDS HERE -- one timestamp, both nodes. The D1 gates close
        ### and GRIN1's RF goes off together, as in the single-node
        ### record_CW_optical_pumping since e88bc0a (2026-10-26): before that
        ### the GRIN1 RF stayed on behind its closed gate through depumping.
        ### The GRIN1 gates close t_depumping later instead, with the pumping
        ### repump -- by then there is no RF behind them -- which keeps this
        ### timestamp at four events and the trace the same length.
        self.ttl_D1_pumping_switch_Node1.on()
        self.ttl_D1_pumping_switch_Node2.on()
        self.dds_GRIN1_Node1.sw.off()
        self.dds_GRIN1_Node2.sw.off()

        delay(t_depumping)

        ### Turn off every pumping RF and light path. Eight events, so two
        ### groups. The pumping repump stays on through depumping, as in both
        ### single-node originals, and goes off here.
        self.ttl_pumping_repump_switch_Node1.on()
        self.ttl_pumping_repump_switch_Node2.on()
        self.ttl_GRIN1_switch_Node1.on()
        self.ttl_GRIN1_switch_Node2.on()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### Restore the feedback amplitudes while the RF switches are off.
        ### .amplitude is amplitudes[0], kept in step by the feedback routine
        ### (aom_feedback.py:182) -- the loading setpoint, as in the originals.
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)


@kernel
def record_recooling_both_nodes(self):
    """Record ONE DMA trace "recooling_both_nodes" that recools both atoms.

    Two-node version of record_recooling (experiment_functions.py), merged the
    way record_CW_optical_pumping_both_nodes is: one trace whose timestamps
    only increase, both nodes' events for a step on one timestamp, at most four
    events per timestamp with 5 us between groups.

    The single-node original switches eight events on ONE timestamp (cooling,
    repump, A1-A4, A5, A6) -- the SED's hard limit -- so a doubled copy would
    drop events. Here the fiber AOMs are switched first, in groups, and the
    light then reaches both atoms on ONE timestamp, when the cooling DP and the
    repump open; it is cut the same way, so each atom is recooled for exactly
    the recooling time.

    The duration is the shared t_recooling (t_recooling_two_nodes), as for
    the pumping stages in record_CW_optical_pumping_both_nodes.

    Leaves the coils at the PGC setting, like the original. The next pumping
    trace (record_CW_optical_pumping_both_nodes) sets the OP coils and waits
    t_OP_coil_relax_time.
    """
    t_recooling = self.t_recooling

    with self.core_dma.record("recooling_both_nodes"):
        ### PGC coils on both nodes, loaded on one timestamp
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[0], self.AZ_bottom_volts_PGC_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[1], -self.AZ_bottom_volts_PGC_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[2], self.AX_volts_PGC_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[3], self.AY_volts_PGC_Node1)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[0], self.AZ_bottom_volts_PGC_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[1], -self.AZ_bottom_volts_PGC_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[2], self.AX_volts_PGC_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[3], self.AY_volts_PGC_Node2)
        delay(1.5 * us)
        self.zotino0_Node1.load()
        self.zotino0_Node2.load()

        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_PGC_Node1, amplitude=self.ampl_cooling_DP_PGC_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_PGC_Node2, amplitude=self.ampl_cooling_DP_PGC_Node2)
        delay(0.4 * ms)  ### coil relaxation time

        ### fiber AOMs first: no light reaches an atom until its cooling DP opens
        self.dds_AOM_A1_Node1.sw.on()
        self.dds_AOM_A1_Node2.sw.on()
        self.dds_AOM_A2_Node1.sw.on()
        self.dds_AOM_A2_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.on()
        self.dds_AOM_A3_Node2.sw.on()
        self.dds_AOM_A4_Node1.sw.on()
        self.dds_AOM_A4_Node2.sw.on()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.on()
            self.dds_AOM_A6_Node1.sw.on()
        else:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.on()
            self.dds_AOM_A6_Node2.sw.on()
        else:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### RECOOLING STARTS HERE -- one timestamp, both nodes
        self.dds_cooling_DP_Node1.sw.on()
        self.dds_cooling_DP_Node2.sw.on()
        self.ttl_repump_switch_Node1.off()
        self.ttl_repump_switch_Node2.off()

        delay(t_recooling)

        ### ... AND ENDS HERE -- one timestamp, both nodes
        self.dds_cooling_DP_Node1.sw.off()
        self.dds_cooling_DP_Node2.sw.off()
        self.ttl_repump_switch_Node1.on()
        self.ttl_repump_switch_Node2.on()
        delay(5 * us)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()


# @kernel
# def record_chopped_blow_away_both_nodes(self):
#     """Record ONE DMA trace "chopped_blow_away_both_nodes": blow-away on both nodes.
#
#     Two-node version of record_chopped_blow_away (experiment_functions.py).
#     There the blow-away light is the cooling DP light through fiber AOM A6
#     alone (A1-A5 off), held on while the FORT is chopped -- off for 35% of each
#     t_BA_chop_period -- so the atom sees the light unshifted.
#
#     The nodes disagree on nearly every number: t_blowaway (150 vs 30 us live),
#     t_BA_chop_period (1.2 vs 1.0 us), the cooling frequency and the coils. So
#     the two chop trains are NOT interleaved: Node1 is blown first, then Node2,
#     each with exactly its single-node timing, in one trace whose timestamps
#     only increase. That costs the second node's t_blowaway, and each atom just
#     sits in its FORT, with its own light off, while the other node is blown.
#
#     Not used by Two_nodes_HOM_experiment, which reads out no spin state; it is
#     for the two-node state readout that follows the HOM measurement.
#     """
#     n_chop_Node1 = int(self.t_blowaway_Node1 / self.t_BA_chop_period_Node1 + 0.5)
#     n_chop_Node2 = int(self.t_blowaway_Node2 / self.t_BA_chop_period_Node2 + 0.5)
#     assert n_chop_Node1 >= 1, "t_blowaway_Node1 should be >= t_BA_chop_period_Node1"
#     assert n_chop_Node2 >= 1, "t_blowaway_Node2 should be >= t_BA_chop_period_Node2"
#
#     ### the FORT is off for 35% of each chop period, as in the single-node trace
#     period_Node1_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node1)
#     pulse_Node1_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node1 * 0.35)
#     period_Node2_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node2)
#     pulse_Node2_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node2 * 0.35)
#
#     with self.core_dma.record("chopped_blow_away_both_nodes"):
#         self.ttl_repump_switch_Node1.on()  ### Repump AOM OFF
#         self.ttl_repump_switch_Node2.on()
#         delay(5 * us)
#
#         ### Blow-away coils on both nodes, loaded on one timestamp
#         self.zotino0_Node1.write_dac(self.coil_channels_Node1[0], self.AZ_bottom_volts_blowaway_Node1)
#         self.zotino0_Node1.write_dac(self.coil_channels_Node1[1], -self.AZ_bottom_volts_blowaway_Node1)
#         self.zotino0_Node1.write_dac(self.coil_channels_Node1[2], self.AX_volts_blowaway_Node1)
#         self.zotino0_Node1.write_dac(self.coil_channels_Node1[3], self.AY_volts_blowaway_Node1)
#         self.zotino0_Node2.write_dac(self.coil_channels_Node2[0], self.AZ_bottom_volts_blowaway_Node2)
#         self.zotino0_Node2.write_dac(self.coil_channels_Node2[1], -self.AZ_bottom_volts_blowaway_Node2)
#         self.zotino0_Node2.write_dac(self.coil_channels_Node2[2], self.AX_volts_blowaway_Node2)
#         self.zotino0_Node2.write_dac(self.coil_channels_Node2[3], self.AY_volts_blowaway_Node2)
#         delay(1.5 * us)
#         self.zotino0_Node1.load()
#         self.zotino0_Node2.load()
#
#         delay(1 * ms)  ### Physical coil-relaxation time
#
#         ### Configure the blow-away light on both nodes, with everything but A6 off
#         self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_blowaway_Node1, amplitude=self.ampl_cooling_DP_MOT_Node1)
#         self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_blowaway_Node2, amplitude=self.ampl_cooling_DP_MOT_Node2)
#         delay(5 * us)
#         self.dds_AOM_A1_Node1.sw.off()
#         self.dds_AOM_A2_Node1.sw.off()
#         self.dds_AOM_A3_Node1.sw.off()
#         self.dds_AOM_A4_Node1.sw.off()
#         delay(5 * us)
#         self.dds_AOM_A1_Node2.sw.off()
#         self.dds_AOM_A2_Node2.sw.off()
#         self.dds_AOM_A3_Node2.sw.off()
#         self.dds_AOM_A4_Node2.sw.off()
#         delay(5 * us)
#         self.dds_AOM_A5_Node1.sw.off()
#         self.dds_AOM_A5_Node2.sw.off()
#         ### Both nodes' blow-away light off until each node's own window,
#         ### whatever the caller left on: the waiting node must not be blown
#         ### (unchopped) while the other one is.
#         self.dds_cooling_DP_Node1.sw.off()
#         self.dds_cooling_DP_Node2.sw.off()
#         delay(5 * us)
#         self.dds_AOM_A6_Node1.sw.off()
#         self.dds_AOM_A6_Node2.sw.off()
#         delay(5 * us)
#         if not self.blowaway_light_off_Node1:
#             self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=dB_to_V(-7.0))
#         if not self.blowaway_light_off_Node2:
#             self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=dB_to_V(-7.0))
#         delay(5 * us)
#
#         ### Node1: light on with the first FORT-off, chopped FORT, light off
#         start_Node1 = now_mu()
#         if not self.blowaway_light_off_Node1:
#             self.dds_AOM_A6_Node1.sw.on()
#             self.dds_cooling_DP_Node1.sw.on()
#         for i in range(n_chop_Node1):
#             at_mu(start_Node1 + i * period_Node1_mu)
#             self.dds_FORT_Node1.sw.off()
#
#             at_mu(start_Node1 + i * period_Node1_mu + pulse_Node1_mu)
#             self.dds_FORT_Node1.sw.on()
#
#         at_mu(start_Node1 + n_chop_Node1 * period_Node1_mu)
#         self.dds_FORT_Node1.sw.on()
#         self.dds_cooling_DP_Node1.sw.off()
#         self.ttl_repump_switch_Node1.on()
#         self.dds_AOM_A6_Node1.sw.off()
#         delay(5 * us)
#
#         ### Node2: the same, after Node1
#         start_Node2 = now_mu()
#         if not self.blowaway_light_off_Node2:
#             self.dds_AOM_A6_Node2.sw.on()
#             self.dds_cooling_DP_Node2.sw.on()
#         for i in range(n_chop_Node2):
#             at_mu(start_Node2 + i * period_Node2_mu)
#             self.dds_FORT_Node2.sw.off()
#
#             at_mu(start_Node2 + i * period_Node2_mu + pulse_Node2_mu)
#             self.dds_FORT_Node2.sw.on()
#
#         at_mu(start_Node2 + n_chop_Node2 * period_Node2_mu)
#         self.dds_FORT_Node2.sw.on()
#         self.dds_cooling_DP_Node2.sw.off()
#         self.ttl_repump_switch_Node2.on()
#         self.dds_AOM_A6_Node2.sw.off()
#         delay(5 * us)
#
#         ### Restore the normal RF settings, as the single-node trace does
#         self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_MOT_Node1)
#         self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_MOT_Node2)
#         self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
#         self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)


@kernel
def record_parity_mapping_both_nodes(self) -> TInt64:
    """Record ONE DMA trace "parity_mapping_both_nodes": both nodes' parity mapping.

    Two-node version of record_parity_mapping (experiment_functions.py), for
    Two_nodes_atom_atom_parity_experiment. Each node's block is that
    function's sequence with its own numbers and unchanged relative timing:
    FORT to the holding set point (amplitudes[2]), 2 us, the 1 -> 1 microwave
    pulse (t_microwave_11_pulse); for the X basis (t_MW_RF_pulse > 0) the m11
    retune and the phase-resetting MW_RF set 0.5 us after that pulse, 2 us,
    then MW and RF together for t_MW_RF_pulse; 2 us later the FORT back to
    science (amplitudes[1]). t_MW_RF_pulse_NodeX = 0 is the Z basis.

    WHEN. The caller plays the trace at herald + min(t_start_MW_mapping_mu
    _Node1, _Node2), and node k's block starts t_start_MW_mapping_mu_NodeX -
    min(...) into it, so node k's mapping starts t_start_MW_mapping_mu_NodeX
    after the herald -- as in its single-node runs, so that calibration
    carries over. Neither D nor t_Node2_rtio_offset_mu enters: Node2's
    excitation, photon and click all moved by D together, and the satellite
    lag is inside both its single-node calibration and this run.

    ORDER. The nodes' X-basis pulses differ (243 vs 69.6 us live), so the
    blocks cannot share timestamps. Each node's own events only move forward,
    which is what the SED lanes care about (they are per crate, see
    record_CW_optical_pumping_both_nodes). Across crates the record order is
    by deadline: both FORT holding sets, both 1 -> 1 pulses, both X-basis
    parts, both FORT restores. The recording ends on the later node's last
    event, so a playback leaves the cursor there.

    THE PRICE OF ONE TRACE. The DMA engine plays records in recorded order,
    about 32 ns each on this master. Node2's first event (its FORT set, over
    DRTIO with the 300 mu underflow margin) is the 9th record, behind
    Node1's FORT set, so it reaches the RTIO core ~0.25 us later than in a
    single-node run. The event times themselves are unchanged, but only
    Node1 keeps its single-node lead floor; Node2's rises by about that
    much. The single-node floors were Node1 clean >= 3500 and Node2 clean
    >= 3750, ~3% underflows at 3500 (RIDs 39411, 39097), so near them give
    Node2 >= 4500, or measure this trace's floor with a paired GVS scan of
    t_start_MW_mapping_mu_Node1/_Node2. The stored 10000 has ample margin.
    Recording Node2 first would only move the penalty onto Node1.

    The FORT set points are baked in at record time, as in the single-node
    trace; amplitudes[2] exists only after feedback, hence the check.

    Returns the lead to play it at, in mu after the herald.
    """
    lead_Node1 = int64(self.t_start_MW_mapping_mu_Node1)
    lead_Node2 = int64(self.t_start_MW_mapping_mu_Node2)
    lead = lead_Node1
    if lead_Node2 < lead:
        lead = lead_Node2
    pulse11_Node1 = self.core.seconds_to_mu(self.t_microwave_11_pulse_Node1)
    pulse11_Node2 = self.core.seconds_to_mu(self.t_microwave_11_pulse_Node2)

    if (self.stabilizer_FORT_Node1.amplitudes[2] <= 0.0
            or self.stabilizer_FORT_Node2.amplitudes[2] <= 0.0):
        raise ValueError("The FORT holding set point (amplitudes[2]) is set by "
                         "the feedback: run with enable_laser_feedback on, or "
                         "the parity mapping turns the FORTs off.")

    with self.core_dma.record("parity_mapping_both_nodes"):
        t0 = now_mu()

        ### Both FORTs to holding, each at its node's lead; the mapping
        ### starts 2 us after each set, as in the single-node trace
        at_mu(t0 + lead_Node1 - lead)
        self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                                amplitude=self.stabilizer_FORT_Node1.amplitudes[2])
        delay(2 * us)
        t_mapping_Node1 = now_mu()
        at_mu(t0 + lead_Node2 - lead)
        self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                                amplitude=self.stabilizer_FORT_Node2.amplitudes[2])
        delay(2 * us)
        t_mapping_Node2 = now_mu()

        ### the 1 -> 1 pulse on each node
        at_mu(t_mapping_Node1)
        self.ttl_microwave_switch_Node1.off()  ### lets the microwaves through
        at_mu(t_mapping_Node1 + pulse11_Node1)
        self.ttl_microwave_switch_Node1.on()  ### blocks them
        delay(2 * us)
        restore_Node1 = now_mu()
        at_mu(t_mapping_Node2)
        self.ttl_microwave_switch_Node2.off()
        at_mu(t_mapping_Node2 + pulse11_Node2)
        self.ttl_microwave_switch_Node2.on()
        delay(2 * us)
        restore_Node2 = now_mu()

        ### X basis: retune to m11 and reset the RF phase 0.5 us after the
        ### 1 -> 1 pulse, then microwaves and RF together
        if self.t_MW_RF_pulse_Node1 > 0.0:
            at_mu(t_mapping_Node1 + 500 + pulse11_Node1)
            self.dds_microwaves_Node1.set(frequency=self.f_microwaves_m11_dds_Node1,
                                          amplitude=dB_to_V(self.p_microwaves_Node1))
            self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                                     amplitude=dB_to_V(self.p_MW_RF_dds_Node1), phase=0.0)
            delay(2 * us)
            self.ttl_microwave_switch_Node1.off()
            self.dds_MW_RF_Node1.sw.on()
            delay(self.t_MW_RF_pulse_Node1)
            self.ttl_microwave_switch_Node1.on()
            self.dds_MW_RF_Node1.sw.off()
            delay(2 * us)
            restore_Node1 = now_mu()

        if self.t_MW_RF_pulse_Node2 > 0.0:
            at_mu(t_mapping_Node2 + 500 + pulse11_Node2)
            self.dds_microwaves_Node2.set(frequency=self.f_microwaves_m11_dds_Node2,
                                          amplitude=dB_to_V(self.p_microwaves_Node2))
            self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                                     amplitude=dB_to_V(self.p_MW_RF_dds_Node2), phase=0.0)
            delay(2 * us)
            self.ttl_microwave_switch_Node2.off()
            self.dds_MW_RF_Node2.sw.on()
            delay(self.t_MW_RF_pulse_Node2)
            self.ttl_microwave_switch_Node2.on()
            self.dds_MW_RF_Node2.sw.off()
            delay(2 * us)
            restore_Node2 = now_mu()

        ### each FORT back to science 2 us after its node's last pulse
        at_mu(restore_Node1)
        self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                                amplitude=self.stabilizer_FORT_Node1.amplitudes[1])
        delay(1 * us)
        end_Node1 = now_mu()
        at_mu(restore_Node2)
        self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                                amplitude=self.stabilizer_FORT_Node2.amplitudes[1])
        delay(1 * us)
        end_Node2 = now_mu()

        if end_Node2 > end_Node1:
            at_mu(end_Node2)
        else:
            at_mu(end_Node1)

    return lead


@kernel
def record_excitation_and_photon_collection_both_nodes(self) -> TInt64:
    """Record ONE DMA trace "excitation_and_photon_collection_both_nodes".

    Two-node version of record_excitation_and_photon_collection
    (experiment_functions.py). In single-node mode, relative to t1 (5 us after
    the trace starts), each node's FORT goes off at t1 and back on at
    t1 + 50 + collection, its excitation pulse (ttl_GRIN2_switch) fires at
    t1 + t_excitation_offset_mu, and the SPCMs count from t1 +
    gate_start_offset_mu for t_photon_collection_time. Each node's numbers are
    calibrated in that frame (its FORT and excitation AOM latencies), so here
    each node plays exactly that block, Node2's shifted by

        D = t_Node2_excitation_delay_mu - t_Node2_rtio_offset_mu

    with two changes forced by sharing ONE gate:

    ONE GATE FOR BOTH PHOTONS. The four SPCMs are shared, so they are gated
    once, over the union of the two nodes' (shifted) gates:
        gate_start = min(G1, G2 + D),  gate_end = max(G1, G2 + D) + L
    where G = gate_start_offset_mu per node and L = t_photon_collection_time,
    the shared two-node setting (t_photon_collection_time_two_nodes).

    BOTH FORTS DARK FOR THE WHOLE GATE. Node k's FORT goes off at
    t1 + gate_start - Gk and back on at t1 + 50 + gate_end - Gk: its own
    single-node block, widened only as far as the shared gate overhangs its
    own. Each node keeps its calibrated lead from FORT-off to gate-open (Gk)
    and from FORT-on to gate-close (Gk - 50), so no FORT light from either node
    reaches the SPCMs while they count. The two nodes' FORT edges are G2 - G1
    apart in programmed time (140 mu live) at every D, which is what aligns
    them at the detectors. Both FORTs stay dark for 50 + gate length.

    THE SIGN AND SIZE OF D. Positive moves Node2 LATER. With both blocks
    started together, Node2's photons arrive ~143 ns after Node1's
    (single-node RIDs 39221 vs 38894/39511, 2026_Compare_Single_Photon_Arrival
    _Timing; this already includes the satellite's ~281 ns DRTIO counter
    offset), so coincidence needs D ~ -143. Confirm it with this trace and one
    node's excitation off (override p_GRIN2_excitation_NodeX = -150.0) by
    comparing the two arrival histograms. t_Node2_excitation_delay_mu is the
    delay itself, as its declaration asks of ported code: its stored 189 is the
    standalone handshake's zero point and must be changed before this runs.
    t_Node2_rtio_offset_mu (electrical, stored 0) is subtracted, as wherever
    else Node2 events are placed; if it is ever set to the measured ~281,
    t_Node2_excitation_delay_mu becomes the purely optical delay (~ +138).

    THE TRACE. Both ttl_exc0_switch open at the trace start, 5 us before t1,
    as in single-node mode -- not shifted by D, which could put Node2's before
    the trace start. Every other edge is placed with at_mu, at most four on one
    timestamp, and the recording ends on the last edge so a playback leaves
    the cursor there. The satellite's edges come in time order (one step back
    for D >= ~100); the master's step back 4-5 times per playback (the three
    repeated gate openings and the exc0 close), using at most 6 of its 8 SED
    lanes for |D| <= 400 ns (modelled, 2026-10-26: no sequence errors).

    Returns gate_end, in mu after t1: the caller reads the SPCMs with
    timestamp_mu(t1 + gate_end), where t1 = playback start + 5 us.
    """
    D = int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu)
    t1 = self.core.seconds_to_mu(5 * us)

    ### each node's single-node numbers, Node2's excitation shifted by D
    excitation_Node1 = int64(self.t_excitation_offset_mu_Node1)
    excitation_Node2 = D + int64(self.t_excitation_offset_mu_Node2)
    pulse_Node1 = self.core.seconds_to_mu(self.t_excitation_pulse_Node1)
    pulse_Node2 = self.core.seconds_to_mu(self.t_excitation_pulse_Node2)
    gate_offset_Node1 = int64(self.gate_start_offset_mu_Node1)
    gate_offset_Node2 = int64(self.gate_start_offset_mu_Node2)
    ### one collection time for both nodes (t_photon_collection_time_two_nodes)
    collection_Node1 = self.core.seconds_to_mu(self.t_photon_collection_time)
    collection_Node2 = collection_Node1

    ### the shared gate: the union of the two (shifted) gates
    gate_start = gate_offset_Node1
    if gate_offset_Node2 + D < gate_start:
        gate_start = gate_offset_Node2 + D
    gate_end = gate_offset_Node1 + collection_Node1
    if gate_offset_Node2 + D + collection_Node2 > gate_end:
        gate_end = gate_offset_Node2 + D + collection_Node2

    ### each FORT dark around the shared gate, with its own calibrated leads
    FORT_off_Node1 = gate_start - gate_offset_Node1
    FORT_on_Node1 = 50 + gate_end - gate_offset_Node1
    FORT_off_Node2 = gate_start - gate_offset_Node2
    FORT_on_Node2 = 50 + gate_end - gate_offset_Node2

    ### excitation path closed 1 us after each pulse, as in single-node mode
    exc0_close_Node1 = excitation_Node1 + pulse_Node1 + 1000
    exc0_close_Node2 = excitation_Node2 + pulse_Node2 + 1000

    trace_end = gate_end
    if exc0_close_Node1 > trace_end:
        trace_end = exc0_close_Node1
    if exc0_close_Node2 > trace_end:
        trace_end = exc0_close_Node2
    if FORT_on_Node1 > trace_end:
        trace_end = FORT_on_Node1
    if FORT_on_Node2 > trace_end:
        trace_end = FORT_on_Node2

    ### Nothing may land before the exc0 openings at the trace start: that
    ### would be a rewind on both crates, and with a large negative D an event
    ### before the playback start. ~ -4.6 us of headroom.
    earliest = excitation_Node1
    if excitation_Node2 < earliest:
        earliest = excitation_Node2
    if FORT_off_Node1 < earliest:
        earliest = FORT_off_Node1
    if FORT_off_Node2 < earliest:
        earliest = FORT_off_Node2
    if t1 + earliest < 8:
        raise ValueError("Node2 excitation delay too negative for the 5 us lead in the excitation trace")

    with self.core_dma.record("excitation_and_photon_collection_both_nodes"):
        self.ttl_exc0_switch_Node1.off()
        self.ttl_exc0_switch_Node2.off()

        ### the excitation pulses, each in its own node's block
        at_mu(t1 + excitation_Node2)
        self.ttl_GRIN2_switch_Node2.off()  # turns on excitation
        at_mu(t1 + excitation_Node2 + pulse_Node2)
        self.ttl_GRIN2_switch_Node2.on()  # turns off excitation
        at_mu(t1 + excitation_Node1)
        self.ttl_GRIN2_switch_Node1.off()
        at_mu(t1 + excitation_Node1 + pulse_Node1)
        self.ttl_GRIN2_switch_Node1.on()

        ### both FORTs dark around the shared gate
        at_mu(t1 + FORT_off_Node2)
        self.dds_FORT_Node2.sw.off()
        at_mu(t1 + FORT_off_Node1)
        self.dds_FORT_Node1.sw.off()
        at_mu(t1 + FORT_on_Node2)
        self.dds_FORT_Node2.sw.on()
        at_mu(t1 + FORT_on_Node1)
        self.dds_FORT_Node1.sw.on()

        ### ONE gate on the four shared, master-local SPCMs
        at_mu(t1 + gate_start)
        self.ttl_SPCM0.gate_rising_mu(gate_end - gate_start)
        at_mu(t1 + gate_start)
        self.ttl_SPCM1.gate_rising_mu(gate_end - gate_start)
        at_mu(t1 + gate_start)
        self.ttl_SPCM0_OtherNode.gate_rising_mu(gate_end - gate_start)
        at_mu(t1 + gate_start)
        self.ttl_SPCM1_OtherNode.gate_rising_mu(gate_end - gate_start)

        ### close each excitation path
        at_mu(t1 + exc0_close_Node2)
        self.ttl_exc0_switch_Node2.on()
        at_mu(t1 + exc0_close_Node1)
        self.ttl_exc0_switch_Node1.on()

        at_mu(t1 + trace_end)

    return gate_end


@rpc
def set_780_waveplates_both_nodes(self):
    """Move both nodes' 780 HWP and QWP to target_780_HWP/QWP_NodeX.

    Host RPC that blocks until all four rotators have stopped (the K10CR1
    driver's move_to waits for the move), so the caller must resync the
    timeline afterwards. Base publishes one node-aware view of the shared
    k10cr1_ndsp controller per node in two-node mode, which turns '780_HWP'
    into '780_HWP_Node1' / '780_HWP_Node2'.
    """
    for node in ("Node1", "Node2"):
        controller = getattr(self, "k10cr1_ndsp_" + node)
        deg_to_pos = getattr(self, "deg_to_pos_" + node)
        for plate in ("780_HWP", "780_QWP"):
            target_deg = getattr(self, "target_" + plate + "_" + node)
            controller.move_to(int(target_deg * deg_to_pos), plate)


@kernel
def run_feedback_and_record_FORT_MM_power(self, record_power=True):
    """
    Function:
        1. Runs feedback to everything in list (6 MOT AOMs and 3 FORT setpoints), on both nodes
        2. records FORT MM and APD powers

    * IF you want to only run feedback and disable recording, set "record_power = False"
    """
    ### EVERY run() gets its own break_realtime, not a fixed delay.
    ###
    ### AOMPowerStabilizer.run() is wall-clock-heavy host work -- get_dataset,
    ### set_dataset, append_to_dataset and print_async are all host round trips
    ### -- while its coded timeline advances only by the delays written inside
    ### it. Wall clock runs ahead of the cursor, so slack is spent and never
    ### recovered. Six runs in a row, separated by nothing but 0.1 ms delays,
    ### is how the 2026-10-07 two-node loading run hit -5.698 ms on channel 5:
    ### the first RTIO event of laser_stabilizer_Node2.run() -- the repump
    ### switch at aom_feedback.py:550 -- was submitted ~5.7 ms in the past.
    ### Node1's run and Node2's run had no delay between them at all.
    ###
    ### A delay() cannot fix this: it would have to be larger than the host
    ### work it is guessing at, and the overrun scales with dataset size and
    ### master load. break_realtime resyncs the cursor to the wall clock, so
    ### each run starts with full slack regardless of what the previous one
    ### cost. Feedback is not timing-critical relative to the sequence -- it
    ### runs before the measurement loop, or between loading attempts -- so
    ### breaking timeline continuity here costs nothing.
    ### BOTH nodes at BOTH setpoints. FeedbackChannel.amplitudes is
    ### np.zeros(len(set_points)) with only [0] seeded (aom_feedback.py:106),
    ### and run(setpoint_index=N) writes ONLY amplitudes[N]. So an index that
    ### is never fed back stays 0.0 -- which, read back as a dds amplitude,
    ### turns the FORT OFF rather than failing.
    ###
    ### The single-node original (experiment_functions.py:413-417) runs the one
    ### FORT stabilizer twice, at index 2 then index 1, then laser_stabilizer
    ### at index 0, so all three are populated. Interleaving two nodes must
    ### keep that second axis: run each node at 2 AND at 1. Pairing one node
    ### with one index instead -- Node1 always 2, Node2 always 1 -- leaves
    ### stabilizer_FORT_Node1.amplitudes[1] at 0.0, and first_shot,
    ### second_shot and two_node_alternating_shot all read exactly that index,
    ### so Node1's FORT would be commanded to zero amplitude at every readout
    ### and drop its atom. Loading is unaffected: it reads .amplitude, which
    ### is amplitudes[0].
    ###
    ### laser_stabilizer runs stay LAST so the FORT is left at the loading
    ### setpoint, as in the single-node original.
    self.core.break_realtime()
    self.stabilizer_FORT_Node1.run(setpoint_index=2)  # FORT science holding setpoint
    self.core.break_realtime()
    self.stabilizer_FORT_Node2.run(setpoint_index=2)  # FORT science holding setpoint
    self.core.break_realtime()
    self.stabilizer_FORT_Node1.run(setpoint_index=1)  # FORT science setpoint
    self.core.break_realtime()
    self.stabilizer_FORT_Node2.run(setpoint_index=1)  # FORT science setpoint
    self.core.break_realtime()
    self.laser_stabilizer_Node1.run()  # 6 MOT AOMs and FORT loading setpoint
    self.core.break_realtime()
    self.laser_stabilizer_Node2.run()  # 6 MOT AOMs and FORT loading setpoint
    self.core.break_realtime()

    ## if laser_stabilizer.run() is in the last sequence, it will leave the FORT at loading setpoint.

    ## record FORT MM and APD powers
    if record_power:
        self.dds_FORT_Node1.sw.on()  ### turns FORT on, both nodes
        self.dds_FORT_Node2.sw.on()
        delay(0.1*ms)

        record_FORT_powers_both_nodes(self)

    ### record_FORT_powers_both_nodes does its own host RPCs, and with
    ### record_power=False the last resync above is already several RPCs old,
    ### so restore slack for the CALLER's next RTIO event. Covers every call
    ### site at once.
    self.core.break_realtime()


@kernel
def first_shot(self):
    """
    first atom readout, both nodes at once.

    Copied from experiment_functions.first_shot. The switching lines are
    unchanged -- the bare names drive both crates. Only the two .set() calls
    are doubled, because f_FORT and f_cooling_DP_RO differ per node.

    Turns on:  Cooling DP, MOT RP, all 6 fiber AOMs (both nodes)
    Turns off at the end:  Cooling DP, MOT RP
    """

    ### set the FORT AOM to the science settings
    self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                            amplitude=self.stabilizer_FORT_Node1.amplitudes[1])
    self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                            amplitude=self.stabilizer_FORT_Node2.amplitudes[1])

    ### set the cooling DP AOM to the readout settings
    self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1,
                                  amplitude=self.ampl_cooling_DP_RO_Node1)
    self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2,
                                  amplitude=self.ampl_cooling_DP_RO_Node2)
    delay(5 * us)

    self.ttl_repump_switch_Node1.off()  ### turn on MOT RP
    self.ttl_repump_switch_Node2.off()
    self.dds_cooling_DP_Node1.sw.on()  ### Turn on cooling
    self.dds_cooling_DP_Node2.sw.on()
    delay(5 * us)
    delay(0.1 * ms)

    self.dds_AOM_A1_Node1.sw.on()
    self.dds_AOM_A1_Node2.sw.on()
    self.dds_AOM_A2_Node1.sw.on()
    self.dds_AOM_A2_Node2.sw.on()
    delay(5 * us)
    self.dds_AOM_A3_Node1.sw.on()
    self.dds_AOM_A3_Node2.sw.on()
    self.dds_AOM_A4_Node1.sw.on()
    self.dds_AOM_A4_Node2.sw.on()
    delay(5 * us)
    ### A5/A6 are the on-chip beams and each node has its own pair, so the
    ### BRANCH is per node too, not just the device name: one node can run with
    ### on-chip beams while the other does not. See point 3 of "three places
    ### two nodes cannot share one line" in the module docstring.
    ### The else branches are REQUIRED, not tidiness. PGC_and_RO_with_on_chip
    ### _beams is True on both nodes, so the `if` never fires and without an
    ### else A5/A6 keep whatever state they were left in -- and the loader
    ### leaves them ON from MOT loading. second_shot DOES have the else and
    ### turns them off, so the first readout ran on six beams and the second on
    ### four. Retention is RO2 vs RO1, so that does not merely add noise, it
    ### makes the ratio meaningless. (The same asymmetry is present in the
    ### single-node original, experiment_functions.py first_shot vs
    ### second_shot; it is NOT introduced by the two-node port.)
    if not self.PGC_and_RO_with_on_chip_beams_Node1:
        self.dds_AOM_A5_Node1.sw.on()
        self.dds_AOM_A6_Node1.sw.on()
    else:
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
    if not self.PGC_and_RO_with_on_chip_beams_Node2:
        self.dds_AOM_A5_Node2.sw.on()
        self.dds_AOM_A6_Node2.sw.on()
    else:
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
    delay(0.1 * ms)

    with parallel:
        self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_first_shot)
        self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_first_shot)
        self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_first_shot)
        self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_first_shot)

    self.SPCM0_RO1 = self.ttl_SPCM0_counter.fetch_count()
    self.SPCM1_RO1 = self.ttl_SPCM1_counter.fetch_count()
    self.SPCM0_OtherNode_RO1 = self.ttl_SPCM0_OtherNode_counter.fetch_count()
    self.SPCM1_OtherNode_RO1 = self.ttl_SPCM1_OtherNode_counter.fetch_count()
    self.AllSPCMs_RO1 = (self.SPCM0_RO1 + self.SPCM1_RO1
                         + self.SPCM0_OtherNode_RO1 + self.SPCM1_OtherNode_RO1)
    delay(0.1 * ms)
    self.dds_cooling_DP_Node1.sw.off()  ### turn off cooling
    self.dds_cooling_DP_Node2.sw.off()
    self.ttl_repump_switch_Node1.on()  ### turn off MOT RP
    self.ttl_repump_switch_Node2.on()
    delay(5 * us)
    delay(10 * us)


@kernel
def second_shot(self):
    """
    non-chopped second atom readout, both nodes at once.

    Copied from experiment_functions.second_shot. Coils and the two .set()
    calls are per node because every one of those values differs; everything
    else is the original line.

    warning: assumes the fiber AOMs are already on, which is usually the case
    """
    ### set the coils to PGC settings
    self.zotino0_Node1.set_dac(
        [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1,
         self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
        channels=self.coil_channels_Node1)
    self.zotino0_Node2.set_dac(
        [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2,
         self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
        channels=self.coil_channels_Node2)
    delay(1 * ms)  ## coils relaxation time

    ### set the FORT AOM to the readout settings
    self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                            amplitude=self.stabilizer_FORT_Node1.amplitudes[1])
    self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                            amplitude=self.stabilizer_FORT_Node2.amplitudes[1])

    ### set the cooling DP AOM to the readout settings
    self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1,
                                  amplitude=self.ampl_cooling_DP_RO_Node1)
    self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2,
                                  amplitude=self.ampl_cooling_DP_RO_Node2)
    delay(5 * us)

    self.ttl_repump_switch_Node1.off()  ### turn on MOT RP
    self.ttl_repump_switch_Node2.off()
    self.dds_cooling_DP_Node1.sw.on()  ### Turn on cooling
    self.dds_cooling_DP_Node2.sw.on()
    delay(5 * us)
    delay(0.1 * ms)

    self.dds_AOM_A1_Node1.sw.on()
    self.dds_AOM_A1_Node2.sw.on()
    self.dds_AOM_A2_Node1.sw.on()
    self.dds_AOM_A2_Node2.sw.on()
    delay(5 * us)
    self.dds_AOM_A3_Node1.sw.on()
    self.dds_AOM_A3_Node2.sw.on()
    self.dds_AOM_A4_Node1.sw.on()
    self.dds_AOM_A4_Node2.sw.on()
    delay(5 * us)
    ### per node, for the same reason as in first_shot
    if not self.PGC_and_RO_with_on_chip_beams_Node1:
        self.dds_AOM_A5_Node1.sw.on()
        self.dds_AOM_A6_Node1.sw.on()
    else:
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        delay(5 * us)
    if not self.PGC_and_RO_with_on_chip_beams_Node2:
        self.dds_AOM_A5_Node2.sw.on()
        self.dds_AOM_A6_Node2.sw.on()
    else:
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)
    delay(0.1 * ms)

    with parallel:
        self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_second_shot)
        self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_second_shot)
        self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_second_shot)
        self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_second_shot)

    self.SPCM0_RO2 = self.ttl_SPCM0_counter.fetch_count()
    self.SPCM1_RO2 = self.ttl_SPCM1_counter.fetch_count()
    self.SPCM0_OtherNode_RO2 = self.ttl_SPCM0_OtherNode_counter.fetch_count()
    self.SPCM1_OtherNode_RO2 = self.ttl_SPCM1_OtherNode_counter.fetch_count()
    self.AllSPCMs_RO2 = (self.SPCM0_RO2 + self.SPCM1_RO2
                         + self.SPCM0_OtherNode_RO2 + self.SPCM1_OtherNode_RO2)
    delay(0.1 * ms)
    self.dds_cooling_DP_Node1.sw.off()  ### turn off cooling
    self.dds_cooling_DP_Node2.sw.off()
    self.ttl_repump_switch_Node1.on()  ### turn off MOT RP
    self.ttl_repump_switch_Node2.on()
    delay(5 * us)
    delay(10 * us)


@kernel
def recooling_after_first_shot(self):
    """
    Recool the atoms after the first shot, both nodes.

    THE ONE STAGE THAT CANNOT BE A SINGLE LINE. t_recooling_after_first_shot
    is 0.0 on Node1 and 1.0 ms on Node2, so Node1 does not recool at all while
    Node2 does. Two independent kernels each just delayed its own amount; one
    kernel has to place each node's window from a common t0 and then resync
    past the longer of the two.
    """
    self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_PGC_Node1,
                                  amplitude=self.ampl_cooling_DP_PGC_Node1)
    self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_PGC_Node2,
                                  amplitude=self.ampl_cooling_DP_PGC_Node2)
    delay(0.1 * ms)

    ### Each branch of a `with parallel` starts at the block's entry time and
    ### the cursor afterwards is the MAXIMUM of the branches, which is exactly
    ### "both nodes from a common t0, then resync past the longer". So no
    ### now_mu() anchor and no t_longest bookkeeping -- and no way for that
    ### arithmetic to drift out of step with what the block actually contains.
    ###
    ### WORTH IT ONLY BECAUSE THE BRANCHES CONTAIN delay(). The manual: "the
    ### statements in a parallel block are actually executed sequentially,
    ### only the RTIO events are SCHEDULED in parallel". Two switch calls with
    ### nothing between them already share a timestamp, so wrapping THOSE in
    ### parallel changes no timing and just spends CPU -- an at_mu, a now_mu,
    ### a compare and a select per statement.
    ###
    ### And the rewind is not free: wall clock advances across a branch even
    ### though the cursor is reset, so a branch that emits many events can put
    ### the NEXT branch into negative slack. Two or three events per branch,
    ### as here, is nowhere near that.
    with parallel:
        if self.t_recooling_after_first_shot_Node1 > 0.0:
            self.ttl_repump_switch_Node1.off()  ### turn on MOT RP
            self.dds_cooling_DP_Node1.sw.on()
            delay(self.t_recooling_after_first_shot_Node1)
            self.dds_cooling_DP_Node1.sw.off()
            self.ttl_repump_switch_Node1.on()  ### turn off MOT RP

        if self.t_recooling_after_first_shot_Node2 > 0.0:
            self.ttl_repump_switch_Node2.off()
            self.dds_cooling_DP_Node2.sw.on()
            delay(self.t_recooling_after_first_shot_Node2)
            self.dds_cooling_DP_Node2.sw.off()
            self.ttl_repump_switch_Node2.on()

    delay(10 * us)


@kernel
def load_until_atom_in_both_nodes_recycle(self):
    """
    Two-node combined loading.
    * based on load_until_atom_in_both_nodes_recycle, with the TTL
      synchronization removed -- there is one timeline now.
    * Checks for atoms in both nodes at the same time using two_atom_threshold

    Before attempting to load, checks whether atoms are already in the FORTs
    based on RO2. If not, turns on the MOT and FORT light on both nodes and
    watches all four SPCMs. Turns the MOTs off as soon as the summed rate says
    both traps are occupied.
    """

    ### First check if there are already atoms based on RO2
    delay(100 * us)
    atom_loaded = False
    if self.measurement > 0:
        if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.two_atom_threshold:
            atom_loaded = True

    if not atom_loaded:
        ### Set the coils to MOT loading setting: MOT_coil_volts_NodeX is
        ### <coil>_NodeX, or <coil>_for_two_nodes_NodeX when the global
        ### override_coils_with_two_nodes_setting is on (Base).
        self.zotino0_Node1.set_dac(self.MOT_coil_volts_Node1,
                                   channels=self.coil_channels_Node1)
        self.zotino0_Node2.set_dac(self.MOT_coil_volts_Node2,
                                   channels=self.coil_channels_Node2)
        delay(1 * ms)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)

        self.ttl_repump_switch_Node1.off()  ### turn on MOT RP
        self.ttl_repump_switch_Node2.off()
        delay(5 * us)
        self.dds_cooling_DP_Node1.sw.on()  ### turn on cooling
        self.dds_cooling_DP_Node2.sw.on()

        self.dds_AOM_A1_Node1.sw.on()
        self.dds_AOM_A1_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A2_Node1.sw.on()
        self.dds_AOM_A2_Node2.sw.on()
        self.dds_AOM_A3_Node1.sw.on()
        self.dds_AOM_A3_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A4_Node1.sw.on()
        self.dds_AOM_A4_Node2.sw.on()
        self.dds_AOM_A5_Node1.sw.on()
        self.dds_AOM_A5_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A6_Node1.sw.on()
        self.dds_AOM_A6_Node2.sw.on()
        delay(0.1 * ms)

        ### turn on the FORTs at their loading setpoints
        self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                                amplitude=self.stabilizer_FORT_Node1.amplitude)
        self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                                amplitude=self.stabilizer_FORT_Node2.amplitude)
        self.dds_FORT_Node1.sw.on()
        self.dds_FORT_Node2.sw.on()
        delay(5 * us)

        ### UV trigger is Node1 only; there is no Node2 UV pulse
        self.zotino0_Node1.set_dac([3.5], self.UV_trig_channel_Node1)
        delay(1 * ms)

        t_before_atom = now_mu()
        t_after_atom = now_mu()
        max_tries = self.max_atom_check_tries_two_node
        max_rounds = self.max_loading_rounds
        atom_check_time = self.t_atom_check_time
        AllSPCMs_atom_check = 0
        AllSPCMs_atom_check_not_loaded = 0
        rounds = 0

        while not atom_loaded and rounds < max_rounds:
            rounds += 1
            ### try_n is reset EVERY round. In the legacy version it was set
            ### once outside the loop and reset only inside the laser-feedback
            ### branch, so with feedback off the inner loop stopped checking
            ### after max_tries and the outer loop spun doing nothing.
            try_n = 0

            while not atom_loaded and try_n < max_tries:
                delay(100 * us)
                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

                AllSPCMs_atom_check = (
                    self.ttl_SPCM0_counter.fetch_count()
                    + self.ttl_SPCM1_counter.fetch_count()
                    + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                    + self.ttl_SPCM1_OtherNode_counter.fetch_count())

                try_n += 1
                if try_n == 1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

                if AllSPCMs_atom_check/atom_check_time > self.two_atom_threshold_for_loading:
                    atom_loaded = True
                    t_after_atom = now_mu()

            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
            else:
                #### how long has passed since the previous atom loading
                self.set_dataset(
                    "time_without_atom",
                    self.core.mu_to_seconds(now_mu() - t_before_atom),
                    broadcast=True)

            ### the dataset writes above are host RPCs: they advance wall
            ### clock while the timeline cursor stands still, so without this
            ### the next RTIO event is eventually submitted in the past.
            self.core.break_realtime()

            if not atom_loaded and self.enable_laser_feedback:
                ### reset cooling DP to MOT settings, run feedback, carry on
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                              amplitude=self.ampl_cooling_DP_MOT_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                              amplitude=self.ampl_cooling_DP_MOT_Node2)
                run_feedback_and_record_FORT_MM_power(self, record_power=False)
                self.n_feedback_per_iteration += 1
                self.dds_FORT_Node1.sw.on()
                self.dds_FORT_Node2.sw.on()
                delay(5 * us)

        if not atom_loaded:
            self.print_async(
                "two-node loading gave up after rounds =", rounds,
                "-- skipping this measurement. Check both MOTs and "
                "two_atom_threshold_for_loading.")

        ### UV off, MOTs away
        self.zotino0_Node1.set_dac([0.0], self.UV_trig_channel_Node1)
        delay(1 * ms)
        self.ttl_repump_switch_Node1.on()  ### turn off MOT RP
        self.ttl_repump_switch_Node2.on()
        self.dds_cooling_DP_Node1.sw.off()  ### turn off cooling
        self.dds_cooling_DP_Node2.sw.off()
        delay(5 * us)
        delay(self.t_MOT_dissipation)

        ### set the coils to PGC settings; effectively turns the coils off
        self.zotino0_Node1.set_dac(
            [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1,
             self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
            channels=self.coil_channels_Node1)
        self.zotino0_Node2.set_dac(
            [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2,
             self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
            channels=self.coil_channels_Node2)
        delay(1 * ms)

        ### Lower both FORTs to their science set points BEFORE PGC, as the
        ### single-node loaders do (load_MOT_and_FORT_until_atom_recycle).
        ### Until 2026-10-27 this loader ran PGC at the loading depth (5.8x
        ### science on Node1, 2.9x on Node2) and only first_shot stepped the
        ### FORT down. Only a fresh load needs it: a reused atom is already at
        ### science from the previous second shot. Feedback-corrected science
        ### amplitude (amplitudes[1]), never p_FORT_*.
        self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                                amplitude=self.stabilizer_FORT_Node1.amplitudes[1])
        self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                                amplitude=self.stabilizer_FORT_Node2.amplitudes[1])
        delay(5 * us)

        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
        self.append_to_dataset("atom_loading_wall_clock", now_mu())
        if atom_loaded:
            self.n_atom_loaded_per_iteration += 1
        delay(1 * ms)
        self.core.break_realtime()

    ###########  PGC on the trapped atoms  #############
    ### do_PGC_after_loading is per node, not shared: each node's PGC window is
    ### its own stage, and t_PGC_after_loading already differs between them
    ### (0.6 vs 1.0 ms). A node that is not doing PGC simply has no window.
    if self.do_PGC_after_loading_Node1 or self.do_PGC_after_loading_Node2:
        ### THE OTHER STAGE THAT CANNOT BE A SINGLE LINE: t_PGC_after_loading
        ### is 0.6 ms on Node1 and 1.0 ms on Node2, so each node's PGC window
        ### is placed from a common t0 and the cursor resynced past the longer.
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_PGC_Node1,
                                      amplitude=self.ampl_cooling_DP_PGC_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_PGC_Node2,
                                      amplitude=self.ampl_cooling_DP_PGC_Node2)

        self.dds_AOM_A1_Node1.sw.on()
        self.dds_AOM_A1_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A2_Node1.sw.on()
        self.dds_AOM_A2_Node2.sw.on()
        self.dds_AOM_A3_Node1.sw.on()
        self.dds_AOM_A3_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A4_Node1.sw.on()
        self.dds_AOM_A4_Node2.sw.on()
        delay(0.1 * ms)
        ### on-chip beams: each node's own pair, on its own flag. The else
        ### branches switch them OFF, as the single-node loaders do: a fresh
        ### load leaves A5/A6 on from the MOT, so without them PGC ran with
        ### six beams after a load and with four after a reused atom.
        if (self.do_PGC_after_loading_Node1
                and not self.PGC_and_RO_with_on_chip_beams_Node1):
            self.dds_AOM_A5_Node1.sw.on()
            self.dds_AOM_A6_Node1.sw.on()
        else:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if (self.do_PGC_after_loading_Node2
                and not self.PGC_and_RO_with_on_chip_beams_Node2):
            self.dds_AOM_A5_Node2.sw.on()
            self.dds_AOM_A6_Node2.sw.on()
        else:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### `with parallel` does BOTH jobs the at_mu bookkeeping used to do:
        ### every statement in the block starts at the block's entry time, and
        ### the cursor afterwards is the MAXIMUM of the branches' end times. So
        ### the common t0 and the resync-past-the-longer are both automatic and
        ### t_pgc_longest is gone -- along with the bug class where that
        ### arithmetic drifts out of step with the block's contents.
        ###
        ### Note it is a timeline construct, not concurrency: the CPU still
        ### submits both branches' events one after another, and both branches'
        ### FIRST events land on the same timestamp. Two events here, so well
        ### inside the four-per-timestamp budget.
        with parallel:
            if self.do_PGC_after_loading_Node1:
                self.ttl_repump_switch_Node1.off()  ### turn on MOT RP
                self.dds_cooling_DP_Node1.sw.on()
                delay(self.t_PGC_after_loading_Node1)
                self.dds_cooling_DP_Node1.sw.off()
                self.ttl_repump_switch_Node1.on()

            if self.do_PGC_after_loading_Node2:
                self.ttl_repump_switch_Node2.off()
                self.dds_cooling_DP_Node2.sw.on()
                delay(self.t_PGC_after_loading_Node2)
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node2.on()

        delay(10 * us)


@kernel
def load_until_atom_in_both_nodes_alternating_shot_recycle(self):
    """
    Two-node combined loading, with a PER-NODE atom check.

    ###################################################################
    ### NOT WORKING -- DO NOT USE. NEEDS MORE MODIFICATION.         ###
    ###################################################################
    As of 2026-10-08 this loader does not load atoms. Use
    load_until_atom_in_both_nodes_recycle (the joint check) instead;
    that one works and is unchanged.

    What is known so far, from RID 38718 (this loader) against RID 38710
    (the joint loader, working):

    * The atom is never loaded -- it is NOT lost after loading. The
      readout saw 0 atoms in 100 shots on Node2 and 1 on Node1, while
      the loader reported 100/100 loaded. So the check passes on
      background and the sequence proceeds with empty traps.
    * Part of it is threshold calibration. A window with one node dark
      still collects the FULL common background (~39900 c/s of FORT
      scatter plus dark counts, not gated by the cooling DP this grid
      switches) and only HALF the MOT fluorescence (~16300 c/s total),
      so the per-node no-atom floor is ~48050 c/s -- which is also what
      you get by halving the joint 96100. Halving therefore puts the
      threshold exactly on the floor. See the derivation beside
      alternating_shot_threshold_for_loading_Node1 in
      ExperimentVariables_master_satellite_Node1.py.
    * Raising the thresholds was NOT sufficient: it still does not load.
      So there is at least one further fault beyond calibration.
    * Unverified suspicion, and the place to start next: the MOT beams
      (dds_AOM_A1..A6 per node), the FORTs and the coils may not be
      left in the right state by this loader's window grid. The grid
      toggles each node's cooling DP and repump every window, which the
      joint loader never does, and nothing here re-asserts the MOT AOMs
      or the coil DACs afterwards.
    * Separately, and true of BOTH two-node loaders: PGC runs at the
      LOADING FORT depth. All four single-node loaders drop the FORT to
      stabilizer_FORT.amplitudes[1] before PGC. Not the cause of the 0%
      above, but a real porting gap.

    Note for whoever picks this up: nothing calls this function any more, so
    it is NOT on a compiled path and the ARTIQ compiler no longer type-checks
    it. Re-point Two_nodes_alternating_shot_experiment at it before trusting
    that it still compiles, and put "Two_nodes_alternating_shot_experiment"
    back into TWO_NODE_ALTERNATING_EXPERIMENTS in applets_master_satellite.py
    so the per-node atom-check histograms come up again.

    Below is the original design intent, kept for whoever picks this up.
    ###################################################################

    Identical to load_until_atom_in_both_nodes_recycle except for the check.
    That one opens ONE gate of all four SPCMs and compares the sum against the
    joint two_atom_threshold_for_loading -- and because every detector sees
    both traps through the beamsplitter fan-out, that sum structurally cannot
    tell "one atom in each trap" from "one bright atom plus background".

    Here the check alternates instead: each window darkens the OTHER node, so
    the four shared counters see only the active node's trap, and each node
    gets its own number compared against its own threshold. Both must pass.

    UNDER MOT LIGHT, not readout light. The loader is already in its MOT state
    when the check runs and stays there; only which node's cooling DP + repump
    is open alternates. So the thresholds are the _for_loading pair (brighter),
    not the readout pair.

    COST, measured against RID 38710 (joint loader, median load 0.85 s ~ 84
    tries): a try goes from 10.1 ms to 2*n*(window + 3*pad) = 26 ms at the
    defaults, so expect the median to land near 2 s. On top of that each node's
    MOT light is off for half the grid, so loading runs at ~50% duty WHILE
    checking -- trapped atoms are not lost, since the FORT holds them
    throughout, but new loading pauses. Expect the upper end of 2-3x.

    If that is too slow, the cheapest lever is a joint pre-check before this
    one: 51000 + 45000 = 96000 > 89000, so a per-node pass ALWAYS implies a
    joint pass and the old 10 ms gate is a filter that cannot reject a real
    load.
    """

    ### Validate the window geometry BEFORE touching hardware, so a bad knob
    ### cannot leave the MOT on. All three are scannable from the dashboard
    ### and every event in the grid below is placed absolutely with at_mu, so
    ### a pad too small to cover the Node2 offset turns an at_mu into a
    ### BACKWARDS jump and underflows mid-check rather than merely running a
    ### short pad.
    if self.t_alternating_RO_pad <= 0.0:
        raise ValueError(
            "t_alternating_RO_pad must be > 0: it is the guard band that "
            "keeps one node's MOT light out of the other node's counted "
            "window, and the check places every event absolutely from it.")
    if self.t_alternating_RO_window <= 0.0:
        raise ValueError("t_alternating_RO_window must be > 0.")
    if (self.t_Node2_rtio_offset_mu
            >= self.core.seconds_to_mu(self.t_alternating_RO_pad)
            or -self.t_Node2_rtio_offset_mu
            >= self.core.seconds_to_mu(self.t_alternating_RO_pad)):
        raise ValueError(
            "|t_Node2_rtio_offset_mu| must be smaller than "
            "t_alternating_RO_pad, or the Node2 shift eats the guard band "
            "separating the two nodes' light.")

    ### First check if there are already atoms based on RO2
    delay(100 * us)
    atom_loaded = False
    if self.measurement > 0:
        if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.two_atom_threshold:
            atom_loaded = True

    if not atom_loaded:
        ### Set the coils to MOT loading setting: MOT_coil_volts_NodeX is
        ### <coil>_NodeX, or <coil>_for_two_nodes_NodeX when the global
        ### override_coils_with_two_nodes_setting is on (Base).
        self.zotino0_Node1.set_dac(self.MOT_coil_volts_Node1,
                                   channels=self.coil_channels_Node1)
        self.zotino0_Node2.set_dac(self.MOT_coil_volts_Node2,
                                   channels=self.coil_channels_Node2)
        delay(1 * ms)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)

        self.ttl_repump_switch_Node1.off()  ### turn on MOT RP
        self.ttl_repump_switch_Node2.off()
        delay(5 * us)
        self.dds_cooling_DP_Node1.sw.on()  ### turn on cooling
        self.dds_cooling_DP_Node2.sw.on()

        self.dds_AOM_A1_Node1.sw.on()
        self.dds_AOM_A1_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A2_Node1.sw.on()
        self.dds_AOM_A2_Node2.sw.on()
        self.dds_AOM_A3_Node1.sw.on()
        self.dds_AOM_A3_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A4_Node1.sw.on()
        self.dds_AOM_A4_Node2.sw.on()
        self.dds_AOM_A5_Node1.sw.on()
        self.dds_AOM_A5_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A6_Node1.sw.on()
        self.dds_AOM_A6_Node2.sw.on()
        delay(0.1 * ms)

        ### turn on the FORTs at their loading setpoints
        self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                                amplitude=self.stabilizer_FORT_Node1.amplitude)
        self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                                amplitude=self.stabilizer_FORT_Node2.amplitude)
        self.dds_FORT_Node1.sw.on()
        self.dds_FORT_Node2.sw.on()
        delay(5 * us)

        ### UV trigger is Node1 only; there is no Node2 UV pulse
        self.zotino0_Node1.set_dac([3.5], self.UV_trig_channel_Node1)
        delay(1 * ms)

        t_before_atom = now_mu()
        t_after_atom = now_mu()
        max_tries = self.max_atom_check_tries_two_node
        max_rounds = self.max_loading_rounds

        ### The same window geometry the readout uses, so the two stages stay
        ### comparable and there is one set of knobs to tune.
        n_windows = self.n_alternating_RO_windows_per_node
        pad_mu = self.core.seconds_to_mu(self.t_alternating_RO_pad)
        window_mu = self.core.seconds_to_mu(self.t_alternating_RO_window)
        node2_offset_mu = self.t_Node2_rtio_offset_mu
        period_mu = window_mu + 3 * pad_mu

        ### Per-node counting time. NOT t_atom_check_time -- that is the joint
        ### gate's duration and does not apply here.
        exposure = n_windows * self.t_alternating_RO_window

        AllSPCMs_atom_check = 0
        AllSPCMs_atom_check_not_loaded = 0
        AllSPCMs_atom_check_Node1 = 0
        AllSPCMs_atom_check_Node2 = 0
        AllSPCMs_atom_check_not_loaded_Node1 = 0
        AllSPCMs_atom_check_not_loaded_Node2 = 0
        rounds = 0

        while not atom_loaded and rounds < max_rounds:
            rounds += 1
            ### try_n is reset EVERY round. In the legacy version it was set
            ### once outside the loop and reset only inside the laser-feedback
            ### branch, so with feedback off the inner loop stopped checking
            ### after max_tries and the outer loop spun doing nothing.
            try_n = 0

            while not atom_loaded and try_n < max_tries:
                ### ALTERNATING ATOM CHECK, under MOT light.
                ###
                ### Both nodes' MOT light is ON when we arrive here. Each
                ### window darkens the OTHER node so the four shared,
                ### master-local counters see only the active node's trap,
                ### then puts it back. Everything is placed absolutely from
                ### one t_grid, exactly as two_node_alternating_shot does.
                self.core.break_realtime()
                t_grid = now_mu()

                for i in range(2 * n_windows):
                    t_window = t_grid + i * period_mu
                    node1_window = (i % 2) == 0

                    ### dark the OTHER node for this window
                    if node1_window:
                        at_mu(t_window - node2_offset_mu)
                        self.ttl_repump_switch_Node2.on()
                        self.dds_cooling_DP_Node2.sw.off()
                    else:
                        at_mu(t_window)
                        self.ttl_repump_switch_Node1.on()
                        self.dds_cooling_DP_Node1.sw.off()

                    ### the counters are master-local, so never offset
                    at_mu(t_window + pad_mu)
                    with parallel:
                        self.ttl_SPCM0_counter.gate_rising_mu(window_mu)
                        self.ttl_SPCM1_counter.gate_rising_mu(window_mu)
                        self.ttl_SPCM0_OtherNode_counter.gate_rising_mu(window_mu)
                        self.ttl_SPCM1_OtherNode_counter.gate_rising_mu(window_mu)

                    ### TRAILING PAD, and it is not cosmetic. gate_rising_mu
                    ### emits a CLOSE event as well as an open one, so all
                    ### four counters close at t_window + pad + window.
                    ### Restoring the light at that same instant would put SIX
                    ### events on one timestamp -- past the four-event rule,
                    ### and two short of the eight SED FIFOs beyond which
                    ### events are silently DISCARDED.
                    if node1_window:
                        at_mu(t_window + 2 * pad_mu + window_mu - node2_offset_mu)
                        self.ttl_repump_switch_Node2.off()
                        self.dds_cooling_DP_Node2.sw.on()
                    else:
                        at_mu(t_window + 2 * pad_mu + window_mu)
                        self.ttl_repump_switch_Node1.off()
                        self.dds_cooling_DP_Node1.sw.on()

                at_mu(t_grid + 2 * n_windows * period_mu)
                delay(0.1 * ms)

                ### Deferred fetches, in emission order. The parity of the
                ### FETCH index reproduces the parity of the gate, which is
                ### what attributes the counts to a node. 2*n totals per
                ### counter against the 64-deep input FIFO, so this is safe to
                ### n = 32; past that the failure is a loud RTIOOverflow.
                AllSPCMs_atom_check_Node1 = 0
                AllSPCMs_atom_check_Node2 = 0
                for i in range(2 * n_windows):
                    window_count = (
                        self.ttl_SPCM0_counter.fetch_count()
                        + self.ttl_SPCM1_counter.fetch_count()
                        + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                        + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                    if (i % 2) == 0:
                        AllSPCMs_atom_check_Node1 += window_count
                    else:
                        AllSPCMs_atom_check_Node2 += window_count

                ### kept so the joint histogram stays comparable with every
                ### run taken before this function existed
                AllSPCMs_atom_check = (AllSPCMs_atom_check_Node1
                                       + AllSPCMs_atom_check_Node2)

                try_n += 1
                if try_n == 1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check
                    AllSPCMs_atom_check_not_loaded_Node1 = AllSPCMs_atom_check_Node1
                    AllSPCMs_atom_check_not_loaded_Node2 = AllSPCMs_atom_check_Node2

                ### BOTH nodes, each against its own threshold. This is the
                ### whole point: the joint sum could be satisfied by one
                ### bright trap, this cannot.
                ###
                ### The thresholds are NOT the joint one halved, and getting
                ### that wrong is silent -- it makes the loader report 100%
                ### loading with 0% retention rather than raising. A window
                ### with one node dark still collects the FULL common
                ### background (FORT scatter + dark counts, ~39900 c/s, not
                ### gated by the cooling DP this grid switches) and only HALF
                ### the MOT fluorescence (~16300 c/s total), so the per-node
                ### no-atom floor is ~48050 c/s while half the joint value is
                ### ~48050 too -- i.e. halving puts the threshold exactly on
                ### the floor. An atom adds ~25100 c/s; the valley is ~60600.
                ### Full derivation beside the Variable in
                ### ExperimentVariables_master_satellite_Node1.py.
                ###
                ### For the same reason two_atom_threshold_for_loading (89000)
                ### must NOT be reused on AllSPCMs_atom_check below: the sum of
                ### two single-lit windows double-counts the background, and
                ### 91% of RID 38718's sums cleared 89000 with no atom present.
                if (AllSPCMs_atom_check_Node1/exposure
                        > self.alternating_shot_threshold_for_loading_Node1
                        and AllSPCMs_atom_check_Node2/exposure
                        > self.alternating_shot_threshold_for_loading_Node2):
                    atom_loaded = True
                    t_after_atom = now_mu()

            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True)
                ### Two values per loaded round, as the joint loader does:
                ### the count that crossed, and the first try's count that did
                ### not. That pairing is what makes the histogram bimodal and
                ### lets the threshold be read off the valley.
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
                self.append_to_dataset("AllSPCMs_alternating_RO_atom_check_in_loading_Node1", AllSPCMs_atom_check_Node1)
                self.append_to_dataset("AllSPCMs_alternating_RO_atom_check_in_loading_Node1", AllSPCMs_atom_check_not_loaded_Node1)
                self.append_to_dataset("AllSPCMs_alternating_RO_atom_check_in_loading_Node2", AllSPCMs_atom_check_Node2)
                self.append_to_dataset("AllSPCMs_alternating_RO_atom_check_in_loading_Node2", AllSPCMs_atom_check_not_loaded_Node2)
            else:
                #### how long has passed since the previous atom loading
                self.set_dataset(
                    "time_without_atom",
                    self.core.mu_to_seconds(now_mu() - t_before_atom),
                    broadcast=True)

            ### the dataset writes above are host RPCs: they advance wall
            ### clock while the timeline cursor stands still, so without this
            ### the next RTIO event is eventually submitted in the past.
            self.core.break_realtime()

            if not atom_loaded and self.enable_laser_feedback:
                ### reset cooling DP to MOT settings, run feedback, carry on
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                              amplitude=self.ampl_cooling_DP_MOT_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                              amplitude=self.ampl_cooling_DP_MOT_Node2)
                run_feedback_and_record_FORT_MM_power(self, record_power=False)
                self.n_feedback_per_iteration += 1
                self.dds_FORT_Node1.sw.on()
                self.dds_FORT_Node2.sw.on()
                delay(5 * us)

        if not atom_loaded:
            self.print_async(
                "two-node loading gave up after rounds =", rounds,
                "-- skipping this measurement. Check both MOTs and "
                "alternating_shot_threshold_for_loading_Node1/_Node2 against "
                "the per-node atom-check histograms.")

        ### UV off, MOTs away
        self.zotino0_Node1.set_dac([0.0], self.UV_trig_channel_Node1)
        delay(1 * ms)
        self.ttl_repump_switch_Node1.on()  ### turn off MOT RP
        self.ttl_repump_switch_Node2.on()
        self.dds_cooling_DP_Node1.sw.off()  ### turn off cooling
        self.dds_cooling_DP_Node2.sw.off()
        delay(5 * us)
        delay(self.t_MOT_dissipation)

        ### set the coils to PGC settings; effectively turns the coils off
        self.zotino0_Node1.set_dac(
            [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1,
             self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
            channels=self.coil_channels_Node1)
        self.zotino0_Node2.set_dac(
            [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2,
             self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
            channels=self.coil_channels_Node2)
        delay(1 * ms)

        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
        self.append_to_dataset("atom_loading_wall_clock", now_mu())
        if atom_loaded:
            self.n_atom_loaded_per_iteration += 1
        delay(1 * ms)
        self.core.break_realtime()

    ###########  PGC on the trapped atoms  #############
    ### do_PGC_after_loading is per node, not shared: each node's PGC window is
    ### its own stage, and t_PGC_after_loading already differs between them
    ### (0.6 vs 1.0 ms). A node that is not doing PGC simply has no window.
    if self.do_PGC_after_loading_Node1 or self.do_PGC_after_loading_Node2:
        ### THE OTHER STAGE THAT CANNOT BE A SINGLE LINE: t_PGC_after_loading
        ### is 0.6 ms on Node1 and 1.0 ms on Node2, so each node's PGC window
        ### is placed from a common t0 and the cursor resynced past the longer.
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_PGC_Node1,
                                      amplitude=self.ampl_cooling_DP_PGC_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_PGC_Node2,
                                      amplitude=self.ampl_cooling_DP_PGC_Node2)

        self.dds_AOM_A1_Node1.sw.on()
        self.dds_AOM_A1_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A2_Node1.sw.on()
        self.dds_AOM_A2_Node2.sw.on()
        self.dds_AOM_A3_Node1.sw.on()
        self.dds_AOM_A3_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A4_Node1.sw.on()
        self.dds_AOM_A4_Node2.sw.on()
        delay(0.1 * ms)
        ### on-chip beams: each node's own pair, on its own flag. The else
        ### branches switch them OFF, as the single-node loaders do: a fresh
        ### load leaves A5/A6 on from the MOT, so without them PGC ran with
        ### six beams after a load and with four after a reused atom.
        if (self.do_PGC_after_loading_Node1
                and not self.PGC_and_RO_with_on_chip_beams_Node1):
            self.dds_AOM_A5_Node1.sw.on()
            self.dds_AOM_A6_Node1.sw.on()
        else:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if (self.do_PGC_after_loading_Node2
                and not self.PGC_and_RO_with_on_chip_beams_Node2):
            self.dds_AOM_A5_Node2.sw.on()
            self.dds_AOM_A6_Node2.sw.on()
        else:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### `with parallel` does BOTH jobs the at_mu bookkeeping used to do:
        ### every statement in the block starts at the block's entry time, and
        ### the cursor afterwards is the MAXIMUM of the branches' end times. So
        ### the common t0 and the resync-past-the-longer are both automatic and
        ### t_pgc_longest is gone -- along with the bug class where that
        ### arithmetic drifts out of step with the block's contents.
        ###
        ### Note it is a timeline construct, not concurrency: the CPU still
        ### submits both branches' events one after another, and both branches'
        ### FIRST events land on the same timestamp. Two events here, so well
        ### inside the four-per-timestamp budget.
        with parallel:
            if self.do_PGC_after_loading_Node1:
                self.ttl_repump_switch_Node1.off()  ### turn on MOT RP
                self.dds_cooling_DP_Node1.sw.on()
                delay(self.t_PGC_after_loading_Node1)
                self.dds_cooling_DP_Node1.sw.off()
                self.ttl_repump_switch_Node1.on()

            if self.do_PGC_after_loading_Node2:
                self.ttl_repump_switch_Node2.off()
                self.dds_cooling_DP_Node2.sw.on()
                delay(self.t_PGC_after_loading_Node2)
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node2.on()

        delay(10 * us)


@kernel
def two_node_alternating_shot(self):
    """
    Alternating two-node readout: even windows Node1, odd windows Node2.

    Still needed, and unchanged in purpose by the gateware: the beamsplitter
    fan-out puts both nodes' fluorescence on all four SPCMs, so separating
    them in time is the only way to attribute a photon to a trap. All four
    counters gate in every window.

    One kernel owns the window parity now. In the legacy version both cores
    ran this whole loop and each only gated its own light, so both nodes
    accumulated into both _alice and _bob and the attribution depended on two
    independent cores agreeing on parity.

    Windows are placed absolutely from one t0, and every fetch_count happens
    after the loop. The legacy version blocked on four fetch_count calls per
    window, which drops the loop to ~zero slack from window 2 onward with
    Node2 DDS writes still inside it.

    LIMIT ON n_alternating_RO_windows_per_node: deferring the fetches means
    every window's count sits in the RTIO input FIFO until the loop ends, and
    each counter queues one total per window -- so 2 * n totals per counter,
    all four counters in parallel. At the default n = 10 that is 20 per
    counter, comfortably inside the 64-deep Kasli input FIFO. Past n = 32 it
    overflows. The failure is loud (RTIOOverflow, not a wrong number), and the
    fix is to fetch in chunks rather than to re-block per window.
    """
    self.zotino0_Node1.set_dac(
        [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1,
         self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
        channels=self.coil_channels_Node1)
    self.zotino0_Node2.set_dac(
        [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2,
         self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
        channels=self.coil_channels_Node2)
    delay(1 * ms)

    self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                            amplitude=self.stabilizer_FORT_Node1.amplitudes[1])
    self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                            amplitude=self.stabilizer_FORT_Node2.amplitudes[1])
    self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1,
                                  amplitude=self.ampl_cooling_DP_RO_Node1)
    self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2,
                                  amplitude=self.ampl_cooling_DP_RO_Node2)
    delay(5 * us)

    self.dds_AOM_A1_Node1.sw.on()
    self.dds_AOM_A1_Node2.sw.on()
    self.dds_AOM_A2_Node1.sw.on()
    self.dds_AOM_A2_Node2.sw.on()
    delay(5 * us)
    self.dds_AOM_A3_Node1.sw.on()
    self.dds_AOM_A3_Node2.sw.on()
    self.dds_AOM_A4_Node1.sw.on()
    self.dds_AOM_A4_Node2.sw.on()
    delay(5 * us)
    ### per node, for the same reason as in first_shot
    if not self.PGC_and_RO_with_on_chip_beams_Node1:
        self.dds_AOM_A5_Node1.sw.on()
        self.dds_AOM_A6_Node1.sw.on()
    else:
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        delay(5 * us)
    if not self.PGC_and_RO_with_on_chip_beams_Node2:
        self.dds_AOM_A5_Node2.sw.on()
        self.dds_AOM_A6_Node2.sw.on()
    else:
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)
    delay(0.1 * ms)

    ### start dark
    self.ttl_repump_switch_Node1.on()
    self.ttl_repump_switch_Node2.on()
    self.dds_cooling_DP_Node1.sw.off()
    self.dds_cooling_DP_Node2.sw.off()
    delay(5 * us)

    ### The pads are the only headroom this loop has, and every knob that
    ### eats them is scannable from the dashboard. Every event below is placed
    ### ABSOLUTELY with at_mu, so a pad too small to cover the Node2 offset
    ### turns an at_mu into a BACKWARDS jump and the kernel underflows
    ### mid-loop rather than merely running a short pad; a pad of 0 collapses
    ### the window structure outright. Fail here, naming the knob.
    if self.t_alternating_RO_pad <= 0.0:
        raise ValueError(
            "t_alternating_RO_pad must be > 0: it is the guard band that "
            "keeps one node's readout light out of the other node's counted "
            "window, and the loop places every event absolutely from it."
        )
    if self.t_alternating_RO_window <= 0.0:
        raise ValueError("t_alternating_RO_window must be > 0.")

    n_windows = self.n_alternating_RO_windows_per_node
    pad_mu = self.core.seconds_to_mu(self.t_alternating_RO_pad)
    window_mu = self.core.seconds_to_mu(self.t_alternating_RO_window)
    node2_offset_mu = self.t_Node2_rtio_offset_mu
    period_mu = window_mu + 3 * pad_mu

    ### One pad now sits BEFORE the gate and one AFTER it, leaving the third
    ### as the dark band between nodes. Node2's events shift by the RTIO
    ### offset, eating that band from one side, so the offset must stay
    ### smaller than a pad or Node2's light can still be on when Node1's
    ### window opens.
    if node2_offset_mu >= pad_mu or -node2_offset_mu >= pad_mu:
        raise ValueError(
            "|t_Node2_rtio_offset_mu| must be smaller than "
            "t_alternating_RO_pad, or the Node2 shift eats the guard band "
            "separating the two nodes' readout light."
        )

    self.core.break_realtime()
    t0 = now_mu()

    for i in range(2 * n_windows):
        t_window = t0 + i * period_mu
        alice_window = (i % 2) == 0

        ### only the active node turns on readout light
        if alice_window:
            at_mu(t_window)
            self.ttl_repump_switch_Node1.off()
            self.dds_cooling_DP_Node1.sw.on()
        else:
            at_mu(t_window - node2_offset_mu)
            self.ttl_repump_switch_Node2.off()
            self.dds_cooling_DP_Node2.sw.on()

        ### the counters are master-local, so never offset
        at_mu(t_window + pad_mu)
        with parallel:
            self.ttl_SPCM0_counter.gate_rising_mu(window_mu)
            self.ttl_SPCM1_counter.gate_rising_mu(window_mu)
            self.ttl_SPCM0_OtherNode_counter.gate_rising_mu(window_mu)
            self.ttl_SPCM1_OtherNode_counter.gate_rising_mu(window_mu)

        ### TRAILING PAD, and it is not cosmetic. gate_rising_mu emits a
        ### CLOSE event as well as an open one, so all four counters close at
        ### t_window + pad + window. Switching the light off at that same
        ### instant put SIX events on one timestamp -- past the four-event
        ### rule, and only two short of the eight SED FIFOs beyond which
        ### events are silently DISCARDED. One pad later splits that into
        ### four and two, leaves the 3-pad period untouched, and guarantees
        ### the whole counted window is lit instead of racing the light-off.
        if alice_window:
            at_mu(t_window + 2 * pad_mu + window_mu)
            self.dds_cooling_DP_Node1.sw.off()
            self.ttl_repump_switch_Node1.on()
        else:
            at_mu(t_window + 2 * pad_mu + window_mu - node2_offset_mu)
            self.dds_cooling_DP_Node2.sw.off()
            self.ttl_repump_switch_Node2.on()

    at_mu(t0 + 2 * n_windows * period_mu)
    delay(1 * ms)

    ### deferred fetches, in emission order
    self.AllSPCMs_alternating_RO_Node1 = 0
    self.AllSPCMs_alternating_RO_Node2 = 0
    for i in range(2 * n_windows):
        window_count = (self.ttl_SPCM0_counter.fetch_count()
                        + self.ttl_SPCM1_counter.fetch_count()
                        + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                        + self.ttl_SPCM1_OtherNode_counter.fetch_count())
        if (i % 2) == 0:
            self.AllSPCMs_alternating_RO_Node1 += window_count
        else:
            self.AllSPCMs_alternating_RO_Node2 += window_count
    self.core.break_realtime()


@kernel
def two_node_alternating_windows(self):
    """Readout optics plus one alternating window grid. Returns (Node1, Node2).

    The shared primitive behind alternating_first_shot and
    alternating_second_shot. Factored rather than copied for two reasons, and
    the second one is the important one:

      * This grid has already needed two safety fixes -- the trailing pad for
        gate_rising_mu's CLOSE event, and the |offset| < pad validation -- and
        there are already two inline copies of it in this file. Copies three
        and four would diverge from those fixes silently.
      * RETENTION IS A RATIO, so the two shots must see IDENTICAL optics or the
        ratio means nothing. That is not hypothetical here: first_shot once
        lacked the A5/A6 else-branches that second_shot had, so the first
        readout ran on six beams and the second on four (see the long comment
        in first_shot). One function for both shots makes that class of
        asymmetry impossible rather than merely fixed.

    Deliberately does NOT write any dataset or attribute. The caller names what
    it measured, which is what lets one grid serve both shots.

    LIMIT ON n_alternating_RO_windows_per_node, unchanged from
    two_node_alternating_shot: the fetches are deferred, so each counter queues
    2 * n totals. At the default n = 10 that is 20 per counter against the
    64-deep Kasli input FIFO; past n = 32 it overflows. The failure is loud
    (RTIOOverflow, not a wrong number).
    """
    self.zotino0_Node1.set_dac(
        [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1,
         self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
        channels=self.coil_channels_Node1)
    self.zotino0_Node2.set_dac(
        [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2,
         self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
        channels=self.coil_channels_Node2)
    delay(1 * ms)

    self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                            amplitude=self.stabilizer_FORT_Node1.amplitudes[1])
    self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                            amplitude=self.stabilizer_FORT_Node2.amplitudes[1])
    self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1,
                                  amplitude=self.ampl_cooling_DP_RO_Node1)
    self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2,
                                  amplitude=self.ampl_cooling_DP_RO_Node2)
    delay(5 * us)

    self.dds_AOM_A1_Node1.sw.on()
    self.dds_AOM_A1_Node2.sw.on()
    self.dds_AOM_A2_Node1.sw.on()
    self.dds_AOM_A2_Node2.sw.on()
    delay(5 * us)
    self.dds_AOM_A3_Node1.sw.on()
    self.dds_AOM_A3_Node2.sw.on()
    self.dds_AOM_A4_Node1.sw.on()
    self.dds_AOM_A4_Node2.sw.on()
    delay(5 * us)
    ### per node, for the same reason as in first_shot
    if not self.PGC_and_RO_with_on_chip_beams_Node1:
        self.dds_AOM_A5_Node1.sw.on()
        self.dds_AOM_A6_Node1.sw.on()
    else:
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        delay(5 * us)
    if not self.PGC_and_RO_with_on_chip_beams_Node2:
        self.dds_AOM_A5_Node2.sw.on()
        self.dds_AOM_A6_Node2.sw.on()
    else:
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)
    delay(0.1 * ms)

    ### start dark
    self.ttl_repump_switch_Node1.on()
    self.ttl_repump_switch_Node2.on()
    self.dds_cooling_DP_Node1.sw.off()
    self.dds_cooling_DP_Node2.sw.off()
    delay(5 * us)

    ### Every event below is placed ABSOLUTELY with at_mu, so a pad too small
    ### to cover the Node2 offset turns an at_mu into a BACKWARDS jump and the
    ### kernel underflows mid-loop; a pad of 0 collapses the window structure
    ### outright. Both knobs are scannable from the dashboard, so fail here,
    ### naming the knob.
    if self.t_alternating_RO_pad <= 0.0:
        raise ValueError(
            "t_alternating_RO_pad must be > 0: it is the guard band that "
            "keeps one node's readout light out of the other node's counted "
            "window, and the loop places every event absolutely from it."
        )
    if self.t_alternating_RO_window <= 0.0:
        raise ValueError("t_alternating_RO_window must be > 0.")

    n_windows = self.n_alternating_RO_windows_per_node
    pad_mu = self.core.seconds_to_mu(self.t_alternating_RO_pad)
    window_mu = self.core.seconds_to_mu(self.t_alternating_RO_window)
    node2_offset_mu = self.t_Node2_rtio_offset_mu
    period_mu = window_mu + 3 * pad_mu

    if node2_offset_mu >= pad_mu or -node2_offset_mu >= pad_mu:
        raise ValueError(
            "|t_Node2_rtio_offset_mu| must be smaller than "
            "t_alternating_RO_pad, or the Node2 shift eats the guard band "
            "separating the two nodes' readout light."
        )

    self.core.break_realtime()
    t0 = now_mu()

    for i in range(2 * n_windows):
        t_window = t0 + i * period_mu
        node1_window = (i % 2) == 0

        ### only the active node turns on readout light
        if node1_window:
            at_mu(t_window)
            self.ttl_repump_switch_Node1.off()
            self.dds_cooling_DP_Node1.sw.on()
        else:
            at_mu(t_window - node2_offset_mu)
            self.ttl_repump_switch_Node2.off()
            self.dds_cooling_DP_Node2.sw.on()

        ### the counters are master-local, so never offset
        at_mu(t_window + pad_mu)
        with parallel:
            self.ttl_SPCM0_counter.gate_rising_mu(window_mu)
            self.ttl_SPCM1_counter.gate_rising_mu(window_mu)
            self.ttl_SPCM0_OtherNode_counter.gate_rising_mu(window_mu)
            self.ttl_SPCM1_OtherNode_counter.gate_rising_mu(window_mu)

        ### TRAILING PAD, and it is not cosmetic. gate_rising_mu emits a CLOSE
        ### event as well as an open one, so all four counters close at
        ### t_window + pad + window. Switching the light off at that same
        ### instant puts SIX events on one timestamp -- past the four-event
        ### rule, and two short of the eight SED FIFOs beyond which events are
        ### silently DISCARDED.
        if node1_window:
            at_mu(t_window + 2 * pad_mu + window_mu)
            self.dds_cooling_DP_Node1.sw.off()
            self.ttl_repump_switch_Node1.on()
        else:
            at_mu(t_window + 2 * pad_mu + window_mu - node2_offset_mu)
            self.dds_cooling_DP_Node2.sw.off()
            self.ttl_repump_switch_Node2.on()

    at_mu(t0 + 2 * n_windows * period_mu)
    delay(1 * ms)

    ### deferred fetches, in emission order
    node1_counts = 0
    node2_counts = 0
    for i in range(2 * n_windows):
        window_count = (self.ttl_SPCM0_counter.fetch_count()
                        + self.ttl_SPCM1_counter.fetch_count()
                        + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                        + self.ttl_SPCM1_OtherNode_counter.fetch_count())
        if (i % 2) == 0:
            node1_counts += window_count
        else:
            node2_counts += window_count
    self.core.break_realtime()

    return node1_counts, node2_counts


@kernel
def alternating_first_shot(self):
    """Node-resolved FIRST shot: one alternating grid, two numbers.

    The alternating counterpart of first_shot. Where that opens one gate of
    all four SPCMs and produces a single joint AllSPCMs_RO1 -- which cannot
    tell one atom in each trap from one bright atom plus background, because
    every detector sees both traps through the beamsplitter fan-out -- this
    separates the two nodes in time and produces one number per node.

    Writes only the attributes. The experiment appends them once both shots
    have run, so a measurement never lands half-recorded.
    """
    node1_counts, node2_counts = two_node_alternating_windows(self)
    self.AllSPCMs_alternating_RO1_Node1 = node1_counts
    self.AllSPCMs_alternating_RO1_Node2 = node2_counts


@kernel
def alternating_second_shot(self):
    """Node-resolved SECOND shot, for per-node retention.

    Identical optics and identical grid to alternating_first_shot -- the same
    function provides both -- so RO2/RO1 per node is a survival probability
    and not an artefact of the two shots being measured differently.

    Compare each node against alternating_shot_threshold_NodeX (counts/s),
    which was declared for exactly this and is read by nothing else yet.
    """
    node1_counts, node2_counts = two_node_alternating_windows(self)
    self.AllSPCMs_alternating_RO2_Node1 = node1_counts
    self.AllSPCMs_alternating_RO2_Node2 = node2_counts


@kernel
def end_measurement(self):
    """
    End the measurement by setting datasets and deciding whether to increment
    the measurement index.

    Copied from experiment_functions.end_measurement, with ONE difference: the
    magnetometer block is gone. It reads

        if self.monitor_magnetometer_in_end_measurement:
            if self.which_node == "alice": measure_Magnetometer_X_Y_Z(self)
            else:                          measure_Magnetometer_X_Y_Z(self)

    and although a two-node run must not take it (monitor_magnetometer_in_end
    _measurement is one shared global since 2026-10-27, and a two-node
    sequence samples no magnetometers -- which is why the block is gone), the
    ARTIQ
    compiler types every branch it can reach -- so it still demands bare
    coil_channels, zotino0 and Magnetometer_*_ch, and coil_channels genuinely
    differs per node ([0,1,13,14] vs [0,1,2,3]). That one dead branch is why
    this is a copy rather than an import.

    Everything else is the original line, including the dataset names, so the
    applets and the analysis notebooks read a two-node run exactly as they
    read a single-node one.
    """
    in_health_check = self.in_health_check

    ### update the datasets
    self.set_dataset(self.measurements_progress, 100 * self.measurement / self.n_measurements, broadcast=True)

    self.append_to_dataset('SPCM0_RO1_current_iteration', self.SPCM0_RO1)
    self.append_to_dataset('SPCM1_RO1_current_iteration', self.SPCM1_RO1)
    self.append_to_dataset('SPCM0_OtherNode_RO1_current_iteration', self.SPCM0_OtherNode_RO1)
    self.append_to_dataset('SPCM1_OtherNode_RO1_current_iteration', self.SPCM1_OtherNode_RO1)
    delay(1 * ms)
    self.append_to_dataset('SPCM0_RO2_current_iteration', self.SPCM0_RO2)
    self.append_to_dataset('SPCM1_RO2_current_iteration', self.SPCM1_RO2)
    self.append_to_dataset('SPCM0_OtherNode_RO2_current_iteration', self.SPCM0_OtherNode_RO2)
    self.append_to_dataset('SPCM1_OtherNode_RO2_current_iteration', self.SPCM1_OtherNode_RO2)
    delay(1 * ms)
    self.append_to_dataset('AllSPCMs_RO1_current_iteration', self.AllSPCMs_RO1)
    self.append_to_dataset('AllSPCMs_RO2_current_iteration', self.AllSPCMs_RO2)
    delay(1 * ms)
    ### Alternating RO
    self.append_to_dataset('AllSPCMs_alternating_RO_Node1_current_iteration', self.AllSPCMs_alternating_RO_Node1)
    self.append_to_dataset('AllSPCMs_alternating_RO_Node2_current_iteration', self.AllSPCMs_alternating_RO_Node2)
    delay(1*ms)

    self.SPCM0_RO1_list[self.measurement] = self.SPCM0_RO1
    self.SPCM1_RO1_list[self.measurement] = self.SPCM1_RO1
    self.SPCM0_RO2_list[self.measurement] = self.SPCM0_RO2
    self.SPCM1_RO2_list[self.measurement] = self.SPCM1_RO2

    self.SPCM0_OtherNode_RO1_list[self.measurement] = self.SPCM0_OtherNode_RO1
    self.SPCM1_OtherNode_RO1_list[self.measurement] = self.SPCM1_OtherNode_RO1
    self.SPCM0_OtherNode_RO2_list[self.measurement] = self.SPCM0_OtherNode_RO2
    self.SPCM1_OtherNode_RO2_list[self.measurement] = self.SPCM1_OtherNode_RO2
    delay(1 * ms)
    self.AllSPCMs_RO1_list[self.measurement] = self.AllSPCMs_RO1
    self.AllSPCMs_RO2_list[self.measurement] = self.AllSPCMs_RO2
    self.atom_loading_time_list[self.measurement] = self.atom_loading_time

    delay(1*ms)

    self.append_to_dataset('AllSPCMs_alternating_RO_Node1', self.AllSPCMs_alternating_RO_Node1)
    self.append_to_dataset('AllSPCMs_alternating_RO_Node2', self.AllSPCMs_alternating_RO_Node2)
    delay(1*ms)

    self.measurement += 1
    delay(1 * ms)
    if not in_health_check:  ## advance and in_health_check are different type so can't be mixed.
        self.append_to_dataset('SPCM0_RO1', self.SPCM0_RO1)
        self.append_to_dataset('SPCM1_RO1', self.SPCM1_RO1)
        self.append_to_dataset('SPCM0_RO2', self.SPCM0_RO2)
        self.append_to_dataset('SPCM1_RO2', self.SPCM1_RO2)
        delay(1 * ms)
        self.append_to_dataset('SPCM0_OtherNode_RO1', self.SPCM0_OtherNode_RO1)
        self.append_to_dataset('SPCM1_OtherNode_RO1', self.SPCM1_OtherNode_RO1)
        self.append_to_dataset('SPCM0_OtherNode_RO2', self.SPCM0_OtherNode_RO2)
        self.append_to_dataset('SPCM1_OtherNode_RO2', self.SPCM1_OtherNode_RO2)

        self.append_to_dataset('AllSPCMs_RO1', self.AllSPCMs_RO1)
        self.append_to_dataset('AllSPCMs_RO2', self.AllSPCMs_RO2)
        delay(1 * ms)
    else:
        self.append_to_dataset('SPCM0_RO1_in_health_check', self.SPCM0_RO1)
        self.append_to_dataset('SPCM1_RO1_in_health_check', self.SPCM1_RO1)
        self.append_to_dataset('SPCM0_RO2_in_health_check', self.SPCM0_RO2)
        self.append_to_dataset('SPCM1_RO2_in_health_check', self.SPCM1_RO2)
        delay(1 * ms)
        self.append_to_dataset('SPCM0_OtherNode_RO1_in_health_check', self.SPCM0_OtherNode_RO1)
        self.append_to_dataset('SPCM1_OtherNode_RO1_in_health_check', self.SPCM1_OtherNode_RO1)
        self.append_to_dataset('SPCM0_OtherNode_RO2_in_health_check', self.SPCM0_OtherNode_RO2)
        self.append_to_dataset('SPCM1_OtherNode_RO2_in_health_check', self.SPCM1_OtherNode_RO2)

        self.append_to_dataset('AllSPCMs_RO1_in_health_check', self.AllSPCMs_RO1)
        self.append_to_dataset('AllSPCMs_RO2_in_health_check', self.AllSPCMs_RO2)

    ### ~25 host RPCs against ~10 ms of coded delay leaves the cursor behind
    ### the wall clock, and the next RTIO event -- in the CALLER -- underflows.
    self.core.break_realtime()


@kernel
def Two_nodes_atom_loading_experiment(self):
    """
    ** modified for master-satellite **
    Simple atom loading experiment in both nodes
    - checking for atoms in both nodes at the same time
    - based on atom_loading_2_experiment

    Sequence as of 2026.07.13
    1. Load atoms in both nodes simultaneously
    2. First shot
    3. FORT drop if > 0
    4. testing individual node shot - Alternating RO
    5. Second shot
    6. end_measurement

    TWO ADVANCE CRITERIA, selected by the global advance_if_atom_in_first_shot.
    This replaced a separate Two_nodes_atom_loading_2_experiment on 2026-10-12:
    the two differed only in this block, and one flag is cheaper to keep in
    step than two copies of a 100-line sequence.

      False (default, historical behaviour)
        Advance as soon as the LOADING CHECK says both traps are occupied.
        This is the only setting that MEASURES loading probability, because
        n_atom_loaded_per_iteration then counts one load per measurement.

      True
        Advance only once the first shot really saw two atoms, retrying
        load+first_shot up to max_loading_rounds times and recording
        the attempt count in n_first_shot_confirm_tries (and, since
        2026-10-27, the time from the first attempt to the passing shot in
        Atom_loading_time_first_shot_alive). Gives a FIXED number
        of confirmed two-atom events per scan point, which matters when the
        loading rate itself depends on the scanned parameter and would
        otherwise widen the error bars unevenly across the scan.

        Note what this does NOT fix: plot_retention_and_loading.py already
        post-selects, computing retention among shots with RO1 above
        threshold. So "only count when there was really an atom" is already
        how retention is defined -- the flag buys constant statistics, not
        correctness.

        On exhaustion the measurement is KEPT and the sequence carries on
        through the second shot and end_measurement, so a scan point always
        completes. Whether a given measurement was confirmed or merely
        exhausted is recoverable from the recorded AllSPCMs_RO1 itself.

    Both branches compile either way, which is the point of the flag living in
    a declared variable rather than arriving through an override dictionary: a
    missing override fails to COMPILE, not to run.
    """

    self.core.reset()
    self.require_D1_lock_to_advance = False  # override experiment variable

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    self.measurement = 0
    while self.measurement < self.n_measurements:
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw two
            ### atoms. Safe to retry because first_shot writes NO datasets --
            ### every append happens in end_measurement -- so a rejected
            ### attempt leaves no trace in any histogram or h5.
            ### Start of this measurement's whole load-until-alive span, for
            ### Atom_loading_time_first_shot_alive below. An elapsed-time
            ### stamp only, never an at_mu anchor.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                ### The loader's own already-loaded pre-check reads this. On a
                ### retry it is stale -- the shot below just said the trap is
                ### empty -- and leaving it set makes the loader return
                ### without loading anything, so this loop would spin without
                ### ever attempting to load again.
                self.AllSPCMs_RO2 = 0

                load_until_atom_in_both_nodes_recycle(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                ### counts/s on BOTH sides. AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and two_atom_threshold is a rate, so
                ### comparing them directly is ~390 > 39000 and never true.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### the rejected attempt's host RPCs advanced the wall
                    ### clock while the cursor stood still
                    self.core.break_realtime()

            ### The time it really took to get this measurement going: every
            ### load attempt, its PGC and first shot, until one shot saw both
            ### atoms (or max_loading_rounds ran out). Atom_loading_time has
            ### each load's MOT time only, so with the confirm on it leaves out
            ### the rejected loads and everything between a load and its shot.
            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that information
            ### goes. Not appended in the else branch below, so the series
            ### exists only for runs that actually used the flag.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        delay(0.1 * ms)
        ### per node, for the same reason as in first_shot
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
            delay(5 * us)

        ### The FORT drop is the knob retention is measured against, and
        ### t_FORT_drop is per node: the two drops are placed from a common t0
        ### and the cursor resynced past the longer by `with parallel`, so a
        ### node with a 0 drop simply has no gap and each node still gets
        ### exactly its own t_FORT_drop. Sharing one bare value would hand Node2
        ### Node1's drop and quietly make the two nodes' retention numbers
        ### incomparable -- the one thing a two-node run exists to compare.
        with parallel:
            if self.t_FORT_drop_Node1 > 0.0:
                self.dds_FORT_Node1.sw.off()
                delay(self.t_FORT_drop_Node1)
                self.dds_FORT_Node1.sw.on()

            if self.t_FORT_drop_Node2 > 0.0:
                self.dds_FORT_Node2.sw.off()
                delay(self.t_FORT_drop_Node2)
                self.dds_FORT_Node2.sw.on()

        delay(self.t_delay_between_shots)

        # delay(1*ms)
        # two_node_alternating_shot(self)
        # delay(1 * ms)

        second_shot(self)

        end_measurement(self)

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)


@kernel
def Two_nodes_alternating_retention_experiment(self):
    """Per-node retention: BOTH shots node-resolved.

    Two_nodes_alternating_shot_experiment keeps the joint first and second
    shots and adds one alternating shot between them, so the retention it
    reports is still the joint RO2/RO1. This replaces both shots with
    alternating ones, which makes retention a per-node number:

        retention(NodeX) = fraction with RO2_NodeX above threshold
                           among those with RO1_NodeX above threshold

    compared against alternating_shot_threshold_Node1 / _Node2 (20000 / 21000
    counts/s), which were declared for exactly this and are read by nothing
    else yet.

    WHAT THIS DOES NOT PRODUCE, and it matters when you open the dashboard:
    the joint first_shot and second_shot never run here, so AllSPCMs_RO1 and
    AllSPCMs_RO2 stay at their seeded ZERO for the whole run. The existing
    "retention and loading AllSPCMs" applet will therefore read 0% -- it is not
    broken, it is being shown a dataset this experiment does not write. Read
    the four per-node histograms instead.

    Faking the joint numbers from the per-node sum was considered and
    rejected: a window with one node dark still carries the FULL common
    background, so the sum of two single-lit windows is the joint value PLUS
    one extra copy of the background and would read high against any joint
    threshold. That arithmetic is what made the per-node atom check fail --
    see the derivation beside alternating_shot_threshold_for_loading_Node1 in
    ExperimentVariables_master_satellite_Node1.py.

    The joint path is untouched: first_shot, second_shot,
    two_node_alternating_shot and both existing two-node experiments are
    unchanged.
    """

    self.core.reset()
    self.require_D1_lock_to_advance = False  # override experiment variable

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    self.measurement = 0
    while self.measurement < self.n_measurements:
        delay(10 * ms)

        ### the JOINT loader, which works. The per-node loading check is a
        ### separate and currently broken path -- see
        ### load_until_atom_in_both_nodes_alternating_shot_recycle.
        load_until_atom_in_both_nodes_recycle(self)

        delay(1 * ms)

        alternating_first_shot(self)
        delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### the readout leaves the fiber AOMs on, exactly as first_shot does
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        delay(0.1 * ms)
        ### per node, for the same reason as in first_shot
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
            delay(5 * us)

        ### t_FORT_drop is per node and is the knob retention is measured
        ### against, so each node gets exactly its own; `with parallel` resyncs
        ### the cursor past the longer drop.
        with parallel:
            if self.t_FORT_drop_Node1 > 0.0:
                self.dds_FORT_Node1.sw.off()
                delay(self.t_FORT_drop_Node1)
                self.dds_FORT_Node1.sw.on()

            if self.t_FORT_drop_Node2 > 0.0:
                self.dds_FORT_Node2.sw.off()
                delay(self.t_FORT_drop_Node2)
                self.dds_FORT_Node2.sw.on()

        delay(self.t_delay_between_shots)

        alternating_second_shot(self)

        ### Appended HERE, not inside the shots and not in end_measurement.
        ### Not in the shots: a measurement must never land half-recorded, and
        ### RO1 appended with RO2 missing would silently misalign every
        ### downstream zip of the two series. Not in end_measurement: that is
        ### shared with the joint experiments, and appending there would add
        ### four columns of zeros to every joint run's h5.
        self.append_to_dataset('AllSPCMs_alternating_RO1_Node1',
                               self.AllSPCMs_alternating_RO1_Node1)
        self.append_to_dataset('AllSPCMs_alternating_RO1_Node2',
                               self.AllSPCMs_alternating_RO1_Node2)
        self.append_to_dataset('AllSPCMs_alternating_RO2_Node1',
                               self.AllSPCMs_alternating_RO2_Node1)
        self.append_to_dataset('AllSPCMs_alternating_RO2_Node2',
                               self.AllSPCMs_alternating_RO2_Node2)
        self.append_to_dataset('AllSPCMs_alternating_RO1_Node1_current_iteration',
                               self.AllSPCMs_alternating_RO1_Node1)
        self.append_to_dataset('AllSPCMs_alternating_RO1_Node2_current_iteration',
                               self.AllSPCMs_alternating_RO1_Node2)
        self.append_to_dataset('AllSPCMs_alternating_RO2_Node1_current_iteration',
                               self.AllSPCMs_alternating_RO2_Node1)
        self.append_to_dataset('AllSPCMs_alternating_RO2_Node2_current_iteration',
                               self.AllSPCMs_alternating_RO2_Node2)
        self.core.break_realtime()

        end_measurement(self)

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)


@kernel
def Two_nodes_HOM_experiment(self):
    """Hong-Ou-Mandel interference between single photons from Node1 and Node2.

    Master-satellite port of the standalone Two_node_single_photon_2_experiment
    (experiment_functions_obsolete.py), built on single_photon_experiment_9's
    loop and data format. Both nodes run ONE loop on one timeline, so the
    standalone TTL handshake is gone.

    1. Both nodes' 780 waveplates to target_780_HWP/QWP_NodeX (once per scan
       point, before anything else)
    2. Feedback, then the DMA traces are recorded
    3. Per measurement:
       a. load an atom in both nodes; first shot
       b. excitation loop, both nodes together, until either atom is lost:
            optical pumping           record_CW_optical_pumping_both_nodes
            n_excitation_attempts x   record_excitation_and_photon_collection
                                      _both_nodes, first click of each SPCM
                                      timestamped. A click on any SPCM ends
                                      the cycle's attempts: the next attempt
                                      runs only after one with no click.
            recooling every recool_every_n_OP cycles  record_recooling_both_nodes
            atom check every atom_check_every_n cycles: both atoms'
              fluorescence on the four SPCMs against two_atom_threshold
       c. second shot, end_measurement, the photon rows saved

    DATA. The compact format of single_photon_experiment_9, so the existing
    analysis code applies: one row per attempt in which any SPCM clicked --
    SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton_reduced_tStamps
    (first click, seconds, -1 if none), reference_tStamps_t1 (that
    attempt's t1) and, since 2026-10-29, excitation_attempt_of_row (that
    attempt within its cycle, 0 = the first); per measurement n_photon_events
    (rows) and
    n_excitation_cycles (loop index at exit); AllSPCMs_RO_atom_check for every
    passed check. An HOM coincidence is a row with clicks on two SPCMs. The
    arrival time is click - t1, with the same t1 as in the single-node
    experiments.

    ONE CLICK ENDS THE CYCLE (since 2026-10-29). A click on any SPCM stops
    that cycle's attempts; it goes on to recooling, the atom check and the
    next pumping as after its last attempt. Both nodes' atom-photon
    entanglement must come from the same attempt, which a later attempt
    after one node's photon would break. So a cycle holds at most one row,
    and (n_excitation_cycles + 1) x n_excitation_attempts is now the most
    attempts a measurement can have played, not the number; the cycle count
    stays exact.

    THE NODE2 DELAY is t_Node2_excitation_delay_mu, used directly as the delay
    (see record_excitation_and_photon_collection_both_nodes): about -143 to
    start with. Its stored 189 is the standalone zero point. Scanning it is
    the HOM scan.

    ONE NODE ONLY. To see each node's photon arrival in exactly this sequence,
    turn the other node's excitation off by override, p_GRIN2_excitation_Node2
    = -150.0 (or _Node1): that GRIN2 DDS then gets no RF, while everything
    else, the dark node's FORT switching included, runs unchanged.

    SHARED SETTINGS. The loop shape (n_excitation_attempts,
    max_excitation_cycles, atom_check_every_n, recool_every_n_OP) and the
    shared durations (t_pumping, t_depumping, t_OP_coil_relax_time,
    t_recooling, t_SPCM_recool_and_shot, t_photon_collection_time) are the
    two-node settings <x>_two_nodes, read here under the bare names. The
    per-node values single-node experiments use are not read. Override one
    for a run with the bare name in override_ExperimentVariables_global, e.g.
    {'t_photon_collection_time': 150*ns}.

    The OP coils are set by the pumping trace alone, which waits
    t_OP_coil_relax_time itself. Until 2026-10-28 13:43 they were also set
    right after each recooling and each passed atom check, with 0.4 ms to
    settle, as in single_photon_experiment_9.
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape (n_excitation_attempts_two_nodes etc.)
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP

    ### One readout gate for both atoms in the atom check
    t_atom_check = self.t_SPCM_recool_and_shot
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    ### photon rows kept per measurement, as in single_photon_experiment_9
    short_timestamps_length = int(max_excitation_cycles * 0.5)

    ### Both nodes' 780 waveplates. A host RPC that returns only once the
    ### rotators have stopped, so the timeline is resynced after it.
    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Recorded AFTER the feedback: the traces bake in the A5/A6 amplitudes
    ### they restore, and the excitation trace bakes in the Node2 delay and the
    ### shared gate of this scan point.
    record_CW_optical_pumping_both_nodes(self)
    record_recooling_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    ### In the log, so a run with the wrong delay (e.g. the stored 189) shows it
    self.print_async("Two_nodes_HOM_experiment: Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu, "mu")
    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("recooling_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    self.core.break_realtime()

    self.measurement = 0
    while self.measurement < self.n_measurements:

        AllSPCMs_RO_atom_check_array = [0] * int(max_excitation_cycles / atom_check_every_n)
        tStamps_t1 = [0.0] * short_timestamps_length
        SPCM0_timestamps = [-1.0] * short_timestamps_length
        SPCM1_timestamps = [-1.0] * short_timestamps_length
        SPCM0_OtherNode_timestamps = [-1.0] * short_timestamps_length
        SPCM1_OtherNode_timestamps = [-1.0] * short_timestamps_length
        attempt_of_row = [0] * short_timestamps_length
        Any_SPCM_click_counter = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, as in Two_nodes_atom_loading_experiment.
            ### Start of this measurement's whole load-until-alive span, for
            ### Atom_loading_time_first_shot_alive below. An elapsed-time
            ### stamp only, never an at_mu anchor.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader skips loading while the last second shot
                    ### saw both atoms. The shot above just said otherwise,
                    ### so clear it -- only here, as single_photon_experiment_9
                    ### does: clearing it before the first try would defeat
                    ### the atom reuse and force a full load every measurement.
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            ### The time it really took to get this measurement going: every
            ### load attempt, its PGC and first shot, until one shot saw both
            ### atoms (or max_loading_rounds ran out). Atom_loading_time has
            ### each load's MOT time only, so with the confirm on it leaves out
            ### the rejected loads and everything between a load and its shot.
            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates. An
        ### override of p_GRIN2_excitation_NodeX to -150 leaves that node dark.
        ### GRIN1 is set and switched by the pumping trace itself.
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation F=1,m=0 -> F'=0,m'=0; photons on the shared SPCMs
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                if (SPCM0_click_time > 0 or SPCM1_click_time > 0
                        or SPCM0_OtherNode_click_time > 0 or SPCM1_OtherNode_click_time > 0):
                    if Any_SPCM_click_counter < short_timestamps_length:
                        if SPCM0_click_time > 0:
                            SPCM0_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM0_click_time)
                        if SPCM1_click_time > 0:
                            SPCM1_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM1_click_time)
                        if SPCM0_OtherNode_click_time > 0:
                            SPCM0_OtherNode_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM0_OtherNode_click_time)
                        if SPCM1_OtherNode_click_time > 0:
                            SPCM1_OtherNode_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM1_OtherNode_click_time)
                        tStamps_t1[Any_SPCM_click_counter] = self.core.mu_to_seconds(t1)
                        attempt_of_row[Any_SPCM_click_counter] = excitation_attempt
                        Any_SPCM_click_counter += 1

                    ### Drain all additional edges, including when the row buffer is already full
                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                    ### Any click ends this cycle's attempts: the next attempt
                    ### runs only after one with no click at all, so both
                    ### nodes' atom-photon entanglement comes from the same
                    ### attempt. On to recooling, the atom check and the next
                    ### pumping, as after the last attempt.
                    break

                delay(5 * us)

            ############################ recooling, both nodes
            if do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0:
                ### The last attempt's photon reads return only ~1-2 us before
                ### this trace's first event (less after a click): 20 us lead.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

                # ### Back to the OP coils early, as single_photon_experiment_9
                # ### does: the pumping trace then finds the field already
                # ### moving from PGC to OP, the condition single-node pumping
                # ### was characterised under.
                # self.zotino0_Node1.set_dac(
                #     [self.AZ_bottom_volts_OP_Node1, -self.AZ_bottom_volts_OP_Node1, self.AX_volts_OP_Node1, self.AY_volts_OP_Node1],
                #     channels=self.coil_channels_Node1)
                # self.zotino0_Node2.set_dac(
                #     [self.AZ_bottom_volts_OP_Node2, -self.AZ_bottom_volts_OP_Node2, self.AX_volts_OP_Node2, self.AY_volts_OP_Node2],
                #     channels=self.coil_channels_Node2)
                # delay(0.4 * ms)

            ############################# both atoms still there? every atom_check_every_n cycles
            if (excitation_cycle + 1) % atom_check_every_n == 0:
                ### set_dac writes ~4.7 us in the past, and with no recooling
                ### before it this follows the last photon read with almost no
                ### slack. The check has no timing relation to the excitation.
                self.core.break_realtime()
                self.zotino0_Node1.set_dac(
                    [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1, self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
                    channels=self.coil_channels_Node1)
                self.zotino0_Node2.set_dac(
                    [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2, self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
                    channels=self.coil_channels_Node2)
                delay(0.4 * ms)

                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[int(excitation_cycle / atom_check_every_n)] = AllSPCMs_RO_atom_check

                ### stop the excitation once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()
                # self.zotino0_Node1.set_dac(
                #     [self.AZ_bottom_volts_OP_Node1, -self.AZ_bottom_volts_OP_Node1, self.AX_volts_OP_Node1, self.AY_volts_OP_Node1],
                #     channels=self.coil_channels_Node1)
                # self.zotino0_Node2.set_dac(
                #     [self.AZ_bottom_volts_OP_Node2, -self.AZ_bottom_volts_OP_Node2, self.AX_volts_OP_Node2, self.AY_volts_OP_Node2],
                #     channels=self.coil_channels_Node2)
                # delay(0.4 * ms)

            delay(5 * us)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off. Resynced first: four DDS writes per node
        ### would otherwise run on the few us left after the last photon read.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        end_measurement(self)

        self.core.break_realtime()

        ### only the passed checks: the loop exits on the failed one
        for val in AllSPCMs_RO_atom_check_array[0:int(excitation_cycle / atom_check_every_n)]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        for i in range(Any_SPCM_click_counter):
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps', SPCM0_timestamps[i])
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps', SPCM1_timestamps[i])
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps', SPCM0_OtherNode_timestamps[i])
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps', SPCM1_OtherNode_timestamps[i])
            self.append_to_dataset('reference_tStamps_t1', tStamps_t1[i])
            self.append_to_dataset('excitation_attempt_of_row', attempt_of_row[i])

        ### Number of compact timestamp rows saved during this measurement
        self.append_to_dataset('n_photon_events', Any_SPCM_click_counter)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)


# @kernel
# def Two_nodes_atom_atom_parity_experiment(self):
#     """Atom-atom parity: a two-photon herald, then each node's atom read out.
#
#     Two-node counterpart of atom_photon_parity_11_AllSPCM_experiment
#     (experiment_functions.py), built on Two_nodes_HOM_experiment's loop:
#
#     1. Both nodes' 780 waveplates to target_780_HWP/QWP_NodeX (once per scan
#        point). Scan target_780_HWP_Node1 and _Node2 as scan variables 1 and 2;
#        pair_scan_sequences steps them together instead of over the grid.
#     2. Feedback; both nodes' microwave and MW_RF DDS set up as in parity_11;
#        the DMA traces recorded.
#     3. Per measurement:
#        a. load an atom in both nodes; first shot (the confirm loop, as in HOM)
#        b. excitation cycles exactly as in Two_nodes_HOM_experiment: OP,
#           n_excitation_attempts attempts with the shared HOM gate, recooling,
#           the atom check every atom_check_every_n cycles. Any click ends the
#           cycle's attempts: a herald (c), or with one, three or four SPCMs
#           clicked, on to recooling, the atom check and the next pumping. The
#           next attempt runs only after one with no click at all, so both
#           nodes' atom-photon entanglement comes from the same attempt. Until
#        c. a HERALD: exactly two of the four SPCMs click in one attempt. Then,
#           with no resync between the photon reads and it, both nodes' parity
#           mapping (record_parity_mapping_both_nodes) at herald +
#           t_start_MW_mapping_mu_NodeX; the blow-away on both nodes
#           (record_chopped_blow_away_both_nodes); the node-resolved
#           alternating readout (two_node_alternating_windows), one count per
#           node.
#        d. second shot, end_measurement. The measurement index advances only on
#           a herald, as in parity_11, so n_measurements is the number of
#           heralded events per scan point.
#
#     THE HERALD TIME. With D tuned for HOM both photons arrive together, but
#     which click is which node's is unknown, so the mapping reference is the
#     MEAN of the two click times: each node's mapping is then at most half the
#     click separation (ns) off its single-node timing. Every detector pair
#     heralds. The pair is recorded, so the analysis picks Psi- (H1V2, V1H2;
#     SPCM0+SPCM1_OtherNode, SPCM1+SPCM0_OtherNode) or Psi+ (H1V1, H2V2) and can
#     use the same-polarization pairs as a check.
#
#     DATA, one entry per herald:
#       SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton: 1.0 for the
#         two detectors that heralded, else 0.0 (parity_11's one-hot, now
#         two-hot)
#       SPCM*_SinglePhoton_reduced_tStamps, reference_tStamps_t1: the four click
#         times and t1 in seconds (-1.0 = no click), the HOM row format
#       excitation_attempt_of_row: the heralding attempt within its cycle,
#         0 = the first (since 2026-10-29)
#       AllSPCMs_alternating_parity_RO_Node1/_Node2: each node's counts after the
#         blow-away over n_alternating_RO_windows_per_node windows; compare
#         counts / t_alternating_RO_exposure with alternating_shot_threshold
#         _NodeX
#       parity_angle_780_HWP/QWP_Node1/_Node2: the scan point's waveplate targets
#     and per pass, heralded or not: n_photon_events (attempts with any click),
#     n_excitation_cycles, AllSPCMs_RO_atom_check and everything end_measurement
#     writes (AllSPCMs_RO1/RO2 among them). Per scan point: n_passes_per_iteration,
#     the passes it took, by which the retention-and-loading applet groups the
#     per-pass shots (n_measurements counts heralds here, not passes).
#     """
#
#     self.core.reset()
#     delay(1 * ms)
#
#     ### The shared loop shape and durations, read under the bare names as in HOM
#     n_excitation_attempts = self.n_excitation_attempts
#     max_excitation_cycles = self.max_excitation_cycles
#     atom_check_every_n = self.atom_check_every_n
#     recool_every_n_OP = self.recool_every_n_OP
#     t_atom_check = self.t_SPCM_recool_and_shot
#     do_pumping = self.t_pumping > 0.0
#     do_recooling = self.t_recooling > 0.0
#
#     set_780_waveplates_both_nodes(self)
#     self.core.break_realtime()
#     delay(10 * ms)
#
#     self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
#     self.n_atom_loaded_per_iteration = 0
#
#     if self.enable_laser_feedback:
#         self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
#                                       amplitude=self.ampl_cooling_DP_MOT_Node1)
#         self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
#                                       amplitude=self.ampl_cooling_DP_MOT_Node2)
#         run_feedback_and_record_FORT_MM_power(self)
#
#     ### Microwaves as in parity_11, per node: the microwave DDS runs
#     ### continuously (phase continuous) behind its switch, which alone gates
#     ### the pulses (on = blocked); MW_RF resets its phase at every set
#     ### (absolute), which the X-basis mapping relies on. The phase modes must
#     ### be set before the mapping trace is recorded.
#     self.core.break_realtime()
#     self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
#     self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
#     self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
#     self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
#     self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
#                                   amplitude=dB_to_V(self.p_microwaves_Node1))
#     self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
#                                   amplitude=dB_to_V(self.p_microwaves_Node2))
#     delay(5 * us)
#     self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
#                              amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
#     self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
#                              amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
#     delay(5 * us)
#     self.ttl_microwave_switch_Node1.on()  ### close the switch
#     self.ttl_microwave_switch_Node2.on()
#     self.dds_MW_RF_Node1.sw.off()
#     self.dds_MW_RF_Node2.sw.off()
#     delay(5 * us)
#     self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
#     self.dds_microwaves_Node2.sw.on()
#     delay(1 * ms)
#
#     ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
#     ### and FORT amplitudes, and the excitation trace this scan point's delay
#     ### and shared gate. Every trace first, then the handles: a recording
#     ### invalidates earlier handles.
#     record_CW_optical_pumping_both_nodes(self)
#     record_recooling_both_nodes(self)
#     gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
#     mapping_lead_mu = record_parity_mapping_both_nodes(self)
#     record_chopped_blow_away_both_nodes(self)
#
#     self.print_async("Two_nodes_atom_atom_parity_experiment: Node2 delay D =",
#                      int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
#                      "mu; shared photon gate closes at t1 +", gate_end_mu,
#                      "mu; mapping starts", mapping_lead_mu, "mu after the herald")
#
#     OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
#     recooling_handle = self.core_dma.get_handle("recooling_both_nodes")
#     excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
#     mapping_handle = self.core_dma.get_handle("parity_mapping_both_nodes")
#     blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
#     self.core.break_realtime()
#
#     ### passes this scan point takes: n_measurements counts heralds, but the
#     ### first and second shot are written once per pass
#     n_passes = 0
#     self.measurement = 0
#     while self.measurement < self.n_measurements:
#         n_passes += 1
#
#         AllSPCMs_RO_atom_check_array = [0] * int(max_excitation_cycles / atom_check_every_n)
#         n_click_attempts = 0
#
#         self.core.break_realtime()
#         self.ttl_exc0_switch_Node1.on()  # turns off the excitation
#         self.ttl_exc0_switch_Node2.on()
#         delay(10 * ms)
#
#         if self.advance_if_atom_in_first_shot:
#             ### Keep a measurement only once the first shot really saw two
#             ### atoms, exactly as in Two_nodes_HOM_experiment.
#             t_first_shot_alive_start = now_mu()
#             atom_confirmed = False
#             confirm_tries = 0
#             while (not atom_confirmed
#                    and confirm_tries < self.max_loading_rounds):
#                 confirm_tries += 1
#
#                 load_until_atom_in_both_nodes_recycle(self)
#                 delay(1 * ms)
#                 first_shot(self)
#                 delay(1 * ms)
#
#                 if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
#                         > self.two_atom_threshold):
#                     atom_confirmed = True
#                 else:
#                     ### only on a retry, so the atom reuse still works
#                     self.AllSPCMs_RO2 = 0
#                     self.core.break_realtime()
#
#             self.append_to_dataset(
#                 'Atom_loading_time_first_shot_alive',
#                 self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
#             self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
#             self.core.break_realtime()
#
#         else:
#             load_until_atom_in_both_nodes_recycle(self)
#
#             delay(1 * ms)
#
#             first_shot(self)
#             delay(1 * ms)
#
#         if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
#             recooling_after_first_shot(self)
#
#         ### first_shot doesn't turn off the fiber AOMs
#         self.dds_AOM_A1_Node1.sw.off()
#         self.dds_AOM_A1_Node2.sw.off()
#         self.dds_AOM_A2_Node1.sw.off()
#         self.dds_AOM_A2_Node2.sw.off()
#         delay(5 * us)
#         self.dds_AOM_A3_Node1.sw.off()
#         self.dds_AOM_A3_Node2.sw.off()
#         self.dds_AOM_A4_Node1.sw.off()
#         self.dds_AOM_A4_Node2.sw.off()
#         delay(5 * us)
#         if not self.PGC_and_RO_with_on_chip_beams_Node1:
#             self.dds_AOM_A5_Node1.sw.off()
#             self.dds_AOM_A6_Node1.sw.off()
#         if not self.PGC_and_RO_with_on_chip_beams_Node2:
#             self.dds_AOM_A5_Node2.sw.off()
#             self.dds_AOM_A6_Node2.sw.off()
#         delay(5 * us)
#
#         ### The excitation tone on both GRIN2 AOMs, behind closed gates
#         self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
#         self.ttl_GRIN2_switch_Node2.on()
#         delay(5 * us)
#         ### float(): an override or scan value written as -150 arrives as an int
#         self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
#                                  amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
#         self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
#                                  amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
#         delay(5 * us)
#         self.dds_GRIN2_Node1.sw.on()
#         self.dds_GRIN2_Node2.sw.on()
#         delay(5 * us)
#
#         ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
#         ### microwave DDS at m11
#         self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
#                                       amplitude=dB_to_V(self.p_microwaves_Node1))
#         self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
#                                       amplitude=dB_to_V(self.p_microwaves_Node2))
#         delay(5 * us)
#
#         heralded = False
#         herald_t1_mu = int64(0)
#         herald_t_end_mu = int64(0)
#         herald_SPCM0_mu = int64(-1)
#         herald_SPCM1_mu = int64(-1)
#         herald_SPCM0_OtherNode_mu = int64(-1)
#         herald_SPCM1_OtherNode_mu = int64(-1)
#         herald_attempt = 0
#
#         excitation_cycle = 0
#         for excitation_cycle in range(max_excitation_cycles):
#             self.core.break_realtime()
#
#             ############################### CW optical pumping, both nodes: F=1,m_F=0
#             if do_pumping:
#                 self.core_dma.playback_handle(OP_handle)
#
#             ############################### excitation; a two-photon coincidence heralds
#             for excitation_attempt in range(n_excitation_attempts):
#                 ### timestamp_mu below waits for the gate to close, so each
#                 ### attempt starts with no slack
#                 slack = now_mu() - self.core.get_rtio_counter_mu()
#                 if slack < 1e5:
#                     self.core.break_realtime()
#
#                 dma_start_mu = now_mu()
#                 self.core_dma.playback_handle(excitation_handle)
#
#                 t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
#                 t_end_SPCM = t1 + gate_end_mu
#
#                 SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
#                 SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
#                 SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
#                 SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)
#
#                 n_clicked = 0
#                 click_sum_mu = int64(0)
#                 if SPCM0_click_time > 0:
#                     n_clicked += 1
#                     click_sum_mu += SPCM0_click_time
#                 if SPCM1_click_time > 0:
#                     n_clicked += 1
#                     click_sum_mu += SPCM1_click_time
#                 if SPCM0_OtherNode_click_time > 0:
#                     n_clicked += 1
#                     click_sum_mu += SPCM0_OtherNode_click_time
#                 if SPCM1_OtherNode_click_time > 0:
#                     n_clicked += 1
#                     click_sum_mu += SPCM1_OtherNode_click_time
#
#                 if n_clicked > 0:
#                     n_click_attempts += 1
#
#                 if n_clicked == 2:
#                     ### HERALD. Nothing between the photon reads and this
#                     ### at_mu: no resync, no RPC, no input read. The mapping
#                     ### lead (t_start_MW_mapping_mu) is the slack it has.
#                     at_mu(click_sum_mu // 2 + mapping_lead_mu)
#                     self.core_dma.playback_handle(mapping_handle)
#                     heralded = True
#                     herald_t1_mu = t1
#                     herald_t_end_mu = t_end_SPCM
#                     herald_SPCM0_mu = SPCM0_click_time
#                     herald_SPCM1_mu = SPCM1_click_time
#                     herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
#                     herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
#                     herald_attempt = excitation_attempt
#                     break
#
#                 ### No herald: drain every clicked channel's extra edges, or
#                 ### they return as false early clicks in a later attempt
#                 if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
#                 if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
#                 if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
#                 if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)
#
#                 ### Any other click (one, three or four SPCMs) ends this
#                 ### cycle's attempts too: the next attempt runs only after one
#                 ### with no click at all, so both nodes' atom-photon
#                 ### entanglement comes from the same attempt. On to
#                 ### recooling, the atom check and the next pumping, as after
#                 ### the last attempt.
#                 if n_clicked > 0:
#                     break
#
#                 delay(5 * us)
#
#             if heralded:
#                 break
#
#             ############################ recooling, both nodes
#             if do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0:
#                 ### The last attempt's photon reads return only ~1-2 us before
#                 ### this trace's first event (less after a click): 20 us lead.
#                 slack = now_mu() - self.core.get_rtio_counter_mu()
#                 if slack < 20000:
#                     delay_mu(20000 - slack)
#                 self.core_dma.playback_handle(recooling_handle)
#                 delay(5 * us)
#
#             ############################# both atoms still there? every atom_check_every_n cycles
#             if (excitation_cycle + 1) % atom_check_every_n == 0:
#                 self.core.break_realtime()
#                 self.zotino0_Node1.set_dac(
#                     [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1, self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
#                     channels=self.coil_channels_Node1)
#                 self.zotino0_Node2.set_dac(
#                     [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2, self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
#                     channels=self.coil_channels_Node2)
#                 delay(0.4 * ms)
#
#                 self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
#                 self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
#                 delay(5 * us)
#
#                 ### fiber AOMs first, then the light reaches both atoms on one timestamp
#                 self.dds_AOM_A1_Node1.sw.on()
#                 self.dds_AOM_A1_Node2.sw.on()
#                 self.dds_AOM_A2_Node1.sw.on()
#                 self.dds_AOM_A2_Node2.sw.on()
#                 delay(5 * us)
#                 self.dds_AOM_A3_Node1.sw.on()
#                 self.dds_AOM_A3_Node2.sw.on()
#                 self.dds_AOM_A4_Node1.sw.on()
#                 self.dds_AOM_A4_Node2.sw.on()
#                 delay(5 * us)
#                 if not self.PGC_and_RO_with_on_chip_beams_Node1:
#                     self.dds_AOM_A5_Node1.sw.on()
#                     self.dds_AOM_A6_Node1.sw.on()
#                 else:
#                     self.dds_AOM_A5_Node1.sw.off()
#                     self.dds_AOM_A6_Node1.sw.off()
#                 if not self.PGC_and_RO_with_on_chip_beams_Node2:
#                     self.dds_AOM_A5_Node2.sw.on()
#                     self.dds_AOM_A6_Node2.sw.on()
#                 else:
#                     self.dds_AOM_A5_Node2.sw.off()
#                     self.dds_AOM_A6_Node2.sw.off()
#                 delay(5 * us)
#                 self.dds_cooling_DP_Node1.sw.on()
#                 self.dds_cooling_DP_Node2.sw.on()
#                 self.ttl_repump_switch_Node1.off()
#                 self.ttl_repump_switch_Node2.off()
#                 delay(1 * us)
#
#                 with parallel:
#                     self.ttl_SPCM0_counter.gate_rising(t_atom_check)
#                     self.ttl_SPCM1_counter.gate_rising(t_atom_check)
#                     self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
#                     self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)
#
#                 AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
#                                              + self.ttl_SPCM1_counter.fetch_count()
#                                              + self.ttl_SPCM0_OtherNode_counter.fetch_count()
#                                              + self.ttl_SPCM1_OtherNode_counter.fetch_count())
#                 AllSPCMs_RO_atom_check_array[int(excitation_cycle / atom_check_every_n)] = AllSPCMs_RO_atom_check
#
#                 ### stop once either atom is lost
#                 if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
#                     delay(100 * us)
#                     break
#
#                 ### The gate read returns a few us before the switch-offs
#                 ### below, which sit 10 us after the gate: 20 us lead first.
#                 slack = now_mu() - self.core.get_rtio_counter_mu()
#                 if slack < 20000:
#                     delay_mu(20000 - slack)
#                 delay(10 * us)
#                 self.dds_cooling_DP_Node1.sw.off()
#                 self.dds_cooling_DP_Node2.sw.off()
#                 self.ttl_repump_switch_Node1.on()
#                 self.ttl_repump_switch_Node2.on()
#                 delay(5 * us)
#                 self.dds_AOM_A1_Node1.sw.off()
#                 self.dds_AOM_A1_Node2.sw.off()
#                 self.dds_AOM_A2_Node1.sw.off()
#                 self.dds_AOM_A2_Node2.sw.off()
#                 delay(5 * us)
#                 self.dds_AOM_A3_Node1.sw.off()
#                 self.dds_AOM_A3_Node2.sw.off()
#                 self.dds_AOM_A4_Node1.sw.off()
#                 self.dds_AOM_A4_Node2.sw.off()
#                 delay(5 * us)
#                 if not self.PGC_and_RO_with_on_chip_beams_Node1:
#                     self.dds_AOM_A5_Node1.sw.off()
#                     self.dds_AOM_A6_Node1.sw.off()
#                 if not self.PGC_and_RO_with_on_chip_beams_Node2:
#                     self.dds_AOM_A5_Node2.sw.off()
#                     self.dds_AOM_A6_Node2.sw.off()
#
#                 ### resync for the next cycle's pumping trace, which sets the
#                 ### OP coils itself (the switch-offs above left little slack)
#                 self.core.break_realtime()
#
#             delay(5 * us)
#
#         parity_RO_Node1 = 0
#         parity_RO_Node2 = 0
#         if heralded:
#             ### The mapping playback left the cursor at its end; resync only
#             ### if it fell behind, as parity_11 does.
#             self.core.break_realtime()
#             delay(5 * us)
#             self.core_dma.playback_handle(blow_away_handle)
#             delay(5 * us)
#             parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)
#
#             ### The heralding channels' extra edges, drained only now, as in
#             ### parity_11, so the mapping jump above had no extra input reads
#             if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
#             if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
#             if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
#             if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
#             self.core.break_realtime()
#
#             ### one entry per herald
#             self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
#             self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
#             self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
#             self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
#             self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
#                                    self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
#             self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
#                                    self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
#             self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
#                                    self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
#             self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
#                                    self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
#             self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
#             self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
#             self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
#             self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
#             self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
#             self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
#             self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
#             self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)
#
#         ### The traces baked in the A5/A6 amplitudes at record time and the
#         ### loader may have run feedback since: restore the live ones while
#         ### the RF switches are off.
#         self.core.break_realtime()
#         self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
#         self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
#         self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
#         self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
#         delay(5 * us)
#
#         self.dds_GRIN2_Node1.sw.off()
#         self.dds_GRIN2_Node2.sw.off()
#         delay(0.1 * ms)
#
#         second_shot(self)
#
#         self.dds_AOM_A1_Node1.sw.off()
#         self.dds_AOM_A1_Node2.sw.off()
#         self.dds_AOM_A2_Node1.sw.off()
#         self.dds_AOM_A2_Node2.sw.off()
#         delay(5 * us)
#         self.dds_AOM_A3_Node1.sw.off()
#         self.dds_AOM_A3_Node2.sw.off()
#         self.dds_AOM_A4_Node1.sw.off()
#         self.dds_AOM_A4_Node2.sw.off()
#         delay(5 * us)
#         self.dds_AOM_A5_Node1.sw.off()
#         self.dds_AOM_A5_Node2.sw.off()
#         self.dds_AOM_A6_Node1.sw.off()
#         self.dds_AOM_A6_Node2.sw.off()
#         delay(0.1 * ms)
#
#         ### end_measurement writes this pass's readouts at the current index
#         ### and steps it; only a herald keeps the step, as in parity_11, so
#         ### n_measurements counts heralded events.
#         measurement_this_pass = self.measurement
#         end_measurement(self)
#         if not heralded:
#             self.measurement = measurement_this_pass
#
#         self.core.break_realtime()
#
#         ### only the passed checks: the loop exits on a failed one or a herald
#         for val in AllSPCMs_RO_atom_check_array[0:int(excitation_cycle / atom_check_every_n)]:
#             self.append_to_dataset('AllSPCMs_RO_atom_check', val)
#
#         self.append_to_dataset('n_photon_events', n_click_attempts)
#         self.append_to_dataset('n_excitation_cycles', excitation_cycle)
#         self.core.break_realtime()
#
#     self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
#     self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
#     self.append_to_dataset('n_passes_per_iteration', n_passes)


# 2026-11-10: simultaneous BA + post-loading MW DDS rearm
# Source: QuantumQuadrate/qn_artiq_routines, 20261020_GRIN_new_wiring
# Verified GitHub commit: 0bd3cfcfe338b2d04dac1156e9170e6f295bf1bf
# Target: subroutines/experiment_functions_two_nodes.py
# CURRENT GITHUB VERSION: replace the existing BA function and the existing
# Two_nodes_atom_atom_parity_experiment with these definitions; add the new
# rearm helper. Do NOT append duplicate definitions.
# Existing imports suffice. Mapping and alternating fluorescence are unchanged.
# Each node keeps its own calibrated settings; BA uses the existing single-node
# whole-chop rounding, not a newly truncated final chop.
# This is a local text delivery, not a repository push or a hardware-tested build.
# If you installed the earlier XX/four-point package, use the FOUR_POINT text
# instead; its shared kernel is patched and its phase controls are preserved.

@kernel
def record_chopped_blow_away_both_nodes(self):
    """Simultaneous BA with each node's independently calibrated settings.

    Both optical BA windows and both first FORT-off edges share one RTIO
    timestamp. Each node keeps its own duration, chop period, frequency,
    coil settings and light-disable flag. Preserve the single-node rounding:
    n_chop = round(t_blowaway / t_BA_chop_period), with effective duration
    n_chop * seconds_to_mu(t_BA_chop_period) and a 35% FORT-off fraction.

    Merge the two edge trains in time order instead of recording one entire
    train before the other. Each node shuts its BA light off at its own end
    and stays in its FORT. Restore RF settings only after BOTH nodes finish.
    This synchronizes programmed RTIO times; optical path / switch delays
    are not inferred from the excitation or photon timing offsets.
    """
    assert self.t_BA_chop_period_Node1 > 0.0, "Node1 BA period must be positive"
    assert self.t_BA_chop_period_Node2 > 0.0, "Node2 BA period must be positive"
    n_chop_Node1 = int(self.t_blowaway_Node1 / self.t_BA_chop_period_Node1 + 0.5)
    n_chop_Node2 = int(self.t_blowaway_Node2 / self.t_BA_chop_period_Node2 + 0.5)
    assert n_chop_Node1 >= 1, "t_blowaway_Node1 should be >= t_BA_chop_period_Node1"
    assert n_chop_Node2 >= 1, "t_blowaway_Node2 should be >= t_BA_chop_period_Node2"

    ### the FORT is off for 35% of each chop period, as in the single-node trace
    period_Node1_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node1)
    pulse_Node1_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node1 * 0.35)
    period_Node2_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node2)
    pulse_Node2_mu = self.core.seconds_to_mu(self.t_BA_chop_period_Node2 * 0.35)

    assert 0 < pulse_Node1_mu < period_Node1_mu, "Node1 BA chop is too short"
    assert 0 < pulse_Node2_mu < period_Node2_mu, "Node2 BA chop is too short"

    with self.core_dma.record("chopped_blow_away_both_nodes"):
        self.ttl_repump_switch_Node1.on()  ### Repump AOM OFF
        self.ttl_repump_switch_Node2.on()
        delay(5 * us)

        ### Blow-away coils on both nodes, loaded on one timestamp
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[0], self.AZ_bottom_volts_blowaway_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[1], -self.AZ_bottom_volts_blowaway_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[2], self.AX_volts_blowaway_Node1)
        self.zotino0_Node1.write_dac(self.coil_channels_Node1[3], self.AY_volts_blowaway_Node1)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[0], self.AZ_bottom_volts_blowaway_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[1], -self.AZ_bottom_volts_blowaway_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[2], self.AX_volts_blowaway_Node2)
        self.zotino0_Node2.write_dac(self.coil_channels_Node2[3], self.AY_volts_blowaway_Node2)
        delay(1.5 * us)
        self.zotino0_Node1.load()
        self.zotino0_Node2.load()

        delay(1 * ms)  ### Physical coil-relaxation time

        ### Configure the blow-away light on both nodes, with everything but A6 off
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_blowaway_Node1, amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_blowaway_Node2, amplitude=self.ampl_cooling_DP_MOT_Node2)
        delay(5 * us)
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        delay(5 * us)
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        ### Keep both BA beams dark during preparation, until the common start.
        self.dds_cooling_DP_Node1.sw.off()
        self.dds_cooling_DP_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)
        if not self.blowaway_light_off_Node1:
            self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=dB_to_V(-7.0))
        if not self.blowaway_light_off_Node2:
            self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=dB_to_V(-7.0))
        delay(5 * us)

        ### Event 2*i = FORT off, 2*i+1 = FORT on; final event = BA off.
        ### Include each node's stop as an event in the same time-ordered merge.
        start_mu = now_mu()
        next_Node1_mu = start_mu
        next_Node2_mu = start_mu
        edge_Node1 = 0
        edge_Node2 = 0
        stop_edge_Node1 = 2 * n_chop_Node1
        stop_edge_Node2 = 2 * n_chop_Node2

        while edge_Node1 <= stop_edge_Node1 or edge_Node2 <= stop_edge_Node2:
            if edge_Node1 > stop_edge_Node1:
                next_mu = next_Node2_mu
            elif edge_Node2 > stop_edge_Node2:
                next_mu = next_Node1_mu
            elif next_Node1_mu <= next_Node2_mu:
                next_mu = next_Node1_mu
            else:
                next_mu = next_Node2_mu
            at_mu(next_mu)

            if edge_Node1 <= stop_edge_Node1 and next_Node1_mu == next_mu:
                if edge_Node1 == 0 and not self.blowaway_light_off_Node1:
                    self.dds_AOM_A6_Node1.sw.on()
                    self.dds_cooling_DP_Node1.sw.on()

                if edge_Node1 == stop_edge_Node1:
                    self.dds_FORT_Node1.sw.on()
                    self.dds_cooling_DP_Node1.sw.off()
                    self.ttl_repump_switch_Node1.on()
                    self.dds_AOM_A6_Node1.sw.off()
                elif edge_Node1 % 2 == 0:
                    self.dds_FORT_Node1.sw.off()
                    next_Node1_mu += pulse_Node1_mu
                else:
                    self.dds_FORT_Node1.sw.on()
                    next_Node1_mu += period_Node1_mu - pulse_Node1_mu
                edge_Node1 += 1

            if edge_Node2 <= stop_edge_Node2 and next_Node2_mu == next_mu:
                if edge_Node2 == 0 and not self.blowaway_light_off_Node2:
                    self.dds_AOM_A6_Node2.sw.on()
                    self.dds_cooling_DP_Node2.sw.on()

                if edge_Node2 == stop_edge_Node2:
                    self.dds_FORT_Node2.sw.on()
                    self.dds_cooling_DP_Node2.sw.off()
                    self.ttl_repump_switch_Node2.on()
                    self.dds_AOM_A6_Node2.sw.off()
                elif edge_Node2 % 2 == 0:
                    self.dds_FORT_Node2.sw.off()
                    next_Node2_mu += pulse_Node2_mu
                else:
                    self.dds_FORT_Node2.sw.on()
                    next_Node2_mu += period_Node2_mu - pulse_Node2_mu
                edge_Node2 += 1

        ### The cursor is now at the later BA end; both FORTs are on.
        delay(5 * us)

        ### Restore the normal RF settings, as the single-node trace does
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_MOT_Node2)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)

@kernel
def rearm_parity_microwave_dds_both_nodes(self):
    """Restore MW DDS outputs after loading/feedback, with atomic MW gates closed.

    Like single-node parity, restore the RF switch state after EVERY loader
    call, including first-shot retries. Do not reset phase or set a shared
    frequency/power: the existing per-node MW11 setup remains authoritative.
    This helper runs before first_shot, never on the photon-to-mapping path.
    """
    self.ttl_microwave_switch_Node1.on()  # external MW gate BLOCKED
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(20 * us)
    self.dds_microwaves_Node1.sw.on()
    self.dds_microwaves_Node2.sw.on()
    delay(5 * us)

@kernel
def Two_nodes_atom_atom_ZZ_experiment(self):
    """Atom-atom parity: a two-photon herald, then each node's atom read out.

    Two-node counterpart of atom_photon_parity_11_AllSPCM_experiment
    (experiment_functions.py), built on Two_nodes_HOM_experiment's loop:

    1. Both nodes' 780 waveplates to target_780_HWP/QWP_NodeX (once per scan
       point). Scan target_780_HWP_Node1 and _Node2 as scan variables 1 and 2;
       pair_scan_sequences steps them together instead of over the grid.
    2. Feedback; both nodes' microwave and MW_RF DDS set up as in parity_11;
       the DMA traces recorded.
    3. Per measurement:
       a. load an atom in both nodes; first shot (the confirm loop, as in HOM)
       b. excitation cycles exactly as in Two_nodes_HOM_experiment: OP,
          n_excitation_attempts attempts with the shared HOM gate, recooling,
          the atom check every atom_check_every_n cycles. Any click ends the
          cycle's attempts: a herald (c), or with one, three or four SPCMs
          clicked, on to recooling, the atom check and the next pumping. The
          next attempt runs only after one with no click at all, so both
          nodes' atom-photon entanglement comes from the same attempt. Until
       c. a HERALD: exactly two of the four SPCMs click in one attempt. Then,
          with no resync between the photon reads and it, both nodes' parity
          mapping (record_parity_mapping_both_nodes) at herald +
          t_start_MW_mapping_mu_NodeX; the blow-away on both nodes
          (record_chopped_blow_away_both_nodes); the node-resolved
          alternating readout (two_node_alternating_windows), one count per
          node.
       d. second shot, end_measurement. The measurement index advances only on
          a herald, as in parity_11, so n_measurements is the number of
          heralded events per scan point.

    THE HERALD TIME. With D tuned for HOM both photons arrive together, but
    which click is which node's is unknown, so the mapping reference is the
    MEAN of the two click times: each node's mapping is then at most half the
    click separation (ns) off its single-node timing. Every detector pair
    heralds. The pair is recorded, so the analysis picks Psi- (H1V2, V1H2;
    SPCM0+SPCM1_OtherNode, SPCM1+SPCM0_OtherNode) or Psi+ (H1V1, H2V2) and can
    use the same-polarization pairs as a check.

    DATA, one entry per herald:
      SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton: 1.0 for the
        two detectors that heralded, else 0.0 (parity_11's one-hot, now
        two-hot)
      SPCM*_SinglePhoton_reduced_tStamps, reference_tStamps_t1: the four click
        times and t1 in seconds (-1.0 = no click), the HOM row format
      excitation_attempt_of_row: the heralding attempt within its cycle,
        0 = the first (since 2026-10-29)
      AllSPCMs_alternating_parity_RO_Node1/_Node2: each node's counts after the
        blow-away over n_alternating_RO_windows_per_node windows; compare
        counts / t_alternating_RO_exposure with alternating_shot_threshold
        _NodeX
      parity_angle_780_HWP/QWP_Node1/_Node2: the scan point's waveplate targets
    and per pass, heralded or not: n_photon_events (attempts with any click),
    n_excitation_cycles, AllSPCMs_RO_atom_check and everything end_measurement
    writes (AllSPCMs_RO1/RO2 among them). Per scan point: n_passes_per_iteration,
    the passes it took, by which the retention-and-loading applet groups the
    per-pass shots (n_measurements counts heralds here, not passes).
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP
    t_atom_check = self.t_SPCM_recool_and_shot
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    record_recooling_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = record_parity_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_parity_experiment: Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("recooling_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("parity_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        AllSPCMs_RO_atom_check_array = [0] * int(max_excitation_cycles / atom_check_every_n)
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; a two-photon coincidence heralds
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 2:
                    ### HERALD. Nothing between the photon reads and this
                    ### at_mu: no resync, no RPC, no input read. The mapping
                    ### lead (t_start_MW_mapping_mu) is the slack it has.
                    at_mu(click_sum_mu // 2 + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (one, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### recooling, the atom check and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            # ############################ recooling, both nodes
            # if do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0:
            #     ### The last attempt's photon reads return only ~1-2 us before
            #     ### this trace's first event (less after a click): 20 us lead.
            #     slack = now_mu() - self.core.get_rtio_counter_mu()
            #     if slack < 20000:
            #         delay_mu(20000 - slack)
            #     self.core_dma.playback_handle(recooling_handle)
            #     delay(5 * us)

            ############################# both atoms still there? every atom_check_every_n cycles
            if (excitation_cycle + 1) % atom_check_every_n == 0:
                self.core.break_realtime()
                self.zotino0_Node1.set_dac(
                    [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1, self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
                    channels=self.coil_channels_Node1)
                self.zotino0_Node2.set_dac(
                    [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2, self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
                    channels=self.coil_channels_Node2)
                delay(0.4 * ms)

                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[int(excitation_cycle / atom_check_every_n)] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

            ############################ recooling, both nodes
            if do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0:
                ### The last attempt's photon reads return only ~1-2 us before
                ### this trace's first event (less after a click): 20 us lead.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### only the passed checks: the loop exits on a failed one or a herald
        for val in AllSPCMs_RO_atom_check_array[0:int(excitation_cycle / atom_check_every_n)]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)




@kernel
def _record_atom_atom_phase_mapping_both_nodes(self) -> TInt64:
    """Record each node's original MW11 mapping followed by its own pi/2 analysis.

    The original ZZ recorder is left untouched. Here the RF DDS uses an explicit
    ABSOLUTE phase mode inside DMA. Node1's programmed phase is 0 turns;
    Node2's phase comes from the host-validated dummy_variable. MW retunes remain
    CONTINUOUS. All original lead times, FORT settings and relative timings
    are retained. This trace is re-recorded at EACH GVS phase point.
    Return the common playback lead in machine units.
    """
    lead_Node1 = int64(self.t_start_MW_mapping_mu_Node1)
    lead_Node2 = int64(self.t_start_MW_mapping_mu_Node2)
    lead = lead_Node1
    if lead_Node2 < lead:
        lead = lead_Node2
    pulse11_Node1 = self.core.seconds_to_mu(self.t_microwave_11_pulse_Node1)
    pulse11_Node2 = self.core.seconds_to_mu(self.t_microwave_11_pulse_Node2)

    if (self.stabilizer_FORT_Node1.amplitudes[2] <= 0.0
            or self.stabilizer_FORT_Node2.amplitudes[2] <= 0.0):
        raise ValueError("The FORT holding set point (amplitudes[2]) is set by "
                         "the feedback: run with enable_laser_feedback on, or "
                         "the parity mapping turns the FORTs off.")

    with self.core_dma.record("atom_atom_phase_mapping_both_nodes"):
        t0 = now_mu()

        ### Both FORTs to holding, each at its node's lead; the mapping
        ### starts 2 us after each set, as in the single-node trace
        at_mu(t0 + lead_Node1 - lead)
        self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                                amplitude=self.stabilizer_FORT_Node1.amplitudes[2])
        delay(2 * us)
        t_mapping_Node1 = now_mu()
        at_mu(t0 + lead_Node2 - lead)
        self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                                amplitude=self.stabilizer_FORT_Node2.amplitudes[2])
        delay(2 * us)
        t_mapping_Node2 = now_mu()

        ### the 1 -> 1 pulse on each node
        at_mu(t_mapping_Node1)
        self.ttl_microwave_switch_Node1.off()  ### lets the microwaves through
        at_mu(t_mapping_Node1 + pulse11_Node1)
        self.ttl_microwave_switch_Node1.on()  ### blocks them
        delay(2 * us)
        restore_Node1 = now_mu()
        at_mu(t_mapping_Node2)
        self.ttl_microwave_switch_Node2.off()
        at_mu(t_mapping_Node2 + pulse11_Node2)
        self.ttl_microwave_switch_Node2.on()
        delay(2 * us)
        restore_Node2 = now_mu()

        ### Equatorial analysis: retune to m11 and reset the RF phase 0.5 us after the
        ### 1 -> 1 pulse, then microwaves and RF together
        if self.t_MW_RF_pulse_Node1 > 0.0:
            at_mu(t_mapping_Node1 + 500 + pulse11_Node1)
            self.dds_microwaves_Node1.set(frequency=self.f_microwaves_m11_dds_Node1,
                                          amplitude=dB_to_V(self.p_microwaves_Node1),
                                          phase_mode=PHASE_MODE_CONTINUOUS)
            self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                                     amplitude=dB_to_V(self.p_MW_RF_dds_Node1),
                                     phase=self._atom_atom_phase_Node1,
                                     phase_mode=PHASE_MODE_ABSOLUTE)
            delay(2 * us)
            self.ttl_microwave_switch_Node1.off()
            self.dds_MW_RF_Node1.sw.on()
            delay(self.t_MW_RF_pulse_Node1)
            self.ttl_microwave_switch_Node1.on()
            self.dds_MW_RF_Node1.sw.off()
            delay(2 * us)
            restore_Node1 = now_mu()

        if self.t_MW_RF_pulse_Node2 > 0.0:
            at_mu(t_mapping_Node2 + 500 + pulse11_Node2)
            self.dds_microwaves_Node2.set(frequency=self.f_microwaves_m11_dds_Node2,
                                          amplitude=dB_to_V(self.p_microwaves_Node2),
                                          phase_mode=PHASE_MODE_CONTINUOUS)
            self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                                     amplitude=dB_to_V(self.p_MW_RF_dds_Node2),
                                     phase=self._atom_atom_phase_Node2,
                                     phase_mode=PHASE_MODE_ABSOLUTE)
            delay(2 * us)
            self.ttl_microwave_switch_Node2.off()
            self.dds_MW_RF_Node2.sw.on()
            delay(self.t_MW_RF_pulse_Node2)
            self.ttl_microwave_switch_Node2.on()
            self.dds_MW_RF_Node2.sw.off()
            delay(2 * us)
            restore_Node2 = now_mu()

        ### each FORT back to science 2 us after its node's last pulse
        at_mu(restore_Node1)
        self.dds_FORT_Node1.set(frequency=self.f_FORT_Node1,
                                amplitude=self.stabilizer_FORT_Node1.amplitudes[1])
        delay(1 * us)
        end_Node1 = now_mu()
        at_mu(restore_Node2)
        self.dds_FORT_Node2.set(frequency=self.f_FORT_Node2,
                                amplitude=self.stabilizer_FORT_Node2.amplitudes[1])
        delay(1 * us)
        end_Node2 = now_mu()

        if end_Node2 > end_Node1:
            at_mu(end_Node2)
        else:
            at_mu(end_Node1)

    return lead



@kernel
def _record_atom_atom_recooling_after_check_both_nodes(self):
    """Recool immediately AFTER a successful atom check, using its PGC field.

    The caller guarantees atom_check_every_n = recool_every_n_OP = 1.
    Atom check has already set both PGC coils and waited 0.4 ms before its
    fluorescence exposure. Do not write either coil DAC again here and do not
    add another 0.4 ms coil wait. Each node still switches its cooling DDS
    from its RO settings to its own PGC settings. Keep the original beam and
    repump switching, t_recooling duration, and FORT handling unchanged.
    The NEXT optical-pumping trace still sets the bias field and waits its
    calibrated t_OP_coil_relax_time. Never use this trace without a preceding
    successful PGC-field atom check.
    """
    t_recooling = self.t_recooling

    with self.core_dma.record("atom_atom_recooling_after_check_both_nodes"):
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_PGC_Node1, amplitude=self.ampl_cooling_DP_PGC_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_PGC_Node2, amplitude=self.ampl_cooling_DP_PGC_Node2)
        delay(5*us)

        self.dds_cooling_DP_Node1.sw.on()
        self.dds_cooling_DP_Node2.sw.on()
        self.ttl_repump_switch_Node1.off()
        self.ttl_repump_switch_Node2.off()

        ### fiber AOMs first: no light reaches an atom until its cooling DP opens
        self.dds_AOM_A1_Node1.sw.on()
        self.dds_AOM_A1_Node2.sw.on()
        self.dds_AOM_A2_Node1.sw.on()
        self.dds_AOM_A2_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.on()
        self.dds_AOM_A3_Node2.sw.on()
        self.dds_AOM_A4_Node1.sw.on()
        self.dds_AOM_A4_Node2.sw.on()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.on()
            self.dds_AOM_A6_Node1.sw.on()
        else:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.on()
            self.dds_AOM_A6_Node2.sw.on()
        else:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### RECOOLING STARTS HERE -- one timestamp, both nodes
        delay(t_recooling)

        ### ... AND ENDS HERE -- one timestamp, both nodes
        self.dds_cooling_DP_Node1.sw.off()
        self.dds_cooling_DP_Node2.sw.off()
        self.ttl_repump_switch_Node1.on()
        self.ttl_repump_switch_Node2.on()
        delay(5 * us)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()



@kernel
def _run_atom_atom_phase_scan_latest_ZZ(self):
    """Latest-ZZ acquisition loop, with equatorial analysis and per-herald phase.

    Preserves loading/rearm, calibrated per-node MW11, simultaneous independent
    BA trains, alternating node-resolved readout, and any-click attempt stop.
    Every non-herald cycle does atom check, then (if both atoms remain) recooling.
    Only the atom check writes the PGC coils; recooling reuses that field.
    All DMA traces are recorded per scan point before ANY handles are obtained.
    Host entry point: Two_nodes_atom_atom_parity_experiment (do not call this
    kernel directly, since the host validates and initializes phase metadata).
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = 1  # fixed for this experiment
    recool_every_n_OP = 1  # fixed for this experiment
    t_atom_check = self.t_SPCM_recool_and_shot
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    _record_atom_atom_recooling_after_check_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = _record_atom_atom_phase_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_parity_experiment (phase scan): Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("atom_atom_recooling_after_check_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("atom_atom_phase_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        AllSPCMs_RO_atom_check_array = [0] * int(max_excitation_cycles / atom_check_every_n)
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; a two-photon coincidence heralds
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 2:
                    ### HERALD. Nothing between the photon reads and this
                    ### at_mu: no resync, no RPC, no input read. The mapping
                    ### lead (t_start_MW_mapping_mu) is the slack it has.
                    at_mu(click_sum_mu // 2 + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (one, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### the atom check, recooling and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            ############################# both atoms still there? every atom_check_every_n cycles
            if (excitation_cycle + 1) % atom_check_every_n == 0:
                self.core.break_realtime()
                self.zotino0_Node1.set_dac(
                    [self.AZ_bottom_volts_PGC_Node1, -self.AZ_bottom_volts_PGC_Node1, self.AX_volts_PGC_Node1, self.AY_volts_PGC_Node1],
                    channels=self.coil_channels_Node1)
                self.zotino0_Node2.set_dac(
                    [self.AZ_bottom_volts_PGC_Node2, -self.AZ_bottom_volts_PGC_Node2, self.AX_volts_PGC_Node2, self.AY_volts_PGC_Node2],
                    channels=self.coil_channels_Node2)
                delay(0.4 * ms)

                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[int(excitation_cycle / atom_check_every_n)] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

            ############################ recooling, both nodes
            if do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0:
                ### The last attempt's photon reads return only ~1-2 us before
                ### this trace's first event (less after a click): 20 us lead.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

            ### Actual programmed analysis settings, one row per two-click herald.
            self.append_to_dataset('parity_MW_RF_phase_turns_Node1', self._atom_atom_phase_Node1)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node1', self.t_MW_RF_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node1', self.t_MW_RF_pi_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_phase_turns_Node2', self._atom_atom_phase_Node2)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node2', self.t_MW_RF_pulse_Node2)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node2', self.t_MW_RF_pi_pulse_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### only the passed checks: the loop exits on a failed one or a herald
        for val in AllSPCMs_RO_atom_check_array[0:int(excitation_cycle / atom_check_every_n)]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)



def Two_nodes_atom_atom_parity_experiment(self):
    """Four-point atomic parity; host entry point called by the existing GVS.

    Append-only interface: scan the EXISTING dummy_variable in turns.
    Node1 RF phase is fixed at 0; Node2 RF phase is dummy_variable.
    Use [0.0, 0.25, 0.5, 0.75], not [0, 90, 180, 270].
    Both analysis pulses are half their own calibrated MW/RF pi time.
    Both check/recooling intervals are forced to one in the kernel as well.
    Do not add @kernel here: validation and metadata initialization are host-side.
    """
    import math

    phase2 = float(self.dummy_variable)
    if not math.isfinite(phase2) or not 0.0 <= phase2 < 1.0:
        raise ValueError("dummy_variable is Node2 RF phase in TURNS: "
                         "use 0, 0.25, 0.5, 0.75, not degrees.")
    # Existing GVS resolves these names before calling the host entry point.
    if getattr(self, "scan_variable1", None) not in (None, "dummy_variable"):
        raise ValueError("For this entry point scan dummy_variable only.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("Leave scan_variable2_name empty for the four-point scan.")

    pi1 = float(self.t_MW_RF_pi_pulse_Node1)
    pi2 = float(self.t_MW_RF_pi_pulse_Node2)
    if (not math.isfinite(pi1) or pi1 <= 0.0
            or not math.isfinite(pi2) or pi2 <= 0.0):
        raise ValueError("Calibrate positive t_MW_RF_pi_pulse_Node1 and Node2 first.")
    pulse1, pulse2 = 0.5 * pi1, 0.5 * pi2
    if (self.core.seconds_to_mu(pulse1) <= 0
            or self.core.seconds_to_mu(pulse2) <= 0):
        raise ValueError("Each pi/2 analysis pulse must span at least one machine unit.")
    cooling = float(self.t_recooling)
    if not math.isfinite(cooling) or cooling <= 0.0:
        raise ValueError("This experiment requires t_recooling > 0: recooling follows every passed atom check.")

    metadata = (
        "parity_MW_RF_phase_turns_Node1", "parity_MW_RF_phase_turns_Node2",
        "parity_MW_RF_pulse_s_Node1", "parity_MW_RF_pulse_s_Node2",
        "parity_MW_RF_pi_pulse_s_Node1", "parity_MW_RF_pi_pulse_s_Node2",
    )
    # These existing angle lists have NO leading dummy row in the current Base.
    # Using their length distinguishes a new run/retry from the next scan point.
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        # Reset stale master-side phase arrays from any earlier RID as well.
        # Do not change Base or the experiment-variable catalog for this version.
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            value = self.get_dataset(key, default=None, archive=False)
            if value is None or len(value) != n_before:
                raise ValueError("Per-herald phase metadata is absent or misaligned: " + key)

    settings = {
        "t_MW_RF_pulse_Node1": pulse1,
        "t_MW_RF_pulse_Node2": pulse2,
        "atom_check_every_n": 1,
        "recool_every_n_OP": 1,
    }
    saved = {key: getattr(self, key) for key in settings}
    # Private, run-local inputs to the kernel/recorder; not persistent variables.
    self._atom_atom_phase_Node1 = 0.0
    self._atom_atom_phase_Node2 = phase2
    try:
        for key, value in settings.items():
            setattr(self, key, value)
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        for key, value in (
            ("atom_check_every_n_two_nodes", 1),
            ("recool_every_n_OP_two_nodes", 1),
            ("phase_MW_RF_turns_Node1", 0.0),
            ("phase_MW_RF_turns_Node2", phase2),
            ("atomic_parity_basis", "equatorial_phase_scan"),
            ("atomic_parity_phase_source", "dummy_variable_in_turns"),
            ("atomic_parity_code_version", "20261110_latest_ZZ_append_only_v1"),
            ("atomic_parity_base_commit", "84332ec15c6c21265b8346c84cea18aa656b1401"),
            ("recooling_reuses_atom_check_PGC_field", True),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        # Scalars describe the last point. The kernel appends all six fields
        # above per herald AFTER BA and fluorescence, never on the herald path.
        _run_atom_atom_phase_scan_latest_ZZ(self)
    except _AtomAtomPhaseRTIOUnderflow:
        # GVS snapshots list datasets BEFORE entering this function. During
        # the first point these six arrays did not exist at that snapshot,
        # so GVS alone cannot roll them back. Trim them here to the matching
        # pre-point herald length; GVS rolls back the original herald arrays.
        # On later points this is also safe: GVS sees arrays already trimmed.
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
        raise
    finally:
        # Do not make pi/2 pulses or the forced intervals new live defaults.
        for key, value in saved.items():
            setattr(self, key, value)


# UPDATED COMPLETE APPEND BLOCK: independent maintenance + per-herald cycle logging.
# Paste at the END of subroutines/experiment_functions_two_nodes.py.
# If you already pasted the previous 20261111 maintenance block, replace that
# whole block with this one.
# No Base/GVS edits. Your restored record_recooling_both_nodes remains untouched.
# Public experiment names of this block (renamed 2026-11-14; user: a new version
# gets a suffix, it does not duplicate a name): Two_nodes_atom_atom_ZZ_2_experiment
# and Two_nodes_atom_atom_parity_2_experiment (its kernel is
# _run_atom_atom_phase_scan_latest_ZZ_2). The earlier definitions above keep
# Two_nodes_atom_atom_ZZ_experiment, Two_nodes_atom_atom_parity_experiment and
# _run_atom_atom_phase_scan_latest_ZZ. ZZ_2 uses a host wrapper for metadata.
# excitation_cycle_of_row: 0 = FIRST cycle; 1 = SECOND, etc., reset each pass.
# Analysis displays cycle_number = excitation_cycle_of_row + 1.
# Unlike legacy readout arrays, new metadata arrays have NO leading dummy row.
# Also log both actual maintenance intervals on every completed herald row.
# The herald-to-mapping timing and the 30/1 maintenance behavior are unchanged.
# New-run data only: do not infer these cycle indices for older HDF5 files.

@kernel
def _atom_atom_prepare_PGC_field_both_nodes(self):
    """Enter each node's PGC field once before a maintenance block.

    Caller supplies RTIO slack and has ended the excitation attempts.
    Both DACs load together; preserve the existing 0.4 ms PGC settling time.
    Cooling DDS frequency/amplitude are set by the subsequent light trace or
    atom-check block. This helper never runs on the herald-to-mapping path.
    """
    self.dds_cooling_DP_Node1.sw.off()
    self.dds_cooling_DP_Node2.sw.off()
    self.ttl_repump_switch_Node1.on()
    self.ttl_repump_switch_Node2.on()
    delay(5 * us)

    self.zotino0_Node1.write_dac(self.coil_channels_Node1[0], self.AZ_bottom_volts_PGC_Node1)
    self.zotino0_Node1.write_dac(self.coil_channels_Node1[1], -self.AZ_bottom_volts_PGC_Node1)
    self.zotino0_Node1.write_dac(self.coil_channels_Node1[2], self.AX_volts_PGC_Node1)
    self.zotino0_Node1.write_dac(self.coil_channels_Node1[3], self.AY_volts_PGC_Node1)
    self.zotino0_Node2.write_dac(self.coil_channels_Node2[0], self.AZ_bottom_volts_PGC_Node2)
    self.zotino0_Node2.write_dac(self.coil_channels_Node2[1], -self.AZ_bottom_volts_PGC_Node2)
    self.zotino0_Node2.write_dac(self.coil_channels_Node2[2], self.AX_volts_PGC_Node2)
    self.zotino0_Node2.write_dac(self.coil_channels_Node2[3], self.AY_volts_PGC_Node2)
    delay(1.5 * us)
    self.zotino0_Node1.load()
    self.zotino0_Node2.load()
    delay(0.4 * ms)



@kernel
def _record_atom_atom_recooling_light_both_nodes(self):
    """Record atom-atom recooling light at each node's calibrated PGC DDS setting.

    The acquisition loop first calls _atom_atom_prepare_PGC_field_both_nodes.
    This trace can then run before an atom check and after a passed check,
    without rewriting coils or waiting for them twice. Shared t_recooling
    controls the light duration. FORT handling is unchanged.
    """
    t_recooling = self.t_recooling

    with self.core_dma.record("atom_atom_recooling_light_both_nodes"):
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_PGC_Node1, amplitude=self.ampl_cooling_DP_PGC_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_PGC_Node2, amplitude=self.ampl_cooling_DP_PGC_Node2)

        ### fiber AOMs first: no light reaches an atom until its cooling DP opens
        self.dds_AOM_A1_Node1.sw.on()
        self.dds_AOM_A1_Node2.sw.on()
        self.dds_AOM_A2_Node1.sw.on()
        self.dds_AOM_A2_Node2.sw.on()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.on()
        self.dds_AOM_A3_Node2.sw.on()
        self.dds_AOM_A4_Node1.sw.on()
        self.dds_AOM_A4_Node2.sw.on()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.on()
            self.dds_AOM_A6_Node1.sw.on()
        else:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.on()
            self.dds_AOM_A6_Node2.sw.on()
        else:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### RECOOLING STARTS HERE -- one timestamp, both nodes
        self.dds_cooling_DP_Node1.sw.on()
        self.dds_cooling_DP_Node2.sw.on()
        self.ttl_repump_switch_Node1.off()
        self.ttl_repump_switch_Node2.off()

        delay(t_recooling)

        ### ... AND ENDS HERE -- one timestamp, both nodes
        self.dds_cooling_DP_Node1.sw.off()
        self.dds_cooling_DP_Node2.sw.off()
        self.ttl_repump_switch_Node1.on()
        self.ttl_repump_switch_Node2.on()
        delay(5 * us)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()



@kernel
def _run_atom_atom_ZZ_with_cycle_log(self):
    """Atom-atom parity: a two-photon herald, then each node's atom read out.

    Two-node counterpart of atom_photon_parity_11_AllSPCM_experiment
    (experiment_functions.py), built on Two_nodes_HOM_experiment's loop:

    1. Both nodes' 780 waveplates to target_780_HWP/QWP_NodeX (once per scan
       point). Scan target_780_HWP_Node1 and _Node2 as scan variables 1 and 2;
       pair_scan_sequences steps them together instead of over the grid.
    2. Feedback; both nodes' microwave and MW_RF DDS set up as in parity_11;
       the DMA traces recorded.
    3. Per measurement:
       a. load an atom in both nodes; first shot (the confirm loop, as in HOM)
       b. excitation cycles exactly as in Two_nodes_HOM_experiment: OP,
          n_excitation_attempts attempts with the shared HOM gate, recooling,
          the atom check every atom_check_every_n cycles. Any click ends the
          cycle's attempts: a herald (c), or with one, three or four SPCMs
          clicked, on to recooling, the atom check and the next pumping. The
          next attempt runs only after one with no click at all, so both
          nodes' atom-photon entanglement comes from the same attempt. Until
       c. a HERALD: exactly two of the four SPCMs click in one attempt. Then,
          with no resync between the photon reads and it, both nodes' parity
          mapping (record_parity_mapping_both_nodes) at herald +
          t_start_MW_mapping_mu_NodeX; the blow-away on both nodes
          (record_chopped_blow_away_both_nodes); the node-resolved
          alternating readout (two_node_alternating_windows), one count per
          node.
       d. second shot, end_measurement. The measurement index advances only on
          a herald, as in parity_11, so n_measurements is the number of
          heralded events per scan point.

    THE HERALD TIME. With D tuned for HOM both photons arrive together, but
    which click is which node's is unknown, so the mapping reference is the
    MEAN of the two click times: each node's mapping is then at most half the
    click separation (ns) off its single-node timing. Every detector pair
    heralds. The pair is recorded, so the analysis picks Psi- (H1V2, V1H2;
    SPCM0+SPCM1_OtherNode, SPCM1+SPCM0_OtherNode) or Psi+ (H1V1, H2V2) and can
    use the same-polarization pairs as a check.

    MAINTENANCE, only after a non-herald cycle:
      - recool every recool_every_n_OP cycles, at each node's PGC field/DDS;
      - atom check every atom_check_every_n cycles;
      - a passed check gets an additional recooling pulse; a failed check exits.
    Both blocks share one PGC-coil transition when their schedules coincide.
    The next OP trace sets the OP field and waits t_OP_coil_relax_time.
    For ZZ, keep t_MW_RF_pulse_Node1/Node2 at zero as before.

    CYCLE METADATA, unseeded and aligned one-to-one with completed heralds:
      excitation_cycle_of_row: zero-based cycle since this pass's initial check;
      atom_check_every_n_of_row / recool_every_n_OP_of_row: actual intervals.
    Use the public host wrapper Two_nodes_atom_atom_ZZ_2_experiment for seeding
    and first-point RTIO rollback of these new datasets.

    DATA, one entry per herald:
      SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton: 1.0 for the
        two detectors that heralded, else 0.0 (parity_11's one-hot, now
        two-hot)
      SPCM*_SinglePhoton_reduced_tStamps, reference_tStamps_t1: the four click
        times and t1 in seconds (-1.0 = no click), the HOM row format
      excitation_attempt_of_row: the heralding attempt within its cycle,
        0 = the first (since 2026-10-29)
      AllSPCMs_alternating_parity_RO_Node1/_Node2: each node's counts after the
        blow-away over n_alternating_RO_windows_per_node windows; compare
        counts / t_alternating_RO_exposure with alternating_shot_threshold
        _NodeX
      parity_angle_780_HWP/QWP_Node1/_Node2: the scan point's waveplate targets
    and per pass, heralded or not: n_photon_events (attempts with any click),
    n_excitation_cycles, AllSPCMs_RO_atom_check and everything end_measurement
    writes (AllSPCMs_RO1/RO2 among them). Per scan point: n_passes_per_iteration,
    the passes it took, by which the retention-and-loading applet groups the
    per-pass shots (n_measurements counts heralds here, not passes).
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP
    if (atom_check_every_n < 1 or int(atom_check_every_n) != atom_check_every_n
            or recool_every_n_OP < 1 or int(recool_every_n_OP) != recool_every_n_OP):
        raise ValueError("Atom-check and recooling intervals must be positive integers.")
    if max_excitation_cycles < 1:
        raise ValueError("max_excitation_cycles must be positive.")
    t_atom_check = self.t_SPCM_recool_and_shot
    if t_atom_check <= 0.0:
        raise ValueError("Atom-check exposure must be positive.")
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    _record_atom_atom_recooling_light_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = record_parity_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_ZZ_2_experiment: Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("atom_atom_recooling_light_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("parity_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        # At least one slot keeps the kernel list typed if checks are farther
        # apart than this pass's cycle limit. Only completed, passed checks are saved.
        AllSPCMs_RO_atom_check_array = [0] * max(1, int(max_excitation_cycles / atom_check_every_n))
        n_passed_atom_checks = 0
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; a two-photon coincidence heralds
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 2:
                    ### HERALD. Nothing between the photon reads and this
                    ### at_mu: no resync, no RPC, no input read. The mapping
                    ### lead (t_start_MW_mapping_mu) is the slack it has.
                    at_mu(click_sum_mu // 2 + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (one, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### recooling, the atom check and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            ### Independent schedules; cycle numbers here are one-based.
            recooling_due = do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0
            atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0
            if recooling_due or atom_check_due:
                self.core.break_realtime()
                _atom_atom_prepare_PGC_field_both_nodes(self)

            ### 1. Periodic recooling, independently of atom checking.
            if recooling_due:
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            ### 2. Periodic atom check. PGC coils are already settled above.
            if atom_check_due:
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[n_passed_atom_checks] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break
                n_passed_atom_checks += 1

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

                ### 3. A passed check always gets recooling when enabled,
                ### even if the regular recooling schedule was not due.
                ### On coincident schedules, this is deliberately a SECOND
                ### pulse: regular recool -> check -> post-check recool.
                ### The check left the PGC coils unchanged; only DDS settings
                ### switch from each node's RO settings back to its PGC values.
                if do_recooling:
                    self.core_dma.playback_handle(recooling_handle)
                    delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            # New metadata has NO leading dummy row. Cycle index is zero-based:
            # 0 = first excitation cycle after this pass's loading/first-shot stage.
            # Append only after completed atomic readout, beside the same herald row.
            self.append_to_dataset('excitation_cycle_of_row', excitation_cycle)
            self.append_to_dataset('atom_check_every_n_of_row', atom_check_every_n)
            self.append_to_dataset('recool_every_n_OP_of_row', recool_every_n_OP)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### Save exactly the passed checks, including a passed final-cycle
        ### check. Do not infer their count from the zero-based cycle index.
        for val in AllSPCMs_RO_atom_check_array[0:n_passed_atom_checks]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)



def Two_nodes_atom_atom_ZZ_2_experiment(self):
    """ZZ host entry: initialize cycle metadata, then run the unchanged ZZ sequence.

    Do not decorate this wrapper with @kernel. GVS already supports host entry
    points (as used by four-point parity). New arrays contain no dummy row.
    Keep both t_MW_RF_pulse_NodeX at zero for a ZZ measurement.
    """
    metadata = ("excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row")
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            values = self.get_dataset(key, default=None, archive=False)
            if values is None or len(values) != n_before:
                raise ValueError("Per-herald cycle metadata is absent or misaligned: " + key)
    self.set_dataset("excitation_cycle_index_base", 0, broadcast=False, persist=False, archive=True)
    self.set_dataset("atom_atom_cycle_log_version", "20261111_v2_unseeded",
                     broadcast=False, persist=False, archive=True)
    self.set_dataset("atom_atom_maintenance_order", "periodic_recool_then_check_then_recool_if_passed",
                     broadcast=False, persist=False, archive=True)
    try:
        _run_atom_atom_ZZ_with_cycle_log(self)
    except _AtomAtomPhaseRTIOUnderflow:
        # GVS rolls back arrays present before it called this wrapper. These
        # new arrays may not have existed at that snapshot on the first point.
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
        raise


@kernel
def _run_atom_atom_phase_scan_latest_ZZ_2(self):
    """Four-point acquisition with independent maintenance intervals.

    After a non-herald cycle: periodic recooling first; periodic atom check
    second; if the check passes, recool again. A failed check exits this pass.
    Both intervals come from the configured two-node settings, not constants.
    PGC coils are loaded once whenever either maintenance block is due.
    Preserves the original mapping, per-herald phases, MW rearm, concurrent
    node-specific BA, alternating fluorescence and any-click attempt stop.
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP
    if (atom_check_every_n < 1 or int(atom_check_every_n) != atom_check_every_n
            or recool_every_n_OP < 1 or int(recool_every_n_OP) != recool_every_n_OP):
        raise ValueError("Atom-check and recooling intervals must be positive integers.")
    if max_excitation_cycles < 1:
        raise ValueError("max_excitation_cycles must be positive.")
    t_atom_check = self.t_SPCM_recool_and_shot
    if t_atom_check <= 0.0:
        raise ValueError("Atom-check exposure must be positive.")
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    _record_atom_atom_recooling_light_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = _record_atom_atom_phase_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_parity_2_experiment (phase scan): Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("atom_atom_recooling_light_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("atom_atom_phase_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        # At least one slot keeps the kernel list typed if checks are farther
        # apart than this pass's cycle limit. Only completed, passed checks are saved.
        AllSPCMs_RO_atom_check_array = [0] * max(1, int(max_excitation_cycles / atom_check_every_n))
        n_passed_atom_checks = 0
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; a two-photon coincidence heralds
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 2:
                    ### HERALD. Nothing between the photon reads and this
                    ### at_mu: no resync, no RPC, no input read. The mapping
                    ### lead (t_start_MW_mapping_mu) is the slack it has.
                    at_mu(click_sum_mu // 2 + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (one, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### the atom check, recooling and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            ### Independent schedules; cycle numbers here are one-based.
            recooling_due = do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0
            atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0
            if recooling_due or atom_check_due:
                self.core.break_realtime()
                _atom_atom_prepare_PGC_field_both_nodes(self)

            ### 1. Periodic recooling, independently of atom checking.
            if recooling_due:
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            ### 2. Periodic atom check. PGC coils are already settled above.
            if atom_check_due:
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[n_passed_atom_checks] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break
                n_passed_atom_checks += 1

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

                ### 3. A passed check always gets recooling when enabled,
                ### even if the regular recooling schedule was not due.
                ### On coincident schedules, this is deliberately a SECOND
                ### pulse: regular recool -> check -> post-check recool.
                ### The check left the PGC coils unchanged; only DDS settings
                ### switch from each node's RO settings back to its PGC values.
                if do_recooling:
                    self.core_dma.playback_handle(recooling_handle)
                    delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            # New metadata has NO leading dummy row. Cycle index is zero-based:
            # 0 = first excitation cycle after this pass's loading/first-shot stage.
            # Append only after completed atomic readout, beside the same herald row.
            self.append_to_dataset('excitation_cycle_of_row', excitation_cycle)
            self.append_to_dataset('atom_check_every_n_of_row', atom_check_every_n)
            self.append_to_dataset('recool_every_n_OP_of_row', recool_every_n_OP)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

            ### Actual programmed analysis settings, one row per two-click herald.
            self.append_to_dataset('parity_MW_RF_phase_turns_Node1', self._atom_atom_phase_Node1)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node1', self.t_MW_RF_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node1', self.t_MW_RF_pi_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_phase_turns_Node2', self._atom_atom_phase_Node2)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node2', self.t_MW_RF_pulse_Node2)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node2', self.t_MW_RF_pi_pulse_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### Save exactly the passed checks, including a passed final-cycle
        ### check. Do not infer their count from the zero-based cycle index.
        for val in AllSPCMs_RO_atom_check_array[0:n_passed_atom_checks]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)



def Two_nodes_atom_atom_parity_2_experiment(self):
    """Four-point atomic parity; host entry point called by the existing GVS.

    Append-only interface: scan the EXISTING dummy_variable in turns.
    Node1 RF phase is fixed at 0; Node2 RF phase is dummy_variable.
    Use [0.0, 0.25, 0.5, 0.75], not [0, 90, 180, 270].
    Both analysis pulses are half their own calibrated MW/RF pi time.
    Atom-check and recooling intervals use the configured two-node settings.
    Do not add @kernel here: validation and metadata initialization are host-side.
    """
    import math

    phase2 = float(self.dummy_variable)
    if not math.isfinite(phase2) or not 0.0 <= phase2 < 1.0:
        raise ValueError("dummy_variable is Node2 RF phase in TURNS: "
                         "use 0, 0.25, 0.5, 0.75, not degrees.")
    # Existing GVS resolves these names before calling the host entry point.
    if getattr(self, "scan_variable1", None) not in (None, "dummy_variable"):
        raise ValueError("For this entry point scan dummy_variable only.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("Leave scan_variable2_name empty for the four-point scan.")

    pi1 = float(self.t_MW_RF_pi_pulse_Node1)
    pi2 = float(self.t_MW_RF_pi_pulse_Node2)
    if (not math.isfinite(pi1) or pi1 <= 0.0
            or not math.isfinite(pi2) or pi2 <= 0.0):
        raise ValueError("Calibrate positive t_MW_RF_pi_pulse_Node1 and Node2 first.")
    pulse1, pulse2 = 0.5 * pi1, 0.5 * pi2
    if (self.core.seconds_to_mu(pulse1) <= 0
            or self.core.seconds_to_mu(pulse2) <= 0):
        raise ValueError("Each pi/2 analysis pulse must span at least one machine unit.")
    for name in ("atom_check_every_n", "recool_every_n_OP"):
        interval = float(getattr(self, name))
        if not math.isfinite(interval) or interval < 1 or int(interval) != interval:
            raise ValueError(name + " must be a positive integer.")
    cooling = float(self.t_recooling)
    if not math.isfinite(cooling) or cooling <= 0.0:
        raise ValueError("This experiment requires t_recooling > 0: recooling follows every passed atom check.")

    metadata = (
        "excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row",
        "parity_MW_RF_phase_turns_Node1", "parity_MW_RF_phase_turns_Node2",
        "parity_MW_RF_pulse_s_Node1", "parity_MW_RF_pulse_s_Node2",
        "parity_MW_RF_pi_pulse_s_Node1", "parity_MW_RF_pi_pulse_s_Node2",
    )
    # These existing angle lists have NO leading dummy row in the current Base.
    # Using their length distinguishes a new run/retry from the next scan point.
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        # Reset stale master-side phase arrays from any earlier RID as well.
        # Do not change Base or the experiment-variable catalog for this version.
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            value = self.get_dataset(key, default=None, archive=False)
            if value is None or len(value) != n_before:
                raise ValueError("Per-herald phase/cycle metadata is absent or misaligned: " + key)

    settings = {
        "t_MW_RF_pulse_Node1": pulse1,
        "t_MW_RF_pulse_Node2": pulse2,
    }
    saved = {key: getattr(self, key) for key in settings}
    # Private, run-local inputs to the kernel/recorder; not persistent variables.
    self._atom_atom_phase_Node1 = 0.0
    self._atom_atom_phase_Node2 = phase2
    try:
        for key, value in settings.items():
            setattr(self, key, value)
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        for key, value in (
            ("atom_check_every_n_two_nodes", int(self.atom_check_every_n)),
            ("recool_every_n_OP_two_nodes", int(self.recool_every_n_OP)),
            ("phase_MW_RF_turns_Node1", 0.0),
            ("phase_MW_RF_turns_Node2", phase2),
            ("atomic_parity_basis", "equatorial_phase_scan"),
            ("atomic_parity_phase_source", "dummy_variable_in_turns"),
            ("atomic_parity_code_version", "20261111_independent_maintenance_cycle_log_v2"),
            ("atomic_parity_base_commit", "fa70fe4478c17c895852f74dd19a4cbb58da54d7"),
            ("recooling_reuses_atom_check_PGC_field", True),
            ("atom_atom_maintenance_order", "periodic_recool_then_check_then_recool_if_passed"),
            ("atom_atom_PGC_settle_s", 0.4 * ms),
            ("excitation_cycle_index_base", 0),
            ("atom_atom_cycle_log_version", "20261111_v2_unseeded"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        # Scalars describe the last point. The kernel appends all metadata fields
        # above per herald AFTER BA and fluorescence, never on the herald path.
        _run_atom_atom_phase_scan_latest_ZZ_2(self)
    except _AtomAtomPhaseRTIOUnderflow:
        # GVS snapshots list datasets BEFORE entering this function. During
        # the first point these arrays did not exist at that snapshot,
        # so GVS alone cannot roll them back. Trim them here to the matching
        # pre-point herald length; GVS rolls back the original herald arrays.
        # On later points this is also safe: GVS sees arrays already trimmed.
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
        raise
    finally:
        # Do not make the temporary pi/2 pulse durations new live defaults.
        for key, value in saved.items():
            setattr(self, key, value)


# 2026-11-16 ZZ_3 APPEND BLOCK: Two_nodes_atom_atom_ZZ_3_experiment.
# User 2026-11-16 01:19: "modify ZZ experiment so that it mimics what parity11
# does - to reset the coils". Two_nodes_atom_atom_ZZ_2_experiment with a
# parity_11 coil reset after every non-herald excitation cycle (see the kernel
# docstring); every dataset and the per-herald cycle metadata are ZZ_2's, and
# ZZ_2 above is left unchanged. New version = new name (user, 2026-11-14).
#
# parity_11 (atom_photon_parity_11_AllSPCM_experiment) runs ONE excitation cycle
# per pass, so between two of its O.P. traces the coils sit at the PGC set from
# second_shot's coil load to the next pass's O.P. trace (experiment_functions.py,
# non-herald pass, recycled atom):
#   second_shot 1 + 0.1 + 0.1 ms, t_SPCM_second_shot, 0.1 ms + 10 us   1.31 ms
#   1 ms (6946), end_measurement 10 x 1 ms, 5 ms (6958), 1 ms (6961)    17 ms
#   1 ms (6731), loader recycle 0.1 + 0.4 + 0.1 ms, t_PGC_after_loading
#   (0.6 ms on Node1; Node2's is 1.0 ms, 0.4 ms more)                  2.2 ms
#   1 ms + 20 us (6747-6749), first_shot 0.1 + 0.1 ms, t_SPCM_first_shot,
#   0.1 ms + 10 us, 10 + 10 + 4 x 5 us (6790-6811), 1 ms (6816)         2.37 ms
#   = 22.9 ms + t_SPCM_first_shot + t_SPCM_second_shot as programmed (Node1);
#   the break_realtime after first_shot (6775) and end_measurement's RPCs add
#   to it: 41301's pass rate (3814 s, 36168 passes) gives ~43-46 ms.
# RID 41301 (Node1 QWP 73, a 0.961, 10 ms shots): 42.9 ms. ZZ_2 at check 1,
# recool 1 and a 20 ms check: ~21.9 ms. ZZ_3_COIL_RESET_DWELL is 41301's dwell,
# in s. For parity_11 at this run's own shot lengths it would be
# 22.9e-3 + t_SPCM_first_shot + t_SPCM_second_shot (62.9 ms at 20 ms shots,
# ~20 ms more per cycle). Node2's coil-memory model (MW11_COIL_MEMORY_* in
# experiment_functions.py, tau_slow 15.2 ms) gives ~5 kHz of f11 shift for ZZ_2
# at check 1, ~1.3-1.5 kHz at 42.9 ms and ~0.4 kHz at 62.9 ms; Node1's coil
# memory is not measured (its constants are 0.0). This resets the coil history
# only: the light history between cycles stays ZZ_2's (one 20 ms check plus
# recooling, against parity_11's two readouts).
ZZ_3_COIL_RESET_DWELL = 42.9e-3

@kernel
def _run_atom_atom_ZZ_3_with_cycle_log(self):
    """Atom-atom ZZ with a parity_11 coil reset between excitation cycles (ZZ_3).

    Two_nodes_atom_atom_ZZ_2_experiment's kernel (_run_atom_atom_ZZ_with_cycle_log)
    with one change, after every non-herald cycle (user, 2026-11-16: "modify ZZ
    experiment so that it mimics what parity11 does - to reset the coils").

    COIL RESET. parity_11 runs one excitation cycle per pass, so before each of
    its O.P. traces the coils have sat at the PGC set for ZZ_3_COIL_RESET_DWELL
    (42.9 ms in RID 41301, see the constant above), and after its excitation
    they stay 1 ms more at the O.P. set (experiment_functions.py 6940). ZZ_2
    between cycles: ~0.14 ms more at O.P., then PGC for t_SPCM_recool_and_shot
    + ~1.9 ms (~21.9 ms with a 20 ms check). ZZ_3, after every non-herald cycle:
      a. 1 ms more at the O.P. field;
      b. the PGC coils on both nodes, every cycle (ZZ_2: only when a recool or
         an atom check is due);
      c. a dark wait at the PGC field (cooling off, repump blocked, FORT at
         science) that makes the PGC dwell before the next OP trace
         ZZ_3_COIL_RESET_DWELL. The recool/check/recool that follows is
         subtracted from the wait, so it still runs right before the next OP,
         as in ZZ_2 (and as parity_11's PGC and first shot); its ~0.3 ms of
         switching edges are not, so the dwell comes out that much longer,
         never shorter. A check after the wait still catches an atom lost in it.
    Cycle 0 is unchanged: it follows the loader and first shot, as in parity_11.
    The herald path (attempts, mapping at the O.P. field, blow-away, readout),
    f11 (set once per pass), every dataset and the cycle metadata are ZZ_2's.
    Cost with 1 attempt, check 1, recool 1 and a 20 ms check: a non-herald
    cycle takes ~46 ms instead of ~23.7 ms.

    ZZ_2's docstring follows; where it describes maintenance, read the above.

    Atom-atom parity: a two-photon herald, then each node's atom read out.

    Two-node counterpart of atom_photon_parity_11_AllSPCM_experiment
    (experiment_functions.py), built on Two_nodes_HOM_experiment's loop:

    1. Both nodes' 780 waveplates to target_780_HWP/QWP_NodeX (once per scan
       point). Scan target_780_HWP_Node1 and _Node2 as scan variables 1 and 2;
       pair_scan_sequences steps them together instead of over the grid.
    2. Feedback; both nodes' microwave and MW_RF DDS set up as in parity_11;
       the DMA traces recorded.
    3. Per measurement:
       a. load an atom in both nodes; first shot (the confirm loop, as in HOM)
       b. excitation cycles exactly as in Two_nodes_HOM_experiment: OP,
          n_excitation_attempts attempts with the shared HOM gate, recooling,
          the atom check every atom_check_every_n cycles. Any click ends the
          cycle's attempts: a herald (c), or with one, three or four SPCMs
          clicked, on to recooling, the atom check and the next pumping. The
          next attempt runs only after one with no click at all, so both
          nodes' atom-photon entanglement comes from the same attempt. Until
       c. a HERALD: exactly two of the four SPCMs click in one attempt. Then,
          with no resync between the photon reads and it, both nodes' parity
          mapping (record_parity_mapping_both_nodes) at herald +
          t_start_MW_mapping_mu_NodeX; the blow-away on both nodes
          (record_chopped_blow_away_both_nodes); the node-resolved
          alternating readout (two_node_alternating_windows), one count per
          node.
       d. second shot, end_measurement. The measurement index advances only on
          a herald, as in parity_11, so n_measurements is the number of
          heralded events per scan point.

    THE HERALD TIME. With D tuned for HOM both photons arrive together, but
    which click is which node's is unknown, so the mapping reference is the
    MEAN of the two click times: each node's mapping is then at most half the
    click separation (ns) off its single-node timing. Every detector pair
    heralds. The pair is recorded, so the analysis picks Psi- (H1V2, V1H2;
    SPCM0+SPCM1_OtherNode, SPCM1+SPCM0_OtherNode) or Psi+ (H1V1, H2V2) and can
    use the same-polarization pairs as a check.

    MAINTENANCE, only after a non-herald cycle:
      - ZZ_3: every cycle, 1 ms more at the OP field, then the PGC coils and a
        dark wait at the PGC field (the COIL RESET above);
      - recool every recool_every_n_OP cycles, at each node's PGC field/DDS;
      - atom check every atom_check_every_n cycles;
      - a passed check gets an additional recooling pulse; a failed check exits.
    The next OP trace sets the OP field and waits t_OP_coil_relax_time.
    For ZZ, keep t_MW_RF_pulse_Node1/Node2 at zero as before.

    CYCLE METADATA, unseeded and aligned one-to-one with completed heralds:
      excitation_cycle_of_row: zero-based cycle since this pass's initial check;
      atom_check_every_n_of_row / recool_every_n_OP_of_row: actual intervals.
    Use the public host wrapper Two_nodes_atom_atom_ZZ_3_experiment for seeding
    and first-point RTIO rollback of these new datasets.

    DATA, one entry per herald:
      SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton: 1.0 for the
        two detectors that heralded, else 0.0 (parity_11's one-hot, now
        two-hot)
      SPCM*_SinglePhoton_reduced_tStamps, reference_tStamps_t1: the four click
        times and t1 in seconds (-1.0 = no click), the HOM row format
      excitation_attempt_of_row: the heralding attempt within its cycle,
        0 = the first (since 2026-10-29)
      AllSPCMs_alternating_parity_RO_Node1/_Node2: each node's counts after the
        blow-away over n_alternating_RO_windows_per_node windows; compare
        counts / t_alternating_RO_exposure with alternating_shot_threshold
        _NodeX
      parity_angle_780_HWP/QWP_Node1/_Node2: the scan point's waveplate targets
    and per pass, heralded or not: n_photon_events (attempts with any click),
    n_excitation_cycles, AllSPCMs_RO_atom_check and everything end_measurement
    writes (AllSPCMs_RO1/RO2 among them). Per scan point: n_passes_per_iteration,
    the passes it took, by which the retention-and-loading applet groups the
    per-pass shots (n_measurements counts heralds here, not passes).
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP
    if (atom_check_every_n < 1 or int(atom_check_every_n) != atom_check_every_n
            or recool_every_n_OP < 1 or int(recool_every_n_OP) != recool_every_n_OP):
        raise ValueError("Atom-check and recooling intervals must be positive integers.")
    if max_excitation_cycles < 1:
        raise ValueError("max_excitation_cycles must be positive.")
    t_atom_check = self.t_SPCM_recool_and_shot
    if t_atom_check <= 0.0:
        raise ValueError("Atom-check exposure must be positive.")
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    _record_atom_atom_recooling_light_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = record_parity_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_ZZ_3_experiment: Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald;",
                     "coil reset: PGC dwell before every later cycle's OP >=", ZZ_3_COIL_RESET_DWELL, "s")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("atom_atom_recooling_light_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("parity_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        # At least one slot keeps the kernel list typed if checks are farther
        # apart than this pass's cycle limit. Only completed, passed checks are saved.
        AllSPCMs_RO_atom_check_array = [0] * max(1, int(max_excitation_cycles / atom_check_every_n))
        n_passed_atom_checks = 0
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; a two-photon coincidence heralds
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 2:
                    ### HERALD. Nothing between the photon reads and this
                    ### at_mu: no resync, no RPC, no input read. The mapping
                    ### lead (t_start_MW_mapping_mu) is the slack it has.
                    at_mu(click_sum_mu // 2 + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (one, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### recooling, the atom check and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            ### Independent schedules; cycle numbers here are one-based.
            recooling_due = do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0
            atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

            ### ZZ_3 COIL RESET, after EVERY non-herald cycle, as between two
            ### parity_11 passes (see the docstring and ZZ_3_COIL_RESET_DWELL):
            ### a. 1 ms more at the OP field (parity_11's delay before its
            ###    second_shot, experiment_functions.py 6940);
            ### b. the PGC coils, both nodes, 0.4 ms settle -- now every cycle;
            ### c. dark at the PGC field until the coils will have sat at PGC for
            ###    ZZ_3_COIL_RESET_DWELL when the next OP trace starts. The light
            ###    below (recool, check, post-check recool) is subtracted so it
            ###    still runs last; its switching edges (~0.3 ms) are not.
            self.core.break_realtime()
            delay(1 * ms)
            _atom_atom_prepare_PGC_field_both_nodes(self)
            ### 0.4 ms = the settle that ends _atom_atom_prepare_PGC_field_both_nodes
            ### (pinned by test_zz_3_resets_the_coils_after_every_non_herald_cycle)
            t_coil_reset_wait = ZZ_3_COIL_RESET_DWELL - 0.4 * ms
            if recooling_due:
                t_coil_reset_wait -= self.t_recooling
            if atom_check_due:
                t_coil_reset_wait -= t_atom_check
                if do_recooling:
                    t_coil_reset_wait -= self.t_recooling
            if t_coil_reset_wait > 0.0:
                delay(t_coil_reset_wait)

            ### 1. Periodic recooling, independently of atom checking.
            if recooling_due:
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            ### 2. Periodic atom check. PGC coils are already settled above.
            if atom_check_due:
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[n_passed_atom_checks] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break
                n_passed_atom_checks += 1

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

                ### 3. A passed check always gets recooling when enabled,
                ### even if the regular recooling schedule was not due.
                ### On coincident schedules, this is deliberately a SECOND
                ### pulse: regular recool -> check -> post-check recool.
                ### The check left the PGC coils unchanged; only DDS settings
                ### switch from each node's RO settings back to its PGC values.
                if do_recooling:
                    self.core_dma.playback_handle(recooling_handle)
                    delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            # New metadata has NO leading dummy row. Cycle index is zero-based:
            # 0 = first excitation cycle after this pass's loading/first-shot stage.
            # Append only after completed atomic readout, beside the same herald row.
            self.append_to_dataset('excitation_cycle_of_row', excitation_cycle)
            self.append_to_dataset('atom_check_every_n_of_row', atom_check_every_n)
            self.append_to_dataset('recool_every_n_OP_of_row', recool_every_n_OP)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### Save exactly the passed checks, including a passed final-cycle
        ### check. Do not infer their count from the zero-based cycle index.
        for val in AllSPCMs_RO_atom_check_array[0:n_passed_atom_checks]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)



def Two_nodes_atom_atom_ZZ_3_experiment(self):
    """ZZ_3 host entry: as Two_nodes_atom_atom_ZZ_2_experiment, for the coil-reset kernel.

    Runs _run_atom_atom_ZZ_3_with_cycle_log (ZZ_2 plus a parity_11 coil reset
    after every non-herald cycle). Same datasets and cycle metadata as ZZ_2;
    atom_atom_maintenance_order names the new order, and
    atom_atom_coil_reset_PGC_dwell_s records ZZ_3_COIL_RESET_DWELL (archive only).

    Meant for atom_check_every_n 1 and recool_every_n_OP 1 (as p4's series B):
    other schedules also get the full dwell after every cycle, which removes the
    speed of sparse checks.

    Do not decorate this wrapper with @kernel. GVS already supports host entry
    points (as used by four-point parity). New arrays contain no dummy row.
    Keep both t_MW_RF_pulse_NodeX at zero for a ZZ measurement.
    """
    metadata = ("excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row")
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            values = self.get_dataset(key, default=None, archive=False)
            if values is None or len(values) != n_before:
                raise ValueError("Per-herald cycle metadata is absent or misaligned: " + key)
    self.set_dataset("excitation_cycle_index_base", 0, broadcast=False, persist=False, archive=True)
    self.set_dataset("atom_atom_cycle_log_version", "20261111_v2_unseeded",
                     broadcast=False, persist=False, archive=True)
    self.set_dataset("atom_atom_maintenance_order",
                     "coil_reset_every_cycle_then_periodic_recool_then_check_then_recool_if_passed",
                     broadcast=False, persist=False, archive=True)
    self.set_dataset("atom_atom_coil_reset_PGC_dwell_s", ZZ_3_COIL_RESET_DWELL,
                     broadcast=False, persist=False, archive=True)
    try:
        _run_atom_atom_ZZ_3_with_cycle_log(self)
    except _AtomAtomPhaseRTIOUnderflow:
        # GVS rolls back arrays present before it called this wrapper. These
        # new arrays may not have existed at that snapshot on the first point.
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
        raise


# 2026-11-17 PARITY_3 APPEND BLOCK: Two_nodes_atom_atom_parity_3_experiment.
# User 2026-11-17: "If the parity experiment hasn't yet been modified to account
# for the coil drift, make another version so that it follows how it is being
# done in ZZ_3." Two_nodes_atom_atom_parity_2_experiment (four-point equatorial
# phase scan: Node1 RF phase 0, Node2 RF phase = dummy_variable in turns, pi/2 on
# both nodes) with ZZ_3's parity_11 coil reset after every non-herald excitation
# cycle -- the same statements, with the same ZZ_3_COIL_RESET_DWELL (42.9 ms,
# defined in the ZZ_3 block above). parity_2 above is left unchanged; every
# dataset and the per-herald phase and cycle metadata are parity_2's. New
# version = new name (user, 2026-11-14).

@kernel
def _run_atom_atom_phase_scan_latest_ZZ_3(self):
    """Four-point phase scan with ZZ_3's coil reset between excitation cycles (parity_3).

    Two_nodes_atom_atom_parity_2_experiment's kernel (_run_atom_atom_phase_scan_latest_ZZ_2)
    with the one change that made ZZ_3 out of ZZ_2 (user, 2026-11-17: "make
    another version so that it follows how it is being done in ZZ_3"):
    after EVERY non-herald cycle, 1 ms more at the OP field, the PGC coils on
    both nodes, then a dark wait at the PGC field so that the coils have sat at
    PGC for ZZ_3_COIL_RESET_DWELL when the next OP trace starts (see the ZZ_3
    block above: parity_11's coil history between two of its OP traces). The
    recool / check / recool that follows is subtracted from the wait, so it
    still runs right before the next OP; a check after the wait still catches
    an atom lost in it. Cycle 0, the herald path (attempts, the phase mapping,
    blow-away, readout), the per-herald phase and cycle metadata and every
    dataset are parity_2's.

    parity_2's docstring follows; where it describes maintenance, read the above.

    Four-point acquisition with independent maintenance intervals.

    After a non-herald cycle: periodic recooling first; periodic atom check
    second; if the check passes, recool again. A failed check exits this pass.
    Both intervals come from the configured two-node settings, not constants.
    parity_3: the PGC coils are loaded after EVERY non-herald cycle (the coil
    reset above), not only when a maintenance block is due.
    Preserves the original mapping, per-herald phases, MW rearm, concurrent
    node-specific BA, alternating fluorescence and any-click attempt stop.
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP
    if (atom_check_every_n < 1 or int(atom_check_every_n) != atom_check_every_n
            or recool_every_n_OP < 1 or int(recool_every_n_OP) != recool_every_n_OP):
        raise ValueError("Atom-check and recooling intervals must be positive integers.")
    if max_excitation_cycles < 1:
        raise ValueError("max_excitation_cycles must be positive.")
    t_atom_check = self.t_SPCM_recool_and_shot
    if t_atom_check <= 0.0:
        raise ValueError("Atom-check exposure must be positive.")
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    _record_atom_atom_recooling_light_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = _record_atom_atom_phase_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_parity_3_experiment (phase scan): Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald;",
                     "coil reset: PGC dwell before every later cycle's OP >=", ZZ_3_COIL_RESET_DWELL, "s")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("atom_atom_recooling_light_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("atom_atom_phase_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        # At least one slot keeps the kernel list typed if checks are farther
        # apart than this pass's cycle limit. Only completed, passed checks are saved.
        AllSPCMs_RO_atom_check_array = [0] * max(1, int(max_excitation_cycles / atom_check_every_n))
        n_passed_atom_checks = 0
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; a two-photon coincidence heralds
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 2:
                    ### HERALD. Nothing between the photon reads and this
                    ### at_mu: no resync, no RPC, no input read. The mapping
                    ### lead (t_start_MW_mapping_mu) is the slack it has.
                    at_mu(click_sum_mu // 2 + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (one, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### the atom check, recooling and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            ### Independent schedules; cycle numbers here are one-based.
            recooling_due = do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0
            atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

            ### ZZ_3 COIL RESET (parity_3), after EVERY non-herald cycle, as between
            ### two parity_11 passes (see the ZZ_3 block and ZZ_3_COIL_RESET_DWELL):
            ### a. 1 ms more at the OP field (parity_11's delay before its
            ###    second_shot, experiment_functions.py 6940);
            ### b. the PGC coils, both nodes, 0.4 ms settle -- now every cycle;
            ### c. dark at the PGC field until the coils will have sat at PGC for
            ###    ZZ_3_COIL_RESET_DWELL when the next OP trace starts. The light
            ###    below (recool, check, post-check recool) is subtracted so it
            ###    still runs last; its switching edges (~0.3 ms) are not.
            self.core.break_realtime()
            delay(1 * ms)
            _atom_atom_prepare_PGC_field_both_nodes(self)
            t_coil_reset_wait = ZZ_3_COIL_RESET_DWELL - 0.4 * ms
            if recooling_due:
                t_coil_reset_wait -= self.t_recooling
            if atom_check_due:
                t_coil_reset_wait -= t_atom_check
                if do_recooling:
                    t_coil_reset_wait -= self.t_recooling
            if t_coil_reset_wait > 0.0:
                delay(t_coil_reset_wait)

            ### 1. Periodic recooling, independently of atom checking.
            if recooling_due:
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            ### 2. Periodic atom check. PGC coils are already settled above.
            if atom_check_due:
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[n_passed_atom_checks] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break
                n_passed_atom_checks += 1

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

                ### 3. A passed check always gets recooling when enabled,
                ### even if the regular recooling schedule was not due.
                ### On coincident schedules, this is deliberately a SECOND
                ### pulse: regular recool -> check -> post-check recool.
                ### The check left the PGC coils unchanged; only DDS settings
                ### switch from each node's RO settings back to its PGC values.
                if do_recooling:
                    self.core_dma.playback_handle(recooling_handle)
                    delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            # New metadata has NO leading dummy row. Cycle index is zero-based:
            # 0 = first excitation cycle after this pass's loading/first-shot stage.
            # Append only after completed atomic readout, beside the same herald row.
            self.append_to_dataset('excitation_cycle_of_row', excitation_cycle)
            self.append_to_dataset('atom_check_every_n_of_row', atom_check_every_n)
            self.append_to_dataset('recool_every_n_OP_of_row', recool_every_n_OP)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

            ### Actual programmed analysis settings, one row per two-click herald.
            self.append_to_dataset('parity_MW_RF_phase_turns_Node1', self._atom_atom_phase_Node1)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node1', self.t_MW_RF_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node1', self.t_MW_RF_pi_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_phase_turns_Node2', self._atom_atom_phase_Node2)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node2', self.t_MW_RF_pulse_Node2)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node2', self.t_MW_RF_pi_pulse_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### Save exactly the passed checks, including a passed final-cycle
        ### check. Do not infer their count from the zero-based cycle index.
        for val in AllSPCMs_RO_atom_check_array[0:n_passed_atom_checks]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)


def Two_nodes_atom_atom_parity_3_experiment(self):
    """parity_3 host entry: as Two_nodes_atom_atom_parity_2_experiment, for the coil-reset kernel.

    Runs _run_atom_atom_phase_scan_latest_ZZ_3 (parity_2 plus ZZ_3's coil reset
    after every non-herald cycle). Same datasets and metadata as parity_2;
    atom_atom_maintenance_order names the new order, atom_atom_coil_reset_PGC_dwell_s
    records ZZ_3_COIL_RESET_DWELL (archive only), atomic_parity_code_version is new.

    Four-point atomic parity; host entry point called by the existing GVS.

    Append-only interface: scan the EXISTING dummy_variable in turns.
    Node1 RF phase is fixed at 0; Node2 RF phase is dummy_variable.
    Use [0.0, 0.25, 0.5, 0.75], not [0, 90, 180, 270].
    Both analysis pulses are half their own calibrated MW/RF pi time.
    Atom-check and recooling intervals use the configured two-node settings.
    Do not add @kernel here: validation and metadata initialization are host-side.
    """
    import math

    phase2 = float(self.dummy_variable)
    if not math.isfinite(phase2) or not 0.0 <= phase2 < 1.0:
        raise ValueError("dummy_variable is Node2 RF phase in TURNS: "
                         "use 0, 0.25, 0.5, 0.75, not degrees.")
    # Existing GVS resolves these names before calling the host entry point.
    if getattr(self, "scan_variable1", None) not in (None, "dummy_variable"):
        raise ValueError("For this entry point scan dummy_variable only.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("Leave scan_variable2_name empty for the four-point scan.")

    pi1 = float(self.t_MW_RF_pi_pulse_Node1)
    pi2 = float(self.t_MW_RF_pi_pulse_Node2)
    if (not math.isfinite(pi1) or pi1 <= 0.0
            or not math.isfinite(pi2) or pi2 <= 0.0):
        raise ValueError("Calibrate positive t_MW_RF_pi_pulse_Node1 and Node2 first.")
    pulse1, pulse2 = 0.5 * pi1, 0.5 * pi2
    if (self.core.seconds_to_mu(pulse1) <= 0
            or self.core.seconds_to_mu(pulse2) <= 0):
        raise ValueError("Each pi/2 analysis pulse must span at least one machine unit.")
    for name in ("atom_check_every_n", "recool_every_n_OP"):
        interval = float(getattr(self, name))
        if not math.isfinite(interval) or interval < 1 or int(interval) != interval:
            raise ValueError(name + " must be a positive integer.")
    cooling = float(self.t_recooling)
    if not math.isfinite(cooling) or cooling <= 0.0:
        raise ValueError("This experiment requires t_recooling > 0: recooling follows every passed atom check.")

    metadata = (
        "excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row",
        "parity_MW_RF_phase_turns_Node1", "parity_MW_RF_phase_turns_Node2",
        "parity_MW_RF_pulse_s_Node1", "parity_MW_RF_pulse_s_Node2",
        "parity_MW_RF_pi_pulse_s_Node1", "parity_MW_RF_pi_pulse_s_Node2",
    )
    # These existing angle lists have NO leading dummy row in the current Base.
    # Using their length distinguishes a new run/retry from the next scan point.
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        # Reset stale master-side phase arrays from any earlier RID as well.
        # Do not change Base or the experiment-variable catalog for this version.
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            value = self.get_dataset(key, default=None, archive=False)
            if value is None or len(value) != n_before:
                raise ValueError("Per-herald phase/cycle metadata is absent or misaligned: " + key)

    settings = {
        "t_MW_RF_pulse_Node1": pulse1,
        "t_MW_RF_pulse_Node2": pulse2,
    }
    saved = {key: getattr(self, key) for key in settings}
    # Private, run-local inputs to the kernel/recorder; not persistent variables.
    self._atom_atom_phase_Node1 = 0.0
    self._atom_atom_phase_Node2 = phase2
    try:
        for key, value in settings.items():
            setattr(self, key, value)
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        for key, value in (
            ("atom_check_every_n_two_nodes", int(self.atom_check_every_n)),
            ("recool_every_n_OP_two_nodes", int(self.recool_every_n_OP)),
            ("phase_MW_RF_turns_Node1", 0.0),
            ("phase_MW_RF_turns_Node2", phase2),
            ("atomic_parity_basis", "equatorial_phase_scan"),
            ("atomic_parity_phase_source", "dummy_variable_in_turns"),
            ("atomic_parity_code_version", "20261117_parity_3_coil_reset_v1"),
            ("atomic_parity_base_commit", "1bb78f1593d78f38e22aebd244c9f6b545057021"),
            ("recooling_reuses_atom_check_PGC_field", True),
            ("atom_atom_maintenance_order",
             "coil_reset_every_cycle_then_periodic_recool_then_check_then_recool_if_passed"),
            ("atom_atom_coil_reset_PGC_dwell_s", ZZ_3_COIL_RESET_DWELL),
            ("atom_atom_PGC_settle_s", 0.4 * ms),
            ("excitation_cycle_index_base", 0),
            ("atom_atom_cycle_log_version", "20261111_v2_unseeded"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        # Scalars describe the last point. The kernel appends all metadata fields
        # above per herald AFTER BA and fluorescence, never on the herald path.
        _run_atom_atom_phase_scan_latest_ZZ_3(self)
    except _AtomAtomPhaseRTIOUnderflow:
        # GVS snapshots list datasets BEFORE entering this function. During
        # the first point these arrays did not exist at that snapshot,
        # so GVS alone cannot roll them back. Trim them here to the matching
        # pre-point herald length; GVS rolls back the original herald arrays.
        # On later points this is also safe: GVS sees arrays already trimmed.
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
        raise
    finally:
        # Do not make the temporary pi/2 pulse durations new live defaults.
        for key, value in saved.items():
            setattr(self, key, value)


# 2026-11-26 PARITY_4 + LOCAL PHASE APPEND BLOCK. User 2026-11-26: "build the parity_3 variant" (atom-atom X/Y
# analysis axes, decision D3 of the 11-26 plan): Node1's analysis phase programmable, and each node's local phase
# fringe measured in the atom-atom production cycle itself. Nothing above this block is edited; both wrappers and
# the kernel are parity_3's, changed only where the docstrings say. New version = new name (user, 2026-11-14).
#
# Two_nodes_atom_atom_parity_4_experiment: parity_3's host wrapper with Node1's phase programmable. The SAME kernel
# (_run_atom_atom_phase_scan_latest_ZZ_3) and mapping recorder. dummy_variable = 1000 x Node1 phase + Node2 phase,
# both in turns: its integer part is Node1's phase in milliturns, its fraction Node2's phase (250.5 = Node1 0.25,
# Node2 0.5 turn). A value in [0, 1) is parity_3's scan.
#
# Two_nodes_atom_atom_local_phase_experiment: the same cycle with ONE node excited and a ONE-click herald.
# _run_atom_atom_local_phase_scan_ZZ_3 is parity_3's kernel with two statements changed: the herald is exactly
# one click (parity_3: two), and the mapping trace plays at that click + the mapping lead (parity_3: the mean of
# the two clicks + the lead). The idle node's excitation is switched off by the run-only override
# p_GRIN2_excitation = -150.0 in its node dictionary, the one-node check Two_nodes_HOM_experiment documents:
# that GRIN2 DDS gets no RF, everything else runs unchanged. The wrapper refuses a run in which not exactly one
# node's excitation is on.

#: A node whose p_GRIN2_excitation is at or below this (dB) counts as not excited (the one-node override is -150).
LOCAL_PHASE_EXCITATION_OFF_DB = -100.0

def Two_nodes_atom_atom_parity_4_experiment(self):
    """parity_4 host entry: parity_3 with Node1's analysis phase programmable.

    Runs parity_3's kernel _run_atom_atom_phase_scan_latest_ZZ_3 and mapping
    recorder unchanged (its print still names parity_3). The only differences
    from Two_nodes_atom_atom_parity_3_experiment are here, on the host:

    dummy_variable = 1000 x Node1 phase + Node2 phase, both in TURNS. The
    integer part is Node1's RF phase in milliturns (0-999), the fraction
    Node2's: 250.5 = Node1 0.25, Node2 0.5 turn; 0.25 = Node1 0, Node2 0.25
    (parity_3's scan). Node1's phase goes to the recorder as Node2's always
    did (_atom_atom_phase_Node1) and to the per-herald phase records.
    atomic_parity_phase_source and atomic_parity_code_version name the new
    encoding; atomic_parity_mode, atom_atom_herald_clicks and
    atom_atom_mapping_reference say it is the two-click atom-atom herald.

    parity_3's docstring otherwise applies: pi/2 = half each node's stored
    t_MW_RF_pi_pulse, the configured two-node check and recool intervals,
    t_recooling > 0, scan dummy_variable only. Host-side, no @kernel.
    """
    import math

    # dummy_variable = 1000 x Node1 phase + Node2 phase, both in TURNS: the
    # integer part is Node1's RF phase in milliturns (0-999), the fraction
    # Node2's RF phase. A value in [0, 1) is parity_3's scan (Node1 at 0).
    value = float(self.dummy_variable)
    if not math.isfinite(value) or not 0.0 <= value < 1000.0:
        raise ValueError("dummy_variable = 1000 x Node1 phase + Node2 phase, both in TURNS "
                         "(250.5 = Node1 0.25, Node2 0.5 turn): use [0, 1000), not degrees.")
    milliturns_Node1 = math.floor(value)
    phase1 = milliturns_Node1 / 1000.0
    phase2 = round(value - milliturns_Node1, 12)
    # Existing GVS resolves these names before calling the host entry point.
    if getattr(self, "scan_variable1", None) not in (None, "dummy_variable"):
        raise ValueError("For this entry point scan dummy_variable only.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("Leave scan_variable2_name empty for the four-point scan.")

    pi1 = float(self.t_MW_RF_pi_pulse_Node1)
    pi2 = float(self.t_MW_RF_pi_pulse_Node2)
    if (not math.isfinite(pi1) or pi1 <= 0.0
            or not math.isfinite(pi2) or pi2 <= 0.0):
        raise ValueError("Calibrate positive t_MW_RF_pi_pulse_Node1 and Node2 first.")
    pulse1, pulse2 = 0.5 * pi1, 0.5 * pi2
    if (self.core.seconds_to_mu(pulse1) <= 0
            or self.core.seconds_to_mu(pulse2) <= 0):
        raise ValueError("Each pi/2 analysis pulse must span at least one machine unit.")
    for name in ("atom_check_every_n", "recool_every_n_OP"):
        interval = float(getattr(self, name))
        if not math.isfinite(interval) or interval < 1 or int(interval) != interval:
            raise ValueError(name + " must be a positive integer.")
    cooling = float(self.t_recooling)
    if not math.isfinite(cooling) or cooling <= 0.0:
        raise ValueError("This experiment requires t_recooling > 0: recooling follows every passed atom check.")

    metadata = (
        "excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row",
        "parity_MW_RF_phase_turns_Node1", "parity_MW_RF_phase_turns_Node2",
        "parity_MW_RF_pulse_s_Node1", "parity_MW_RF_pulse_s_Node2",
        "parity_MW_RF_pi_pulse_s_Node1", "parity_MW_RF_pi_pulse_s_Node2",
    )
    # These existing angle lists have NO leading dummy row in the current Base.
    # Using their length distinguishes a new run/retry from the next scan point.
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        # Reset stale master-side phase arrays from any earlier RID as well.
        # Do not change Base or the experiment-variable catalog for this version.
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            value = self.get_dataset(key, default=None, archive=False)
            if value is None or len(value) != n_before:
                raise ValueError("Per-herald phase/cycle metadata is absent or misaligned: " + key)

    settings = {
        "t_MW_RF_pulse_Node1": pulse1,
        "t_MW_RF_pulse_Node2": pulse2,
    }
    saved = {key: getattr(self, key) for key in settings}
    # Private, run-local inputs to the kernel/recorder; not persistent variables.
    self._atom_atom_phase_Node1 = phase1
    self._atom_atom_phase_Node2 = phase2
    try:
        for key, value in settings.items():
            setattr(self, key, value)
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        for key, value in (
            ("atom_check_every_n_two_nodes", int(self.atom_check_every_n)),
            ("recool_every_n_OP_two_nodes", int(self.recool_every_n_OP)),
            ("phase_MW_RF_turns_Node1", phase1),
            ("phase_MW_RF_turns_Node2", phase2),
            ("atomic_parity_basis", "equatorial_phase_scan"),
            ("atomic_parity_phase_source", "dummy_variable_1000xNode1_plus_Node2_in_turns"),
            ("atomic_parity_code_version", "20261126_parity_4_node1_phase_v1"),
            ("atomic_parity_base_commit", "d6cb5ee84787ed1315a26d78f895fe28f072bcf3"),
            ("atomic_parity_mode", "atom_atom_two_click_herald"),
            ("atom_atom_herald_clicks", 2),
            ("atom_atom_mapping_reference", "mean_of_the_two_herald_clicks"),
            ("recooling_reuses_atom_check_PGC_field", True),
            ("atom_atom_maintenance_order",
             "coil_reset_every_cycle_then_periodic_recool_then_check_then_recool_if_passed"),
            ("atom_atom_coil_reset_PGC_dwell_s", ZZ_3_COIL_RESET_DWELL),
            ("atom_atom_PGC_settle_s", 0.4 * ms),
            ("excitation_cycle_index_base", 0),
            ("atom_atom_cycle_log_version", "20261111_v2_unseeded"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        # Scalars describe the last point. The kernel appends all metadata fields
        # above per herald AFTER BA and fluorescence, never on the herald path.
        _run_atom_atom_phase_scan_latest_ZZ_3(self)
    except _AtomAtomPhaseRTIOUnderflow:
        # GVS snapshots list datasets BEFORE entering this function. During
        # the first point these arrays did not exist at that snapshot,
        # so GVS alone cannot roll them back. Trim them here to the matching
        # pre-point herald length; GVS rolls back the original herald arrays.
        # On later points this is also safe: GVS sees arrays already trimmed.
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
        raise
    finally:
        # Do not make the temporary pi/2 pulse durations new live defaults.
        for key, value in saved.items():
            setattr(self, key, value)


@kernel
def _run_atom_atom_local_phase_scan_ZZ_3(self):
    """parity_3's kernel with a ONE-click herald (Two_nodes_atom_atom_local_phase_experiment).

    Two statements differ from _run_atom_atom_phase_scan_latest_ZZ_3, both on
    the herald path: the herald condition is n_clicked == 1 (parity_3: 2), and
    the mapping trace plays at that click + mapping_lead_mu (parity_3: at the
    mean of the two clicks + mapping_lead_mu). One node is excited; the other's
    excitation is off by its run-only p_GRIN2_excitation override (the host
    wrapper checks it). Two, three or four clicks end the cycle's attempts
    without a herald, as one, three or four do in parity_3. Everything else,
    the setup, the five DMA traces, loading, first shot, pumping, the coil
    reset and maintenance, blow-away, readout and every dataset, is
    parity_3's statement for statement; its docstring applies.
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP
    if (atom_check_every_n < 1 or int(atom_check_every_n) != atom_check_every_n
            or recool_every_n_OP < 1 or int(recool_every_n_OP) != recool_every_n_OP):
        raise ValueError("Atom-check and recooling intervals must be positive integers.")
    if max_excitation_cycles < 1:
        raise ValueError("max_excitation_cycles must be positive.")
    t_atom_check = self.t_SPCM_recool_and_shot
    if t_atom_check <= 0.0:
        raise ValueError("Atom-check exposure must be positive.")
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    _record_atom_atom_recooling_light_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = _record_atom_atom_phase_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_local_phase_experiment (one-click herald): Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald;",
                     "coil reset: PGC dwell before every later cycle's OP >=", ZZ_3_COIL_RESET_DWELL, "s")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("atom_atom_recooling_light_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("atom_atom_phase_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        # At least one slot keeps the kernel list typed if checks are farther
        # apart than this pass's cycle limit. Only completed, passed checks are saved.
        AllSPCMs_RO_atom_check_array = [0] * max(1, int(max_excitation_cycles / atom_check_every_n))
        n_passed_atom_checks = 0
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        self.dds_GRIN2_Node1.sw.on()
        self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; ONE click heralds (local phase scan)
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 1:
                    ### HERALD: exactly one click. The mapping plays at that
                    ### click + the lead, as the atom-atom trace plays at the
                    ### mean of its two clicks + the lead. Nothing between the
                    ### photon reads and this at_mu: no resync, no RPC, no input
                    ### read. The mapping lead (t_start_MW_mapping_mu) is the
                    ### slack it has.
                    at_mu(click_sum_mu + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (two, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### the atom check, recooling and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            ### Independent schedules; cycle numbers here are one-based.
            recooling_due = do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0
            atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

            ### ZZ_3 COIL RESET (parity_3), after EVERY non-herald cycle, as between
            ### two parity_11 passes (see the ZZ_3 block and ZZ_3_COIL_RESET_DWELL):
            ### a. 1 ms more at the OP field (parity_11's delay before its
            ###    second_shot, experiment_functions.py 6940);
            ### b. the PGC coils, both nodes, 0.4 ms settle -- now every cycle;
            ### c. dark at the PGC field until the coils will have sat at PGC for
            ###    ZZ_3_COIL_RESET_DWELL when the next OP trace starts. The light
            ###    below (recool, check, post-check recool) is subtracted so it
            ###    still runs last; its switching edges (~0.3 ms) are not.
            self.core.break_realtime()
            delay(1 * ms)
            _atom_atom_prepare_PGC_field_both_nodes(self)
            t_coil_reset_wait = ZZ_3_COIL_RESET_DWELL - 0.4 * ms
            if recooling_due:
                t_coil_reset_wait -= self.t_recooling
            if atom_check_due:
                t_coil_reset_wait -= t_atom_check
                if do_recooling:
                    t_coil_reset_wait -= self.t_recooling
            if t_coil_reset_wait > 0.0:
                delay(t_coil_reset_wait)

            ### 1. Periodic recooling, independently of atom checking.
            if recooling_due:
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            ### 2. Periodic atom check. PGC coils are already settled above.
            if atom_check_due:
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[n_passed_atom_checks] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break
                n_passed_atom_checks += 1

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

                ### 3. A passed check always gets recooling when enabled,
                ### even if the regular recooling schedule was not due.
                ### On coincident schedules, this is deliberately a SECOND
                ### pulse: regular recool -> check -> post-check recool.
                ### The check left the PGC coils unchanged; only DDS settings
                ### switch from each node's RO settings back to its PGC values.
                if do_recooling:
                    self.core_dma.playback_handle(recooling_handle)
                    delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            # New metadata has NO leading dummy row. Cycle index is zero-based:
            # 0 = first excitation cycle after this pass's loading/first-shot stage.
            # Append only after completed atomic readout, beside the same herald row.
            self.append_to_dataset('excitation_cycle_of_row', excitation_cycle)
            self.append_to_dataset('atom_check_every_n_of_row', atom_check_every_n)
            self.append_to_dataset('recool_every_n_OP_of_row', recool_every_n_OP)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

            ### Actual programmed analysis settings, one row per one-click herald.
            self.append_to_dataset('parity_MW_RF_phase_turns_Node1', self._atom_atom_phase_Node1)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node1', self.t_MW_RF_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node1', self.t_MW_RF_pi_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_phase_turns_Node2', self._atom_atom_phase_Node2)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node2', self.t_MW_RF_pulse_Node2)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node2', self.t_MW_RF_pi_pulse_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### Save exactly the passed checks, including a passed final-cycle
        ### check. Do not infer their count from the zero-based cycle index.
        for val in AllSPCMs_RO_atom_check_array[0:n_passed_atom_checks]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)


def Two_nodes_atom_atom_local_phase_experiment(self):
    """Local phase scan host entry: ONE node excited, a ONE-click herald.

    Each node's local phase fringe in the atom-atom production cycle: the same
    loading, first shot, pumping, excitation trace, coil reset, maintenance,
    mapping recorder (both nodes' traces), blow-away and readout as parity_3.
    The kernel _run_atom_atom_local_phase_scan_ZZ_3 differs from parity_3's in
    two statements: the herald is exactly one click, and the mapping plays at
    that click + the mapping lead (parity_3: at the mean of its two clicks +
    the lead), so each node's photon-to-mapping interval is the atom-atom one.

    THE EXCITED NODE. Switch the idle node's excitation off with the run-only
    override p_GRIN2_excitation = -150.0 in its node dictionary (the one-node
    check of Two_nodes_HOM_experiment: that GRIN2 DDS gets no RF, everything
    else runs unchanged). Exactly one node's p_GRIN2_excitation must be above
    LOCAL_PHASE_EXCITATION_OFF_DB; otherwise this raises before the kernel.
    The idle node keeps its atom, pumping, mapping and readout, so the cycle
    and its timing are the atom-atom ones; its readout is not a measurement.

    THE PHASES, as in Two_nodes_atom_atom_parity_4_experiment: dummy_variable
    = 1000 x Node1 phase + Node2 phase, both in TURNS (Node1 local: scan the
    integer part, 0, 125, ..., 875; Node2 local: scan the fraction).

    Datasets are parity_3's; atomic_parity_basis is local_equatorial_phase_scan
    (not a two-node phase scan), atomic_parity_mode local_one_click_herald,
    atomic_parity_excited_node the excited node, atom_atom_herald_clicks 1 and
    atom_atom_mapping_reference herald_click. Host-side, no @kernel.
    """
    import math

    # dummy_variable = 1000 x Node1 phase + Node2 phase, both in TURNS: the
    # integer part is Node1's RF phase in milliturns (0-999), the fraction
    # Node2's RF phase. A value in [0, 1) is parity_3's scan (Node1 at 0).
    value = float(self.dummy_variable)
    if not math.isfinite(value) or not 0.0 <= value < 1000.0:
        raise ValueError("dummy_variable = 1000 x Node1 phase + Node2 phase, both in TURNS "
                         "(250.5 = Node1 0.25, Node2 0.5 turn): use [0, 1000), not degrees.")
    milliturns_Node1 = math.floor(value)
    phase1 = milliturns_Node1 / 1000.0
    phase2 = round(value - milliturns_Node1, 12)
    # Existing GVS resolves these names before calling the host entry point.
    if getattr(self, "scan_variable1", None) not in (None, "dummy_variable"):
        raise ValueError("For this entry point scan dummy_variable only.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("Leave scan_variable2_name empty for the four-point scan.")

    # LOCAL MODE: exactly one node's excitation on; the idle node's is off by
    # the run-only override p_GRIN2_excitation = -150.0 in its node dictionary.
    excited = [node for node in ("Node1", "Node2")
               if float(getattr(self, "p_GRIN2_excitation_" + node)) > LOCAL_PHASE_EXCITATION_OFF_DB]
    if len(excited) != 1:
        raise ValueError("Local phase scan: exactly one node's excitation must be on. Override the idle "
                         "node's p_GRIN2_excitation = -150.0 in its node dictionary.")
    pi1 = float(self.t_MW_RF_pi_pulse_Node1)
    pi2 = float(self.t_MW_RF_pi_pulse_Node2)
    if (not math.isfinite(pi1) or pi1 <= 0.0
            or not math.isfinite(pi2) or pi2 <= 0.0):
        raise ValueError("Calibrate positive t_MW_RF_pi_pulse_Node1 and Node2 first.")
    pulse1, pulse2 = 0.5 * pi1, 0.5 * pi2
    if (self.core.seconds_to_mu(pulse1) <= 0
            or self.core.seconds_to_mu(pulse2) <= 0):
        raise ValueError("Each pi/2 analysis pulse must span at least one machine unit.")
    for name in ("atom_check_every_n", "recool_every_n_OP"):
        interval = float(getattr(self, name))
        if not math.isfinite(interval) or interval < 1 or int(interval) != interval:
            raise ValueError(name + " must be a positive integer.")
    cooling = float(self.t_recooling)
    if not math.isfinite(cooling) or cooling <= 0.0:
        raise ValueError("This experiment requires t_recooling > 0: recooling follows every passed atom check.")

    metadata = (
        "excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row",
        "parity_MW_RF_phase_turns_Node1", "parity_MW_RF_phase_turns_Node2",
        "parity_MW_RF_pulse_s_Node1", "parity_MW_RF_pulse_s_Node2",
        "parity_MW_RF_pi_pulse_s_Node1", "parity_MW_RF_pi_pulse_s_Node2",
    )
    # These existing angle lists have NO leading dummy row in the current Base.
    # Using their length distinguishes a new run/retry from the next scan point.
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        # Reset stale master-side phase arrays from any earlier RID as well.
        # Do not change Base or the experiment-variable catalog for this version.
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            value = self.get_dataset(key, default=None, archive=False)
            if value is None or len(value) != n_before:
                raise ValueError("Per-herald phase/cycle metadata is absent or misaligned: " + key)

    settings = {
        "t_MW_RF_pulse_Node1": pulse1,
        "t_MW_RF_pulse_Node2": pulse2,
    }
    saved = {key: getattr(self, key) for key in settings}
    # Private, run-local inputs to the kernel/recorder; not persistent variables.
    self._atom_atom_phase_Node1 = phase1
    self._atom_atom_phase_Node2 = phase2
    try:
        for key, value in settings.items():
            setattr(self, key, value)
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        for key, value in (
            ("atom_check_every_n_two_nodes", int(self.atom_check_every_n)),
            ("recool_every_n_OP_two_nodes", int(self.recool_every_n_OP)),
            ("phase_MW_RF_turns_Node1", phase1),
            ("phase_MW_RF_turns_Node2", phase2),
            ("atomic_parity_basis", "local_equatorial_phase_scan"),
            ("atomic_parity_phase_source", "dummy_variable_1000xNode1_plus_Node2_in_turns"),
            ("atomic_parity_code_version", "20261126_local_phase_one_click_v1"),
            ("atomic_parity_base_commit", "d6cb5ee84787ed1315a26d78f895fe28f072bcf3"),
            ("atomic_parity_mode", "local_one_click_herald"),
            ("atomic_parity_excited_node", excited[0]),
            ("atom_atom_herald_clicks", 1),
            ("atom_atom_mapping_reference", "herald_click"),
            ("recooling_reuses_atom_check_PGC_field", True),
            ("atom_atom_maintenance_order",
             "coil_reset_every_cycle_then_periodic_recool_then_check_then_recool_if_passed"),
            ("atom_atom_coil_reset_PGC_dwell_s", ZZ_3_COIL_RESET_DWELL),
            ("atom_atom_PGC_settle_s", 0.4 * ms),
            ("excitation_cycle_index_base", 0),
            ("atom_atom_cycle_log_version", "20261111_v2_unseeded"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        # Scalars describe the last point. The kernel appends all metadata fields
        # above per herald AFTER BA and fluorescence, never on the herald path.
        _run_atom_atom_local_phase_scan_ZZ_3(self)
    except _AtomAtomPhaseRTIOUnderflow:
        # GVS snapshots list datasets BEFORE entering this function. During
        # the first point these arrays did not exist at that snapshot,
        # so GVS alone cannot roll them back. Trim them here to the matching
        # pre-point herald length; GVS rolls back the original herald arrays.
        # On later points this is also safe: GVS sees arrays already trimmed.
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
        raise
    finally:
        # Do not make the temporary pi/2 pulse durations new live defaults.
        for key, value in saved.items():
            setattr(self, key, value)


@kernel
def _run_atom_atom_local_phase_scan_ZZ_3_2(self):
    """_run_atom_atom_local_phase_scan_ZZ_3 with optional PREPARATION-ONLY cycles (Two_nodes_atom_atom_local_phase_2_experiment).

    A preparation cycle is a complete excitation cycle with the excited node's
    GRIN2 RF switched off: the OP trace, the excitation trace with its photon
    reads and drains, 1 ms more at the OP field, the coil reset dwell, recool,
    atom check and post-check recool, all as after a non-herald cycle. It has
    no excitation light, and a click in it (background) never heralds. With
    _local_phase_prep_cycles = 1 (arm B) every pass runs one before its first
    excitation cycle, so that cycle has a later cycle's history; with 0 (arm
    A) this kernel is _run_atom_atom_local_phase_scan_ZZ_3 event for event.

    The changes, all marked "_2:": the gated node's GRIN2 RF stays off from the
    pass set-up until the preparation cycle's excitation trace has played,
    then goes on 1 ms before the PGC coils, where it stays as in every later
    cycle; the loop runs max_excitation_cycles + _local_phase_prep_cycles
    cycles (the atom-check array is sized for them); no herald in a
    preparation cycle; excitation_cycle_of_row and n_excitation_cycles count
    EXCITATION cycles only (0 = the first one; -1 = the pass ended in its
    preparation cycle); per pass it appends local_phase_pass_prep_cycles,
    local_phase_pass_heralded and local_phase_pass_checks_passed. The
    maintenance schedules count physical cycles, preparation cycles included.
    """

    self.core.reset()
    delay(1 * ms)

    ### The shared loop shape and durations, read under the bare names as in HOM
    n_excitation_attempts = self.n_excitation_attempts
    max_excitation_cycles = self.max_excitation_cycles
    atom_check_every_n = self.atom_check_every_n
    recool_every_n_OP = self.recool_every_n_OP
    if (atom_check_every_n < 1 or int(atom_check_every_n) != atom_check_every_n
            or recool_every_n_OP < 1 or int(recool_every_n_OP) != recool_every_n_OP):
        raise ValueError("Atom-check and recooling intervals must be positive integers.")
    if max_excitation_cycles < 1:
        raise ValueError("max_excitation_cycles must be positive.")
    t_atom_check = self.t_SPCM_recool_and_shot
    if t_atom_check <= 0.0:
        raise ValueError("Atom-check exposure must be positive.")
    do_pumping = self.t_pumping > 0.0
    do_recooling = self.t_recooling > 0.0
    ### _2: preparation-only cycles before the first excitation cycle of every
    ### pass (host wrapper: 0 = arm A, 1 = arm B) and the node whose GRIN2 RF
    ### they gate (the excited node)
    n_prep = self._local_phase_prep_cycles
    prep_gate_Node1 = self._local_phase_prep_gate_Node1
    prep_gate_Node2 = self._local_phase_prep_gate_Node2
    if n_prep < 0:
        raise ValueError("_local_phase_prep_cycles must not be negative.")

    set_780_waveplates_both_nodes(self)
    self.core.break_realtime()
    delay(10 * ms)

    self.n_feedback_per_iteration = 2  ### see Two_nodes_atom_loading_experiment
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_MOT_Node1,
                                      amplitude=self.ampl_cooling_DP_MOT_Node1)
        self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_MOT_Node2,
                                      amplitude=self.ampl_cooling_DP_MOT_Node2)
        run_feedback_and_record_FORT_MM_power(self)

    ### Microwaves as in parity_11, per node: the microwave DDS runs
    ### continuously (phase continuous) behind its switch, which alone gates
    ### the pulses (on = blocked); MW_RF resets its phase at every set
    ### (absolute), which the X-basis mapping relies on. The phase modes must
    ### be set before the mapping trace is recorded.
    self.core.break_realtime()
    self.dds_microwaves_Node1.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves_Node2.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF_Node1.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF_Node2.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                  amplitude=dB_to_V(self.p_microwaves_Node1))
    self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                  amplitude=dB_to_V(self.p_microwaves_Node2))
    delay(5 * us)
    self.dds_MW_RF_Node1.set(frequency=self.f_MW_RF_dds_Node1,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node1))
    self.dds_MW_RF_Node2.set(frequency=self.f_MW_RF_dds_Node2,
                             amplitude=dB_to_V(self.p_MW_RF_dds_Node2))
    delay(5 * us)
    self.ttl_microwave_switch_Node1.on()  ### close the switch
    self.ttl_microwave_switch_Node2.on()
    self.dds_MW_RF_Node1.sw.off()
    self.dds_MW_RF_Node2.sw.off()
    delay(5 * us)
    self.dds_microwaves_Node1.sw.on()  ### the DDS, not the switch
    self.dds_microwaves_Node2.sw.on()
    delay(1 * ms)

    ### Recorded AFTER the feedback, as in HOM: the traces bake in the A5/A6
    ### and FORT amplitudes, and the excitation trace this scan point's delay
    ### and shared gate. Every trace first, then the handles: a recording
    ### invalidates earlier handles.
    record_CW_optical_pumping_both_nodes(self)
    _record_atom_atom_recooling_light_both_nodes(self)
    gate_end_mu = record_excitation_and_photon_collection_both_nodes(self)
    mapping_lead_mu = _record_atom_atom_phase_mapping_both_nodes(self)
    record_chopped_blow_away_both_nodes(self)

    self.print_async("Two_nodes_atom_atom_local_phase_2_experiment (one-click herald,", n_prep,
                     "preparation cycle(s) per pass): Node2 delay D =",
                     int64(self.t_Node2_excitation_delay_mu) - int64(self.t_Node2_rtio_offset_mu),
                     "mu; shared photon gate closes at t1 +", gate_end_mu,
                     "mu; mapping starts", mapping_lead_mu, "mu after the herald;",
                     "coil reset: PGC dwell before every later cycle's OP >=", ZZ_3_COIL_RESET_DWELL, "s")

    OP_handle = self.core_dma.get_handle("CW_optical_pumping_both_nodes")
    recooling_handle = self.core_dma.get_handle("atom_atom_recooling_light_both_nodes")
    excitation_handle = self.core_dma.get_handle("excitation_and_photon_collection_both_nodes")
    mapping_handle = self.core_dma.get_handle("atom_atom_phase_mapping_both_nodes")
    blow_away_handle = self.core_dma.get_handle("chopped_blow_away_both_nodes")
    self.core.break_realtime()

    ### passes this scan point takes: n_measurements counts heralds, but the
    ### first and second shot are written once per pass
    n_passes = 0
    self.measurement = 0
    while self.measurement < self.n_measurements:
        n_passes += 1

        # At least one slot keeps the kernel list typed if checks are farther
        # apart than this pass's cycle limit. Only completed, passed checks are saved.
        AllSPCMs_RO_atom_check_array = [0] * max(1, int((max_excitation_cycles + n_prep) / atom_check_every_n))  ### _2
        n_passed_atom_checks = 0
        n_click_attempts = 0

        self.core.break_realtime()
        self.ttl_exc0_switch_Node1.on()  # turns off the excitation
        self.ttl_exc0_switch_Node2.on()
        delay(10 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the first shot really saw two
            ### atoms, exactly as in Two_nodes_HOM_experiment.
            t_first_shot_alive_start = now_mu()
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_in_both_nodes_recycle(self)
                rearm_parity_microwave_dds_both_nodes(self)
                delay(1 * ms)
                first_shot(self)
                delay(1 * ms)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.two_atom_threshold):
                    atom_confirmed = True
                else:
                    ### only on a retry, so the atom reuse still works
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset(
                'Atom_loading_time_first_shot_alive',
                self.core.mu_to_seconds(now_mu() - t_first_shot_alive_start))
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_in_both_nodes_recycle(self)
            rearm_parity_microwave_dds_both_nodes(self)

            delay(1 * ms)

            first_shot(self)
            delay(1 * ms)

        if self.t_recooling_after_first_shot_Node1 > 0 or self.t_recooling_after_first_shot_Node2 > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs
        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams_Node1:
            self.dds_AOM_A5_Node1.sw.off()
            self.dds_AOM_A6_Node1.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams_Node2:
            self.dds_AOM_A5_Node2.sw.off()
            self.dds_AOM_A6_Node2.sw.off()
        delay(5 * us)

        ### The excitation tone on both GRIN2 AOMs, behind closed gates
        self.ttl_GRIN2_switch_Node1.on()  # turns off excitation
        self.ttl_GRIN2_switch_Node2.on()
        delay(5 * us)
        ### float(): an override or scan value written as -150 arrives as an int
        self.dds_GRIN2_Node1.set(frequency=self.f_GRIN2_excitation_Node1,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node1)))
        self.dds_GRIN2_Node2.set(frequency=self.f_GRIN2_excitation_Node2,
                                 amplitude=dB_to_V(float(self.p_GRIN2_excitation_Node2)))
        delay(5 * us)
        ### _2: a node gated for the preparation cycle keeps its GRIN2 RF off
        ### until that cycle's excitation trace has played
        if not (n_prep > 0 and prep_gate_Node1):
            self.dds_GRIN2_Node1.sw.on()
        if not (n_prep > 0 and prep_gate_Node2):
            self.dds_GRIN2_Node2.sw.on()
        delay(5 * us)

        ### Back to the 1 -> 1 transition: an X-basis mapping leaves the
        ### microwave DDS at m11
        self.dds_microwaves_Node1.set(frequency=self.f_microwaves_11_dds_Node1,
                                      amplitude=dB_to_V(self.p_microwaves_Node1))
        self.dds_microwaves_Node2.set(frequency=self.f_microwaves_11_dds_Node2,
                                      amplitude=dB_to_V(self.p_microwaves_Node2))
        delay(5 * us)

        heralded = False
        herald_t1_mu = int64(0)
        herald_t_end_mu = int64(0)
        herald_SPCM0_mu = int64(-1)
        herald_SPCM1_mu = int64(-1)
        herald_SPCM0_OtherNode_mu = int64(-1)
        herald_SPCM1_OtherNode_mu = int64(-1)
        herald_attempt = 0

        excitation_cycle = 0
        for excitation_cycle in range(max_excitation_cycles + n_prep):  ### _2
            self.core.break_realtime()
            prep_cycle = excitation_cycle < n_prep  ### _2

            ############################### CW optical pumping, both nodes: F=1,m_F=0
            if do_pumping:
                self.core_dma.playback_handle(OP_handle)

            ############################### excitation; ONE click heralds (local phase scan)
            for excitation_attempt in range(n_excitation_attempts):
                ### timestamp_mu below waits for the gate to close, so each
                ### attempt starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + gate_end_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                n_clicked = 0
                click_sum_mu = int64(0)
                if SPCM0_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_click_time
                if SPCM1_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_click_time
                if SPCM0_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM0_OtherNode_click_time
                if SPCM1_OtherNode_click_time > 0:
                    n_clicked += 1
                    click_sum_mu += SPCM1_OtherNode_click_time

                if n_clicked > 0:
                    n_click_attempts += 1

                if n_clicked == 1 and not prep_cycle:  ### _2: never in a preparation cycle
                    ### HERALD: exactly one click. The mapping plays at that
                    ### click + the lead, as the atom-atom trace plays at the
                    ### mean of its two clicks + the lead. Nothing between the
                    ### photon reads and this at_mu: no resync, no RPC, no input
                    ### read. The mapping lead (t_start_MW_mapping_mu) is the
                    ### slack it has.
                    at_mu(click_sum_mu + mapping_lead_mu)
                    self.core_dma.playback_handle(mapping_handle)
                    heralded = True
                    herald_t1_mu = t1
                    herald_t_end_mu = t_end_SPCM
                    herald_SPCM0_mu = SPCM0_click_time
                    herald_SPCM1_mu = SPCM1_click_time
                    herald_SPCM0_OtherNode_mu = SPCM0_OtherNode_click_time
                    herald_SPCM1_OtherNode_mu = SPCM1_OtherNode_click_time
                    herald_attempt = excitation_attempt
                    break

                ### No herald: drain every clicked channel's extra edges, or
                ### they return as false early clicks in a later attempt
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                ### Any other click (two, three or four SPCMs) ends this
                ### cycle's attempts too: the next attempt runs only after one
                ### with no click at all, so both nodes' atom-photon
                ### entanglement comes from the same attempt. On to
                ### the atom check, recooling and the next pumping, as after
                ### the last attempt.
                if n_clicked > 0:
                    break

                delay(5 * us)

            if heralded:
                break

            ### Independent schedules; cycle numbers here are one-based.
            recooling_due = do_recooling and (excitation_cycle + 1) % recool_every_n_OP == 0
            atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

            ### ZZ_3 COIL RESET (parity_3), after EVERY non-herald cycle, as between
            ### two parity_11 passes (see the ZZ_3 block and ZZ_3_COIL_RESET_DWELL):
            ### a. 1 ms more at the OP field (parity_11's delay before its
            ###    second_shot, experiment_functions.py 6940);
            ### b. the PGC coils, both nodes, 0.4 ms settle -- now every cycle;
            ### c. dark at the PGC field until the coils will have sat at PGC for
            ###    ZZ_3_COIL_RESET_DWELL when the next OP trace starts. The light
            ###    below (recool, check, post-check recool) is subtracted so it
            ###    still runs last; its switching edges (~0.3 ms) are not.
            self.core.break_realtime()
            ### _2: the preparation cycle's excitation trace has played: the
            ### gated GRIN2 RF goes back on here, 1 ms before the PGC coils
            if prep_cycle and excitation_cycle == n_prep - 1:
                if prep_gate_Node1:
                    self.dds_GRIN2_Node1.sw.on()
                if prep_gate_Node2:
                    self.dds_GRIN2_Node2.sw.on()
            delay(1 * ms)
            _atom_atom_prepare_PGC_field_both_nodes(self)
            t_coil_reset_wait = ZZ_3_COIL_RESET_DWELL - 0.4 * ms
            if recooling_due:
                t_coil_reset_wait -= self.t_recooling
            if atom_check_due:
                t_coil_reset_wait -= t_atom_check
                if do_recooling:
                    t_coil_reset_wait -= self.t_recooling
            if t_coil_reset_wait > 0.0:
                delay(t_coil_reset_wait)

            ### 1. Periodic recooling, independently of atom checking.
            if recooling_due:
                self.core_dma.playback_handle(recooling_handle)
                delay(5 * us)

            ### 2. Periodic atom check. PGC coils are already settled above.
            if atom_check_due:
                self.dds_cooling_DP_Node1.set(frequency=self.f_cooling_DP_RO_Node1, amplitude=self.ampl_cooling_DP_RO_Node1)
                self.dds_cooling_DP_Node2.set(frequency=self.f_cooling_DP_RO_Node2, amplitude=self.ampl_cooling_DP_RO_Node2)
                delay(5 * us)

                ### fiber AOMs first, then the light reaches both atoms on one timestamp
                self.dds_AOM_A1_Node1.sw.on()
                self.dds_AOM_A1_Node2.sw.on()
                self.dds_AOM_A2_Node1.sw.on()
                self.dds_AOM_A2_Node2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.on()
                self.dds_AOM_A3_Node2.sw.on()
                self.dds_AOM_A4_Node1.sw.on()
                self.dds_AOM_A4_Node2.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.on()
                    self.dds_AOM_A6_Node1.sw.on()
                else:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.on()
                    self.dds_AOM_A6_Node2.sw.on()
                else:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()
                delay(5 * us)
                self.dds_cooling_DP_Node1.sw.on()
                self.dds_cooling_DP_Node2.sw.on()
                self.ttl_repump_switch_Node1.off()
                self.ttl_repump_switch_Node2.off()
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(t_atom_check)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(t_atom_check)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())
                AllSPCMs_RO_atom_check_array[n_passed_atom_checks] = AllSPCMs_RO_atom_check

                ### stop once either atom is lost
                if AllSPCMs_RO_atom_check / t_atom_check < self.two_atom_threshold:
                    delay(100 * us)
                    break
                n_passed_atom_checks += 1

                ### The gate read returns a few us before the switch-offs
                ### below, which sit 10 us after the gate: 20 us lead first.
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 20000:
                    delay_mu(20000 - slack)
                delay(10 * us)
                self.dds_cooling_DP_Node1.sw.off()
                self.dds_cooling_DP_Node2.sw.off()
                self.ttl_repump_switch_Node1.on()
                self.ttl_repump_switch_Node2.on()
                delay(5 * us)
                self.dds_AOM_A1_Node1.sw.off()
                self.dds_AOM_A1_Node2.sw.off()
                self.dds_AOM_A2_Node1.sw.off()
                self.dds_AOM_A2_Node2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3_Node1.sw.off()
                self.dds_AOM_A3_Node2.sw.off()
                self.dds_AOM_A4_Node1.sw.off()
                self.dds_AOM_A4_Node2.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams_Node1:
                    self.dds_AOM_A5_Node1.sw.off()
                    self.dds_AOM_A6_Node1.sw.off()
                if not self.PGC_and_RO_with_on_chip_beams_Node2:
                    self.dds_AOM_A5_Node2.sw.off()
                    self.dds_AOM_A6_Node2.sw.off()

                ### resync for the next cycle's pumping trace, which sets the
                ### OP coils itself (the switch-offs above left little slack)
                self.core.break_realtime()

                ### 3. A passed check always gets recooling when enabled,
                ### even if the regular recooling schedule was not due.
                ### On coincident schedules, this is deliberately a SECOND
                ### pulse: regular recool -> check -> post-check recool.
                ### The check left the PGC coils unchanged; only DDS settings
                ### switch from each node's RO settings back to its PGC values.
                if do_recooling:
                    self.core_dma.playback_handle(recooling_handle)
                    delay(5 * us)

            delay(5 * us)

        parity_RO_Node1 = 0
        parity_RO_Node2 = 0
        if heralded:
            ### The mapping playback left the cursor at its end; resync only
            ### if it fell behind, as parity_11 does.
            self.core.break_realtime()
            delay(5 * us)
            self.core_dma.playback_handle(blow_away_handle)
            delay(5 * us)
            parity_RO_Node1, parity_RO_Node2 = two_node_alternating_windows(self)

            ### The heralding channels' extra edges, drained only now, as in
            ### parity_11, so the mapping jump above had no extra input reads
            if herald_SPCM0_mu > 0: self.ttl_SPCM0.count(herald_t_end_mu)
            if herald_SPCM1_mu > 0: self.ttl_SPCM1.count(herald_t_end_mu)
            if herald_SPCM0_OtherNode_mu > 0: self.ttl_SPCM0_OtherNode.count(herald_t_end_mu)
            if herald_SPCM1_OtherNode_mu > 0: self.ttl_SPCM1_OtherNode.count(herald_t_end_mu)
            self.core.break_realtime()

            ### one entry per herald
            self.append_to_dataset('SPCM0_SinglePhoton', 1.0 if herald_SPCM0_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_SinglePhoton', 1.0 if herald_SPCM1_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', 1.0 if herald_SPCM0_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', 1.0 if herald_SPCM1_OtherNode_mu > 0 else 0.0)
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_mu) if herald_SPCM0_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_mu) if herald_SPCM1_mu > 0 else -1.0)
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM0_OtherNode_mu) if herald_SPCM0_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps',
                                   self.core.mu_to_seconds(herald_SPCM1_OtherNode_mu) if herald_SPCM1_OtherNode_mu > 0 else -1.0)
            self.append_to_dataset('reference_tStamps_t1', self.core.mu_to_seconds(herald_t1_mu))
            self.append_to_dataset('excitation_attempt_of_row', herald_attempt)
            # New metadata has NO leading dummy row. Cycle index is zero-based:
            # 0 = first excitation cycle after this pass's loading/first-shot stage.
            # Append only after completed atomic readout, beside the same herald row.
            self.append_to_dataset('excitation_cycle_of_row', excitation_cycle - n_prep)  ### _2: excitation cycles only
            self.append_to_dataset('atom_check_every_n_of_row', atom_check_every_n)
            self.append_to_dataset('recool_every_n_OP_of_row', recool_every_n_OP)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node1', parity_RO_Node1)
            self.append_to_dataset('AllSPCMs_alternating_parity_RO_Node2', parity_RO_Node2)
            self.append_to_dataset('parity_angle_780_HWP_Node1', self.target_780_HWP_Node1)
            self.append_to_dataset('parity_angle_780_HWP_Node2', self.target_780_HWP_Node2)
            self.append_to_dataset('parity_angle_780_QWP_Node1', self.target_780_QWP_Node1)
            self.append_to_dataset('parity_angle_780_QWP_Node2', self.target_780_QWP_Node2)

            ### Actual programmed analysis settings, one row per one-click herald.
            self.append_to_dataset('parity_MW_RF_phase_turns_Node1', self._atom_atom_phase_Node1)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node1', self.t_MW_RF_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node1', self.t_MW_RF_pi_pulse_Node1)
            self.append_to_dataset('parity_MW_RF_phase_turns_Node2', self._atom_atom_phase_Node2)
            self.append_to_dataset('parity_MW_RF_pulse_s_Node2', self.t_MW_RF_pulse_Node2)
            self.append_to_dataset('parity_MW_RF_pi_pulse_s_Node2', self.t_MW_RF_pi_pulse_Node2)

        ### The traces baked in the A5/A6 amplitudes at record time and the
        ### loader may have run feedback since: restore the live ones while
        ### the RF switches are off.
        self.core.break_realtime()
        self.dds_AOM_A5_Node1.set(frequency=self.AOM_A5_freq_Node1, amplitude=self.stabilizer_AOM_A5_Node1.amplitude)
        self.dds_AOM_A6_Node1.set(frequency=self.AOM_A6_freq_Node1, amplitude=self.stabilizer_AOM_A6_Node1.amplitude)
        self.dds_AOM_A5_Node2.set(frequency=self.AOM_A5_freq_Node2, amplitude=self.stabilizer_AOM_A5_Node2.amplitude)
        self.dds_AOM_A6_Node2.set(frequency=self.AOM_A6_freq_Node2, amplitude=self.stabilizer_AOM_A6_Node2.amplitude)
        delay(5 * us)

        self.dds_GRIN2_Node1.sw.off()
        self.dds_GRIN2_Node2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1_Node1.sw.off()
        self.dds_AOM_A1_Node2.sw.off()
        self.dds_AOM_A2_Node1.sw.off()
        self.dds_AOM_A2_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A3_Node1.sw.off()
        self.dds_AOM_A3_Node2.sw.off()
        self.dds_AOM_A4_Node1.sw.off()
        self.dds_AOM_A4_Node2.sw.off()
        delay(5 * us)
        self.dds_AOM_A5_Node1.sw.off()
        self.dds_AOM_A5_Node2.sw.off()
        self.dds_AOM_A6_Node1.sw.off()
        self.dds_AOM_A6_Node2.sw.off()
        delay(0.1 * ms)

        ### end_measurement writes this pass's readouts at the current index
        ### and steps it; only a herald keeps the step, as in parity_11, so
        ### n_measurements counts heralded events.
        measurement_this_pass = self.measurement
        end_measurement(self)
        if not heralded:
            self.measurement = measurement_this_pass

        self.core.break_realtime()

        ### Save exactly the passed checks, including a passed final-cycle
        ### check. Do not infer their count from the zero-based cycle index.
        for val in AllSPCMs_RO_atom_check_array[0:n_passed_atom_checks]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        self.append_to_dataset('n_photon_events', n_click_attempts)
        self.append_to_dataset('n_excitation_cycles', excitation_cycle - n_prep)  ### _2: -1 = ended in preparation
        ### _2: per pass, for the retention from the first shot in both arms
        self.append_to_dataset('local_phase_pass_prep_cycles', n_prep)
        self.append_to_dataset('local_phase_pass_heralded', 1 if heralded else 0)
        self.append_to_dataset('local_phase_pass_checks_passed', n_passed_atom_checks)
        self.core.break_realtime()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('n_passes_per_iteration', n_passes)


def Two_nodes_atom_atom_local_phase_2_experiment(self):
    """Local phase reference with an optional PREPARATION-ONLY cycle (2026-11-30, Node2 Stage 1 pilot).

    Two_nodes_atom_atom_local_phase_experiment with three changes; its
    docstring applies otherwise (one excited node, the idle node's
    p_GRIN2_excitation = -150.0, the one-click herald, the coil reset).

    1. THE CONDITION per scan point: dummy_variable = 1000 x condition + the
       EXCITED node's RF phase in turns, [0, 1); the idle node's phase is 0.
           condition 0: arm A (the current sequence), X readout (pi/2)
           condition 1: arm B (one preparation-only cycle), X readout
           condition 2: arm A, Z readout (no analysis pulse on the excited node)
           condition 3: arm B, Z readout
       So A and B points interleave inside one run, i.e. one calibration
       epoch. The idle node always plays its pi/2 analysis. Z needs the Z
       photon plates (the run's node dictionary); nothing here moves plates.
    2. THE KERNEL: _run_atom_atom_local_phase_scan_ZZ_3_2 with
       _local_phase_prep_cycles = 0 (arm A: _run_atom_atom_local_phase_scan_ZZ_3
       event for event) or 1 (arm B: one complete cycle with the excited node's
       GRIN2 RF off before the first excitation cycle of every pass; no herald
       from it). See the kernel's docstring.
    3. THE RECORDS. Per herald, host-side after the scan point:
       local_phase_condition_of_row, local_phase_prep_cycles_of_row (physical
       preparation cycles before the pass's first excitation cycle),
       local_phase_readout_Z_of_row, the PROGRAMMED leads
       local_phase_lead_mu_Node1_of_row / _Node2_of_row and the playback lead
       local_phase_playback_lead_mu_of_row (their minimum, after the herald
       click), and the excited node's calibration in use
       (local_phase_f11_Hz_of_row, local_phase_f_m11_Hz_of_row,
       local_phase_f_MW_RF_Hz_of_row, local_phase_t_MW11_s_of_row).
       excitation_cycle_of_row is the ACCEPTED excitation-cycle index (0 = the
       first excitation cycle). Per pass (kernel): local_phase_pass_prep_cycles,
       local_phase_pass_heralded, local_phase_pass_checks_passed. Per scan
       point: local_phase_point_condition, local_phase_point_t_start_s /
       _t_end_s (host clock around the kernel call, compile included) and
       local_phase_point_heralds. All of these are programmed values or
       recorded outcomes: command timing reconstructed from them is an
       analysis step, and none of it is a measured hardware latency.

    Host-side, no @kernel.
    """
    import math
    import time

    # dummy_variable = 1000 x condition + the excited node's phase in TURNS
    value = float(self.dummy_variable)
    if not math.isfinite(value) or not 0.0 <= value < 4000.0:
        raise ValueError("dummy_variable = 1000 x condition + the excited node's phase in TURNS (condition 0 A/X, "
                         "1 B/X, 2 A/Z, 3 B/Z; 1000.25 = arm B, X readout, 0.25 turn): use [0, 4000).")
    condition = int(math.floor(value / 1000.0))
    phase = round(value - 1000.0 * condition, 12)
    if not 0.0 <= phase < 1.0:
        raise ValueError("dummy_variable: the part below the thousands is the excited node's phase in turns, [0, 1).")
    n_prep = condition % 2
    z_readout = condition >= 2
    # Existing GVS resolves these names before calling the host entry point.
    if getattr(self, "scan_variable1", None) not in (None, "dummy_variable"):
        raise ValueError("For this entry point scan dummy_variable only.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("Leave scan_variable2_name empty: dummy_variable carries the condition and the phase.")

    # LOCAL MODE: exactly one node's excitation on; the idle node's is off by
    # the run-only override p_GRIN2_excitation = -150.0 in its node dictionary.
    excited = [node for node in ("Node1", "Node2")
               if float(getattr(self, "p_GRIN2_excitation_" + node)) > LOCAL_PHASE_EXCITATION_OFF_DB]
    if len(excited) != 1:
        raise ValueError("Local phase scan: exactly one node's excitation must be on. Override the idle "
                         "node's p_GRIN2_excitation = -150.0 in its node dictionary.")
    excited_node = excited[0]
    pi1 = float(self.t_MW_RF_pi_pulse_Node1)
    pi2 = float(self.t_MW_RF_pi_pulse_Node2)
    if (not math.isfinite(pi1) or pi1 <= 0.0
            or not math.isfinite(pi2) or pi2 <= 0.0):
        raise ValueError("Calibrate positive t_MW_RF_pi_pulse_Node1 and Node2 first.")
    pulse1, pulse2 = 0.5 * pi1, 0.5 * pi2
    if (self.core.seconds_to_mu(pulse1) <= 0
            or self.core.seconds_to_mu(pulse2) <= 0):
        raise ValueError("Each pi/2 analysis pulse must span at least one machine unit.")
    if z_readout:
        # Z readout: no analysis pulse on the excited node (the recorder plays
        # MW+RF only for a positive pulse); the idle node keeps its pi/2
        if excited_node == "Node1":
            pulse1 = 0.0
        else:
            pulse2 = 0.0
    phase1 = phase if excited_node == "Node1" else 0.0
    phase2 = phase if excited_node == "Node2" else 0.0
    for name in ("atom_check_every_n", "recool_every_n_OP"):
        interval = float(getattr(self, name))
        if not math.isfinite(interval) or interval < 1 or int(interval) != interval:
            raise ValueError(name + " must be a positive integer.")
    cooling = float(self.t_recooling)
    if not math.isfinite(cooling) or cooling <= 0.0:
        raise ValueError("This experiment requires t_recooling > 0: recooling follows every passed atom check.")

    metadata = (
        "excitation_cycle_of_row", "atom_check_every_n_of_row", "recool_every_n_OP_of_row",
        "parity_MW_RF_phase_turns_Node1", "parity_MW_RF_phase_turns_Node2",
        "parity_MW_RF_pulse_s_Node1", "parity_MW_RF_pulse_s_Node2",
        "parity_MW_RF_pi_pulse_s_Node1", "parity_MW_RF_pi_pulse_s_Node2",
    )
    lead1 = int(self.t_start_MW_mapping_mu_Node1)
    lead2 = int(self.t_start_MW_mapping_mu_Node2)
    row_values = (
        ("local_phase_condition_of_row", condition),
        ("local_phase_prep_cycles_of_row", n_prep),
        ("local_phase_readout_Z_of_row", 1 if z_readout else 0),
        ("local_phase_lead_mu_Node1_of_row", lead1),
        ("local_phase_lead_mu_Node2_of_row", lead2),
        ("local_phase_playback_lead_mu_of_row", min(lead1, lead2)),
        ("local_phase_f11_Hz_of_row", float(getattr(self, "f_microwaves_11_dds_" + excited_node))),
        ("local_phase_f_m11_Hz_of_row", float(getattr(self, "f_microwaves_m11_dds_" + excited_node))),
        ("local_phase_f_MW_RF_Hz_of_row", float(getattr(self, "f_MW_RF_dds_" + excited_node))),
        ("local_phase_t_MW11_s_of_row", float(getattr(self, "t_microwave_11_pulse_" + excited_node))),
    )
    per_pass = ("local_phase_pass_prep_cycles", "local_phase_pass_heralded", "local_phase_pass_checks_passed")
    per_point = ("local_phase_point_condition", "local_phase_point_t_start_s", "local_phase_point_t_end_s",
                 "local_phase_point_heralds")
    # These existing angle lists have NO leading dummy row in the current Base.
    # Using their length distinguishes a new run/retry from the next scan point.
    angles = self.get_dataset("parity_angle_780_HWP_Node1", archive=False)
    n_before = len(angles)
    if n_before == 0:
        # Reset stale master-side arrays from any earlier RID as well.
        for key in metadata + tuple(key for key, _ in row_values) + per_pass + per_point:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata + tuple(key for key, _ in row_values):
            value = self.get_dataset(key, default=None, archive=False)
            if value is None or len(value) != n_before:
                raise ValueError("Per-herald metadata is absent or misaligned: " + key)
    pass_lengths = {key: len(self.get_dataset(key, default=[], archive=False)) for key in per_pass}

    settings = {
        "t_MW_RF_pulse_Node1": pulse1,
        "t_MW_RF_pulse_Node2": pulse2,
    }
    saved = {key: getattr(self, key) for key in settings}
    # Private, run-local inputs to the kernel/recorder; not persistent variables.
    self._atom_atom_phase_Node1 = phase1
    self._atom_atom_phase_Node2 = phase2
    self._local_phase_prep_cycles = n_prep
    self._local_phase_prep_gate_Node1 = excited_node == "Node1"
    self._local_phase_prep_gate_Node2 = excited_node == "Node2"
    try:
        for key, value in settings.items():
            setattr(self, key, value)
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        for key, value in (
            ("atom_check_every_n_two_nodes", int(self.atom_check_every_n)),
            ("recool_every_n_OP_two_nodes", int(self.recool_every_n_OP)),
            ("phase_MW_RF_turns_Node1", phase1),
            ("phase_MW_RF_turns_Node2", phase2),
            ("atomic_parity_basis", "local_Z_readout" if z_readout else "local_equatorial_phase_scan"),
            ("atomic_parity_phase_source", "dummy_variable_1000xcondition_plus_excited_node_phase_in_turns"),
            ("atomic_parity_code_version", "20261130_local_phase_prep_cycle_v1"),
            ("atomic_parity_base_commit", "d6cb5ee84787ed1315a26d78f895fe28f072bcf3"),
            ("atomic_parity_mode", "local_one_click_herald"),
            ("atomic_parity_excited_node", excited_node),
            ("atom_atom_herald_clicks", 1),
            ("atom_atom_mapping_reference", "herald_click"),
            ("recooling_reuses_atom_check_PGC_field", True),
            ("atom_atom_maintenance_order",
             "coil_reset_every_cycle_then_periodic_recool_then_check_then_recool_if_passed"),
            ("atom_atom_coil_reset_PGC_dwell_s", ZZ_3_COIL_RESET_DWELL),
            ("atom_atom_PGC_settle_s", 0.4 * ms),
            ("excitation_cycle_index_base", 0),
            ("atom_atom_cycle_log_version", "20261111_v2_unseeded"),
            ("local_phase_condition_encoding",
             "dummy_variable = 1000 x condition + excited-node phase (turns); 0 A/X, 1 B/X, 2 A/Z, 3 B/Z"),
            ("local_phase_prep_cycle_definition",
             "complete cycle with the excited node's GRIN2 RF off: OP, excitation trace and photon reads (no "
             "herald), 1 ms at the OP field, coil reset dwell, recool, atom check, recool"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        # Scalars describe the last point. The kernel appends the metadata above
        # per herald AFTER BA and fluorescence, never on the herald path.
        t_start = time.time()
        _run_atom_atom_local_phase_scan_ZZ_3_2(self)
        t_end = time.time()
    except _AtomAtomPhaseRTIOUnderflow:
        # As in Two_nodes_atom_atom_local_phase_experiment, plus the per-pass
        # arrays (trimmed to their length at this point's start).
        if getattr(self, "enable_Catch_UnderFlow", False):
            for key in metadata:
                values = self.get_dataset(key, archive=False)
                self.set_dataset(key, list(values[:n_before]),
                                 broadcast=True, persist=False, archive=True)
            for key, length in pass_lengths.items():
                values = self.get_dataset(key, default=[], archive=False)
                self.set_dataset(key, list(values[:length]),
                                 broadcast=True, persist=False, archive=True)
        raise
    finally:
        # Do not make the temporary analysis-pulse durations new live defaults.
        for key, value in saved.items():
            setattr(self, key, value)

    # Host-side records of this completed scan point: one row per new herald.
    n_new = len(self.get_dataset("parity_angle_780_HWP_Node1", archive=False)) - n_before
    for _ in range(n_new):
        for key, value in row_values:
            self.append_to_dataset(key, value)
    for key, value in (("local_phase_point_condition", condition), ("local_phase_point_t_start_s", t_start),
                       ("local_phase_point_t_end_s", t_end), ("local_phase_point_heralds", n_new)):
        self.append_to_dataset(key, value)
