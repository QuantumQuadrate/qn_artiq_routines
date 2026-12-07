from artiq.experiment import *
from artiq.coredevice.ad9910 import (
    PHASE_MODE_ABSOLUTE,
    PHASE_MODE_CONTINUOUS,
    PHASE_MODE_TRACKING,
    RAM_DEST_ASF,
    RAM_MODE_RAMPUP
)
from artiq.coredevice.urukul import CFG_MASK_NU
from artiq.language import us, ns, MHz
import logging
import numpy as np
import math
import pyvisa as visa

import os, sys
cwd = os.getcwd() + "\\"

sys.path.append(cwd)
sys.path.append(cwd+"\\repository\\qn_artiq_routines")

from utilities.conversions import dB_to_V_kernel as dB_to_V
from subroutines.k10cr1_functions import *
from utilities.helper_functions import _rand_shift, _count_threshold_crossings_in_loading_window

"""
Table of contents:
1. Subroutine functions
2. Experiment functions
3. Diagnostic functions
"""

###############################################################################
# 1. SUBROUTINE FUNCTIONS
# These are functions that get used within various experiments. they are not
# intended to be run in a standalone fashion, e.g. from GeneralVariableScan.
# Consequently, note that the name should not end in "experiment"
###############################################################################

@kernel
def run_feedback_and_record_FORT_MM_power(self, record_power = True):
    """
    Function:
        1. Runs feedback to everything in list (6 MOT AOMs and 3 FORT setpoints)
        2. records FORT MM and APD powers

    * IF you want to only run feedback and disable recording, set "record_power = False"

    """
    self.stabilizer_FORT.run(setpoint_index=2)  # FORT science holding setpoint
    delay(0.1*ms)
    self.stabilizer_FORT.run(setpoint_index=1)  # FORT science setpoint
    delay(0.1*ms)
    self.laser_stabilizer.run() # 6 MOT AOMs and FORT loading setpoint
    delay(0.1*ms)

    ## if self.laser_stabilizer.run() is in the last sequence, it will leave the FORT at loading setpoint.

    ## record FORT MM and APD powers
    if record_power:
        ### The three stabilizer runs above budget their time with fixed
        ### delays and never call break_realtime, so any host work that
        ### outruns those budgets erodes slack permanently. Nothing below is
        ### timing-critical relative to the feedback, so resync the cursor
        ### before driving the FORT switch rather than inheriting whatever
        ### slack the feedback left. (Observed as RTIOUnderflow on channel 39
        ### with ~-5.9 ms slack under the DRTIO master gateware, which costs
        ### slightly more CPU per RTIO event than the standalone build.)
        self.core.break_realtime()
        self.dds_FORT.sw.on()  ### turns FORT on
        delay(0.1*ms)

        record_FORT_MM_power(self)
        record_FORT_APD_power(self)

    ### Feedback is wall-clock work: three stabilizer runs, each doing
    ### blocking sampler reads and dataset writes, budgeted only with fixed
    ### 0.1 ms delays. Whatever the host overruns is slack lost for good,
    ### and with record_power=False nothing above restores it, so the
    ### CALLER's next RTIO event is submitted in the past -- observed as
    ### RTIOUnderflow at -5.58 ms on channel 56 (dds_microwaves.sw)
    ### immediately after this returned. Restoring here covers every call
    ### site at once; no caller can rely on a deterministic cursor across a
    ### feedback run, and the branch above has restored since 2026-09-10.
    self.core.break_realtime()

@kernel
def tune_shims_for_atom_loading(self) -> TInt32:
    """
    Helper function for automatic shim tuning during atom loading.
    Scan AX_volts_MOT and AY_volts_MOT within +/-0.3 V of their current values.
    Keep MOT+FORT on continuously (assumed already on when this is called).
    Use single_atom_threshold_for_loading as threshold (counts/s).
    Update AX_volts_MOT and AY_volts_MOT datasets ONLY if strictly better than baseline.
    Returns 1 if updated, 0 otherwise.

    It checks atom loading at shim values with grid points that vary slightly in each trial.
    Otherwise, the grid points will always be limited to a few shim values and the code toggles
    between these values only.

    Akbar 2025-12-17
    """
    self.core.break_realtime()

    # --- config ---
    gate_time = 20 * ms
    n_samples = 50                  # 1s = gate_time * n_samples evaluation window
    target_crossings = 8           # early exit threshold

    coarse_step = 0.15
    fine_step   = 0.05
    fine_span   = 0.10              # search +/- 0.10 V around best in fine pass

    # --- anchor (safety box around current shims) ---
    ax0 = self.AX_volts_MOT
    ay0 = self.AY_volts_MOT
    ax_min, ax_max = ax0 - 0.3, ax0 + 0.3
    ay_min, ay_max = ay0 - 0.3, ay0 + 0.3

    # If current point is already good enough, do nothing
    self.zotino0.set_dac([self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, ax0, ay0],
                         channels=self.coil_channels)
    delay(3 * s) ### warm up
    baseline = _count_threshold_crossings_in_loading_window(
        self, self.single_atom_threshold_for_loading, gate_time, n_samples)
    if baseline >= target_crossings:
        return 0

    best_atoms = baseline
    best_ax, best_ay = ax0, ay0

    # --- per-call grid dithers (change EVERY call, even hours later) ---
    coarse_shift_x = _rand_shift(self, coarse_step, 1)
    coarse_shift_y = _rand_shift(self, coarse_step, 2)
    fine_shift_x   = _rand_shift(self, fine_step,   3)
    fine_shift_y   = _rand_shift(self, fine_step,   4)

    # --- coarse scan: dx,dy in [-0.3, +0.3] step 0.15, with dithers ---
    # points per axis: 5  (i=0..4)
    for ix in range(5):
        dx = (-0.30 + ix * coarse_step) + coarse_shift_x
        ax = ax0 + dx
        if ax < ax_min: ax = ax_min
        elif ax > ax_max: ax = ax_max

        for iy in range(5):
            dy = (-0.30 + iy * coarse_step) + coarse_shift_y
            ay = ay0 + dy
            if ay < ay_min: ay = ay_min
            elif ay > ay_max: ay = ay_max

            delay(1 * ms)

            self.zotino0.set_dac([self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, ax, ay],
                                 channels=self.coil_channels)
            delay(1 * ms)

            atoms = _count_threshold_crossings_in_loading_window(
                self, self.single_atom_threshold_for_loading, gate_time, n_samples)

            # EARLY EXIT: accept immediately if "good enough"
            if atoms >= target_crossings:
                self.AX_volts_MOT = ax
                self.AY_volts_MOT = ay
                self.set_dataset("AX_volts_MOT", ax, broadcast=True, persist=True)
                self.set_dataset("AY_volts_MOT", ay, broadcast=True, persist=True)
                self.print_async("Target loading reached at ", atoms)
                delay(1 * ms)
                return 1

            if atoms > best_atoms:
                self.print_async("Best atom loading crossing threshold so far (coarse scan): ", atoms)
                best_atoms, best_ax, best_ay = atoms, ax, ay

    # --- fine scan around best: +/- fine_span with step 0.05, with dithers ---
    # points per axis: 5  (i=0..4) covering [-0.10, -0.05, 0, +0.05, +0.10] + shift
    for ix in range(5):
        dx = (-fine_span + ix * fine_step) + fine_shift_x
        ax = best_ax + dx
        if ax < ax_min: ax = ax_min
        elif ax > ax_max: ax = ax_max

        for iy in range(5):
            dy = (-fine_span + iy * fine_step) + fine_shift_y
            ay = best_ay + dy
            if ay < ay_min: ay = ay_min
            elif ay > ay_max: ay = ay_max

            delay(1 * ms)

            self.zotino0.set_dac([self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, ax, ay],
                                 channels=self.coil_channels)
            delay(1 * ms)

            atoms = _count_threshold_crossings_in_loading_window(
                self, self.single_atom_threshold_for_loading, gate_time, n_samples)

            if atoms >= target_crossings:
                self.AX_volts_MOT = ax
                self.AY_volts_MOT = ay
                self.set_dataset("AX_volts_MOT", ax, broadcast=True, persist=True)
                self.set_dataset("AY_volts_MOT", ay, broadcast=True, persist=True)
                self.print_async("Target loading reached at ", atoms)
                delay(1 * ms)
                return 1

            if atoms > best_atoms:
                self.print_async("Best atom loading crossing threshold so far (fine scan): ", atoms)
                best_atoms, best_ax, best_ay = atoms, ax, ay

    # --- update only if improved ---
    if (best_atoms > baseline) and ((best_ax != ax0) or (best_ay != ay0)):
        self.AX_volts_MOT = best_ax
        self.AY_volts_MOT = best_ay
        self.set_dataset("AX_volts_MOT", best_ax, broadcast=True, persist=True)
        self.set_dataset("AY_volts_MOT", best_ay, broadcast=True, persist=True)
        delay(1 * ms)
        return 1

    return 0

@kernel
def load_MOT_and_FORT(self):
    """
    The FORT loading sequence, from loading a MOT to hopefully trapping one atom

    Loads the MOT then the turns on the FORT and waits a fixed amount of time
    to load an atom. Optionally, the FORT can be turned on right away if
    FORT_on_at_start is True.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP


    :param self: the experiment instance
    :return:
    """
    #todo: [changes] getting read of FORT_on_at_MOT_start
    self.dds_FORT.sw.on()
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)

    delay(0.01 * ms)

    # Turn on the MOT coils and cooling light
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
        channels=self.coil_channels)

    # set the cooling DP AOM to the MOT settings
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
    # delay(0.1 * ms)
    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    self.dds_cooling_DP.sw.on()
    self.ttl_repump_switch.off()

    delay(1*ms)

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    self.dds_AOM_A5.sw.on()
    self.dds_AOM_A6.sw.on()

    ### wait for the MOT to load
    delay(self.t_MOT_loading)

    # # todo: make this work for bob too.
    # if self.which_node == 'alice':
    #     self.stabilizer_FORT.run(setpoint_index=1) # the science setpoint
    # elif self.which_node == 'bob':
    #     self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.ampl_FORT_RO)

    self.dds_cooling_DP.sw.off()
    self.ttl_repump_switch.on()
    delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate
    t_gate_end = self.ttl_SPCM0.gate_rising(self.t_SPCM_first_shot)
    self.SPCM0_FORT_science = self.ttl_SPCM0.count(t_gate_end)
    delay(1*ms)

    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

    ### set the coils to PGC settings
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
        channels=self.coil_channels)
    delay(0.4 * ms)  ## coils relaxation time

    ### Lower the FORT to science setpoint
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])


    ###########  PGC on the trapped atom  #############
    if self.do_PGC_after_loading:
        ### set the cooling DP AOM to the PGC settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
        self.ttl_repump_switch.off()  ### turn on MOT RP
        self.dds_cooling_DP.sw.on()  ### turn on cooling
        delay(10 * us)
        if self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(self.t_PGC_after_loading)  ### this is the PGC time
        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling
    ###################################################

@kernel
def load_MOT_and_FORT_until_atom(self):
    """
    Turning on the MOT and FORT light at the same time and monitor SPCM0. Turn off the MOT as soon as an atom is trapped.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP


    :param self: the experiment instance
    :return:
    """

    if self.monitors_for_atom_loading:
        measure_Magnetometer(self)
        delay(1 * ms)
        Sampler_test(self)
        delay(1 * ms)

    ### Set the coils to MOT loading setting
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
        channels=self.coil_channels)

    ### set the cooling DP AOM to the MOT settings
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
    delay(0.1 * ms)

    self.dds_cooling_DP.sw.on()  ### turn on cooling
    self.ttl_repump_switch.off()  ### turn on MOT RP

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    delay(0.1 * ms)
    self.dds_AOM_A5.sw.on()
    self.dds_AOM_A6.sw.on()

    self.dds_FORT.sw.off()
    delay(1*ms)

    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
    self.dds_FORT.sw.on()

    if self.which_node == "alice":
        delay(1 * ms)
        self.zotino0.set_dac([3.5], self.UV_trig_channel)

    max_tries = 100  ### Maximum number of attempts before running the feedback
    atom_check_time = self.t_atom_check_time
    atom_loaded = False
    try_n = 0
    t_before_atom = now_mu() ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
    t_after_atom = now_mu()
    time_without_atom = 0.0

    AllSPCMs_atom_check_loaded = 0  ### for initilization
    AllSPCMs_atom_check_not_loaded = 0

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    while True:
        while not atom_loaded and try_n < max_tries:
            delay(100 * us)  ### Needs a delay of about 100us or maybe less
            with parallel:
                self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

            # SPCM0_atom_check = self.ttl_SPCM0_counter.fetch_count()
            # SPCM1_atom_check = self.ttl_SPCM1_counter.fetch_count()

            # AllSPCMs_atom_check = int((SPCM0_atom_check + SPCM1_atom_check) / 2)
            AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                  self.ttl_SPCM1_counter.fetch_count() + \
                                  self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                  self.ttl_SPCM1_OtherNode_counter.fetch_count())

            try_n += 1

            ### To save only one photon counts of unloaded case for each loaded atom. Otherwise, the unloaded counts
            ### would overwhelm the dataset.
            if try_n == 1:
                AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

            if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                atom_loaded = True
                AllSPCMs_atom_check_loaded = AllSPCMs_atom_check


        if atom_loaded:
            # t_before_atom = t_after_atom ### I don't know why I had this! Removed and seems working fine.
            self.set_dataset("time_without_atom", 0.0, broadcast=True) ### resetting time_without_atom when we load an atom
            t_after_atom = now_mu()

            ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
            self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_loaded)
            self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
            delay(1 * ms)
            break  ### Exit the outer loop if an atom is loaded

        #### time_without_atom shows how long is passed from the previous atom loading. Calculated only when try_n > max_tries
        delay(0.1 * ms)
        t_no_atom = now_mu()
        time_without_atom = self.core.mu_to_seconds(t_no_atom - t_before_atom)
        self.set_dataset("time_without_atom", time_without_atom, broadcast=True)

        ### If max_tries reached and still no atom, run feedback
        if self.enable_laser_feedback:
            # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
            # delay(0.1 * ms)
            # self.zotino0.set_dac([0.0], self.Osc_trig_channel)
            delay(0.1 * ms) ### necessary to avoid underflow

            ### Same as load_until_atom_smooth_FORT_recycle: the slack is eaten
            ### by the set_dataset RPC above, NOT by the DRTIO crossing -- both
            ### destinations measured the same 1 us minimum lead, so Node1 is
            ### exposed here too. This branch has already given up on the
            ### current loading attempt, so nothing here is timing-critical.
            self.core.break_realtime()

            ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
            ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
            delay(0.1 * ms)
            run_feedback_and_record_FORT_MM_power(self, record_power = False)
            self.n_feedback_per_iteration += 1
            # bug -- microwave dds and FORT are off after AOM feedback; not clear why yet. for now, just turn them back on
            self.dds_microwaves.sw.on()
            self.dds_FORT.sw.on()
            delay(0.1 * ms)

            try_n = 0

    ### The loading loop above drains a few us of slack per iteration:
    ### host RPCs advance wall clock while the timeline cursor does not
    ### (set_dataset(broadcast) measured at ~4 us through this master,
    ### plus print_async and the per-try CPU work), and nothing in the
    ### loop ever restores it. After a few hundred tries the deficit
    ### reaches milliseconds and the first RTIO event after the loop --
    ### this Zotino write, channel 33 -- is submitted in the past.
    ### Seen at -0.51 ms and -3.58 ms. The loop has just ended and
    ### nothing here is timing-critical, so restore the slack.
    self.core.break_realtime()

    self.zotino0.set_dac([0.0], self.UV_trig_channel)
    delay(100*us)

    ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
        channels=self.coil_channels)
    delay(0.4 * ms)

    self.ttl_repump_switch.on()  ### turn off MOT RP
    self.dds_cooling_DP.sw.off()  ### turn off cooling

    delay(1 * ms)
    delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate

    ### Lower the FORT to science setpoint
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])


    ###########  PGC on the trapped atom  #############
    if self.do_PGC_after_loading:
        ### set the cooling DP AOM to the PGC settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
        delay(1*us)
        if self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        self.ttl_repump_switch.off()  ### turn on MOT RP
        self.dds_cooling_DP.sw.on()  ### turn on cooling
        delay(10 * us)

        delay(self.t_PGC_after_loading)  ### this is the PGC time
        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling
    ###################################################
    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

    ### I don't know what this SPCM0_FORT_science is used for. Set to 0 for now:
    self.SPCM0_FORT_science = 0
    # t_gate_end = self.ttl_SPCM0.gate_rising(self.t_SPCM_first_shot)
    # self.SPCM0_FORT_science = self.ttl_SPCM0.count(t_gate_end)

    ### saving the atom loading time for each loaded atom.
    self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
    self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
    delay(1 * ms)
    self.append_to_dataset("atom_loading_wall_clock", now_mu())  ### just to plot Atom_loading_time vs actual time in analysis
    self.n_atom_loaded_per_iteration += 1
    delay(1 * ms)

@kernel
def load_MOT_and_FORT_until_atom_recycle(self):
    """
    Before attempting to load MOT and FORT, it checks if there is already an atom in the FORT. If not, then it turns on the MOT and FORT
    light at the same time and monitor SPCM0. Turn off the MOT as soon as an atom is trapped.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP

    :param self: the experiment instance
    :return:
    """

    ### First check if there is already an atom in the FORT based on RO2
    delay(100 * us)
    if self.measurement > 0:
        if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.single_atom_threshold:
            atom_loaded = True

            ### Lower the FORT to science setpoint
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

            ###########  PGC on the trapped atom  #############
            if self.do_PGC_after_loading:
                ### Set the coils to PGC setting
                self.zotino0.set_dac(
                    [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                    channels=self.coil_channels)
                delay(0.4 * ms)
                ### set the cooling DP AOM to the PGC settings
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)

                self.dds_AOM_A1.sw.on()
                self.dds_AOM_A2.sw.on()
                self.dds_AOM_A3.sw.on()
                self.dds_AOM_A4.sw.on()
                delay(0.1 * ms)
                if not self.PGC_and_RO_with_on_chip_beams:
                    self.dds_AOM_A5.sw.on()
                    self.dds_AOM_A6.sw.on()

                self.dds_cooling_DP.sw.on()  ### turn on cooling
                self.ttl_repump_switch.off()  ### turn on MOT RP
                delay(self.t_PGC_after_loading)  ### this is the PGC time
                self.dds_cooling_DP.sw.off()  ### turn off cooling
                self.ttl_repump_switch.on()  ### turn off MOT RP
            ###################################################
        else:
            atom_loaded = False
    else:
        atom_loaded = False


    ### load an atom if atom_loaded = False
    if not atom_loaded:

        if self.monitors_for_atom_loading:
            measure_Magnetometer(self)
            delay(1*ms)
            Sampler_test(self)
            delay(1*ms)

        ### Set the coils to MOT loading setting
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
            channels=self.coil_channels)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)

        self.dds_cooling_DP.sw.on()  ### turn on cooling
        self.ttl_repump_switch.off()  ### turn on MOT RP

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        delay(0.1 * ms)
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()

        if self.which_node == 'alice':
            delay(1 * ms)
            self.zotino0.set_dac([3.5], self.UV_trig_channel)

        max_tries = 100  ### Maximum number of attempts before running the feedback
        atom_check_time = self.t_atom_check_time
        try_n = 0
        t_before_atom = now_mu() ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
        t_after_atom = now_mu()
        time_without_atom = 0.0

        AllSPCMs_atom_check_loaded = 0 ### for initilization
        AllSPCMs_atom_check_not_loaded = 0

        while True:
            while not atom_loaded and try_n < max_tries:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

                # AllSPCMs_atom_check = int((self.ttl_SPCM0_counter.fetch_count() + self.ttl_SPCM1_counter.fetch_count()) / 2)
                AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                           self.ttl_SPCM1_counter.fetch_count() + \
                                           self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                           self.ttl_SPCM1_OtherNode_counter.fetch_count())
                try_n += 1

                ### To save only one photon counts of unloaded case for each loaded atom. Otherwise, the unloaded counts
                ### would overwhelm the dataset.
                if try_n==1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

                if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                    delay(100 * us)  ### Needs a delay of about 100us or maybe less
                    atom_loaded = True
                    AllSPCMs_atom_check_loaded = AllSPCMs_atom_check


            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True) ### resetting time_without_atom when we load an atom
                t_after_atom = now_mu()

                ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_loaded)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
                delay(1 * ms)
                break  ### Exit the outer loop if an atom is loaded

            #### time_without_atom shows how long is passed from the previous atom loading. Calculated only when try_n > max_tries
            delay(0.1 * ms)
            t_no_atom = now_mu()
            time_without_atom = self.core.mu_to_seconds(t_no_atom - t_before_atom)
            self.set_dataset("time_without_atom", time_without_atom, broadcast=True)

            ### If max_tries reached and still no atom, run feedback
            if self.enable_laser_feedback:
                delay(0.1 * ms) ### necessary to avoid underflow

                ### Same as load_until_atom_smooth_FORT_recycle: the slack is
                ### eaten by the set_dataset RPC above, NOT by the DRTIO
                ### crossing -- both destinations measured the same 1 us
                ### minimum lead, so Node1 is exposed here too. This branch has
                ### already given up on the current loading attempt, so nothing
                ### here is timing-critical.
                self.core.break_realtime()

                ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
                ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
                delay(0.1 * ms)
                run_feedback_and_record_FORT_MM_power(self, record_power = False)
                self.n_feedback_per_iteration += 1
                # bug -- microwave dds and FORT are off after AOM feedback; not clear why yet. for now, just turn them back on
                self.dds_microwaves.sw.on()
                self.dds_FORT.sw.on()
                delay(0.1 * ms)

                try_n = 0

        ### The loading loop above drains a few us of slack per iteration:
        ### host RPCs advance wall clock while the timeline cursor does not
        ### (set_dataset(broadcast) measured at ~4 us through this master,
        ### plus print_async and the per-try CPU work), and nothing in the
        ### loop ever restores it. After a few hundred tries the deficit
        ### reaches milliseconds and the first RTIO event after the loop --
        ### this Zotino write, channel 33 -- is submitted in the past.
        ### Seen at -0.51 ms and -3.58 ms. The loop has just ended and
        ### nothing here is timing-critical, so restore the slack.
        self.core.break_realtime()

        if self.which_node == 'alice':
            self.zotino0.set_dac([0.0], self.UV_trig_channel)
        delay(100*us)

        ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(0.4 * ms)

        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling

        delay(1 * ms)
        delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate

        ### Lower the FORT to science setpoint
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])


        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
            if self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()
            self.ttl_repump_switch.off()  ### turn on MOT RP
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            # delay(10 * us)

            delay(self.t_PGC_after_loading)  ### this is the PGC time
            self.ttl_repump_switch.on()  ### turn off MOT RP
            self.dds_cooling_DP.sw.off()  ### turn off cooling
        ###################################################

        ### I don't know what this SPCM0_FORT_science is used for. Set to 0 for now:
        self.SPCM0_FORT_science = 0
        # t_gate_end = self.ttl_SPCM0.gate_rising(self.t_SPCM_first_shot)
        # self.SPCM0_FORT_science = self.ttl_SPCM0.count(t_gate_end)

        ### saving the atom loading time for each loaded atom.
        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
        delay(1 * ms)
        self.append_to_dataset("atom_loading_wall_clock", now_mu()) ### just to plot Atom_loading_time vs actual time in analysis
        self.n_atom_loaded_per_iteration += 1
        delay(10 * ms)

@kernel
def load_until_atom_smooth_FORT_recycle(self):
    """
    Based on load_MOT_and_FORT_until_atom_recycle but lowering FORT smoothly to Science set point instead of step function.

    Before attempting to load MOT and FORT, it checks if there is already an atom in the FORT. If not, then it turns on the MOT and FORT
    light at the same time and monitor SPCM0. Turn off the MOT as soon as an atom is trapped.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP

    :param self: the experiment instance
    :return:
    """

    ### First check if there is already an atom in the FORT based on RO2
    ### This will miss the first measurement of each iteration (except the first iteration)
    ### and results in the first RO1 to be less than threshold. But it is OK.
    delay(100 * us)
    if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.single_atom_threshold:
        atom_loaded = True

        # ### Lower the FORT to science setpoint
        # if self.which_node == 'alice':
        #     # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        # elif self.which_node == 'bob':
        #     self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude * self.p_FORT_RO)

        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            ### Set the coils to PGC setting
            self.zotino0.set_dac(
                [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                channels=self.coil_channels)
            delay(1 * ms)
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)

            self.dds_AOM_A1.sw.on()
            self.dds_AOM_A2.sw.on()
            self.dds_AOM_A3.sw.on()
            self.dds_AOM_A4.sw.on()
            delay(0.1 * ms)
            if self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()

            self.dds_cooling_DP.sw.on()  ### turn on cooling
            self.ttl_repump_switch.off()  ### turn on MOT RP
            delay(self.t_PGC_after_loading)  ### this is the PGC time
            self.dds_cooling_DP.sw.off()  ### turn off cooling
            self.ttl_repump_switch.on()  ### turn off MOT RP
        ###################################################
    else:
        atom_loaded = False

    ### load an atom if atom_loaded = False
    if not atom_loaded:

        if self.monitors_for_atom_loading:
            measure_Magnetometer(self)
            delay(1*ms)
            Sampler_test(self)
            delay(1*ms)
            measure_GRIN1(self)
            delay(1 * ms)

        ### Set the coils to MOT loading setting
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
            channels=self.coil_channels)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(1 * ms)

        self.dds_cooling_DP.sw.on()  ### turn on cooling
        self.ttl_repump_switch.off()  ### turn on MOT RP
        delay(0.1 * ms)

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
        delay(0.1 * ms)

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()

        delay(1 * ms)
        self.zotino0.set_dac([3.5], self.UV_trig_channel)

        max_tries = 100  ### Maximum number of attempts before running the feedback
        atom_check_time = self.t_atom_check_time
        try_n = 0
        t_before_atom = now_mu() ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
        t_after_atom = now_mu()
        time_without_atom = 0.0

        AllSPCMs_atom_check_loaded = 0  ### for initilization
        AllSPCMs_atom_check_not_loaded = 0

        shim_tune_runs = 0

        while True:
            while not atom_loaded and try_n < max_tries:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

                AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                          self.ttl_SPCM1_counter.fetch_count() + \
                                          self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                          self.ttl_SPCM1_OtherNode_counter.fetch_count())

                try_n += 1

                ### To save only one photon counts of unloaded case for each loaded atom. Otherwise, the unloaded counts
                ### would overwhelm the dataset.
                if try_n == 1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

                if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                    delay(100 * us)  ### Needs a delay of about 100us or maybe less
                    atom_loaded = True
                    AllSPCMs_atom_check_loaded = AllSPCMs_atom_check


            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True) ### resetting time_without_atom when we load an atom
                t_after_atom = now_mu()

                ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_loaded)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
                delay(1 * ms)
                break  ### Exit the outer loop if an atom is loaded

            #### time_without_atom shows how long is passed from the previous atom loading. Calculated only when try_n > max_tries
            delay(0.1 * ms)
            t_no_atom = now_mu()
            time_without_atom = self.core.mu_to_seconds(t_no_atom - t_before_atom)
            self.set_dataset("time_without_atom", time_without_atom, broadcast=True)

            ### If max_tries reached and atom loading is too bad, run shim tuning.
            t_shim_tune_trigger = 10.0  # seconds
            max_shim_tune_runs = 3  # prevents infinite tuning loop

            if self.tune_shims_when_loading_is_bad and (time_without_atom > t_shim_tune_trigger) and (shim_tune_runs < max_shim_tune_runs):
                self.print_async("Atom loading is bad. Tuning X and Y shims.")
                tune_shims_for_atom_loading(self)
                shim_tune_runs += 1

                ### Shim tuning is host-heavy for the same reason; restore
                ### before going back round the loading loop.
                self.core.break_realtime()

                ### restart the loading attempt with the (possibly) improved shims
                try_n = 0
                t_before_atom = now_mu()
                delay(0.1 * ms)
                continue

            ### If max_tries reached and still no atom, run feedback
            if self.enable_laser_feedback:
                delay(0.1 * ms) ### necessary to avoid underflow

                ### NOT a DRTIO penalty. measure_drtio_event_cost (2026-09-10)
                ### showed master and satellite behave identically: both accept
                ### a 1 us lead and both underflow at 0.5 us. The slack is spent
                ### BEFORE this call -- the set_dataset RPC above and the loop's
                ### host-side work advance wall clock while the cursor stands
                ### still. The observed failure was 0.586 ms behind, ~500x past
                ### that floor, so no plausible delay() would have covered it.
                ### Nothing here is timing-critical (the loop has given up and
                ### feedback is wall-clock work), so restore the slack instead.
                self.core.break_realtime()

                # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
                # delay(0.1 * ms)
                # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

                ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
                ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
                delay(0.1 * ms)
                run_feedback_and_record_FORT_MM_power(self, record_power = False)
                self.n_feedback_per_iteration += 1
                # bug -- microwave dds and FORT are off after AOM feedback; not clear why yet. for now, just turn them back on
                self.dds_microwaves.sw.on()
                self.dds_FORT.sw.on()
                delay(0.1 * ms)

                try_n = 0

        ### The loading loop above drains a few us of slack per iteration:
        ### host RPCs advance wall clock while the timeline cursor does not
        ### (set_dataset(broadcast) measured at ~4 us through this master,
        ### plus print_async and the per-try CPU work), and nothing in the
        ### loop ever restores it. After a few hundred tries the deficit
        ### reaches milliseconds and the first RTIO event after the loop --
        ### this Zotino write, channel 33 -- is submitted in the past.
        ### Seen at -0.51 ms and -3.58 ms. The loop has just ended and
        ### nothing here is timing-critical, so restore the slack.
        self.core.break_realtime()

        self.zotino0.set_dac([0.0], self.UV_trig_channel)
        delay(100*us)

        ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(1 * ms)

        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling

        delay(1 * ms)
        delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate

        ### Lower the FORT to science setpoint
        FORT_ramp1_smoothstep(self, direction="down")
        # if self.which_node == 'alice':
        #     # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        #     FORT_ramp1_smoothstep(self, direction="down")
        # elif self.which_node == 'bob':
        #     # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude * self.p_FORT_RO)
        #     FORT_ramp1_smoothstep(self, direction="down")

        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
            self.ttl_repump_switch.off()  ### turn on MOT RP
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            # delay(10 * us)
            if self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()
            delay(self.t_PGC_after_loading)  ### this is the PGC time
            self.ttl_repump_switch.on()  ### turn off MOT RP
            self.dds_cooling_DP.sw.off()  ### turn off cooling
        ###################################################

        ### I don't know what this SPCM0_FORT_science is used for. Set to 0 for now:
        self.SPCM0_FORT_science = 0
        # t_gate_end = self.ttl_SPCM0.gate_rising(self.t_SPCM_first_shot)
        # self.SPCM0_FORT_science = self.ttl_SPCM0.count(t_gate_end)

        ### saving the atom loading time for each loaded atom.
        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
        delay(1 * ms)
        self.append_to_dataset("atom_loading_wall_clock", now_mu()) ### just to plot Atom_loading_time vs actual time in analysis
        self.n_atom_loaded_per_iteration += 1
        delay(10 * ms)

@kernel
def first_shot(self):
    """
    first atom readout.

    Turns on:
        Cooling DP
        MOT RP
        All 6 fiber AOMs

    Turns off at the end:
        Cooling DP
        MOT RP

    :return:
    """

    ### set the FORT AOM to the science settings
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

    ### set the cooling DP AOM to the readout settings
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)

    self.ttl_repump_switch.off()  ### turn on MOT RP
    self.dds_cooling_DP.sw.on()  ### Turn on cooling
    delay(0.1 * ms)

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    if not self.PGC_and_RO_with_on_chip_beams:
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
    delay(0.1 * ms)

    if self.use_chopped_readout:
        chopped_RO_handle = self.core_dma.get_handle("chopped_RO")
        delay(10 * ms)
        self.ttl_repump_switch.off()  ### turn on MOT RP
        ### DMA playback
        self.core_dma.playback_handle(chopped_RO_handle)
        delay(10 * ms)
        self.SPCM0_RO1 = self.ttl_SPCM0.count(now_mu())
        self.SPCM1_RO1 = self.ttl_SPCM1.count(now_mu())
        self.AllSPCMs_RO1 = int((self.SPCM0_RO1 + self.SPCM1_RO1) / 2)
        delay(0.1 * ms)
        self.dds_cooling_DP.sw.off()  ### turn off cooling
        self.ttl_repump_switch.on()  ### turn off MOT RP
        delay(10 * us)

    else:
        # self.ttl_repump_switch.off()  ### turn on MOT RP
        # self.dds_cooling_DP.sw.on()  ### Turn on cooling
        # delay(0.1 * ms)
        # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
        # delay(0.1 * ms)
        # self.zotino0.set_dac([0.0], self.Osc_trig_channel)
        # delay(1 * ms)
        with parallel:
            self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_first_shot)
            self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_first_shot)
            self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_first_shot)
            self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_first_shot)

        self.SPCM0_RO1 = self.ttl_SPCM0_counter.fetch_count()
        self.SPCM1_RO1 = self.ttl_SPCM1_counter.fetch_count()
        self.SPCM0_OtherNode_RO1 = self.ttl_SPCM0_OtherNode_counter.fetch_count()
        self.SPCM1_OtherNode_RO1 = self.ttl_SPCM1_OtherNode_counter.fetch_count()
        self.AllSPCMs_RO1 = self.SPCM0_RO1 + self.SPCM1_RO1 + self.SPCM0_OtherNode_RO1 + self.SPCM1_OtherNode_RO1
        delay(0.1 * ms)
        self.dds_cooling_DP.sw.off() ### turn off cooling
        self.ttl_repump_switch.on() ### turn off MOT RP
        delay(10 * us)

    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

@kernel
def second_shot(self):
    """
    non-chopped second atom readout.

    Turns on:
        Cooling DP
        MOT RP
        All 6 fiber AOMs

    Turns off at the end:
        Cooling DP
        MOT RP

    warning: assumes the fiber AOMs are already on, which is usually the case
    :return:
    """
    ### set the coils to PGC settings
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
        channels=self.coil_channels)
    delay(1 * ms)  ## coils relaxation time

    ### set the FORT AOM to the readout settings
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
    # FORT_ramp2_smoothstep(self, direction="up")

    ### set the cooling DP AOM to the readout settings
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)

    self.ttl_repump_switch.off()  ### turn on MOT RP
    self.dds_cooling_DP.sw.on()  ### Turn on cooling
    delay(0.1 * ms)

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    if not self.PGC_and_RO_with_on_chip_beams:
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
    else:
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()
    delay(0.1 * ms)

    if self.use_chopped_readout:
        chopped_RO_handle = self.core_dma.get_handle("chopped_RO")
        delay(10 * ms)
        ### DMA playback
        self.core_dma.playback_handle(chopped_RO_handle)
        delay(10 * ms)
        self.SPCM0_RO2 = self.ttl_SPCM0.count(now_mu())
        self.SPCM1_RO2 = self.ttl_SPCM1.count(now_mu())
        self.AllSPCMs_RO2 = int((self.SPCM0_RO2 + self.SPCM1_RO2) / 2)
        delay(0.1 * ms)
        # self.dds_cooling_DP.sw.off()  ### turn off cooling
        # self.ttl_repump_switch.on()  ### turn off MOT RP
        # delay(10 * us)

    # if self.use_chopped_readout:
    #     # rtio_log("chop_RO_counter", 0)
    #     # rtio_log("chop_RO_dma", 0)
    #     delay(10*ms)
    #     ro_dma_handle = self.core_dma.get_handle("second_chopped_readout")
    #     delay(10 * ms)
    #
    #     # todo set RO coils here?
    #
    #     self.ttl_repump_switch.off()  # turns the RP AOM on
    #     self.dds_cooling_DP.sw.off()  # the chop sequence likes to turn the FORT off
    #
    #     delay(1 * ms)
    #     # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
    #     # delay(0.1 * ms)
    #     # self.zotino0.set_dac([0.0], self.Osc_trig_channel)
    #     self.dds_FORT.sw.on()  # the chop sequence likes to turn the FORT off
    #
    #     delay(10 * ms)
    #
    #     # we want to initiate the chop playback and read in detector clicks while the chop sequence is playing.
    #     # the edge_counter.gate_rising(duration) function is equivalent to:
    #     #         edge_counter.set_config(
    #     #             count_rising=count_rising,
    #     #             count_falling=count_falling,
    #     #             send_count_event=False,
    #     #             reset_to_zero=True)
    #     #         delay_mu(duration_mu)
    #     #         edge_counter.set_config(
    #     #             count_rising=False,
    #     #             count_falling=False,
    #     #             send_count_event=True,
    #     #             reset_to_zero=False)
    #     #
    #     # we want the dma playback to happen during the gating, so we call the _set_sensitivity functions directly
    #
    #     now = now_mu()
    #     rtio_log("chop_RO_counter", 1)
    #     self.ttl_SPCM0_counter.set_config(
    #             count_rising=True,
    #             count_falling=False,
    #             send_count_event=False,
    #             reset_to_zero=True)
    #     delay(1*us)
    #     rtio_log("chop_RO_dma", 1)
    #     self.core_dma.playback_handle(ro_dma_handle) # not sure if I need extra delay here
    #     rtio_log("chop_RO_dma", 0)
    #     at_mu(now + self.core.seconds_to_mu(self.t_SPCM_second_shot+10*us))
    #     self.ttl_SPCM0_counter.set_config(
    #             count_rising=False,
    #             count_falling=False,
    #             send_count_event=True,
    #             reset_to_zero=False)
    #     self.SPCM0_RO2 = self.ttl_SPCM0_counter.fetch_count()
    #     rtio_log("chop_RO_counter", 0)
    #     delay(10*ms)

    else:
        with parallel:
            self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_second_shot)
            self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_second_shot)
            self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_second_shot)
            self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_second_shot)

        self.SPCM0_RO2 = self.ttl_SPCM0_counter.fetch_count()
        self.SPCM1_RO2 = self.ttl_SPCM1_counter.fetch_count()
        self.SPCM0_OtherNode_RO2 = self.ttl_SPCM0_OtherNode_counter.fetch_count()
        self.SPCM1_OtherNode_RO2 = self.ttl_SPCM1_OtherNode_counter.fetch_count()
        self.AllSPCMs_RO2 = self.SPCM0_RO2 + self.SPCM1_RO2 + self.SPCM0_OtherNode_RO2 + self.SPCM1_OtherNode_RO2

        delay(0.1 * ms)
        self.dds_cooling_DP.sw.off() ### turn off cooling
        self.ttl_repump_switch.on()  ### turn off MOT RP
        delay(10 * us)

    # ### set the FORT AOM back to loading setting
    # if self.which_node == 'alice':
    #     self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[0])
    # elif self.which_node == 'bob':
    #     self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)

@kernel
def atom_parity_shot(self):
    """
    non-chopped atom readout used in atom parity oscillation experiments. Uses the second_shot parameters.

    Turns on:
        Cooling DP
        MOT RP
        All 6 fiber AOMs

    Turns off at the end:
        Cooling DP
        MOT RP

    warning: assumes the fiber AOMs are already on, which is usually the case
    :return:
    """
    ### set the coils to PGC settings
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
        channels=self.coil_channels)
    delay(1 * ms)  ## coils relaxation time

    ### set the cooling DP AOM to the readout settings
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)

    delay(10 * us)

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    if not self.PGC_and_RO_with_on_chip_beams:
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
    else:
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()
    delay(10 * us)

    self.ttl_repump_switch.off()  ### turn on MOT RP
    self.dds_cooling_DP.sw.on()  ### Turn on cooling
    delay(10 * us)

    with parallel:
        self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_second_shot)
        self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_second_shot)
        self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_second_shot)
        self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_second_shot)

    self.SPCM0_RO2 = self.ttl_SPCM0_counter.fetch_count()
    self.SPCM1_RO2 = self.ttl_SPCM1_counter.fetch_count()
    self.SPCM0_OtherNode_RO2 = self.ttl_SPCM0_OtherNode_counter.fetch_count()
    self.SPCM1_OtherNode_RO2 = self.ttl_SPCM1_OtherNode_counter.fetch_count()
    self.AllSPCMs_parity_RO = self.SPCM0_RO2 + self.SPCM1_RO2 + self.SPCM0_OtherNode_RO2 + self.SPCM1_OtherNode_RO2

    delay(0.1 * ms)
    self.dds_cooling_DP.sw.off()  ### turn off cooling
    self.ttl_repump_switch.on()  ### turn off MOT RP
    delay(10 * us)

@kernel
def recooling_after_first_shot(self):
    """
    Recooling after first shot. Improves the atom temperature.
    At the moment, this is a Node2 specific code, using only MOT 2, 4 for recooling.

    Eunji
    """
    delay(1 * ms)
    self.dds_AOM_A1.sw.off()   ## 1D PGC with beam 2,4
    # self.dds_AOM_A2.sw.off()
    self.dds_AOM_A3.sw.off()   ## 1D PGC with beam 2,4
    # self.dds_AOM_A4.sw.off()
    # self.dds_AOM_A5.sw.off()  ## already off if RO only done with on-chip beams.
    # self.dds_AOM_A6.sw.off()  ## already off if RO only done with on-chip beams.

    delay(10 * us)
    self.dds_cooling_DP.sw.on()  ### turn on cooling
    self.ttl_repump_switch.off()  ### turn on MOT RP

    delay(self.t_recooling_after_first_shot)

    self.dds_cooling_DP.sw.off()  ### turn off cooling
    self.ttl_repump_switch.on()  ### turn off MOT RP
    delay(10 * us)

    ###todo: decide to turn off or on
    ## Turning AOM 1 and 3 back ON so they are in the same state as after first_shot,
    ## to minimize disruptions to the current code.
    # self.dds_AOM_A1.sw.on()
    # self.dds_AOM_A3.sw.on()

@kernel
def record_chopped_RO(self):
    ### Akbar 2025-11-25
    t_FORT_offset = self.core.seconds_to_mu(100 * ns)  ### delay wrt "t0" in each cycle
    t_FORT_OFF = self.core.seconds_to_mu(self.chop_RO_FORT_off)  ### the length of the FORT OFF time

    t_cooling_offset = self.core.seconds_to_mu(self.chop_RO_pulse_offset)  ### delay wrt "t0" in each cycle
    t_cooling_length = self.core.seconds_to_mu(self.chop_RO_pulse_length)  ### duration of the cooling pulse

    t_gate_offset = self.core.seconds_to_mu(self.chop_RO_gate_offset)  ### delay wrt t0 for gate to open
    t_gate_length = self.core.seconds_to_mu(self.chop_RO_gate_length)  ### gate open time

    with self.core_dma.record("chopped_RO"):
        for i in range(4000): ### number of cycles to repeat
            t0 = now_mu()

            at_mu(t0 + t_FORT_offset)
            self.dds_FORT.sw.off()
            at_mu(t0 + t_FORT_offset + t_FORT_OFF)
            self.dds_FORT.sw.on()

            at_mu(t0 + t_cooling_offset)
            # self.dds_MW_RF.sw.on()  ### a dummy dds to turn on instead of cooling
            self.dds_cooling_DP.sw.on()  ### Turn on cooling
            at_mu(t0 + t_cooling_offset + t_cooling_length)
            # self.dds_MW_RF.sw.on()  ### a dummy dds to turn off instead of cooling
            self.dds_cooling_DP.sw.off()  ### Turn off cooling

            at_mu(t0 + t_gate_offset)
            self.ttl0._set_sensitivity(1)
            self.ttl1._set_sensitivity(1)

            at_mu(t0 + t_gate_offset + t_gate_length)
            self.ttl0._set_sensitivity(0)
            self.ttl1._set_sensitivity(0)

            delay(0.5 * us)

@kernel
def chopped_RO(self):
    """
    chopped readout for testing the effect of it on retention, for example.
    Akbar 2025-11-26
    """

    ### Set the coils to PGC_optimization setting to scan the values
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_PGC_optimization, -self.AZ_bottom_volts_PGC_optimization, self.AX_volts_PGC_optimization,
         self.AY_volts_PGC_optimization],
        channels=self.coil_channels)
    delay(1 * ms)

    ### set the cooling DP AOM to the PGC optimization setting to scan the values
    ampl_cooling_DP_PGC_optimization = self.ampl_cooling_DP_MOT * self.p_cooling_DP_PGC_optimization
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC_optimization, amplitude=ampl_cooling_DP_PGC_optimization)

    ### set the FORT AOM to the science settings
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

    self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    delay(1 * ms)

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    if not self.PGC_and_RO_with_on_chip_beams:
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
    else:
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()
    delay(0.1 * ms)

    chopped_RO_handle = self.core_dma.get_handle("chopped_RO")
    delay(10 * ms)
    self.ttl_repump_switch.off()  ### turn on MOT RP
    ### DMA playback
    self.core_dma.playback_handle(chopped_RO_handle)
    delay(10 * ms)
    self.SPCM0_test_RO = self.ttl_SPCM0.count(now_mu())
    delay(0.1 * ms)
    self.dds_cooling_DP.sw.off()  ### turn off cooling
    self.ttl_repump_switch.on()  ### turn off MOT RP

    self.zotino0.set_dac([0.0], self.Osc_trig_channel)
    delay(1 * ms)

    ### Set the coils to PGC setting:
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC,
         self.AY_volts_PGC],
        channels=self.coil_channels)
    delay(1 * ms)

    ### set the cooling DP AOM to the readout settings
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)
    delay(1 * ms)

@kernel
def record_chopped_blow_away(self):
    """Record the chopped blow-away sequence as DMA."""

    n_chop_cycles = int(self.t_blowaway / self.t_BA_chop_period + 0.5)
    assert n_chop_cycles >= 1, "t_blowaway should be >= t_BA_chop_period"

    BA_pulse = self.t_BA_chop_period * 0.35
    period_mu = self.core.seconds_to_mu(self.t_BA_chop_period)
    BA_pulse_length_mu = self.core.seconds_to_mu(BA_pulse)

    with self.core_dma.record("chopped_blow_away"):

        self.ttl_repump_switch.on()  ### Repump AOM OFF

        ### Set blow-away coil voltages using forward scheduling
        self.zotino0.write_dac(self.coil_channels[0], self.AZ_bottom_volts_blowaway)
        self.zotino0.write_dac(self.coil_channels[1], -self.AZ_bottom_volts_blowaway)
        self.zotino0.write_dac(self.coil_channels[2], self.AX_volts_blowaway)
        self.zotino0.write_dac(self.coil_channels[3], self.AY_volts_blowaway)
        delay(1.5 * us)
        self.zotino0.load()

        delay(1 * ms)  ### Physical coil-relaxation time

        ### Configure blow-away light
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_blowaway, amplitude=self.ampl_cooling_DP_MOT)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        ### A6 set in both branches: without it light off put 9 events at one timestamp (RTIO sequence error)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=dB_to_V(-7.0))
        if self.blowaway_light_off:
            self.dds_cooling_DP.sw.off()
            self.dds_AOM_A6.sw.off()
        else:
            self.dds_AOM_A6.sw.on()
            self.dds_cooling_DP.sw.on()

        ### Chopped FORT sequence
        start = now_mu()

        for i in range(n_chop_cycles):
            at_mu(start + i * period_mu)
            self.dds_FORT.sw.off()

            at_mu(start + i * period_mu + BA_pulse_length_mu)
            self.dds_FORT.sw.on()

        at_mu(start + n_chop_cycles * period_mu)
        self.dds_FORT.sw.on()

        ### Turn off blow-away light
        self.dds_cooling_DP.sw.off()
        self.ttl_repump_switch.on()
        self.dds_AOM_A6.sw.off()

        ### Restore normal RF settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_MOT)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

@kernel
def record_chopped_blow_away_dark(self):
    """Record the DARK twin of the chopped blow-away as DMA, "chopped_blow_away_dark".

    The survival-control blow-away of holding_survival_MWRFm11_experiment and
    holding_Ramsey_echo_MWRFm11_experiment: record_chopped_blow_away with the blow-away
    light kept OFF, so a control shot spends the blow-away's time, coil change and FORT
    chops but no state-selective light reaches the atom.

    Identical events at identical times: repump off, blow-away coils and the 1 ms coil
    relaxation, cooling DP set to the blow-away frequency, A1-A5 off, the same A6 set (so the
    SPI timing and the chop start are the same), the same n_chop_cycles FORT chops and the
    same restores. The only difference is the light branch: the two calls that turn the light
    ON in record_chopped_blow_away (dds_AOM_A6.sw.on, dds_cooling_DP.sw.on) are sw.off()
    here. Both are already off at that point (the OP DMA leaves them off), so these keep the
    event count without changing a switch. Independent of blowaway_light_off.

    Not an experiment function: no "experiment" in the name, so the GVS registry skips it.
    """

    n_chop_cycles = int(self.t_blowaway / self.t_BA_chop_period + 0.5)
    assert n_chop_cycles >= 1, "t_blowaway should be >= t_BA_chop_period"

    BA_pulse = self.t_BA_chop_period * 0.35
    period_mu = self.core.seconds_to_mu(self.t_BA_chop_period)
    BA_pulse_length_mu = self.core.seconds_to_mu(BA_pulse)

    with self.core_dma.record("chopped_blow_away_dark"):  ### the dark twin of "chopped_blow_away"

        self.ttl_repump_switch.on()  ### Repump AOM OFF

        ### Set blow-away coil voltages using forward scheduling
        self.zotino0.write_dac(self.coil_channels[0], self.AZ_bottom_volts_blowaway)
        self.zotino0.write_dac(self.coil_channels[1], -self.AZ_bottom_volts_blowaway)
        self.zotino0.write_dac(self.coil_channels[2], self.AX_volts_blowaway)
        self.zotino0.write_dac(self.coil_channels[3], self.AY_volts_blowaway)
        delay(1.5 * us)
        self.zotino0.load()

        delay(1 * ms)  ### Physical coil-relaxation time

        ### Configure blow-away light
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_blowaway, amplitude=self.ampl_cooling_DP_MOT)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()

        ### DARK: the light branch of record_chopped_blow_away (blowaway_light_off False) with its two
        ### sw.on() replaced by sw.off(). The A6 set stays, so the timing below is identical.
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=dB_to_V(-7.0))
        self.dds_AOM_A6.sw.off()
        self.dds_cooling_DP.sw.off()

        ### Chopped FORT sequence
        start = now_mu()

        for i in range(n_chop_cycles):
            at_mu(start + i * period_mu)
            self.dds_FORT.sw.off()

            at_mu(start + i * period_mu + BA_pulse_length_mu)
            self.dds_FORT.sw.on()

        at_mu(start + n_chop_cycles * period_mu)
        self.dds_FORT.sw.on()

        ### Turn off blow-away light
        self.dds_cooling_DP.sw.off()
        self.ttl_repump_switch.on()
        self.dds_AOM_A6.sw.off()

        ### Restore normal RF settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_MOT)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

@kernel
def record_CW_optical_pumping(self):
    """Record the CW optical-pumping DMA trace "CW_optical_pumping".

    The D1 optical pumping of every single-node experiment that pumps with D1,
    on both nodes since the 2026-10-20 Node1 rewire, after which Node1's GRIN
    AOMs are wired like Node2's: dds_GRIN1 carries the D1 pumping tone to the GRIN1 AOM (gate
    ttl_GRIN1_switch), dds_GRIN2 the excitation tone to the GRIN2 AOM, and the
    D1 light comes from an external source gated by ttl_D1_pumping_switch.
    Both nodes deliver the pumping repump through fiber AOMs A5/A6 only:
    Node1's extra A1-A4 repump (commented out below) was dropped after the
    user's 2026-10-21 test on Node1 showed A5/A6 alone pump fine.

    Named record_CW_optical_pumping_node2, recording "CW_optical_pumping_node2",
    until 2026-10-23. The old Node1 versions, the non-DMA CW_optical_pumping_*
    and the chopped and without-coil variants are in
    experiment_functions_obsolete.py.
    """
    with self.core_dma.record("CW_optical_pumping"):
        ### Turn off unused light
        with parallel:
            self.dds_cooling_DP.sw.off()
            self.ttl_repump_switch.on()
            self.ttl_exc0_switch.on()
            self.ttl_D1_pumping_switch.on()

        ### Configure pumping-repump delivery AOMs
        ### These must remain sequential if they share the same Urukul SPI bus
        # if self.which_node == "alice":
        #     ### Node1 also delivers the pumping repump through A1-A4
        #     self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=dB_to_V(-5.0))
        #     self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=dB_to_V(-5.0))
        #     self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=dB_to_V(-5.0))
        #     self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=dB_to_V(-5.0))
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=dB_to_V(-5.0))
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=dB_to_V(-5.0))

        # if self.which_node == "alice":
        #     with parallel:
        #         self.dds_AOM_A1.sw.on()
        #         self.dds_AOM_A2.sw.on()
        #         self.dds_AOM_A3.sw.on()
        #         self.dds_AOM_A4.sw.on()
        # delay(5 * us)
        with parallel:
            self.dds_AOM_A5.sw.on()
            self.dds_AOM_A6.sw.on()

        ### Program the coil voltages forward in time
        self.zotino0.write_dac(self.coil_channels[0], self.AZ_bottom_volts_OP)
        self.zotino0.write_dac(self.coil_channels[1], -self.AZ_bottom_volts_OP)
        self.zotino0.write_dac(self.coil_channels[2], self.AX_volts_OP)
        self.zotino0.write_dac(self.coil_channels[3], self.AY_volts_OP)
        delay(1.5 * us)
        self.zotino0.load()

        ### Physical coil-relaxation time
        # delay(0.395 * ms)
        delay(self.t_OP_coil_relax_time)

        ### Configure GRIN1 DDS
        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        self.dds_GRIN1.sw.on()
        delay(2*us)

        ### Optical pumping
        with parallel:
            self.ttl_pumping_repump_switch.off()
            self.ttl_D1_pumping_switch.off()
            self.ttl_GRIN1_switch.off()

        delay(self.t_pumping)

        ### Turn off D1 pumping light
        with parallel:
            self.ttl_D1_pumping_switch.on()
            self.ttl_GRIN1_switch.on()
            self.dds_GRIN1.sw.off()

        delay(self.t_depumping)

        ### Turn off all pumping RF/light paths
        with parallel:
            self.ttl_pumping_repump_switch.on()
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
            # self.dds_GRIN1.sw.off()
        # if self.which_node == "alice":
        #     delay(5 * us)
        #     with parallel:
        #         self.dds_AOM_A1.sw.off()
        #         self.dds_AOM_A2.sw.off()
        #         self.dds_AOM_A3.sw.off()
        #         self.dds_AOM_A4.sw.off()

        ### Restore feedback amplitudes while RF switches are off
        # if self.which_node == "alice":
            # self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
            # self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
            # self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)
            # self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)
        # delay(1.7 * us)  ### to match the timing with node1

@kernel
def record_recooling(self):
    with self.core_dma.record("recooling"):

        ### Set PGC coil voltages using forward scheduling
        self.zotino0.write_dac(self.coil_channels[0], self.AZ_bottom_volts_PGC)
        self.zotino0.write_dac(self.coil_channels[1], -self.AZ_bottom_volts_PGC)
        self.zotino0.write_dac(self.coil_channels[2], self.AX_volts_PGC)
        self.zotino0.write_dac(self.coil_channels[3], self.AY_volts_PGC)
        delay(1.5 * us)
        self.zotino0.load()

        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
        delay(0.4 * ms)  ### coil relaxation time

        self.dds_cooling_DP.sw.on()
        self.ttl_repump_switch.off()

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()

        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.on()
            self.dds_AOM_A6.sw.on()
        else:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        delay(self.t_recooling)

        self.dds_cooling_DP.sw.off()
        self.ttl_repump_switch.on()

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

@kernel
def record_excitation_and_photon_collection(self):
    collection_mu = self.core.seconds_to_mu(self.t_photon_collection_time)
    excitation_pulse_mu = self.core.seconds_to_mu(self.t_excitation_pulse)

    with self.core_dma.record("excitation_and_photon_collection"):
        self.ttl_exc0_switch.off()
        delay(5 * us)

        ### t1 is located here during playback
        with parallel:
            with sequential:
                self.dds_FORT.sw.off()
                delay_mu(50 + collection_mu)
                self.dds_FORT.sw.on()

            with sequential:
                delay_mu(int(self.t_excitation_offset_mu))
                self.ttl_GRIN2_switch.off()
                delay_mu(excitation_pulse_mu)
                self.ttl_GRIN2_switch.on()
                delay_mu(1000)
                self.ttl_exc0_switch.on()

            with sequential:
                delay_mu(int(self.gate_start_offset_mu))
                with parallel:
                    self.ttl_SPCM0.gate_rising(self.t_photon_collection_time)
                    self.ttl_SPCM1.gate_rising(self.t_photon_collection_time)
                    self.ttl_SPCM0_OtherNode.gate_rising(self.t_photon_collection_time)
                    self.ttl_SPCM1_OtherNode.gate_rising(self.t_photon_collection_time)

@kernel
def record_parity_mapping(self):
    with self.core_dma.record("parity_mapping"):

        ###todo: if FORT power drifts a lot involving feedcback, FORT power setting should be outside dma
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2*us)

        t_mapping = now_mu()
        self.ttl_microwave_switch.off()

        at_mu(t_mapping + int(self.t_microwave_11_pulse / ns))
        self.ttl_microwave_switch.on()

        if self.t_MW_RF_pulse > 0:
            at_mu(t_mapping + 500 + int(self.t_microwave_11_pulse / ns))
            self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves))
            self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds), phase=0.0)

            # at_mu(t_mapping + 1500 + int(self.t_microwave_11_pulse / ns)
            delay(2 * us)
            with parallel:
                self.ttl_microwave_switch.off()
                self.dds_MW_RF.sw.on()
            delay(self.t_MW_RF_pulse)
            # at_mu(t_mapping + 1500 + int(self.t_microwave_11_pulse / ns) + int(self.t_MW_RF_pulse / ns))
            with parallel:
                self.ttl_microwave_switch.on()
                self.dds_MW_RF.sw.off()

        delay(2*us)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

@kernel
def measure_FORT_MM_fiber(self):
    # ALICE & BOB: both use Sampler1 - ch7
    # BOB: IF FORT feedback use APD, make sure to change MM smapler ch & APD sampler ch in BaseExperiment.py

    measurement_buf = np.array([0.0]*8)
    measurement = 0.0
    avgs = 50
    for i in range(avgs):
        self.sampler1.sample(measurement_buf)
        measurement += measurement_buf[self.FORT_MM_sampler_ch]
        delay(0.1*ms)
    measurement /= avgs
    self.append_to_dataset("FORT_MM_science_volts", measurement)

@kernel
def measure_GRIN1(self):

    """
    used for monitring GRIN1
    GRIN1_sampler_ch = 4 defined at "BaseExperiment.py"

    can be used for monitoring exitation power

    """
    measurement_buf = np.array([0.0]*8)
    measurement = 0.0
    avgs = 5

    # self.dds_FORT.sw.off() ### Why turnning off FORT?
    self.ttl_repump_switch.on()  # turns the RP AOM off
    self.dds_cooling_DP.sw.off()

    # todo: D1 feedback
    # self.dds_GRIN1.set(frequency=self.f_excitation, amplitude=dB_to_V(1.0))

    # UNBLOCKING GRIN1
    self.ttl_GRIN1_switch.off()
    # self.dds_GRIN1.set(frequency=self.f_excitation, amplitude=dB_to_V(0.0))
    self.dds_GRIN1.sw.on()

    #turning D1 ON. Since 2026-10-19 Node1's D1 AOM runs from an external RF
    # source switched by ttl_D1_pumping_switch (active low: off() = D1 on),
    # not by the Urukul channel dds_GRIN2.
    self.ttl_D1_pumping_switch.off()

    delay(0.1*ms)

    for i in range(avgs):
        self.sampler1.sample(measurement_buf)
        measurement += measurement_buf[self.GRIN1_sampler_ch]
        delay(0.1*ms)
    measurement /= avgs
    self.append_to_dataset("GRIN1_D1_monitor", measurement)

    # turning D1 off & repump on
    # self.dds_GRIN1.set(frequency=self.f_excitation, amplitude=self.stabilizer_excitation.amplitudes[0])
    self.ttl_D1_pumping_switch.on()  # D1 off
    # self.ttl_repump_switch.off()  # turns the RP AOM on
    self.ttl_exc0_switch.off() # turns EXC0 AOM on

    delay(0.1*ms)
    measurement = 0.0

    for i in range(avgs):
        self.sampler1.sample(measurement_buf)
        measurement += measurement_buf[self.GRIN1_sampler_ch]
        delay(0.1*ms)
    measurement /= avgs
    self.append_to_dataset("GRIN1_EXC_monitor", measurement)


    # turning EXC OFF
    self.dds_GRIN1.sw.off()
    self.ttl_GRIN1_switch.on()
    self.ttl_exc0_switch.on()

    delay(0.1 * ms)

@kernel
def measure_REPUMP(self):
    """
    This is for monitring MOT REPUMP power

    Used in end_measurement

    It uses feedback_channels.json to find which which sampler channel is used for AOM 5 and 6.
    This is defined in BaseExperiment.

    """
    measurement_buf = np.array([0.0]*8)
    measurement1 = 0.0 # RP on AOM5
    measurement2 = 0.0 # RP on AOM6

    avgs = 10

    self.ttl_repump_switch.off()  # turns on RP AOM
    self.ttl_pumping_repump_switch.on() ### turn off pumping RP
    self.dds_cooling_DP.sw.off() ## turn off cooling

    delay(0.1 * ms)

    self.dds_AOM_A5.sw.on()
    self.dds_AOM_A6.sw.on()

    delay(0.1 * ms)

    for i in range(avgs):
        self.sampler0.sample(measurement_buf)
        delay(0.1 * ms)
        measurement1 += measurement_buf[self.RP_AOM5_ch] # AOM5
        delay(0.1 * ms)
        measurement2 += measurement_buf[self.RP_AOM6_ch] # AOM6

    measurement1 /= avgs
    measurement2 /= avgs

    self.append_to_dataset("REPUMP1_monitor", measurement1)
    self.append_to_dataset("REPUMP2_monitor", measurement2)

    self.ttl_repump_switch.on()  # turns the RP AOM off
    self.dds_AOM_A5.sw.off()
    self.dds_AOM_A6.sw.off()

    delay(0.1 * ms)

@kernel
def measure_PUMPING_REPUMP(self):
    """
    used for monitring REPUMP power
    PUMPING_REPUMP1_monitor, PUMPING_REPUMP2_monitor defined

    This is in end_measurement

    Pumping Repumper is sent to AOM5 & 6

    AOM5: Sampler0, 1
    AOM6: Sampler0, 2

    """
    measurement_buf = np.array([0.0]*8)
    measurement1 = 0.0 # Repump 5
    measurement2 = 0.0 # Repump 6

    avgs = 10

    # self.dds_FORT.sw.off() ### Why tunning of FORT?
    self.ttl_repump_switch.on()  # turns the RP AOM off
    self.dds_cooling_DP.sw.off()

    self.ttl_pumping_repump_switch.off() # turns on PR AOM

    # self.dds_AOM_A5.set(frequency=self.AOM_A5_freq,amplitude=dB_to_V(-8.0))
    # self.dds_AOM_A6.set(frequency=self.AOM_A6_freq,amplitude=dB_to_V(-8.0))

    self.dds_AOM_A5.sw.on()
    self.dds_AOM_A6.sw.on()

    delay(0.1 * ms)

    # Repump 1
    for i in range(avgs):
        self.sampler0.sample(measurement_buf)
        delay(0.1 * ms)
        measurement1 += measurement_buf[1] # Repump 5
        # delay(0.1 * ms)
        measurement2 += measurement_buf[2] # Repump 6


    measurement1 /= avgs
    measurement2 /= avgs

    self.append_to_dataset("PUMPING_REPUMP1_monitor", measurement1)
    self.append_to_dataset("PUMPING_REPUMP2_monitor", measurement2)

    self.ttl_pumping_repump_switch.on()  # turns the PR AOM off

    # self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
    # self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)


    self.dds_AOM_A5.sw.off()
    self.dds_AOM_A6.sw.off()

    delay(0.1 * ms)

@kernel
def Sampler_test(self):
    '''
    I have conencted 1V signal from the linear DC power supply to different sampler channels.
    I am going to see if the measurement of these channels fluctuate.

    In the first block, I save only a single channel from each Sampler. For this, you need to change the dataset in BaseExperiment
    to self.experiment.set_dataset("Sampler0_test", [0.0], broadcast=True), and the same for Sampler1&2.

    In the 2nd block below, I am saving all the Sampler channels in the datasets to monitor all channels.
    Since most of the lasers, if not all, are off during this measurement, the Sampler channels (except those connected to DC
    power supply for monitoring) should show zero volts.
    For this block, you should use self.experiment.set_dataset("Sampler0_test", [np.zeros(8, dtype=float)], broadcast=True)
    and the same for Sampler1&2.

    '''
    #### --------------- Use only one of the two following blocks ------------------

    # ####     saving only one channel from each Sampler ##################
    # Sampler0_ch = 2 # Sampler 0 - ch2
    # Sampler1_ch = 5 # Sampler 1 - ch5
    # Sampler2_ch = 0 # Sampler 2 - ch0
    #
    # Sampler0_measurement_buf = np.array([0.0]*8)
    # Sampler1_measurement_buf = np.array([0.0]*8)
    # Sampler2_measurement_buf = np.array([0.0]*8)
    #
    # Sampler0_measurement = 0.0
    # Sampler1_measurement = 0.0
    # Sampler2_measurement = 0.0
    # avgs = 5
    #
    # delay(50 * us)
    # for i in range(avgs):
    #     self.sampler0.sample(Sampler0_measurement_buf)
    #     delay(20 * us)
    #     self.sampler1.sample(Sampler1_measurement_buf)
    #     delay(20 * us)
    #     self.sampler2.sample(Sampler2_measurement_buf)
    #
    #     delay(20 * us)
    #     Sampler0_measurement += Sampler0_measurement_buf[Sampler0_ch]
    #     Sampler1_measurement += Sampler1_measurement_buf[Sampler1_ch]
    #     Sampler2_measurement += Sampler2_measurement_buf[Sampler2_ch]
    #     delay(20 * us)
    #
    # Sampler0_measurement /= avgs
    # Sampler1_measurement /= avgs
    # Sampler2_measurement /= avgs
    #
    # self.append_to_dataset("Sampler0_test", Sampler0_measurement)
    # self.append_to_dataset("Sampler1_test", Sampler1_measurement)
    # self.append_to_dataset("Sampler2_test", Sampler2_measurement)



    ####     saving all the channels from the Samplers ##################

    ### set the cooling DP AOM to the MOT settings to monitor the MOT powers in MOT 1,2,5, and 6.
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
    delay(1 * ms)

    self.dds_cooling_DP.sw.on()  ### turn on cooling
    self.ttl_repump_switch.on()  ### turn off MOT RP
    delay(0.1 * ms)

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.off()
    self.dds_AOM_A4.sw.off()
    self.dds_AOM_A5.sw.on()
    self.dds_AOM_A6.sw.on()
    delay(0.1 * ms)

    ### Set the coils to 1V. So Sampler_test also tests coil driver output in combination with Zotino.
    # self.dds_FORT.sw.on()

    self.zotino0.set_dac(
        [1.0, 1.0, 1.0, 1.0], channels=self.coil_channels)
    delay(1.0 * ms)

    Sampler0_measurement_buf = np.array([0.0] * 8)
    Sampler1_measurement_buf = np.array([0.0] * 8)
    Sampler2_measurement_buf = np.array([0.0] * 8)


    delay(50 * us)

    self.sampler0.sample(Sampler0_measurement_buf)
    delay(20 * us)
    self.sampler1.sample(Sampler1_measurement_buf)
    delay(20 * us)
    self.sampler2.sample(Sampler2_measurement_buf)
    delay(20 * us)

    self.append_to_dataset("Sampler0_test", Sampler0_measurement_buf)
    self.append_to_dataset("Sampler1_test", Sampler1_measurement_buf)
    self.append_to_dataset("Sampler2_test", Sampler2_measurement_buf)

    delay(0.1 * ms)

@kernel
def measure_MOT_end(self):
    """
    used for monitring MOT power
    MOT_end_monitor1 defined

    This is in end_measurement

    AOM1: Sampler0, 7
    AOM2: Sampler0, 5
    AOM3: Sampler0, 3
    AOM4: Sampler0, 4
    AOM5: Sampler0, 1
    AOM6: Sampler0, 2

    """
    ao_s1 = 7
    ao_s2 = 5
    ao_s3 = 3
    ao_s4 = 4
    ao_s5 = 1
    ao_s6 = 2

    avgs = 50


    self.dds_FORT.sw.off()
    self.ttl_repump_switch.on()  # turns the RP AOM on
    self.dds_cooling_DP.sw.on()

    delay(0.1 * ms)

    ### MOT1 & MOT2 & MOT5
    measurement_buf = np.array([0.0] * 8)
    measurement1 = 0.0  # MOT1
    measurement2 = 0.0  # MOT2
    measurement3 = 0.0  # MOT5

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A5.sw.on()

    delay(0.1 * ms)

    for i in range(avgs):
        self.sampler0.sample(measurement_buf)
        delay(0.1 * ms)
        measurement1 += measurement_buf[ao_s1]  # MOT1
        delay(0.1 * ms)
        measurement2 += measurement_buf[ao_s2]  # MOT2
        measurement3 += measurement_buf[ao_s5]  # MOT5

    measurement1 /= avgs
    measurement2 /= avgs
    measurement3 /= avgs

    self.append_to_dataset("MOT1_end_monitor", measurement1)
    self.append_to_dataset("MOT2_end_monitor", measurement2)
    self.append_to_dataset("MOT5_end_monitor", measurement3)

    delay(0.1 * ms)

    # # Repump
    #
    # self.ttl_repump_switch.off()  # turns the RP AOM on
    # self.dds_cooling_DP.sw.off()
    #
    # delay(0.1 * ms)
    #
    # measurement_buf = np.array([0.0] * 8)
    # measurement1 = 0.0  # MOT1
    # measurement2 = 0.0  # MOT2
    # measurement3 = 0.0  # MOT5
    #
    # for i in range(avgs):
    #     self.sampler0.sample(measurement_buf)
    #     delay(0.1 * ms)
    #     measurement1 += measurement_buf[ao_s1]  # MOT1
    #     delay(0.1 * ms)
    #     measurement2 += measurement_buf[ao_s2]  # MOT2
    #     measurement3 += measurement_buf[ao_s5]  # MOT5
    #
    # measurement1 /= avgs
    # measurement2 /= avgs
    # measurement3 /= avgs
    #
    #
    # self.append_to_dataset("REPUMP1_monitor", measurement1)
    # self.append_to_dataset("REPUMP2_monitor", measurement2)
    # self.append_to_dataset("REPUMP5_monitor", measurement3)
    #
    # self.dds_AOM_A1.sw.off()
    # self.dds_AOM_A2.sw.off()
    # self.dds_AOM_A5.sw.off()
    #
    # delay(0.1 * ms)


    ### MOT3 & MOT4 & MOT6

    self.ttl_repump_switch.on()  # turns the RP AOM off
    self.dds_cooling_DP.sw.on()

    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    self.dds_AOM_A6.sw.on()

    delay(0.1 * ms)

    measurement_buf = np.array([0.0] * 8)
    measurement1 = 0.0
    measurement2 = 0.0
    measurement3 = 0.0

    delay(0.1 * ms)

    for i in range(avgs):
        self.sampler0.sample(measurement_buf)
        delay(0.1 * ms)
        measurement1 += measurement_buf[ao_s3]
        delay(0.1 * ms)
        measurement2 += measurement_buf[ao_s4]
        measurement3 += measurement_buf[ao_s6]

    measurement1 /= avgs
    measurement2 /= avgs
    measurement3 /= avgs

    self.append_to_dataset("MOT3_end_monitor", measurement1)
    self.append_to_dataset("MOT4_end_monitor", measurement2)
    self.append_to_dataset("MOT6_end_monitor", measurement3)


    # # repump
    #
    # self.ttl_repump_switch.off()  # turns the RP AOM on
    # self.dds_cooling_DP.sw.off()
    #
    # measurement_buf = np.array([0.0] * 8)
    # measurement1 = 0.0
    # measurement2 = 0.0
    # measurement3 = 0.0
    #
    # delay(0.1 * ms)
    #
    # for i in range(avgs):
    #     self.sampler0.sample(measurement_buf)
    #     delay(0.1 * ms)
    #     measurement1 += measurement_buf[ao_s3]
    #     delay(0.1 * ms)
    #     measurement2 += measurement_buf[ao_s4]
    #     measurement3 += measurement_buf[ao_s6]
    #
    # measurement1 /= avgs
    # measurement2 /= avgs
    # measurement3 /= avgs
    #
    # self.append_to_dataset("REPUMP3_monitor", measurement1)
    # self.append_to_dataset("REPUMP4_monitor", measurement2)
    # self.append_to_dataset("REPUMP6_monitor", measurement3)
    #
    #
    # self.dds_AOM_A3.sw.off()
    # self.dds_AOM_A4.sw.off()
    # self.dds_AOM_A6.sw.off()
    #
    # self.ttl_repump_switch.on()  # turns the RP AOM off


    delay(0.1 * ms)

@kernel
def measure_Magnetometer(self):
    ### x,y, and z axes are connected to Sampler2 Ch1,2, and 3, respectively.
    avgs = 1

    ### Re-arm slack before the first output. end_measurement calls this
    ### right after its set_dataset(measurements_progress) RPC, which is
    ### SYNCHRONOUS: the kernel waits for the host while the timeline stands
    ### still, and when that wait outran the delays after it, the coil write
    ### below underflowed -- RID 38968, -550 us on zotino0, after six good
    ### readings. break_realtime only ever moves the cursor forward, and
    ### nothing here is timed against an earlier event.
    self.core.break_realtime()

    #####################################  Measure with Zotino set to zero V
    ### Turn off all the coils
    self.zotino0.set_dac(
        [0.0, 0.0, 0.0, 0.0],
        channels=self.coil_channels)
    delay(2 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)

    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_Zero_X", MagnetometerZ * 350) ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_Zero_Y", MagnetometerX * 350) ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_Zero_Z", MagnetometerY * 350)
    delay(0.1*ms)

    #####################################  Measure in the OP phase
    ### Set the coils to OP setting
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_OP, -self.AZ_bottom_volts_OP, self.AX_volts_OP, self.AY_volts_OP],
        channels=self.coil_channels)
    delay(2 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)
    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_OP_X", MagnetometerZ * 350)  ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_OP_Y", MagnetometerX * 350)  ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_OP_Z", MagnetometerY * 350)

    #####################################  Measure in the MOT phase
    ### Set the coils to MOT loading setting
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
        channels=self.coil_channels)
    delay(2 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)

    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_MOT_X", MagnetometerZ * 350)  ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_MOT_Y", MagnetometerX * 350)  ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_MOT_Z", MagnetometerY * 350)
    delay(1*ms)

@kernel
def test_magnetometer_experiment(self):
    self.core.reset()
    self.measurement = 0
    while self.measurement < self.n_measurements:
        delay(100*ms)
        # measure_Magnetometer_Node2(self)
        # measure_Magnetometer_Node2_dummy_step(self)
        # measure_Magnetometer_X_Y_Z(self)
        # delay(100*ms)

        self.zotino0.set_dac(
            [3.0, 3.0, 3.0, 3.0],
            channels=self.coil_channels)
        delay(200 * ms)

        self.measurement += 1
        self.set_dataset(self.measurements_progress, 100 * self.measurement / self.n_measurements, broadcast=True)

@kernel
def measure_Magnetometer_Node2(self):
    ### x,y, and z axes are connected to Sampler2 Ch1,2, and 3, respectively.
    avgs = 1
    mGauss_per_Volt = 1 #625

    #####################################  Measure with Zotino set to zero V
    ### Turn off all the coils
    self.zotino0.set_dac(
        [0.0, 0.0, 0.0, 0.0],
        channels=self.coil_channels)
    delay(200 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)

    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_Zero_X", MagnetometerX * mGauss_per_Volt) ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_Zero_Y", MagnetometerY * mGauss_per_Volt) ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_Zero_Z", MagnetometerZ * mGauss_per_Volt)
    delay(0.1*ms)

    #####################################  Measure in the OP phase
    ### Set the coils to OP setting
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_OP, -self.AZ_bottom_volts_OP, self.AX_volts_OP, self.AY_volts_OP],
        channels=self.coil_channels)
    delay(1 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)
    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_OP_X", MagnetometerX * mGauss_per_Volt)  ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_OP_Y", MagnetometerY * mGauss_per_Volt)  ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_OP_Z", MagnetometerZ * mGauss_per_Volt)

    # #### I added Mag690 magnetometer (borrowed from Josiah) temporary to test our magnetometer.
    # #### It is connected to Sampler1_ch0 to 2. To be deleted soon.
    # measurement_buf = np.array([0.0] * 8)
    # MagnetometerX = 0.0
    # MagnetometerY = 0.0
    # MagnetometerZ = 0.0
    #
    # for i in range(avgs):
    #     self.sampler1.sample(measurement_buf)
    #     MagnetometerX += measurement_buf[0]
    #     MagnetometerY += measurement_buf[1]
    #     MagnetometerZ += measurement_buf[2]
    #     delay(0.1 * ms)
    #
    # MagnetometerX /= avgs
    # MagnetometerY /= avgs
    # MagnetometerZ /= avgs
    # self.append_to_dataset("Magnetometer_Mag690_Zero_X", MagnetometerX * mGauss_per_Volt)  ### 1V corresponds to 100 mG
    # self.append_to_dataset("Magnetometer_Mag690_Zero_Y", MagnetometerY * mGauss_per_Volt)  ###
    # self.append_to_dataset("Magnetometer_Mag690_Zero_Z", MagnetometerZ * mGauss_per_Volt)
    # delay(0.1 * ms)

    #####################################  Measure in the MOT phase
    ### Set the coils to MOT loading setting
    self.zotino0.set_dac(
        [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
        channels=self.coil_channels)
    delay(10 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)

    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_MOT_X", MagnetometerX * mGauss_per_Volt)  ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_MOT_Y", MagnetometerY * mGauss_per_Volt)  ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_MOT_Z", MagnetometerZ * mGauss_per_Volt)
    delay(1*ms)

@kernel
def measure_Magnetometer_X_Y_Z(self):
    ### x,y, and z axes are connected to Sampler2 Ch1,2, and 3, respectively.
    ### to test each coils separately
    ## Zero: 3V @ AZ_bot
    ## OP: 3V @ AZ_top
    ## MOT: 3V @ AX
    ## TEST: 3V @ AY


    avgs = 1
    if self.which_node == 'alice':
        mGauss_per_Volt = 350
    else:
        mGauss_per_Volt = 625 #625

    ### Re-arm slack before the first output. end_measurement calls this
    ### right after its set_dataset(measurements_progress) RPC, which is
    ### SYNCHRONOUS: the kernel waits for the host while the timeline stands
    ### still, and when that wait outran the delays after it, the coil write
    ### below underflowed -- RID 38968, -550 us on zotino0, after six good
    ### readings. break_realtime only ever moves the cursor forward, and
    ### nothing here is timed against an earlier event.
    self.core.break_realtime()

    #####################################  Measure with Zotino set to 3V
    self.zotino0.set_dac(
        [3.0, 0.0, 0.0, 0.0],
        channels=self.coil_channels)
    delay(200 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)

    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_Zero_X", MagnetometerX * mGauss_per_Volt) ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_Zero_Y", MagnetometerY * mGauss_per_Volt) ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_Zero_Z", MagnetometerZ * mGauss_per_Volt)
    delay(0.1*ms)

    #####################################  Measure in the OP phase
    ### Set the coils to OP setting
    self.zotino0.set_dac(
        [0.0, 3.0, 0.0, 0.0],
        channels=self.coil_channels)
    delay(1 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)
    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_OP_X", MagnetometerX * mGauss_per_Volt)  ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_OP_Y", MagnetometerY * mGauss_per_Volt)  ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_OP_Z", MagnetometerZ * mGauss_per_Volt)

    #####################################  Measure in the MOT phase
    ### Set the coils to MOT loading setting
    self.zotino0.set_dac(
        [0.0, 0.0, 3.0, 0.0],
        channels=self.coil_channels)
    delay(10 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)

    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_MOT_X", MagnetometerX * mGauss_per_Volt)  ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_MOT_Y", MagnetometerY * mGauss_per_Volt)  ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_MOT_Z", MagnetometerZ * mGauss_per_Volt)
    delay(1*ms)

    #####################################
    ### Set the coils to MOT loading setting
    self.zotino0.set_dac(
        [0.0, 0.0, 0.0, 3.0],
        channels=self.coil_channels)
    delay(10 * ms)

    measurement_buf = np.array([0.0] * 8)
    MagnetometerX = 0.0
    MagnetometerY = 0.0
    MagnetometerZ = 0.0

    for i in range(avgs):
        self.sampler2.sample(measurement_buf)
        MagnetometerX += measurement_buf[self.Magnetometer_X_ch]
        MagnetometerY += measurement_buf[self.Magnetometer_Y_ch]
        MagnetometerZ += measurement_buf[self.Magnetometer_Z_ch]
        delay(0.1 * ms)

    MagnetometerX /= avgs
    MagnetometerY /= avgs
    MagnetometerZ /= avgs
    self.append_to_dataset("Magnetometer_TEST_X", MagnetometerX * mGauss_per_Volt)  ### 1V corresponds to 350 mG
    self.append_to_dataset("Magnetometer_TEST_Y", MagnetometerY * mGauss_per_Volt)  ### sensor's X axis is coils' Y axis, and vice versa.
    self.append_to_dataset("Magnetometer_TEST_Z", MagnetometerZ * mGauss_per_Volt)
    delay(1*ms)

@kernel
def end_measurement(self):
    """
    End the measurement by setting datasets and deciding whether to increment the measuement index
    :param self:
    :return measurement: TInt32, the measurement index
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
    self.append_to_dataset('AllSPCMs_alternating_RO_alice_current_iteration', self.AllSPCMs_alternating_RO_alice)
    self.append_to_dataset('AllSPCMs_alternating_RO_bob_current_iteration', self.AllSPCMs_alternating_RO_bob)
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

    ### now done at the beginning of the experiment for FORT POL stabilization
    # delay(1*ms)
    # measure_FORT_MM_fiber(self)

    # if self.which_node == "alice":
    #     # delay(1 * ms)
    #     # measure_GRIN1(self)
    #     # delay(1 * ms)
    #     # measure_PUMPING_REPUMP(self)
    #     # delay(1 * ms)
    #     # measure_Magnetometer(self)
    #     # delay(1*ms)
    #     # Sampler_test(self)
    #     # delay(1*ms)
    #     # measure_MOT_end(self)
    #     # delay(1*ms)
    #     # measure_REPUMP(self)
    # # elif self.which_node == "bob":
    # #     measure_Magnetometer_Node2(self)

    if self.monitor_magnetometer_in_end_measurement:
        if self.which_node == "alice":
            # measure_Magnetometer(self)
            measure_Magnetometer_X_Y_Z(self)
        else:
            # measure_Magnetometer_Node2(self)
            measure_Magnetometer_X_Y_Z(self)

    delay(1*ms)

    self.append_to_dataset('AllSPCMs_alternating_RO_alice', self.AllSPCMs_alternating_RO_alice)
    self.append_to_dataset('AllSPCMs_alternating_RO_bob', self.AllSPCMs_alternating_RO_bob)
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

    ### Re-arm the timeline for the next measurement.
    ###
    ### This function spends real time on 25 host RPCs: 24 append_to_dataset
    ### calls, which are async, plus the measurements_progress set_dataset,
    ### which is NOT -- it returns a value, so it blocks for a full round
    ### trip, every measurement -- while advancing the timeline by only ~10 ms
    ### of delay(). When the host is busy (every broadcast dataset also goes
    ### out to the dashboard and to every subscribed applet) the real time
    ### spent exceeds the timeline advanced, and the loop wraps with the
    ### cursor BEHIND the wall clock. The next RTIO event then underflows,
    ### inside whatever the caller does first rather than here, which is why
    ### this reads as a bug in the atom loading routine:
    ###
    ###   RTIOUnderflow ... channel 36, slack -6144984 mu
    ###     load_MOT_and_FORT_until_atom_recycle, at the dds_FORT.set that
    ###     lowers the FORT to the science setpoint
    ###
    ### -6.14 ms there, after the delay(10 * ms) at the top of
    ### atom_loading_2_experiment's measurement loop, means this function
    ### returned about 16 ms behind.
    ###
    ### Placed here rather than at the 47 call sites. core.break_realtime()
    ### only ever moves the cursor FORWARD -- "if the time cursor is already
    ### after that position, this function does nothing" -- so on a healthy
    ### run, standalone included, this is a no-op, and it only acts in the
    ### case that would otherwise have raised. It also makes the dozen
    ### hand-placed `delay(5 * ms) ### hopefully to avoid underflow.` lines
    ### after other end_measurement calls redundant; they are left alone
    ### because they now serve as plain inter-measurement spacing.
    self.core.break_realtime()

@kernel
def FORT_ramp1_smoothstep(self, direction="down"):
    """
    #todo: this could be written as dma. But, needs to be re-recorded after laser feedback

    For ramping FORT from loading setpoint to science and vice versa.
    Smoothly ramp FORT power using a quintic smoothstep profile. If t_FORT_ramp is too short (<1ms), it uses less
    number of steps to avoid Underflow errors. This can handle any t_FORT_ramp, from 1us to 10ms, for example.

    direction: "down" or "up"
    """
    #### With t_FORT_ramp as a control variable to scan
    # assert (direction == "down" or direction == "up"), "Direction must be 'down' or 'up'"
    #
    # p_high = self.stabilizer_FORT.amplitudes[0]
    # p_low = self.stabilizer_FORT.amplitudes[1]
    # n_steps_max = 2000
    # step_delay_min = 10 * us
    #
    # ### Choose step count so delay >= step_delay_min, but not more than n_steps_max
    # n_steps = int(self.t_FORT_ramp / step_delay_min)
    # if n_steps > n_steps_max:
    #     n_steps = n_steps_max
    # elif n_steps < 1:
    #     n_steps = 1  # safety in extreme case
    #
    # step_delay = self.t_FORT_ramp / n_steps
    #
    # for i in range(n_steps):
    #     x = i / (n_steps - 1) if n_steps > 1 else 1.0
    #     smoothstep = 6 * x ** 5 - 15 * x ** 4 + 10 * x ** 3
    #
    #     if direction == "down":
    #         p_FORT = p_high - smoothstep * (p_high - p_low)
    #     else:
    #         p_FORT = p_low + smoothstep * (p_high - p_low)
    #
    #     delay(step_delay)
    #     self.dds_FORT.set(frequency=self.f_FORT, amplitude=p_FORT)



    #### With t_FORT_step as a control variable to scan
    assert (direction == "down" or direction == "up"), "Direction must be 'down' or 'up'"

    p_high = self.stabilizer_FORT.amplitudes[0]
    p_low = self.stabilizer_FORT.amplitudes[1]
    t_ramp = 10 * ms
    step_delay_min = 10 * us

    if self.t_FORT_step < step_delay_min:
        self.t_FORT_step = step_delay_min

    n_steps = int(t_ramp / self.t_FORT_step)
    if n_steps < 1:
        n_steps = 1  # safety in extreme case

    for i in range(n_steps):
        x = i / (n_steps - 1) if n_steps > 1 else 1.0
        smoothstep = 6 * x ** 5 - 15 * x ** 4 + 10 * x ** 3

        if direction == "down":
            p_FORT = p_high - smoothstep * (p_high - p_low)
        else:
            p_FORT = p_low + smoothstep * (p_high - p_low)

        delay(self.t_FORT_step)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=p_FORT)

@kernel
def FORT_ramp2_smoothstep(self, direction="down"):
    """
    #todo: this could be written as dma. But, needs to be re-recorded after laser feedback

    For ramping FORT from science setpoint to holding (microwave) and vice versa.
    Smoothly ramp FORT power using a quintic smoothstep profile. If t_FORT_ramp is too short (<1ms), it uses less
    number of steps to avoid Underflow errors. This can handle any t_FORT_ramp, from 1us to 10ms, for example.

    direction: "down" or "up"
    """

    assert (direction == "down" or direction == "up"), "Direction must be 'down' or 'up'"

    p_high = self.stabilizer_FORT.amplitudes[1]
    # p_low = self.p_FORT_holding * self.stabilizer_FORT.amplitudes[1]
    p_low = self.stabilizer_FORT.amplitudes[2]
    n_steps_max = 2000
    step_delay_min = 10 * us

    ### Choose step count so delay >= step_delay_min, but not more than n_steps_max
    n_steps = int(self.t_FORT_ramp / step_delay_min)
    if n_steps > n_steps_max:
        n_steps = n_steps_max
    elif n_steps < 1:
        n_steps = 1  # safety in extreme case

    step_delay = self.t_FORT_ramp / n_steps

    for i in range(n_steps):
        x = i / (n_steps - 1) if n_steps > 1 else 1.0
        smoothstep = 6 * x ** 5 - 15 * x ** 4 + 10 * x ** 3

        if direction == "down":
            p_FORT = p_high - smoothstep * (p_high - p_low)
        else:
            p_FORT = p_low + smoothstep * (p_high - p_low)

        delay(step_delay)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=p_FORT)

###############################################################################
# 2. EXPERIMENT FUNCTIONS
# These are the experiments we run, and the name of each should end with
# experiment in order to have it show up in GeneralVariableScans
###############################################################################
@kernel
def test_ttl_pulse_experiment(self):
    """
    testing TTL on scope
                                             Node1              Node2
    ttl_node1_ output1/input1:            ttl 12(out)         ttl 8 (in)
    ttl_node2_ input1/output1:            ttl 11(in)          ttl 15 (out)
    ttl_node1_ output2/input2:            ttl 15(out)         ttl 9 (in)

    """
    self.core.reset()
    self.measurement = 0

    if self.which_node == 'alice':
        self.ttl11.input()
        self.ttl12.output()
        self.ttl15.output()
    else:
        self.ttl8.input()
        self.ttl15.output()
        self.ttl9.input()

    while self.measurement < self.n_measurements:
        delay(1 * s)
        # with parallel:
        #     self.ttl8.sample_input()
        #     self.ttl9.sample_input()
        #
        # with parallel:
        #     readout1 = int(self.ttl8.sample_get())
        #     readout2 = int(self.ttl9.sample_get())

        print("-----n_measurements: ", self.measurement ,"-------")
        print("pulsed ")

        # self.ttl15.on()
        # self.ttl8.sample_input()
        # readout1 = int(self.ttl8.sample_get())
        # delay(2*s)
        # self.ttl15.off()
        # self.ttl8.sample_input()
        # readout1 = int(self.ttl8.sample_get())
        # delay(5*s)
        # delay(6 * s)

        # print("Reading out ttl12: ", readout1)
        # print("Reading out ttl15: ", readout2)
        delay(5 * s)

        self.measurement += 1

        # delay(100*ns)

        # self.ttl8.sample_input()
        # readout = int(self.ttl8.sample_get())  ## this is 1 when the laser is locked, it is 0 otherwise.
        # delay(1*s)
        # print('ttl15 on, readout with ttl8 = ', readout)


        # # delay(5*s)
        # delay(80*ns)
        # # delay(100*ns)
        #
        # self.ttl8.sample_input()
        #  = int(self.ttl8.sample_get())  ## this is 1 when the laser is locked, it is 0 otherwise.
        # delay(1*s)
        # print('ttl15 off, readout with ttl8 = ', readout)

        # delay(1 * s)

@kernel
def atom_loading_experiment(self):
    """
    The most basic two-readout single atom experiment.

    Load a MOT, load a single atom, readout, wait self.t_delay_between_shots, readout again.

    :param self: an experiment instance.
    :return:
    """

    self.core.reset()

    self.SPCM0_RO1 = 0
    self.SPCM0_RO2 = 0
    self.SPCM1_RO1 = 0
    self.SPCM1_RO2 = 0

    self.require_D1_lock_to_advance = False # override experiment variable

    delay(10 * ms)



    ### Akbar 2025-11-25
    ### record and get handle
    record_chopped_RO(self)
    delay(10 * ms)
    self.core.break_realtime()



    self.measurement = 0
    while self.measurement < self.n_measurements:

        if self.enable_laser_feedback:
            ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
            ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
            delay(0.1 * ms)
            run_feedback_and_record_FORT_MM_power(self)

        load_MOT_and_FORT(self)
        delay(0.1*ms)

        first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()

        # self.dds_cooling_DP.sw.off()
        delay(self.t_delay_between_shots)
        # self.dds_cooling_DP.sw.on()

        # rtio_log("2nd_shot_block",1)
        second_shot(self)
        # rtio_log("2nd_shot_block", 0)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)

    # self.dds_FORT.sw.off()

@kernel
def atom_loading_2_experiment(self):
    """
    Simple atom loading experiment.

    """

    self.core.reset()
    self.require_D1_lock_to_advance = False # override experiment variable

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    if self.tune_852_waveplates_to_target_in_experiment:
        delay(100 * ms)
        move_to_target_deg(self, name="852_HWP", target_deg=self.target_852_HWP)
        move_to_target_deg(self, name="852_QWP", target_deg=self.target_852_QWP)
        delay(10 * ms)

        self.core.reset()

    if self.enable_laser_feedback:
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        run_feedback_and_record_FORT_MM_power(self)

    self.measurement = 0
    while self.measurement < self.n_measurements:
        delay(10 * ms)

        # # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
        # # delay(0.1 * ms)
        # # self.zotino0.set_dac([0.0], self.Osc_trig_channel)
        #
        # # load_until_atom_smooth_FORT_recycle(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        #
        # # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
        # # delay(0.1 * ms)
        # # self.zotino0.set_dac([0.0], self.Osc_trig_channel)
        #
        # delay(1*ms)
        # first_shot(self)
        # delay(1 * ms)
        #
        # if self.t_recooling_after_first_shot > 0:
        #     recooling_after_first_shot(self)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                # load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            # load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()

        # delay(1*ms)
        # two_node_alternating_shot(self)
        # delay(1 * ms)

        delay(self.t_delay_between_shots)
        second_shot(self)

        end_measurement(self)

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)

@kernel
def blowaway_fidelity_measurement_experiment(self):
    """
    An experiment to measure the fidelity of blowaway.


    """

    self.core.reset()

    self.require_D1_lock_to_advance = False

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    record_chopped_blow_away(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        load_until_atom_smooth_FORT_recycle(self)
        # load_MOT_and_FORT_until_atom_recycle(self)

        delay(1 * ms)

        first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        # ############################### pump into F=1
        # ### Turning on fiber AOMs 5 & 6 for delivery of the pumping repump
        # self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=dB_to_V(-5.0))
        # self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=dB_to_V(-5.0))
        # self.dds_AOM_A5.sw.on()
        # self.dds_AOM_A6.sw.on()
        #
        # self.ttl_pumping_repump_switch.off()
        # # delay(self.t_depumping)
        # delay(1000*us)
        # self.ttl_pumping_repump_switch.on()
        # self.dds_AOM_A5.sw.off()
        # self.dds_AOM_A6.sw.off()
        # delay(100 * us)
        # self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        # self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)
        # delay(100 * us)
        # #############################

        ############################### pump into F=2
        ### Since the atoms after loading are already in F=2 (mostly), we first pump into F=1 with 100us fixed time.
        ### Then this part shows how long it takes to pump into F=2.
        self.ttl_repump_switch.off()  # turns the MOT RP AOM on
        # delay(self.t_depumping)  # leave the repump on so atoms are left in F=2
        delay(1000 * us)
        self.ttl_repump_switch.on()  # turns the MOT RP AOM off
        delay(0.1 * ms)
        #############################

        ######################## blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms)  ### hopefully to avoid underflow.

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)

@kernel
def atom_loading_optimizer_experiment(self):
    """
    To be used in GVO to optimize atom loading time.
    Simple atom loading experiment to optimize atom loading time.
    Use this in GVO with atom_loading_time_cost. This measures the atom loading time based on RO1 rather in FORT loading.
    Does not try to load an atom forever. It stops after a few trials.
    Otherwise, we cannot use this function to optimize atom loading time; with wrong shims settings, for example,
    it would keep trying and never finishes the iteration.

    turn on MOT and FORT until an atom is detected. Then turn off MOT to dissipate, and do RO1 and RO2.

    :param self: an experiment instance.
    :return:
    """

    self.core.reset()
    self.require_D1_lock_to_advance = False # override experiment variable

    if self.enable_laser_feedback:
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        run_feedback_and_record_FORT_MM_power(self)

    self.measurement = 0
    while self.measurement < self.n_measurements:
        delay(1 * ms)
        self.dds_FORT.sw.off()

        ###################################################### atom loading attempt
        ### Set the coils to MOT loading setting
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
            channels=self.coil_channels)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)

        self.dds_cooling_DP.sw.on()  ### turn on cooling
        self.ttl_repump_switch.off()  ### turn on MOT RP

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        delay(0.1 * ms)
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
        delay(1*ms)


        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()

        delay(1 * ms)
        self.zotino0.set_dac([3.5], self.UV_trig_channel)

        max_tries = 100  ### Maximum number of attempts before running the feedback
        atom_check_time = self.t_atom_check_time
        atom_loaded = False
        try_n = 0
        t_before_atom = now_mu()  ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
        t_after_atom = now_mu()

        while not atom_loaded and try_n < max_tries:
            delay(100 * us)  ### Needs a delay of about 100us or maybe less
            with parallel:
                self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

            # SPCM0_atom_check = self.ttl_SPCM0_counter.fetch_count()
            # SPCM1_atom_check = self.ttl_SPCM1_counter.fetch_count()
            # SPCM0_OtherNode_atom_check = self.ttl_SPCM0_OtherNode_counter.fetch_count()
            # SPCM1_OtherNode_atom_check = self.ttl_SPCM1_OtherNode_counter.fetch_count()

            AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                      self.ttl_SPCM1_counter.fetch_count() + \
                                      self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                      self.ttl_SPCM1_OtherNode_counter.fetch_count())
            try_n += 1

            if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                atom_loaded = True

            ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
            self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check)

        delay(1 * ms)
        self.zotino0.set_dac([0.0], self.UV_trig_channel)
        delay(100 * us)

        if not atom_loaded:
            ### If max_tries reached and still no atom, run feedback
            if self.enable_laser_feedback:
                delay(0.1 * ms)  ### necessary to avoid underflow
                ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
                delay(0.1 * ms)
                self.laser_stabilizer.run()
                self.dds_FORT.sw.on()
                delay(0.1 * ms)

        ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
        delay(1 * ms)
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(0.4 * ms)

        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling

        delay(1 * ms)
        delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate


        # ###########  PGC on the trapped atom  #############
        # if self.do_PGC_after_loading:
        #     self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        #     ### set the cooling DP AOM to the PGC settings
        #     self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
        #     self.ttl_repump_switch.off()  ### turn on MOT RP
        #     self.dds_cooling_DP.sw.on()  ### turn on cooling
        #     delay(10 * us)
        #     if self.PGC_and_RO_with_on_chip_beams:
        #             self.dds_AOM_A5.sw.off()
        #             self.dds_AOM_A6.sw.off()
        #     delay(self.t_PGC_after_loading)  ### this is the PGC time
        # ###################################################

        ### saving the atom loading time for each loaded atom.
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
        delay(1 * ms)
        ###################################################### end of atom loading attempt


        first_shot(self)
        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(100 * us)  ### Needs a delay of about 100us or maybe less
            atom_loaded = True
            t_after_atom = now_mu()
            self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
        else:
            self.atom_loading_time = 10e9
            ### Just a large number to show no atom loading. This is compared to the typical 0.5 second atom loading.

        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()

        delay(5*ms)
        second_shot(self)

        end_measurement(self)

    self.dds_FORT.sw.off()

@kernel
def atom_loading_for_optimization_experiment(self):
    """
    Simple atom loading experiment using load_until_atom_smooth_FORT_recycle. We use this function with additional stages
    compared to atom_loading_2_experiment to scan and optimize different parameters like 852 waveplates.
    For PGC optimization use atom_loading_for_PGC_optimization_experiment below.

    :param self: an experiment instance.
    :return:
    """

    self.core.reset()
    self.require_D1_lock_to_advance = False # override experiment variable

    self.set_dataset('SPCM0_test_RO', [0], broadcast=True)
    self.set_dataset('SPCM1_test_RO', [0], broadcast=True)
    self.set_dataset('SPCM0_OtherNode_test_RO', [0], broadcast=True)
    self.set_dataset('SPCM1_OtherNode_test_RO', [0], broadcast=True)
    self.set_dataset('AllSPCMs_test_RO', [0], broadcast=True)




    ######### to scan 852 waveplates with t_FORT_drop = 10us for example and find max retention (low T)
    delay(1*ms)
    move_to_target_deg(self, name="852_HWP", target_deg=self.target_852_HWP)
    move_to_target_deg(self, name="852_QWP", target_deg=self.target_852_QWP)

    delay(5*ms)
    self.core.reset()

    position_852_HWP = get_rotator_deg(self, name="852_HWP")
    position_852_QWP = get_rotator_deg(self, name="852_QWP")

    delay(5 * ms)
    self.core.reset()
    self.print_async("position_852_HWP: ", position_852_HWP)
    self.print_async("position_852_QWP:", position_852_QWP)
    ###################################################################################################


    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        run_feedback_and_record_FORT_MM_power(self)

    self.measurement = 0
    while self.measurement < self.n_measurements:
        delay(10 * ms)

        # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
        # delay(0.1 * ms)
        # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

        # load_MOT_and_FORT(self)
        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        load_until_atom_smooth_FORT_recycle(self)

        delay(1*ms)
        first_shot(self)
        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        # ###########  PGC on the trapped atom to optimize coils and cooling_DP_PGC, for example #############
        # ### Set the coils to PGC_optimization setting:
        # self.zotino0.set_dac(
        #     [self.AZ_bottom_volts_PGC_optimization, -self.AZ_bottom_volts_PGC_optimization, self.AX_volts_PGC_optimization, self.AY_volts_PGC_optimization],
        #     channels=self.coil_channels)
        # delay(1 * ms)
        # ### set the cooling DP AOM to the PGC settings
        # ampl_cooling_DP_PGC_optimization = self.ampl_cooling_DP_MOT * self.p_cooling_DP_PGC_optimization
        # self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC_optimization, amplitude=ampl_cooling_DP_PGC_optimization)
        # self.ttl_repump_switch.off()  ### turn on MOT RP
        # self.dds_cooling_DP.sw.on()  ### turn on cooling
        # delay(10 * us)
        # if self.PGC_and_RO_with_on_chip_beams:
        #     self.dds_AOM_A5.sw.off()
        #     self.dds_AOM_A6.sw.off()
        # delay(self.t_PGC_after_loading)  ### this is the PGC time
        # self.ttl_repump_switch.on()  ### turn off MOT RP
        # self.dds_cooling_DP.sw.off()  ### turn off cooling
        # delay(10*us)
        #
        # ### Set the coils to PGC setting:
        # self.zotino0.set_dac(
        #     [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC,
        #      self.AY_volts_PGC],
        #     channels=self.coil_channels)
        # delay(0.4 * ms)
        # ###################################################


        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()


        # ################## to see if RO heats atoms
        # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.p_FORT_holding * self.stabilizer_FORT.amplitudes[1])
        # delay(5*us)
        # test_shot(self)
        # delay(10*us)
        # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        # ###########################################


        # ################## to optimize readout settings
        # ### Set the coils to PGC_optimization setting:
        # self.zotino0.set_dac(
        #     [self.AZ_bottom_volts_PGC_optimization, -self.AZ_bottom_volts_PGC_optimization, self.AX_volts_PGC_optimization,
        #      self.AY_volts_PGC_optimization],
        #     channels=self.coil_channels)
        # delay(1 * ms)
        #
        # ### set the cooling DP AOM to the PGC optimization settings
        # ampl_cooling_DP_PGC_optimization = self.ampl_cooling_DP_MOT * self.p_cooling_DP_PGC_optimization
        # self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC_optimization, amplitude=ampl_cooling_DP_PGC_optimization)
        #
        # # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.p_FORT_holding * self.stabilizer_FORT.amplitudes[1])
        # FORT_ramp2_smoothstep(self, direction="down") ### ramping FORT to p_FORT_holding
        #
        # delay(5 * us)
        # test_shot(self)
        # delay(10 * us)
        #
        # # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        # FORT_ramp2_smoothstep(self, direction="up")
        # ###########################################


        # delay(self.t_delay_between_shots)
        second_shot(self)

        self.append_to_dataset('SPCM0_test_RO', self.SPCM0_test_RO)
        self.append_to_dataset('SPCM1_test_RO', self.SPCM1_test_RO)
        self.append_to_dataset('SPCM0_OtherNode_test_RO', self.SPCM0_OtherNode_test_RO)
        self.append_to_dataset('SPCM1_OtherNode_test_RO', self.SPCM1_OtherNode_test_RO)
        self.append_to_dataset('AllSPCMs_test_RO', self.AllSPCMs_test_RO)

        end_measurement(self)

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)


    # self.dds_FORT.sw.off()

@kernel
def atom_loading_for_PGC_optimization_experiment(self):
    """
    Simple atom loading experiment using load_until_atom_smooth_FORT_recycle and an extra RO or PGC between the shots
    to optimize PGC settings without affecting loading.

    """

    self.core.reset()
    self.require_D1_lock_to_advance = False # override experiment variable

    ######### to scan 852 waveplates with t_FORT_drop = 10us for example and find max retention (low T)
    delay(1 * ms)
    move_to_target_deg(self, name="852_HWP", target_deg=self.target_852_HWP)
    move_to_target_deg(self, name="852_QWP", target_deg=self.target_852_QWP)

    delay(5 * ms)
    self.core.reset()


    if self.enable_laser_feedback:
        run_feedback_and_record_FORT_MM_power(self)

    self.measurement = 0
    while self.measurement < self.n_measurements:
        delay(10 * ms)

        # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
        # delay(0.1 * ms)
        # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

        # load_MOT_and_FORT(self)
        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        load_until_atom_smooth_FORT_recycle(self)

        delay(1*ms)
        first_shot(self)
        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ###########  PGC on the trapped atom to optimize coils and cooling_DP_PGC, for example #############
        ### Set the coils to PGC_optimization setting:
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC_optimization, -self.AZ_bottom_volts_PGC_optimization, self.AX_volts_PGC_optimization,
             self.AY_volts_PGC_optimization],
            channels=self.coil_channels)
        delay(1 * ms)
        ### set the cooling DP AOM to the PGC optimization settings
        ampl_cooling_DP_PGC_optimization = self.ampl_cooling_DP_MOT * self.p_cooling_DP_PGC_optimization
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC_optimization, amplitude=ampl_cooling_DP_PGC_optimization)
        self.ttl_repump_switch.off()  ### turn on MOT RP
        self.dds_cooling_DP.sw.on()  ### turn on cooling
        delay(10 * us)
        if self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(self.t_PGC_after_loading)  ### this is the PGC time
        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling
        delay(10 * us)

        ### Set the coils to PGC setting:
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC,
             self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(1 * ms)
        ###################################################

        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()


        second_shot(self)

        end_measurement(self)

    self.dds_FORT.sw.off()

@kernel
def beam_balancing_with_atoms_experiment(self):
    """
    The idea is to use the loaded atom to balance the MOT beam pairs one by one.
    1- Load an atom
    2- Do optical pumping (not neccesary)
    3- Turn on MOT 1 and 3 for a time t such that retention drops to 50%
    4- Use MOT1 power as is (constant) and change MOT3 power (the opposite beam to MOT1) to maximize retention.

    Repeat this for MOT 2 and 4, and MOT5 and 6.
    """

    self.core.reset()

    record_chopped_blow_away(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    ### Recording costs CPU time, not timeline. Restore the slack that the
    ### delay(100 * ms) after the chopped-pumping recording (archived
    ### 2026-10-23; never played back) used to give the first event.
    self.core.break_realtime()
    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        load_until_atom_smooth_FORT_recycle(self)

        delay(1 * ms)

        first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        # ############################# optical pumping phase - pumps atoms into F=1,m_F=0
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        # ### with cw pumping:
        # if self.t_pumping > 0.0:
        #     delay(10 * us)
        #     CW_optical_pumping_node1(self)
        #     delay(10 * us)

        delay(1*ms)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()
        delay(1*ms)

        FORT_ramp1_smoothstep(self, direction="down")

        ### Changing power of fiber AOM3
        self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=dB_to_V(self.p_excitation))

        if self.t_blowaway > 0:
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_blowaway, amplitude=self.ampl_cooling_DP_MOT)
            delay(10*us)
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            self.ttl_repump_switch.off()  ### turn on MOT RP
            with parallel:
                self.dds_AOM_A1.sw.on()
                self.dds_AOM_A3.sw.on()
            delay(self.t_blowaway)
            with parallel:
                self.dds_AOM_A1.sw.off()
                self.dds_AOM_A3.sw.off()

        self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)


        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms)  ### hopefully to avoid underflow.

    delay(10 * ms)
    self.dds_FORT.sw.off()
    delay(1 * ms)

@kernel
def beam_balancing_with_atoms2_experiment(self):
    """
    In beam_balancing_with_atoms_experiment the retention was not sensitive enough to beam imbalance. So, here, I am dropping the
    FORT for 10us before measuring retention to see if imbalance heats up the atoms. With this we are basically
    mimizing the temperature, which we care about. With t_recooling=50ms, I see a nice trend in atom retention vs beam imbalance.

    The idea is to use the loaded atom to balance the MOT beam pairs one by one.
    1- Load an atom, and do RO1.
    2- Turn on MOT 1 and 3 for a time t (say 20ms similar to RO time).
    3- Keep MOT1 power as is (constant) and change MOT3 power (the opposite beam to MOT1) to maximize retention after 10us FORT
    drop.

    Repeat this for MOT 2 and 4, and MOT5 and 6.
    """

    self.core.reset()
    self.require_D1_lock_to_advance = False  # override experiment variable

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        load_until_atom_smooth_FORT_recycle(self)

        delay(1 * ms)

        first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1*ms)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()
        delay(1*ms)


        ### Changing power of fiber AOM3
        self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=dB_to_V(self.p_AOM_A3_optimization))
        self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=dB_to_V(self.p_AOM_A3_optimization))

        # self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=dB_to_V(self.p_AOM_A2_optimization))
        # self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=dB_to_V(self.p_AOM_A2_optimization))

        if self.t_recooling > 0:
            # self.dds_cooling_DP.set(frequency=self.f_cooling_DP_blowaway, amplitude=self.ampl_cooling_DP_MOT)
            delay(10*us)
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            self.ttl_repump_switch.off()  ### turn on MOT RP
            with parallel:
                # self.dds_AOM_A1.sw.on()
                # self.dds_AOM_A3.sw.on()

                self.dds_AOM_A2.sw.on()
                self.dds_AOM_A4.sw.on()

            delay(self.t_recooling)
            with parallel:
                # self.dds_AOM_A1.sw.off()
                # self.dds_AOM_A3.sw.off()

                self.dds_AOM_A2.sw.off()
                self.dds_AOM_A4.sw.off()

        self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
        self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)

        # self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
        # self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)

        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()

        delay(10*us)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms)  ### hopefully to avoid underflow.

    delay(10 * ms)
    self.dds_FORT.sw.off()
    delay(1 * ms)

@kernel
def microwave_Rabi_2_experiment(self):
    """
    Microwave and optical pumping experiment based on load_MOT_and_FORT_until_atom(self).

    This experiment is used for any experiment which involves optical pumping and a microwave rotations with a constant
    microwave amplitude over a specified (possibly zero) duration. For example, this can be used for
    - microwave Rabi oscillations to test the optical pumping fidelity
    - microwave spectroscopy (useful for zeroing the magnetic field by finding the resonances for different ground state
    transitions |F=1,m>->|F=2,m'>)
    - depumping measurements (by using a non-zero depump time)

    self is the experiment instance to which ExperimentVariables are bound
    """

    self.core.reset()

    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0

    # delay(1 * ms)
    # move_to_target_deg(self, name="852_HWP", target_deg=self.target_852_HWP)
    # move_to_target_deg(self, name="852_QWP", target_deg=self.target_852_QWP)
    #
    # delay(5 * ms)
    # self.core.reset()

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    # node1_epoch, node1_duration_mu, node1_ptr = CW_OP_node1_handle
    # node2_epoch, node2_duration_mu, node2_ptr = CW_OP_node2_handle
    #
    # self.print_async("Node 1 DMA duration:", node1_duration_mu, "mu")
    # self.print_async("Node 2 DMA duration:", node2_duration_mu, "mu")
    # self.print_async("Node 2 minus Node 1:", node2_duration_mu - node1_duration_mu, "mu")

    self.core.break_realtime()

    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

    # delay(1 * ms)
    # move_to_target_deg(self, name="780_HWP", target_deg=self.target_780_HWP)
    # move_to_target_deg(self, name="780_QWP", target_deg=self.target_780_QWP)
    # delay(10 * ms)
    self.core.reset()

    # delay(1 * ms)
    self.dds_microwaves.set(frequency=self.f_microwaves_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()
    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                # load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            # load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        #todo: check node1 pumping repump efficiency;
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        # delay(1 * ms)
        # FORT_ramp2_smoothstep(self, direction="down")
        # delay(2 * us)

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     # delay(1 * ms)
        #     self.core.break_realtime()

        # ### 60Hz triggering
        # phase_delay_mu = self.core.seconds_to_mu(self.dummy_variable)
        # t_sequence_mu = wait_for_ac_trigger(self, phase_delay_mu)
        # at_mu(t_sequence_mu)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)

        ##todo: this is hardcoded delay to acount for coil drift- set it smaller so that mapping is tuned correclty
        delay(10*us)
        # delay(self.dummy_variable)
        # delay(2*ms)

        ############################
        # microwave phase
        ############################

        if self.t_microwave_pulse > 0.0:
            # if self.which_node == "alice":
            #     #todo: does this really help?
            #     ### Changing the bias field
            #     self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
            #                           self.AX_volts_microwave, self.AY_volts_microwave],
            #                          channels=self.coil_channels)
            #     delay(1 * ms)

            #todo: does this really help?
            # FORT_ramp2_smoothstep(self, direction="down")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2]) ### lower the FORT power
            delay(2 * us)

            self.ttl_microwave_switch.off()
            delay(self.t_microwave_pulse)
            self.ttl_microwave_switch.on()
            delay(2 * us)

            # FORT_ramp2_smoothstep(self, direction="up")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
            delay(2 * us)

        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()

        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms)  ### hopefully to avoid underflow.

    # delay(10*ms)
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.dds_microwaves.sw.off()
    self.dds_FORT.sw.off()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)

@kernel
def microwave_Ramsey_00_experiment(self):
    """
    Ramsey experiment with two pi/2 MW pulses with a variable time delay in the middle.
    This experiment can be used to measure the T2* of the clock or 01 qubit.
    """

    self.core.reset()

    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0

    # if self.t_pumping > 0.0:
    #     record_chopped_optical_pumping(self)
    #     delay(100*ms)
    #
    # record_chopped_blow_away(self)
    #
    # ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1*ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    # delay(1 * ms)
    self.dds_microwaves.set(frequency=self.f_microwaves_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()
    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)

                delay(1 * ms)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)

            delay(1 * ms)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1*ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        ############################
        # microwave phase
        ############################
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave], channels=self.coil_channels)
        # delay(1 * ms)

        # FORT_ramp2_smoothstep(self, direction="down")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.p_FORT_holding * self.stabilizer_FORT.amplitudes[1])

        ### first pi/2 pulse
        self.ttl_microwave_switch.off()
        delay(self.t_microwave_pulse/2)
        self.ttl_microwave_switch.on()

        ################## use only one of the following:
        ### without spin echo:
        delay(self.t_delay_between_shots)

        # ### with spin echo. This does not work well. Needs debugging.
        # delay(self.t_delay_between_shots/2)
        # self.ttl_microwave_switch.off()
        # delay(self.t_microwave_00_pulse)
        # self.ttl_microwave_switch.on()
        # delay(self.t_delay_between_shots/2)

        ########################################

        ### second pi/2 pulse
        self.ttl_microwave_switch.off()
        delay(self.t_microwave_pulse/2)
        self.ttl_microwave_switch.on()

        delay(2*us)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        # FORT_ramp2_smoothstep(self, direction="up")

        ############################
        # blow-away phase - push out atoms in F=2 only
        ############################

        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms) ### hopefully to avoid underflow.

    delay(10*ms)
    self.dds_FORT.sw.off()
    delay(1*ms)
    self.dds_microwaves.sw.off()

@kernel
def microwave_Ramsey_11_experiment(self):
    """
    Ramsey experiment with two pi/2 MW pulses with a variable time delay in the middle.

    This experiment can be used to measure the T2* of the mF=+1 and mF'=+1 qubit.

    1- atom loading
    2- OP
    3- MW transfer from mF=0 to mF'=1
    4- two MW pi/2 pulses between mF=+1 and mF'=+1 with a variable delay in between.
    5- Blowaway F=2 states and RO

    """

    self.core.reset()

    # record_chopped_blow_away(self)
    #
    # ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    # delay(1 * ms)
    self.dds_microwaves.set(frequency=self.f_microwaves_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()
    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)

                delay(1 * ms)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)

            delay(1 * ms)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################ optical pumping phase - pumps atoms into F=1,m_F=0
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1*ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        ############################ microwave 1: transfer mF=0 to mF'=1
        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.p_FORT_holding*self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        # FORT_ramp2_smoothstep(self, direction="down")
        delay(2 * us)

        self.ttl_microwave_switch.off()
        delay(self.t_microwave_01_pulse)
        self.ttl_microwave_switch.on()
        # delay(2 * us)

        ############################ microwave 2: Ramsey between mF=1 and mF'=1
        self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        ### first pi/2 pulse
        self.ttl_microwave_switch.off()
        delay(self.t_microwave_11_pulse/2)
        self.ttl_microwave_switch.on()

        ### use only one of the following:

        ### without spin echo:
        delay(self.t_delay_between_shots)

        # ### with spin echo. This does not work well. Needs debugging.
        # delay(self.t_delay_between_shots/2)
        # self.ttl_microwave_switch.off()
        # delay(self.t_microwave_00_pulse)
        # self.ttl_microwave_switch.on()
        # delay(self.t_delay_between_shots/2)


        ### second pi/2 pulse
        self.ttl_microwave_switch.off()
        delay(self.t_microwave_11_pulse/2)
        self.ttl_microwave_switch.on()

        delay(2*us)
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2*us)

        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms) ### hopefully to avoid underflow.

    delay(10*ms)
    self.dds_FORT.sw.off()
    delay(1*ms)
    self.dds_microwaves.sw.off()

@kernel
def microwave_Rabi_2_and_EXC_experiment(self):
    """
    Microwave and optical pumping and Excitation experiment

    Sequence:
        OP => EXC (~n attempts) => MW00 => BA

    This experiment is used to characterize the excitation efficiency and optimize the power/pulse.

    """

    self.core.reset()

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    # delay(1 * ms)
    self.dds_microwaves.set(frequency=self.f_microwaves_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()
    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        # load_until_atom_smooth_FORT_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                first_shot(self)   # starts with FORT science setpoint;

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            first_shot(self)   # starts with FORT science setpoint;

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        if self.t_pumping > 0.0:
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10*us)

        for excitation_attempt in range(self.n_excitation_attempts):  ##### testing with multiple excitations

            slack = now_mu() - self.core.get_rtio_counter_mu()
            if slack < 1e5:
                # self.print_async("slack added in measurement:", self.measurement)
                self.core.break_realtime()

            self.ttl_exc0_switch.off()  # turns on the excitation0 AOM
            delay(5 * us)

            t1 = now_mu()
            self.dds_FORT.sw.off()  ### turns FORT off

            at_mu(t1 + 50 + int(self.t_photon_collection_time / ns))
            self.dds_FORT.sw.on()  ### turns FORT on 50ns after photon collection ended

            at_mu(t1 + int(self.t_excitation_offset_mu))
            self.ttl_GRIN2_switch.off()  # turns on excitation after t_excitation_offset_mu

            at_mu(t1 + int(self.t_excitation_offset_mu) + int(self.t_excitation_pulse / ns))
            self.ttl_GRIN2_switch.on()  # turns off excitation

            at_mu(t1 + int(self.t_excitation_offset_mu) + int(self.t_excitation_pulse / ns) + 1000)
            self.ttl_exc0_switch.on()  # turns off the excitation0 AOM

        # self.core.break_realtime()
        if self.t_microwave_pulse > 0.0:
            # FORT_ramp2_smoothstep(self, direction="down")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            delay(2 * us)

            self.ttl_microwave_switch.off()
            delay(self.t_microwave_pulse)
            self.ttl_microwave_switch.on()
            delay(2 * us)

            # FORT_ramp2_smoothstep(self, direction="up")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
            delay(2 * us)

        self.core.break_realtime()

        ############################
        # blow-away phase - push out atoms in F=2 only
        ############################
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms) ### hopefully to avoid underflow.

    delay(10 * ms)
    self.dds_FORT.sw.off()
    delay(1 * ms)
    self.dds_microwaves.sw.off()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)

@kernel
def microwave_Rabi_2_and_EXC_MW11_BA_experiment(self):
    """
    Microwave and optical pumping and Excitation experiment

    Sequence:
        OP => EXC (~n attempts) => MW11 => BA

    This experiment is used to characterize the excitation efficiency and optimize the power/pulse.

    """

    self.core.reset()

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    # delay(1 * ms)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()
    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        # load_until_atom_smooth_FORT_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                first_shot(self)   # starts with FORT science setpoint;

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            first_shot(self)   # starts with FORT science setpoint;

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        if self.t_pumping > 0.0:
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10*us)

        for excitation_attempt in range(self.n_excitation_attempts):  ##### testing with multiple excitations

            slack = now_mu() - self.core.get_rtio_counter_mu()
            if slack < 1e5:
                # self.print_async("slack added in measurement:", self.measurement)
                self.core.break_realtime()

            self.ttl_exc0_switch.off()  # turns on the excitation0 AOM
            delay(5 * us)

            t1 = now_mu()
            self.dds_FORT.sw.off()  ### turns FORT off

            at_mu(t1 + 50 + int(self.t_photon_collection_time / ns))
            self.dds_FORT.sw.on()  ### turns FORT on 50ns after photon collection ended

            at_mu(t1 + int(self.t_excitation_offset_mu))
            self.ttl_GRIN2_switch.off()  # turns on excitation after t_excitation_offset_mu

            at_mu(t1 + int(self.t_excitation_offset_mu) + int(self.t_excitation_pulse / ns))
            self.ttl_GRIN2_switch.on()  # turns off excitation

            at_mu(t1 + int(self.t_excitation_offset_mu) + int(self.t_excitation_pulse / ns) + 1000)
            self.ttl_exc0_switch.on()  # turns off the excitation0 AOM

        # self.core.break_realtime()
        if self.t_microwave_11_pulse > 0.0:
            # FORT_ramp2_smoothstep(self, direction="down")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            delay(2 * us)

            self.ttl_microwave_switch.off()
            delay(self.t_microwave_11_pulse)
            self.ttl_microwave_switch.on()
            delay(2 * us)

            # FORT_ramp2_smoothstep(self, direction="up")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
            delay(2 * us)

        self.core.break_realtime()

        ############################
        # blow-away phase - push out atoms in F=2 only
        ############################
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms) ### hopefully to avoid underflow.

    delay(10 * ms)
    self.dds_FORT.sw.off()
    delay(1 * ms)
    self.dds_microwaves.sw.off()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)


@kernel
def microwave_freq_scan_experiment(self):
    """
    This experiment scans the microwave frequency to find the transitions from F=1 to F=2 manifold btw different Zeeman levels.
    This is the first step for atom mapping. The code works, but the results are not very good. It is better to
    use microwave_freq_scan_with_photons_experiment to find these transitions.

    1- loads an atom using load_MOT_and_FORT_until_atom
    2- Uses MOT RP to pump atoms into F=2 manifold
    3- Uses microwave pi pulse to transfer population, say from (F=2, mF=0), to F=1
    4- Blow away F=2 atoms
    5- Measure retention

    * If microwave is off resonance, the retention is zero
    * If microwave is on resonance, the retention is ~1/5 = 20%.

    * another method for pumping added later to use pumping repumper instead of MOT RP
    * the base retention in this case would be 100% off-resonance

    """

    self.core.reset()

    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0

    record_chopped_blow_away(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")

    if self.enable_laser_feedback:
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ### Turn on the bias field for OP
        self.zotino0.set_dac([self.AZ_bottom_volts_OP, -self.AZ_bottom_volts_OP,
                              self.AX_volts_OP, self.AY_volts_OP], channels=self.coil_channels)

        self.dds_microwaves.set(frequency=self.f_microwaves_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(0.1 * ms)
        self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.
        delay(0.5 * ms) ### coils relaxation time



        ### ******************** Use either Method A or B for pumping:
        ############################ The pumping phase - Method A - pumps atoms into F=1 manifold
        ### Turning on fiber AOMs 5 & 6 for delivery of the pumping repump
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=dB_to_V(-5.0))
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=dB_to_V(-5.0))
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
        self.ttl_pumping_repump_switch.off() ### turning on pumping RP
        delay(3 * ms)  # leave the repump on
        self.ttl_pumping_repump_switch.on() ### turning off pumping RP
        delay(1 * ms)
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        # ############################ The pumping phase - Method B - pumps atoms into F=2 manifold
        # self.ttl_repump_switch.off()  # turns the MOT RP AOM on
        # delay(1 * ms)  # leave the repump on so atoms are left in F=2
        # self.ttl_repump_switch.on()  # turns the MOT RP AOM off
        # delay(1 * ms)

        ### ************************************************************


        ### Change the bias field for microwave pulse
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave], channels=self.coil_channels)
        # delay(0.5 * ms)


        ############################ microwave phase
        if self.t_microwave_pulse > 0.0:
            # FORT_ramp2_smoothstep(self, direction="down")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            delay(5 * us)
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_pulse)
            self.ttl_microwave_switch.on()
            delay(10 * us)
            # FORT_ramp2_smoothstep(self, direction="up")
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])


        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms) ### hopefully to avoid underflow.

    delay(10*ms)
    self.dds_FORT.sw.off()
    delay(1*ms)
    self.dds_microwaves.sw.off()

@kernel
def microwave_map01_map11_experiment(self):
    """
    Using the microwave frequencies found with microwave_freq_scan_with_photons_experiment, this experiment maps from
    F=1,mF=0 to F=2,mF=1, then maps F=2,mF=1 to F=1,mF=1. We should be able to transfer >90% of
    population and find the microwave resonance frequencies more accurately than with microwave_freq_scan_with_photons_experiment.

    1- loads an atom using load_MOT_and_FORT_until_atom
    2- Pumps the atom into F=1,mF=0
    3- Uses microwave pi pulse to transfer population from F=1,mF=0 to F=2,mF=1
    4- Apply another microwave pulse to do Rabi oscillation between F=2,mF=1 and F=1,mF=1
    5- Blow away F=2 manifold
    6- Measure retention

    """

    self.core.reset()
    delay(1 * ms)

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0

    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0
    # SPCM0_OtherNode_SinglePhoton = 0
    # SPCM1_OtherNode_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    delay(1 * ms)

    self.core.break_realtime()

    self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs.
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        # ### 60Hz triggering
        # phase_delay_mu = self.core.seconds_to_mu(self.dummy_variable)
        # t_sequence_mu = wait_for_ac_trigger(self, phase_delay_mu)
        # at_mu(t_sequence_mu)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            # delay(5.5 * us) ##todo: this is hardcoded delay to acount for coil drift- set it smaller so that mapping is tuned correctly

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1

        ### Changing the bias field for microwave
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)

        # delay(2*ms)

        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(2 * us)

        # FORT_ramp2_smoothstep(self, direction="down")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        ##### Mapping from |1,0> to |2,1>
        if self.t_microwave_01_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_01_pulse)
            self.ttl_microwave_switch.on()
            delay(2 * us)

        ### The FORT stays at holding through both pulses: an extra up/down to
        ### science between them cost Node1 0.1-0.2 retention (RIDs 39332-39339).
        self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        ##### Mapping from |2,1> to |1,1>
        if self.t_microwave_11_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_11_pulse)
            self.ttl_microwave_switch.on()

        delay(5 * us)
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        self.core.break_realtime()
        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        # self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', SPCM0_OtherNode_SinglePhoton)
        # self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', SPCM1_OtherNode_SinglePhoton)
        delay(1 * ms)

    delay(10 * ms)
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def microwave_map01_map11_CORPSE_experiment(self):
    """
    Using the microwave frequencies found with microwave_freq_scan_with_photons_experiment, this experiment maps from
    F=1,mF=0 to F=2,mF=1, then maps F=2,mF=1 to F=1,mF=1. It uses CORPSE pulses for both mapping. CORPSE is going to help mittigate the
    effect of resonance fluctuation.

    1- loads an atom using load_MOT_and_FORT_until_atom
    2- Pumps the atom into F=1,mF=0
    3- Uses microwave CORPSE pulses to transfer population from F=1,mF=0 to F=2,mF=1
    4- Uses microwave CORPSE pulses to transfer population from F=2,mF=1 to F=1,mF=1
    5- Blow away F=2 manifold
    6- Measure retention

    """

    self.core.reset()
    delay(1 * ms)

    self.dds_microwaves.set_phase_mode(PHASE_MODE_TRACKING)
    t_microwave_01_CORPSE1 = 420./180. * self.t_microwave_01_pulse
    t_microwave_01_CORPSE2 = 300./180. * self.t_microwave_01_pulse
    t_microwave_01_CORPSE3 = 60./180. * self.t_microwave_01_pulse

    t_microwave_11_CORPSE1 = 420. / 180. * self.t_microwave_11_pulse
    t_microwave_11_CORPSE2 = 300. / 180. * self.t_microwave_11_pulse
    t_microwave_11_CORPSE3 = 60. / 180. * self.t_microwave_11_pulse

    ### overwritten below but initialized here so they are always initialized
    self.SPCM0_RO1 = 0
    self.SPCM0_RO2 = 0
    self.SPCM1_RO1 = 0
    self.SPCM1_RO2 = 0
    SPCM0_SinglePhoton = 0
    SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    # record_chopped_optical_pumping(self)
    # delay(100 * ms)
    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)
        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        ### optical pumping phase - pumps atoms into F=1,m_F=0
        ############################

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # if self.t_pumping > 0.0:
        #     self.ttl_repump_switch.on()  # turns off the MOT RP AOM
        #     self.ttl_exc0_switch.on()  # turns off the excitation
        #     self.dds_cooling_DP.sw.off()  # no cooling light
        #     delay(1 * us)
        #
        #     ### set coils for pumping
        #     self.zotino0.set_dac(
        #         [self.AZ_bottom_volts_OP, -self.AZ_bottom_volts_OP, self.AX_volts_OP, self.AY_volts_OP],
        #         channels=self.coil_channels)
        #     delay(1 * ms)  # coil relaxation time. 0.4ms was not enough based on oscilloscope.
        #
        #     self.dds_GRIN1.set(frequency=self.f_excitation, amplitude=dB_to_V(5.0))  ### set to 5V for optical pumping
        #     self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=dB_to_V(-5.0))
        #     self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=dB_to_V(-5.0))
        #     delay(1 * us)
        #
        #     ### Tunring on pumping RP:
        #     self.ttl_pumping_repump_switch.off()
        #     self.dds_AOM_A5.sw.on()
        #     self.dds_AOM_A6.sw.on()
        #
        #     delay(1 * ms)
        #
        #     self.ttl_GRIN1_switch.off()  ### Turn on GRIN1 AOM
        #     delay(10 * us)
        #
        #     self.core_dma.playback_handle(op_dma_handle)
        #     delay(self.t_depumping)
        #     self.dds_GRIN2.sw.off()  ### turning off D1 DP
        #     self.ttl_pumping_repump_switch.on()  ### turning off pumping RP
        #
        #     delay(2 * us)
        #     self.dds_AOM_A5.sw.off()
        #     self.dds_AOM_A6.sw.off()
        #     delay(100 * us)
        #
        #     self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        #     self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)
        #     delay(1 * ms)
        #
        #     self.ttl_GRIN1_switch.on()  ### Turn off GRIN1 AOM
        #     delay(10 * us)


        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        ### set coils for microwave
        # self.zotino0.set_dac(
        #     [self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave, self.AX_volts_microwave, self.AY_volts_microwave],
        #     channels=self.coil_channels)
        # delay(1 * ms)  # coil relaxation time.

        # FORT_ramp2_smoothstep(self, direction="down")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        phi = 0.0
        if self.t_microwave_01_pulse > 0.0:
            self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves), phase = 0.0)
            self.ttl_microwave_switch.off()
            delay(t_microwave_01_CORPSE1)
            # self.ttl_microwave_switch.on()
            # delay(2 * us)

            self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves), phase=0.5 + phi)
            # self.ttl_microwave_switch.off()
            delay(t_microwave_01_CORPSE2)
            # self.ttl_microwave_switch.on()
            # delay(2 * us)

            self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves), phase=0.0 + 0)
            # self.ttl_microwave_switch.off()
            delay(t_microwave_01_CORPSE3)
            self.ttl_microwave_switch.on()
            delay(1 * us)

        ############################ microwave phase to transfer population from F=2,mF=1 to F=1,mF=1
        if self.t_microwave_11_pulse > 0.0:
            self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves), phase=0.0)
            delay(100 * us)
            self.ttl_microwave_switch.off()
            delay(t_microwave_11_CORPSE1)
            self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves), phase=0.5)
            delay(t_microwave_11_CORPSE2)
            self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves), phase=0.0)
            delay(t_microwave_11_CORPSE3)
            self.ttl_microwave_switch.on()

        delay(10 * us)
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(6 * ms)  ### hopefully to avoid underflow.
        self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    delay(10 * ms)
    self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def microwave_map00_map0m1_experiment(self):
    """
    This experiment maps from F=1,mF=0 to F=2,mF=0, then maps F=2,mF=0 to F=1,mF=-1.

    1- loads an atom using load_MOT_and_FORT_until_atom
    2- Pumps the atom into F=1,mF=0
    3- Uses microwave pi pulse to transfer population from F=1,mF=0 to F=2,mF=0
    4- Apply another microwave pulse to transfer from F=2,mF=0 to F=1,mF=-1
    5- Blow away F=2 manifold
    6- Measure retention

    """

    self.core.reset()
    delay(1 * ms)

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0
    #
    # record_chopped_optical_pumping(self)
    # delay(100 * ms)

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            # delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=0
        self.dds_microwaves.set(frequency=self.f_microwaves_00_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        # FORT_ramp2_smoothstep(self, direction="down")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        if self.t_microwave_00_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_00_pulse)
            self.ttl_microwave_switch.on()

        ############################ microwave phase to transfer population from F=2,mF=0 to F=1,mF=-1
        self.dds_microwaves.set(frequency=self.f_microwaves_m10_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(2 * us)

        if self.t_microwave_m10_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_m10_pulse)
            self.ttl_microwave_switch.on()

        # delay(5 * us)
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    delay(10 * ms)
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def microwave_map01_MWRFm11_experiment(self):
    """
    This experiment tests the MW+RF two-photon transition from F=2,mF=1 to F=1,mF=-1. Can be used to find the transition
    resonance or Rabi frequency

    1- loads an atom
    2- Pumps the atom into F=1,mF=0
    3- Uses microwave pi pulse to transfer population from F=1,mF=0 to F=2,mF=1
    4- Apply microwave + RF pulses to do Rabi oscillation between F=1,mF=-1 and F=2,mF=1
    6- Blow away F=2 manifold
    7- Measure retention

    """

    self.core.reset()
    delay(1 * ms)

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    delay(1 * ms)
    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    delay(1 * ms)
    self.core.break_realtime()

    self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.

    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    delay(1 * ms)

    self.dds_MW_RF.sw.off()  ### turn off RF

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(1 * ms)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(1 * ms)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave], channels=self.coil_channels)
        # delay(1 * ms)
        # delay(5*us)

        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        # FORT_ramp2_smoothstep(self, direction="down")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        if self.t_microwave_01_pulse > 0.0:
            # delay(5 * us)
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_01_pulse)
            self.ttl_microwave_switch.on()
            delay(0.5 * us)

        ############################ microwave + RF phase to transfer population from F=2,mF=1 to F=1,mF=-1
        if self.t_MW_RF_pulse>0:
            self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves))
            self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds), phase=0.0)
            delay(2 * us)

            with parallel:
                self.ttl_microwave_switch.off() ### turn on MW
                self.dds_MW_RF.sw.on()  ### turn on RF

            delay(self.t_MW_RF_pulse)

            with parallel:
                self.ttl_microwave_switch.on() ### turn off MW
                self.dds_MW_RF.sw.off()  ### turn off RF

        # delay(5*us)
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(5*us)

        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        self.core.break_realtime()

        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        # delay(1 * ms)

    self.core.break_realtime()
    # self.dds_FORT.sw.off()
    self.dds_MW_RF.sw.off()  ### turn off RF
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def microwave_Ramsey_MWRFm11_experiment(self):
    """
    Ramsey experiment with two pi/2 MW+RF pulses with a variable time delay in the middle.
    This experiment can be used to measure the T2* of F=1,mF=-1 and F=2,mF=1 qubit.

    1- loads an atom
    2- Pumps the atom into F=1,mF=0
    3- Uses microwave pi pulse to transfer population from F=1,mF=0 to F=2,mF=1
    4- Applies two MW + RF pi/2 pulse with a variable delay in between
    5- Blow away F=2 manifold
    6- Measure retention

    """

    self.core.reset()
    delay(1 * ms)

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.
    self.dds_MW_RF.sw.off()  ### turn off RF

    delay(1 * ms)

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        # FORT_ramp2_smoothstep(self, direction="down")
        delay(2 * us)

        if self.t_microwave_01_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_01_pulse)
            self.ttl_microwave_switch.on()

        ############################################### Ramsey phase
        ####### First MW+RF pi/2 pulse
        if self.t_MW_RF_pulse>0:
            self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves))
            delay(2 * us)

            with parallel:
                self.ttl_microwave_switch.off() ### turn on MW
                self.dds_MW_RF.sw.on()  ### turn on RF

            delay(self.t_MW_RF_pulse/2)

            with parallel:
                self.ttl_microwave_switch.on() ### turn off MW
                self.dds_MW_RF.sw.off()  ### turn off RF


        delay(self.t_delay_between_shots)

        ####### Second MW+RF pi/2 pulse
        if self.t_MW_RF_pulse > 0:
            with parallel:
                self.ttl_microwave_switch.off()  ### turn on MW
                self.dds_MW_RF.sw.on()  ### turn on RF

            delay(self.t_MW_RF_pulse/2)

            with parallel:
                self.ttl_microwave_switch.on()  ### turn off MW
                self.dds_MW_RF.sw.off()  ### turn off RF

        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    self.core.break_realtime()
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def holding_survival_MWRFm11_experiment(self):
    """
    Stage A of the Node1 holding-power study: atom survival at the HOLDING FORT set point versus the added hold,
    with no MW/RF drive and no state-selective blow-away.

    Built from microwave_Ramsey_MWRFm11_experiment: same order, same comments where unchanged, every difference
    marked ###. Every shot is the Ramsey-timed survival control of holding_Ramsey_echo_MWRFm11_experiment
    (shot_type 2): the parent's timeline with every DDS set and every delay kept (MW01 slot, both pi/2 slots, the
    final-pulse phase write at POW 0), but ttl_microwave_switch and dds_MW_RF.sw are never switched, and the dark
    blow-away DMA "chopped_blow_away_dark" (record_chopped_blow_away_dark: same coils, chops and timing, light off)
    replaces "chopped_blow_away". The second shot is state-insensitive (cooling + repump), so retention = survival;
    an atom missing in the second shot is lost, never a qubit state.

    1- loads an atom; first shot at the science set point (amplitudes[1])                            (unchanged)
    2- OP DMA "CW_optical_pumping": PGC->OP coil switch (Zotino LDAC), delay(t_OP_coil_relax_time) at the
       SCIENCE set point, D1 pumping into F=1,mF=0                                                     (unchanged)
    3- holding entry: dds_FORT.set(amplitudes[2]), the existing abrupt step (no ramp, not moved)      (unchanged)
    4- MW01 slot (t_microwave_01_pulse), pi/2 slot, dark T, pi/2 slot; no switch is ever opened
    5- holding exit: dds_FORT.set(amplitudes[1]); dark blow-away; 0.1 ms; second shot; end_measurement

    Timeline from holding entry (programmed):
        dds_FORT.set(amplitudes[2]) (~1.26 us SPI, IO_UPDATE ~1.25 us after the call), 2 us
        MW01 slot: t_microwave_01_pulse
        dds_microwaves.set(f_microwaves_m11_dds, POW 0, CONTINUOUS) (~1.26 us), 2 us
        pi/2 slot: 0.5 * t_MW_RF_pi_pulse
        dark T = t_delay_between_shots, anchored with at_mu from the end of the first slot; inside it, after
            2 us, the final-pulse phase write at POW 0 (kept so the timeline equals the Stage B Ramsey-timed control)
        pi/2 slot: 0.5 * t_MW_RF_pi_pulse
        holding exit: dds_FORT.set(amplitudes[1])
    So holding_exposure_of_row = T + t_microwave_01_pulse + t_MW_RF_pi_pulse + ~6.5 us of DDS writes and waits.
    The coil wait (t_OP_coil_relax_time, from the OP LDAC) ends before the D1 pumping, i.e. entirely at the science
    set point, before holding entry.

    Added hold: T = t_delay_between_shots (s, GVS scan_variable1), the dark time between the two pi/2 slots.
    T_mu = round(T / ref_period), as delay() rounds. The "0 added hold" point is T = 10 us, the shortest valid T:
    it still includes the fixed slots above, so it measures all loss up to the earliest interrogation endpoint, not
    an instantaneous drop. Holding power: set_point_FORT_APD_holding (FORT APD volts; GVS scan_variable2 or an
    override), written into self.stabilizer_FORT.set_points[2] at kernel start BEFORE the feedback (the stabilizer
    copied the stored value at prepare, aom_feedback.py), so the per-point feedback and the loader's feedback
    re-runs servo amplitudes[2] to it. Loading [0] and science [1] are never written; nothing is persisted.

    Datasets (all seeded in Base.initialize_result_state):
        per measurement, appended after end_measurement under its in_health_check guard, so row i aligns with row i
        of AllSPCMs_RO1/RO2 after the seed:
            holding_shot_type_of_row   (int)   always 2 here (control, Ramsey-timed)
            holding_phase_turns_of_row (float) always 0.0 here
            holding_dark_time_of_row   (float) T_mu in s
            holding_exposure_of_row    (float) holding-entry FORT set call -> holding-exit FORT set call, s
            holding_entry_mu_of_row    (int)   now_mu() at the holding-entry FORT set call
        per scan point, after the feedback:
            holding_set_point_V        (float) stabilizer_FORT.set_points[2], FORT APD V
            holding_APD_V              (float) FORT APD (200 averages) with the FORT at amplitudes[2]
            holding_APD_dark_V         (float) FORT APD (200 averages) with the FORT RF switch off
            holding_amplitude          (float) stabilizer_FORT.amplitudes[2] after the feedback

    Asserted: t_delay_between_shots >= 10 us, t_MW_RF_pi_pulse > 0, t_microwave_01_pulse > 0, t_pumping > 0 (else no
    OP and no coil switch), t_blowaway >= t_BA_chop_period, enable_laser_feedback (else amplitudes[2] = 0, i.e. the
    FORT off at holding), set_point_FORT_APD_holding > 0. t_MW_RF_pulse is NOT read.

    Master-satellite single-node only (Base seeds); not for the standalone stack.
    """

    ### NEW: guards. The matched timeline needs nonzero slots (a zero pulse time would shorten it silently), the
    ### holding amplitude only exists after feedback, and the shortest dark interval must hold a phase write.
    assert self.t_delay_between_shots >= 10 * us, "t_delay_between_shots must be >= 10 us"
    assert self.t_MW_RF_pi_pulse > 0.0, "t_MW_RF_pi_pulse must be > 0 (it sets the pi/2 slots)"
    assert self.t_microwave_01_pulse > 0.0, "t_microwave_01_pulse must be > 0 (it sets the MW01 slot)"
    assert self.t_pumping > 0.0, "t_pumping must be > 0 (else no optical pumping and no OP coil switch)"
    assert self.t_blowaway >= self.t_BA_chop_period, "t_blowaway must be >= t_BA_chop_period"
    assert self.enable_laser_feedback, "enable_laser_feedback must be True (else the holding amplitude is 0)"
    assert self.set_point_FORT_APD_holding > 0.0, "set_point_FORT_APD_holding must be > 0"

    self.core.reset()
    delay(1 * ms)

    ### NEW: this scan point's holding set point. The FORT FeedbackChannel copied the STORED set points when the
    ### stabilizer was built at prepare (aom_feedback.py), so a scanned or overridden set_point_FORT_APD_holding
    ### never reaches the loop otherwise. Written before the feedback, so the feedback below and the loader's
    ### feedback re-runs servo amplitudes[2] to it. Index 2 (holding) only. Nothing is persisted: the stabilizer is
    ### rebuilt from the stored value every run. Precedent: AtomLoadingOptimizer_load_until_atom_master_satellite.py.
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    ### NEW: holding-level FORT APD readings, once per scan point, right after the feedback set amplitudes[2]:
    ### (a) FORT at the holding amplitude, (b) FORT RF switch off (APD dark reading). 200 averages each, the loop of
    ### record_FORT_APD_power (k10cr1_functions.py), 1 ms settling before each. A ratio of holding readings is an
    ### optical-power ratio only after subtracting the dark reading. Both readings see the state the feedback left
    ### (MOT beams on: laser_stabilizer leaves the MOT AOMs on), so their difference is the FORT-only signal.
    ### Then the FORT goes back to that state: on, at the loading amplitude (laser_stabilizer.run + record_power).
    if self.enable_laser_feedback:
        APD_buf = np.array([0.0] * 8)
        holding_APD_V = 0.0
        holding_APD_dark_V = 0.0
        APD_avgs = 200

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        self.dds_FORT.sw.on()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_V += APD_buf[6]
        holding_APD_V /= APD_avgs

        self.dds_FORT.sw.off()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_dark_V += APD_buf[6]
        holding_APD_dark_V /= APD_avgs

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()
        delay(0.1 * ms)

        self.append_to_dataset('holding_set_point_V', self.stabilizer_FORT.set_points[2])
        self.append_to_dataset('holding_APD_V', holding_APD_V)
        self.append_to_dataset('holding_APD_dark_V', holding_APD_dark_V)
        self.append_to_dataset('holding_amplitude', self.stabilizer_FORT.amplitudes[2])
        self.core.break_realtime()
        delay(1 * ms)

    ### NEW: only the dark blow-away is recorded and played; Stage A never removes F=2 atoms
    record_chopped_blow_away_dark(self)
    record_CW_optical_pumping(self)

    ba_dark_dma_handle = self.core_dma.get_handle("chopped_blow_away_dark")  ### NEW
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    ### NEW: both qubit DDSes in PHASE_MODE_CONTINUOUS (parity_11 precedent): the mode persists across the kernels of
    ### a run by attribute writeback. The sets below also pass it explicitly.
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF.set_phase_mode(PHASE_MODE_CONTINUOUS)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.
    self.dds_MW_RF.sw.off()  ### turn off RF

    delay(1 * ms)

    ### NEW: slot lengths and the dark time, computed once. pi/2 = 0.5 * t_MW_RF_pi_pulse (t_MW_RF_pulse is not
    ### read). T_mu is rounded like delay() rounds (seconds_to_mu floors: 2 ms -> 1999999 mu).
    t_half_pi = 0.5 * self.t_MW_RF_pi_pulse
    T_mu = int64(self.t_delay_between_shots / self.core.ref_period + 0.5)  ### rounded, all in int64
    dark_time_s = self.core.mu_to_seconds(T_mu)

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        ### Stage A: the DDS set and the MW01 slot stay, the switch is never opened
        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        t_hold_entry = now_mu()  ### NEW: holding entry = this FORT set call (holding_entry_mu_of_row)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        # FORT_ramp2_smoothstep(self, direction="down")
        delay(2 * us)

        delay(self.t_microwave_01_pulse)  ### NEW: MW01 slot without the pulse (t_microwave_01_pulse > 0 asserted)

        ############################################### Ramsey-timed survival slots   ### NEW: no switch opened below
        ####### First MW+RF pi/2 slot
        ### NEW: no t_MW_RF_pulse guard (t_MW_RF_pi_pulse > 0 asserted); explicit POW 0 and CONTINUOUS mode
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=0.0, phase_mode=PHASE_MODE_CONTINUOUS)
        delay(2 * us)

        delay(t_half_pi)  ### NEW: pi/2 slot = 0.5 * t_MW_RF_pi_pulse

        t_end = now_mu()  ### NEW: end of the first slot; the dark time is anchored to it

        ### NEW: dark time T. The final-pulse phase write (POW 0) of the Ramsey-timed control is kept, so the
        ### timeline is the one of holding_Ramsey_echo_MWRFm11_experiment's shot_type 2 to the ns.
        delay(2 * us)
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=0.0, phase_mode=PHASE_MODE_CONTINUOUS)
        at_mu(t_end + T_mu)

        ####### Second MW+RF pi/2 slot
        delay(t_half_pi)

        t_hold_exit = now_mu()  ### NEW: holding exit = this FORT set call
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        ############################ blow-away phase - push out atoms in F=2 only
        ### NEW: the DARK blow-away (same timeline, light off), so retention = survival
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dark_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)

        ### NEW: per-shot records, under end_measurement's guard for AllSPCMs_RO1/RO2, so row i of each matches
        ### row i of AllSPCMs_RO1/RO2 (after the seeds)
        if not self.in_health_check:
            self.append_to_dataset('holding_shot_type_of_row', 2)
            self.append_to_dataset('holding_phase_turns_of_row', 0.0)
            self.append_to_dataset('holding_dark_time_of_row', dark_time_s)
            self.append_to_dataset('holding_exposure_of_row', self.core.mu_to_seconds(t_hold_exit - t_hold_entry))
            self.append_to_dataset('holding_entry_mu_of_row', t_hold_entry)
            self.core.break_realtime()
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    self.core.break_realtime()
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def holding_Ramsey_echo_MWRFm11_experiment(self):
    """
    Stage B of the Node1 holding-power study: interleaved MW+RF Ramsey and Hahn echo with a final-pulse phase scan,
    plus matched survival controls, at the HOLDING FORT set point set_point_FORT_APD_holding.

    Built from microwave_Ramsey_MWRFm11_experiment: same order, same comments where unchanged, every difference
    marked ###. Qubit: F=1,mF=-1 <-> F=2,mF=+1, driven by MW (dds_microwaves, gated by ttl_microwave_switch; off()
    lets the MW through) + RF (dds_MW_RF, gated by dds_MW_RF.sw).

    1- loads an atom; first shot at the science set point (amplitudes[1])                            (unchanged)
    2- OP DMA "CW_optical_pumping": PGC->OP coil switch (Zotino LDAC), delay(t_OP_coil_relax_time) at the
       SCIENCE set point, D1 pumping into F=1,mF=0                                                     (unchanged)
    3- holding entry: dds_FORT.set(amplitudes[2]), the existing abrupt step (no ramp, not moved)      (unchanged)
    4- MW pi pulse F=1,mF=0 -> F=2,mF=1 (t_microwave_01_pulse)                                       (unchanged)
    5- Ramsey: pi/2(POW 0) - T - pi/2(POW phi)
       echo:   pi/2(POW 0) - T/2 - pi(POW 0.25 turn) - T/2 - pi/2(POW phi)
    6- holding exit: dds_FORT.set(amplitudes[1]); blow away F=2 (dark twin for controls); 0.1 ms; second shot
       (state-insensitive); end_measurement. Retention = population in F=1 (|1,-1>) among survivors, times survival.

    Timeline from holding entry (programmed):
        dds_FORT.set(amplitudes[2]) (~1.26 us SPI, IO_UPDATE ~1.25 us after the call), 2 us
        MW01: ttl_microwave_switch low for t_microwave_01_pulse
        dds_microwaves.set(f_microwaves_m11_dds, POW 0, CONTINUOUS) (~1.26 us), 2 us
        pi/2: MW + RF switches open together for 0.5 * t_MW_RF_pi_pulse
        Ramsey: dark T_mu from the pulse-1 switch-off edges to the final switch-on edges (at_mu anchored)
        echo:   dark T_half_mu, pi (t_MW_RF_pi_pulse), dark T_half_mu, each anchored with at_mu from the
                preceding switch-off edges
        pi/2: 0.5 * t_MW_RF_pi_pulse, then holding exit dds_FORT.set(amplitudes[1])
    Every phase write sits in a dark interval: t_end = now_mu() at the preceding switch-off, delay(2 us), the set()
    (~1.26 us), then at_mu(t_end + interval); for T >= 10 us it always ends before the anchor (never rewinds).
    The coil wait (t_OP_coil_relax_time, from the OP LDAC) ends before the D1 pumping, i.e. entirely at the science
    set point, before holding entry.

    Shot cycle: k = measurement % 20 at the top of each loop iteration, blk = k // 5, pos = k % 5.
        k          0  1  2  3  4 |  5  6  7  8  9 | 10 11 12 13 14 | 15 16 17 18 19
        sequence   R  E  R  E  C |  R  E  R  E  C |  R  E  R  E  C |  R  E  R  E  C
        shot_type  0  1  0  1  2 |  0  1  0  1  3 |  0  1  0  1  2 |  0  1  0  1  3
        j          0  0  1  1  - |  2  2  3  3  - |  4  4  5  5  - |  6  6  7  7  -
    R = Ramsey (0), E = echo (1), C = survival control: Ramsey-timed (2) in blocks 0 and 2, echo-timed (3) in
    blocks 1 and 3. Final-pulse phase_turns = j * 0.125 (0..315 deg in 45 deg steps); controls 0.0. Per 20 shots:
    Ramsey and echo at each of the 8 phases once, 2 Ramsey-timed and 2 echo-timed controls.

    Conventions:
        T = t_delay_between_shots (s, GVS scan_variable1): TOTAL dark time, pulse durations excluded.
        T_mu = round(T / ref_period), as delay() rounds; T_half_mu = T_mu // 2. Ramsey dark time = T_mu; echo dark
        time = 2 * T_half_mu (recorded per shot). Shortest valid T: 10 us (T_half 5 us > the ~3.3 us of a write).
        pi/2 = 0.5 * t_MW_RF_pi_pulse, pi = t_MW_RF_pi_pulse; t_MW_RF_pulse (stored 0.0) is NOT read.
        Phases: dds_microwaves POW in TURNS, PHASE_MODE_CONTINUOUS (the accumulator runs on, so a set() at the same
        FTW is an exact phase step). Pulse 1 POW 0, echo pi POW 0.25 turn (fixed), final pi/2 POW phase_turns.
        dds_MW_RF is never re-set here (only by Base initialize_hardware, per scan point), so its phase runs free
        and stays coherent between the pulses. Two-photon phase sign: not calibrated here (run sheet).
    Controls: the IDENTICAL timeline (every DDS set and phase write, every delay, the pi slot when echo-timed), but
    ttl_microwave_switch and dds_MW_RF.sw are never switched (every switch block sits inside `if drive:`, every delay
    outside), and the dark blow-away DMA "chopped_blow_away_dark" (record_chopped_blow_away_dark) replaces
    "chopped_blow_away". A control's retention is the survival of the matched Ramsey or echo timeline.

    Holding power: set_point_FORT_APD_holding (FORT APD volts; GVS scan_variable2 or an override) is written into
    self.stabilizer_FORT.set_points[2] at kernel start BEFORE the feedback (the stabilizer copied the stored value
    at prepare, aom_feedback.py), so the per-point feedback and the loader's feedback re-runs servo amplitudes[2]
    to it. Loading [0] and science [1] are never written; nothing is persisted (the stabilizer is rebuilt every run
    from the stored value, so no restore is needed). One MW+RF drive (f_microwaves_m11_dds) per run.

    Datasets (all seeded in Base.initialize_result_state):
        per measurement, appended after end_measurement under its in_health_check guard, so row i aligns with row i
        of AllSPCMs_RO1/RO2 after the seed:
            holding_shot_type_of_row   (int)   0 Ramsey, 1 echo, 2 control Ramsey-timed, 3 control echo-timed
            holding_phase_turns_of_row (float) final-pulse POW in turns (0.0 for controls)
            holding_dark_time_of_row   (float) programmed dark time in s (T_mu, or 2 * T_half_mu when echo-timed)
            holding_exposure_of_row    (float) holding-entry FORT set call -> holding-exit FORT set call, s
            holding_entry_mu_of_row    (int)   now_mu() at the holding-entry FORT set call
        per scan point, after the feedback:
            holding_set_point_V        (float) stabilizer_FORT.set_points[2], FORT APD V
            holding_APD_V              (float) FORT APD (200 averages) with the FORT at amplitudes[2]
            holding_APD_dark_V         (float) FORT APD (200 averages) with the FORT RF switch off
            holding_amplitude          (float) stabilizer_FORT.amplitudes[2] after the feedback

    Asserted: t_delay_between_shots >= 10 us, t_MW_RF_pi_pulse > 0, t_microwave_01_pulse > 0, t_pumping > 0 (else no
    OP and no coil switch), t_blowaway >= t_BA_chop_period, enable_laser_feedback (else amplitudes[2] = 0, i.e. the
    FORT off at holding), set_point_FORT_APD_holding > 0, not blowaway_light_off (the Ramsey and echo shots need the
    state-selective blow-away), n_measurements % 20 == 0 (whole shot cycles).

    Master-satellite single-node only (Base seeds); not for the standalone stack.
    """

    ### NEW: guards. A zero pulse time would play nothing silently (the parent skips its pulses when t_MW_RF_pulse
    ### is 0, the stored value), the holding amplitude only exists after feedback, and the shortest dark interval
    ### must hold a phase write.
    assert self.t_delay_between_shots >= 10 * us, "t_delay_between_shots must be >= 10 us"
    assert self.t_MW_RF_pi_pulse > 0.0, "t_MW_RF_pi_pulse must be > 0 (pi/2 = 0.5 * t_MW_RF_pi_pulse)"
    assert self.t_microwave_01_pulse > 0.0, "t_microwave_01_pulse must be > 0 (MW01 state preparation)"
    assert self.t_pumping > 0.0, "t_pumping must be > 0 (else no optical pumping and no OP coil switch)"
    assert self.t_blowaway >= self.t_BA_chop_period, "t_blowaway must be >= t_BA_chop_period"
    assert self.enable_laser_feedback, "enable_laser_feedback must be True (else the holding amplitude is 0)"
    assert self.set_point_FORT_APD_holding > 0.0, "set_point_FORT_APD_holding must be > 0"
    assert not self.blowaway_light_off, "blowaway_light_off must be False (state-selective blow-away needed)"
    assert self.n_measurements % 20 == 0, "n_measurements must be a multiple of 20 (whole shot cycles)"

    self.core.reset()
    delay(1 * ms)

    ### NEW: this scan point's holding set point. The FORT FeedbackChannel copied the STORED set points when the
    ### stabilizer was built at prepare (aom_feedback.py), so a scanned or overridden set_point_FORT_APD_holding
    ### never reaches the loop otherwise. Written before the feedback, so the feedback below and the loader's
    ### feedback re-runs servo amplitudes[2] to it. Index 2 (holding) only. Nothing is persisted: the stabilizer is
    ### rebuilt from the stored value every run. Precedent: AtomLoadingOptimizer_load_until_atom_master_satellite.py.
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    ### NEW: holding-level FORT APD readings, once per scan point, right after the feedback set amplitudes[2]:
    ### (a) FORT at the holding amplitude, (b) FORT RF switch off (APD dark reading). 200 averages each, the loop of
    ### record_FORT_APD_power (k10cr1_functions.py), 1 ms settling before each. A ratio of holding readings is an
    ### optical-power ratio only after subtracting the dark reading. Both readings see the state the feedback left
    ### (MOT beams on: laser_stabilizer leaves the MOT AOMs on), so their difference is the FORT-only signal.
    ### Then the FORT goes back to that state: on, at the loading amplitude (laser_stabilizer.run + record_power).
    if self.enable_laser_feedback:
        APD_buf = np.array([0.0] * 8)
        holding_APD_V = 0.0
        holding_APD_dark_V = 0.0
        APD_avgs = 200

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        self.dds_FORT.sw.on()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_V += APD_buf[6]
        holding_APD_V /= APD_avgs

        self.dds_FORT.sw.off()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_dark_V += APD_buf[6]
        holding_APD_dark_V /= APD_avgs

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()
        delay(0.1 * ms)

        self.append_to_dataset('holding_set_point_V', self.stabilizer_FORT.set_points[2])
        self.append_to_dataset('holding_APD_V', holding_APD_V)
        self.append_to_dataset('holding_APD_dark_V', holding_APD_dark_V)
        self.append_to_dataset('holding_amplitude', self.stabilizer_FORT.amplitudes[2])
        self.core.break_realtime()
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_chopped_blow_away_dark(self)  ### NEW: the dark twin, played by the survival controls
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    ba_dark_dma_handle = self.core_dma.get_handle("chopped_blow_away_dark")  ### NEW
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    ### NEW: both qubit DDSes in PHASE_MODE_CONTINUOUS (parity_11 precedent): the mode persists across the kernels of
    ### a run by attribute writeback. The phase-carrying sets below also pass it explicitly.
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF.set_phase_mode(PHASE_MODE_CONTINUOUS)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.
    self.dds_MW_RF.sw.off()  ### turn off RF

    delay(1 * ms)

    ### NEW: pulse lengths and dark times, computed once. pi/2 = 0.5 * t_MW_RF_pi_pulse, pi = t_MW_RF_pi_pulse
    ### (t_MW_RF_pulse is not read). T_mu is rounded like delay() rounds (seconds_to_mu floors: 2 ms -> 1999999 mu).
    t_half_pi = 0.5 * self.t_MW_RF_pi_pulse
    t_pi = self.t_MW_RF_pi_pulse
    T_mu = int64(self.t_delay_between_shots / self.core.ref_period + 0.5)  ### rounded, all in int64
    T_half_mu = T_mu // 2
    dark_time_Ramsey_s = self.core.mu_to_seconds(T_mu)
    dark_time_echo_s = self.core.mu_to_seconds(2 * T_half_mu)

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        ### NEW: shot cycle of 20 (see the docstring table). measurement only advances in end_measurement.
        k = self.measurement % 20
        blk = k // 5
        pos = k % 5
        drive = pos != 4
        if drive:
            echo = pos % 2 == 1
            phase_turns = (2 * blk + pos // 2) * 0.125
            if echo:
                shot_type = 1
            else:
                shot_type = 0
        else:
            echo = blk % 2 == 1
            phase_turns = 0.0
            if echo:
                shot_type = 3
            else:
                shot_type = 2
        if echo:
            dark_time_s = dark_time_echo_s
        else:
            dark_time_s = dark_time_Ramsey_s

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        t_hold_entry = now_mu()  ### NEW: holding entry = this FORT set call (holding_entry_mu_of_row)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        # FORT_ramp2_smoothstep(self, direction="down")
        delay(2 * us)

        ### NEW: t_microwave_01_pulse > 0 is asserted; a control keeps the slot but never opens the switch
        if drive:
            self.ttl_microwave_switch.off()
        delay(self.t_microwave_01_pulse)
        if drive:
            self.ttl_microwave_switch.on()

        ############################################### Ramsey / Hahn-echo phase   ### NEW (the parent: Ramsey only)
        ####### First MW+RF pi/2 pulse
        ### NEW: no t_MW_RF_pulse guard (t_MW_RF_pi_pulse > 0 asserted); explicit POW 0 and CONTINUOUS mode
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=0.0, phase_mode=PHASE_MODE_CONTINUOUS)
        delay(2 * us)

        if drive:  ### NEW: controls never switch; every delay stays outside `if drive:`
            with parallel:
                self.ttl_microwave_switch.off() ### turn on MW
                self.dds_MW_RF.sw.on()  ### turn on RF

        delay(t_half_pi)  ### NEW: pi/2 = 0.5 * t_MW_RF_pi_pulse (the parent: t_MW_RF_pulse/2)

        if drive:
            with parallel:
                self.ttl_microwave_switch.on() ### turn off MW
                self.dds_MW_RF.sw.off()  ### turn off RF

        t_end = now_mu()  ### NEW: pulse-1 switch-off edges; every dark interval is anchored with at_mu

        if echo:
            ####### NEW: Hahn echo, T_half - pi - T_half. The pi (POW 0.25 turn, fixed) in the middle.
            delay(2 * us)
            self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                    phase=0.25, phase_mode=PHASE_MODE_CONTINUOUS)
            at_mu(t_end + T_half_mu)

            if drive:
                with parallel:
                    self.ttl_microwave_switch.off()  ### turn on MW
                    self.dds_MW_RF.sw.on()  ### turn on RF

            delay(t_pi)

            if drive:
                with parallel:
                    self.ttl_microwave_switch.on()  ### turn off MW
                    self.dds_MW_RF.sw.off()  ### turn off RF

            t_end = now_mu()  ### pi switch-off edges
            delay(2 * us)
            self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                    phase=phase_turns, phase_mode=PHASE_MODE_CONTINUOUS)
            at_mu(t_end + T_half_mu)
        else:
            ####### NEW: Ramsey dark time T (the parent: delay(self.t_delay_between_shots)), with the phase write
            delay(2 * us)
            self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                    phase=phase_turns, phase_mode=PHASE_MODE_CONTINUOUS)
            at_mu(t_end + T_mu)

        ####### Second (final) MW+RF pi/2 pulse, POW phase_turns
        if drive:
            with parallel:
                self.ttl_microwave_switch.off()  ### turn on MW
                self.dds_MW_RF.sw.on()  ### turn on RF

        delay(t_half_pi)

        if drive:
            with parallel:
                self.ttl_microwave_switch.on()  ### turn off MW
                self.dds_MW_RF.sw.off()  ### turn off RF

        t_hold_exit = now_mu()  ### NEW: holding exit = this FORT set call
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            if drive:
                self.core_dma.playback_handle(ba_dma_handle)
            else:
                self.core_dma.playback_handle(ba_dark_dma_handle)  ### NEW: control: same timeline, light off

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)

        ### NEW: per-shot records, under end_measurement's guard for AllSPCMs_RO1/RO2, so row i of each matches
        ### row i of AllSPCMs_RO1/RO2 (after the seeds)
        if not self.in_health_check:
            self.append_to_dataset('holding_shot_type_of_row', shot_type)
            self.append_to_dataset('holding_phase_turns_of_row', phase_turns)
            self.append_to_dataset('holding_dark_time_of_row', dark_time_s)
            self.append_to_dataset('holding_exposure_of_row', self.core.mu_to_seconds(t_hold_exit - t_hold_entry))
            self.append_to_dataset('holding_entry_mu_of_row', t_hold_entry)
            self.core.break_realtime()
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    self.core.break_realtime()
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def holding_release_recapture_MWRFm11_experiment(self):
    """
    Ramsey-entry thermometry for the Node1 holding-power study: release-and-recapture at the HOLDING FORT set point,
    at the instant R where the first MW+RF pi/2 pulse of holding_Ramsey_echo_MWRFm11_experiment (Stage B) switches
    on, after the entire Stage B preparation. Recapture versus the release time t_FORT_drop measures the motional
    (mostly kinetic) energy distribution the Ramsey starts from. No MW+RF pulse is played.

    A copy of holding_survival_MWRFm11_experiment (Stage A): same order, same comments where unchanged (Stage A's own
    differences from microwave_Ramsey_MWRFm11_experiment stay marked ### NEW), every difference from Stage A marked
    ### RELEASE:
      a) the MW01 pi IS played (ttl_microwave_switch off, delay(t_microwave_01_pulse), on: the parent's block), so the
         atom is released in F=2,mF=+1, the internal state of the Stage B Ramsey and echo shots at R. Stage A keeps
         the slot with the switch closed (F=1,mF=0).
      b) at R, right after the m11 DDS write + 2 us (where Stage B opens the MW and RF switches), the existing release
         idiom: if t_FORT_drop > 0: dds_FORT.sw.off(); delay(t_FORT_drop); dds_FORT.sw.on(). Only the FORT RF switch
         moves: the DDS keeps amplitudes[2], so the trap is released from and comes back at the HOLDING depth.
         t_FORT_drop = 0 plays no event: the matched zero-release reference (Stage A's timeline plus the MW01 pi).
      c) everything after R (both pi/2 slots with the dark T between them, the holding exit, the dark blow-away, the
         second shot) is Stage A's, shifted by t_FORT_drop.
      d) assert t_FORT_drop >= 0.

    1- loads an atom; first shot at the science set point (amplitudes[1]), the herald                (unchanged)
       then recooling_after_first_shot if t_recooling_after_first_shot > 0                           (unchanged)
    2- OP DMA "CW_optical_pumping": PGC->OP coil switch (Zotino LDAC), delay(t_OP_coil_relax_time) at the
       SCIENCE set point, D1 pumping into F=1,mF=0                                                     (unchanged)
    3- holding entry: dds_FORT.set(amplitudes[2]), the existing abrupt step (no ramp, not moved)      (unchanged)
    4- MW01 pi F=1,mF=0 -> F=2,mF=+1                                                                 ### RELEASE
    5- release at R for t_FORT_drop, recapture at the holding depth                                   ### RELEASE
    6- pi/2 slot, dark T, pi/2 slot: the post-recapture hold at holding, no MW/RF switch opened       (shifted)
    7- holding exit: dds_FORT.set(amplitudes[1]); dark blow-away; 0.1 ms; second shot; end_measurement (shifted)

    Timeline from the holding-entry call E (programmed; the numbers are for t_microwave_01_pulse = 14.7 us):
        E                  dds_FORT.set(amplitudes[2]): ~1.26 us SPI, IO_UPDATE (= the holding step) at E + 1.248 us
        E + 3.256 us       MW01 pi: ttl_microwave_switch.off() for t_microwave_01_pulse, then .on()
                           dds_microwaves.set(f_microwaves_m11_dds, POW 0, CONTINUOUS) (~1.25 us), 2 us
        R                  = E + 6.508 us + t_microwave_01_pulse = the holding step + 5.260 us + t_microwave_01_pulse
                             (19.96 us after the step at 14.7 us); dds_FORT.sw.off(), the release (t_FORT_drop > 0)
        R + t_FORT_drop    dds_FORT.sw.on(), the recapture at the holding amplitude (t_FORT_drop > 0)
        then               pi/2 slot 0.5 * t_MW_RF_pi_pulse; dark T, anchored with at_mu from the end of that slot, with
                           the final-pulse phase write (POW 0) inside; pi/2 slot; no MW/RF switch
        holding exit       dds_FORT.set(amplitudes[1]) (the abrupt return to science), the dark blow-away DMA
    So holding_exposure_of_row = T + t_microwave_01_pulse + t_MW_RF_pi_pulse + 6.508 us + t_FORT_drop, i.e.
    T + 291.008 us + t_FORT_drop at t_microwave_01_pulse 14.7 us and t_MW_RF_pi_pulse 269.8 us. It includes the
    release, when the FORT is off. The drop-to-release delay is 5.260 us + t_microwave_01_pulse: a scan of
    t_microwave_01_pulse moves it but also changes the MW01 pulse area (the readout does not see the internal state).

    Readout, state-insensitive: the dark blow-away DMA "chopped_blow_away_dark" (record_chopped_blow_away_dark: same
    coils, chops and timing, light off) replaces "chopped_blow_away", and the second shot is cooling + repump. So
    retention = recapture x survival, whatever the hyperfine state; an atom missing in the second shot is lost.

    Knobs: t_FORT_drop (s, GVS scan_variable1; the existing ExperimentVariable t_FORT_drop_Node1, stored 0.0): the
    release time. T = t_delay_between_shots >= 10 us: the post-recapture hold at holding. Holding power:
    set_point_FORT_APD_holding, written into self.stabilizer_FORT.set_points[2] at kernel start BEFORE the feedback
    (the stabilizer copied the stored value at prepare, aom_feedback.py), as in Stage A. Nothing is persisted.

    Datasets: Stage A's, all seeded in Base.initialize_result_state; nothing new is appended. Per measurement, after
    end_measurement under its in_health_check guard (row i aligns with row i of AllSPCMs_RO1/RO2 after the seed):
        holding_shot_type_of_row   (int)   always 2 (Ramsey-timed, no MW+RF pulse, state-insensitive readout, as in
                                           Stage A; the run's experiment_function tells this kernel from Stage A)
        holding_phase_turns_of_row (float) always 0.0
        holding_dark_time_of_row   (float) T_mu in s
        holding_exposure_of_row    (float) holding-entry FORT set call -> holding-exit FORT set call, s (with the
                                           release)
        holding_entry_mu_of_row    (int)   now_mu() at the holding-entry FORT set call
    per scan point, after the feedback: holding_set_point_V, holding_APD_V, holding_APD_dark_V, holding_amplitude.
    t_FORT_drop itself is not appended (no seeded per-shot dataset fits it): the executed release is
    holding_exposure_of_row - holding_dark_time_of_row - (t_microwave_01_pulse + t_MW_RF_pi_pulse + 6.508 us), and
    the GVS scan sequence gives it per point.

    Asserted: Stage A's asserts (t_delay_between_shots >= 10 us, t_MW_RF_pi_pulse > 0, t_microwave_01_pulse > 0,
    t_pumping > 0, t_blowaway >= t_BA_chop_period, enable_laser_feedback, set_point_FORT_APD_holding > 0) and
    t_FORT_drop >= 0 (s: 1e-05 is 10 us). t_MW_RF_pulse is NOT read.

    Master-satellite single-node only (Base seeds); not for the standalone stack.
    """

    ### NEW: guards. The matched timeline needs nonzero slots (a zero pulse time would shorten it silently), the
    ### holding amplitude only exists after feedback, and the shortest dark interval must hold a phase write.
    assert self.t_delay_between_shots >= 10 * us, "t_delay_between_shots must be >= 10 us"
    assert self.t_MW_RF_pi_pulse > 0.0, "t_MW_RF_pi_pulse must be > 0 (it sets the pi/2 slots)"
    assert self.t_microwave_01_pulse > 0.0, "t_microwave_01_pulse must be > 0 (it sets the MW01 slot)"
    assert self.t_pumping > 0.0, "t_pumping must be > 0 (else no optical pumping and no OP coil switch)"
    assert self.t_blowaway >= self.t_BA_chop_period, "t_blowaway must be >= t_BA_chop_period"
    assert self.enable_laser_feedback, "enable_laser_feedback must be True (else the holding amplitude is 0)"
    assert self.set_point_FORT_APD_holding > 0.0, "set_point_FORT_APD_holding must be > 0"
    assert self.t_FORT_drop >= 0.0 and self.t_FORT_drop <= 200 * us, "t_FORT_drop must be 0-200 us (in s)"  ### RELEASE

    self.core.reset()
    delay(1 * ms)

    ### NEW: this scan point's holding set point. The FORT FeedbackChannel copied the STORED set points when the
    ### stabilizer was built at prepare (aom_feedback.py), so a scanned or overridden set_point_FORT_APD_holding
    ### never reaches the loop otherwise. Written before the feedback, so the feedback below and the loader's
    ### feedback re-runs servo amplitudes[2] to it. Index 2 (holding) only. Nothing is persisted: the stabilizer is
    ### rebuilt from the stored value every run. Precedent: AtomLoadingOptimizer_load_until_atom_master_satellite.py.
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    ### NEW: holding-level FORT APD readings, once per scan point, right after the feedback set amplitudes[2]:
    ### (a) FORT at the holding amplitude, (b) FORT RF switch off (APD dark reading). 200 averages each, the loop of
    ### record_FORT_APD_power (k10cr1_functions.py), 1 ms settling before each. A ratio of holding readings is an
    ### optical-power ratio only after subtracting the dark reading. Both readings see the state the feedback left
    ### (MOT beams on: laser_stabilizer leaves the MOT AOMs on), so their difference is the FORT-only signal.
    ### Then the FORT goes back to that state: on, at the loading amplitude (laser_stabilizer.run + record_power).
    if self.enable_laser_feedback:
        APD_buf = np.array([0.0] * 8)
        holding_APD_V = 0.0
        holding_APD_dark_V = 0.0
        APD_avgs = 200

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        self.dds_FORT.sw.on()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_V += APD_buf[6]
        holding_APD_V /= APD_avgs

        self.dds_FORT.sw.off()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_dark_V += APD_buf[6]
        holding_APD_dark_V /= APD_avgs

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()
        delay(0.1 * ms)

        self.append_to_dataset('holding_set_point_V', self.stabilizer_FORT.set_points[2])
        self.append_to_dataset('holding_APD_V', holding_APD_V)
        self.append_to_dataset('holding_APD_dark_V', holding_APD_dark_V)
        self.append_to_dataset('holding_amplitude', self.stabilizer_FORT.amplitudes[2])
        self.core.break_realtime()
        delay(1 * ms)

    ### NEW: only the dark blow-away is recorded and played; Stage A never removes F=2 atoms
    record_chopped_blow_away_dark(self)
    record_CW_optical_pumping(self)

    ba_dark_dma_handle = self.core_dma.get_handle("chopped_blow_away_dark")  ### NEW
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    ### NEW: both qubit DDSes in PHASE_MODE_CONTINUOUS (parity_11 precedent): the mode persists across the kernels of
    ### a run by attribute writeback. The sets below also pass it explicitly.
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF.set_phase_mode(PHASE_MODE_CONTINUOUS)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.
    self.dds_MW_RF.sw.off()  ### turn off RF

    delay(1 * ms)

    ### NEW: slot lengths and the dark time, computed once. pi/2 = 0.5 * t_MW_RF_pi_pulse (t_MW_RF_pulse is not
    ### read). T_mu is rounded like delay() rounds (seconds_to_mu floors: 2 ms -> 1999999 mu).
    t_half_pi = 0.5 * self.t_MW_RF_pi_pulse
    T_mu = int64(self.t_delay_between_shots / self.core.ref_period + 0.5)  ### rounded, all in int64
    dark_time_s = self.core.mu_to_seconds(T_mu)

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        ### RELEASE: the MW01 pi is played, as in the Stage B Ramsey and echo shots (Stage A: the slot only)
        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        t_hold_entry = now_mu()  ### NEW: holding entry = this FORT set call (holding_entry_mu_of_row)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        # FORT_ramp2_smoothstep(self, direction="down")
        delay(2 * us)

        ### RELEASE: the MW01 pi F=1,mF=0 -> F=2,mF=+1, the parent's block (t_microwave_01_pulse > 0 asserted)
        self.ttl_microwave_switch.off()  ### turn on MW
        delay(self.t_microwave_01_pulse)
        self.ttl_microwave_switch.on()  ### turn off MW

        ############################################### Ramsey-timed survival slots   ### RELEASE: no MW/RF switch below
        ####### First MW+RF pi/2 slot
        ### NEW: no t_MW_RF_pulse guard (t_MW_RF_pi_pulse > 0 asserted); explicit POW 0 and CONTINUOUS mode
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=0.0, phase_mode=PHASE_MODE_CONTINUOUS)
        delay(2 * us)

        ### RELEASE: release-and-recapture at R, where the Stage B first MW+RF pi/2 pulse switches on (the holding
        ### step + 5.260 us + t_microwave_01_pulse). The existing release idiom, FORT RF switch only: the DDS keeps
        ### amplitudes[2], so the trap comes back at the HOLDING depth. One event per edge, nothing inside the
        ### release interval; t_FORT_drop = 0 plays no event (the matched zero-release reference).
        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()

        delay(t_half_pi)  ### NEW: pi/2 slot = 0.5 * t_MW_RF_pi_pulse

        t_end = now_mu()  ### NEW: end of the first slot; the dark time is anchored to it

        ### NEW: dark time T. The final-pulse phase write (POW 0) of the Ramsey-timed control is kept: the timeline
        ### is Stage B's shot_type 2 to the ns plus the MW01 pi edges, shifted by t_FORT_drop after R.
        delay(2 * us)
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=0.0, phase_mode=PHASE_MODE_CONTINUOUS)
        at_mu(t_end + T_mu)

        ####### Second MW+RF pi/2 slot
        delay(t_half_pi)

        t_hold_exit = now_mu()  ### NEW: holding exit = this FORT set call
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        ############################ blow-away phase - push out atoms in F=2 only
        ### NEW: the DARK blow-away (same timeline, light off), so retention = recapture x survival
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dark_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)

        ### NEW: per-shot records, under end_measurement's guard for AllSPCMs_RO1/RO2, so row i of each matches
        ### row i of AllSPCMs_RO1/RO2 (after the seeds)
        if not self.in_health_check:
            self.append_to_dataset('holding_shot_type_of_row', 2)
            self.append_to_dataset('holding_phase_turns_of_row', 0.0)
            self.append_to_dataset('holding_dark_time_of_row', dark_time_s)
            self.append_to_dataset('holding_exposure_of_row', self.core.mu_to_seconds(t_hold_exit - t_hold_entry))
            self.append_to_dataset('holding_entry_mu_of_row', t_hold_entry)
            self.core.break_realtime()
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    self.core.break_realtime()
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def microwave_map00_RF01_map00_experiment(self):
    """
    This experiment tries to find the RF transition rate and frequency around 2MHz.

    1- loads an atom
    2- Pumps the atom into F=1,mF=0
    3- Uses microwave pi pulse to transfer population from F=1,mF=0 to F=2,mF=0
    4- Uses RF on-resonance to transfer population from F=2,mF=0 to F=2,mF=1
    5- Uses microwave pi pulse to transfer population from F=2,mF=0 back to F=1,mF=0
    6- Blow away F=2 manifold
    7- Measure retention

    """

    self.core.reset()
    delay(1 * ms)

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    # record_chopped_optical_pumping(self)
    # delay(100 * ms)

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)
        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        # FORT_ramp2_smoothstep(self, direction="down")

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=0
        self.dds_microwaves.set(frequency=self.f_microwaves_00_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        if self.t_microwave_00_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_00_pulse)
            self.ttl_microwave_switch.on()
            delay(2 * us)

        ############################ RF phase to transfer population from F=2,mF=0 to F=2,mF=1
        if self.t_MW_RF_pulse>0.0:
            self.dds_MW_RF.sw.on()  ### turn on RF
            delay(self.t_MW_RF_pulse)
            self.dds_MW_RF.sw.off()  ### turn off RF
            delay(2 * us)

        ############################ microwave phase to transfer population from F=2,mF=0 to F=1,mF=0
        if self.t_microwave_00_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_00_pulse)
            self.ttl_microwave_switch.on()
            delay(2 * us)

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)
        # FORT_ramp2_smoothstep(self, direction="up")


        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    self.core.break_realtime()
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

@kernel
def single_photon_experiment_9_atom_loading_advance_AllSPCM(self):
    """
    This is similar to single_photon_experiment_8_atom_loading_advance

    - optical pumping: record_CW_optical_pumping, with the OP coils (the
      without-coil version this note once named is in
      experiment_functions_obsolete.py)
    - waiting "0.4ms" for OP coil to relax at the beginning of excitation cycles and after atom check
    - inside fast cycles, use 0.4ms relaxation time as before.
    - short_timestamps_length increased to int(self.max_excitation_cycles * 0.5)
    - Drain all additional edges, including when the timestamp buffer is already full
    """

    self.core.reset()
    delay(1 * ms)

    #### recording DMA
    record_CW_optical_pumping(self)
    # record_CW_optical_pumping_node2_without_coil(self)
    record_recooling(self)
    record_excitation_and_photon_collection(self)

    #### getting DMA handles
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    # CW_OP_node2_without_coil_handle = self.core_dma.get_handle("CW_optical_pumping_node2_without_coil")
    recooling_dma_handle = self.core_dma.get_handle("recooling")
    excitation_dma_handle = self.core_dma.get_handle("excitation_and_photon_collection")

    delay(1 * ms)
    self.core.break_realtime()
    AllSPCMs_RO_atom_check_array = [0]

    ### short_timestamps_length is a fraction of the max_excitation_cycles. A photon is registered only in 5% of the
    ### excitation cycles. So no need to keep a large array. For assurance, we can use an array 10% of the max_excitation_cycles.
    # short_timestamps_length = int(self.max_excitation_cycles * 0.1)
    short_timestamps_length = int(self.max_excitation_cycles * 0.5)

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)

    self.measurement = 0  # advances in end_measurement
    delay(100*ms)

    while self.measurement < self.n_measurements:
        Any_SPCM_click_counter = 0

        AllSPCMs_RO_atom_check_array = [0] * int(self.max_excitation_cycles/self.atom_check_every_n)
        tStamps_t1 = [0.0]  * short_timestamps_length
        SPCM0_timestamps = [-1.0]  * short_timestamps_length
        SPCM1_timestamps = [-1.0]  * short_timestamps_length
        SPCM0_OtherNode_timestamps = [-1.0]  * short_timestamps_length
        SPCM1_OtherNode_timestamps = [-1.0]  * short_timestamps_length

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        # delay(1 * ms)

        # load_MOT_and_FORT_until_atom(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                # delay(1 * ms)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            # delay(1 * ms)

            first_shot(self)
        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        excitation_cycle = 1 ### just for initialization.

        # ### set coils for pumping - this is inside the recorded optical pumping function
        # self.zotino0.set_dac(
        #     [self.AZ_bottom_volts_OP, -self.AZ_bottom_volts_OP, self.AX_volts_OP, self.AY_volts_OP],
        #     channels=self.coil_channels)
        # # delay(5 * ms)
        # delay(0.4 * ms)

        for excitation_cycle in range(self.max_excitation_cycles):
            self.core.break_realtime()

            ############################### CW optical pumping phase - pumps atoms into F=1,m_F=0
            if self.t_pumping > 0.0:
                # delay(10 * us)
                self.core_dma.playback_handle(CW_OP_handle)
                # self.core_dma.playback_handle(CW_OP_node2_without_coil_handle)

            ############################### excitation phase - excite F=1,m=0 -> F'=0,m'=0, detect photon
            for excitation_attempt in range(self.n_excitation_attempts):
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    # self.print_async("slack added in measurement:", self.measurement)
                    self.core.break_realtime()

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_dma_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + int(self.gate_start_offset_mu) + self.core.seconds_to_mu(self.t_photon_collection_time)

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                if SPCM0_click_time > 0.0 or SPCM1_click_time > 0.0 or  SPCM0_OtherNode_click_time > 0.0 or SPCM1_OtherNode_click_time > 0.0:
                    if Any_SPCM_click_counter < short_timestamps_length:
                        if SPCM0_click_time > 0.0:
                            SPCM0_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM0_click_time)

                        if SPCM1_click_time > 0.0:
                            SPCM1_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM1_click_time)

                        if SPCM0_OtherNode_click_time > 0.0:
                            SPCM0_OtherNode_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM0_OtherNode_click_time)

                        if SPCM1_OtherNode_click_time > 0.0:
                            SPCM1_OtherNode_timestamps[Any_SPCM_click_counter] = self.core.mu_to_seconds(SPCM1_OtherNode_click_time)

                        tStamps_t1[Any_SPCM_click_counter] = self.core.mu_to_seconds(t1)
                        Any_SPCM_click_counter += 1

                    ### Drain all additional edges, including when the timestamp buffer is already full
                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                delay(5 * us)

            ############################ atom cooling phase with PGC settings
            if self.t_recooling > 0  and (excitation_cycle + 1) % self.recool_every_n_OP == 0:
                self.core_dma.playback_handle(recooling_dma_handle)
                delay(5*us)

                # if not (excitation_cycle + 1) % self.atom_check_every_n == 0:
                ## set coils for pumping
                # self.zotino0.set_dac(
                #     [self.AZ_bottom_volts_OP, -self.AZ_bottom_volts_OP, self.AX_volts_OP, self.AY_volts_OP],
                #     channels=self.coil_channels)
                # delay(0.4*ms)

            ############################# readout to see if the atom survived every self.atom_check_every_n
            if (excitation_cycle + 1) % self.atom_check_every_n == 0:
                delay(5*us)

                self.zotino0.set_dac(
                    [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                    channels=self.coil_channels)
                delay(0.4 * ms)

                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)

                ### todo: this is inside recooling block. I am recooling every cycle so do not have set coils here

                self.dds_cooling_DP.sw.on()
                self.ttl_repump_switch.off()
                delay(1 * us)

                self.dds_AOM_A1.sw.on()
                self.dds_AOM_A2.sw.on()
                self.dds_AOM_A3.sw.on()
                self.dds_AOM_A4.sw.on()
                if not self.PGC_and_RO_with_on_chip_beams:
                    self.dds_AOM_A5.sw.on()
                    self.dds_AOM_A6.sw.on()

                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_recool_and_shot)
                    self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_recool_and_shot)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)

                SPCM0_RO_atom_check = self.ttl_SPCM0_counter.fetch_count()
                SPCM1_RO_atom_check = self.ttl_SPCM1_counter.fetch_count()
                SPCM0_OtherNode_RO_atom_check = self.ttl_SPCM0_OtherNode_counter.fetch_count()
                SPCM1_OtherNode_RO_atom_check = self.ttl_SPCM1_OtherNode_counter.fetch_count()

                AllSPCMs_RO_atom_check = int(SPCM0_RO_atom_check + SPCM1_RO_atom_check + SPCM0_OtherNode_RO_atom_check + SPCM1_OtherNode_RO_atom_check)
                AllSPCMs_RO_atom_check_array[int(excitation_cycle / self.atom_check_every_n)] = AllSPCMs_RO_atom_check

                ### stopping the excitation cycle after the atom is lost
                if AllSPCMs_RO_atom_check / self.t_SPCM_recool_and_shot < self.single_atom_threshold:
                    delay(100 * us)
                    break

                delay(10 * us)
                self.dds_cooling_DP.sw.off()
                self.ttl_repump_switch.on()
                self.dds_AOM_A1.sw.off()
                self.dds_AOM_A2.sw.off()
                self.dds_AOM_A3.sw.off()
                self.dds_AOM_A4.sw.off()
                delay(1 * us)
                if not self.PGC_and_RO_with_on_chip_beams:
                    self.dds_AOM_A5.sw.off()
                    self.dds_AOM_A6.sw.off()
                delay(1 * us)
                ##############################

                ### set coils for pumping
                # self.zotino0.set_dac(
                #     [self.AZ_bottom_volts_OP, -self.AZ_bottom_volts_OP, self.AX_volts_OP, self.AY_volts_OP],
                #     channels=self.coil_channels)
                # # delay(5*ms)
                # delay(0.4 * ms)

            delay(5 * us)

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        self.core.break_realtime()

        self.dds_GRIN1.sw.off()
        self.dds_GRIN2.sw.off()
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        delay(0.1 * ms)

        end_measurement(self)

        # delay(5 * ms)
        self.core.break_realtime()

        ### only the elements in range [0:excitation_cycle + 1] contain non-zero values because the loop exits after
        ### the atom is lost. +1 is because python sttops the loop one count earlier.
        for val in AllSPCMs_RO_atom_check_array[0:int(excitation_cycle/self.atom_check_every_n)]:
            self.append_to_dataset('AllSPCMs_RO_atom_check', val)

        i = 0
        while i < len(tStamps_t1) and tStamps_t1[i] > 0.0:
            self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps', SPCM0_timestamps[i])
            self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps', SPCM1_timestamps[i])
            self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps', SPCM0_OtherNode_timestamps[i])
            self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps', SPCM1_OtherNode_timestamps[i])
            self.append_to_dataset('reference_tStamps_t1', tStamps_t1[i])
            i += 1

        ### Number of compact timestamp rows saved during this measurement
        self.append_to_dataset('n_photon_events', Any_SPCM_click_counter)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)

        # delay(1*ms)
        self.core.break_realtime()

    # delay(15 * ms)
    self.core.break_realtime()

@kernel
def atom_photon_parity_11_AllSPCM_experiment(self):
    """
    *** compatible with either node1 or node2
    *** DMA

    Same sequence as atom_photon_parity_10_AllSPCM_experiment, plus complete draining of
    leftover SPCM edges, ported from single_photon_experiment_9_atom_loading_advance_AllSPCM:

    - ttl.timestamp_mu() pops only ONE edge per channel from the RTIO input FIFO. Any extra
      edge in the same gate (double click, afterpulse, dark count) stays buffered and is
      returned by a later attempt's timestamp_mu() as a false early count, whose stale
      timestamp makes at_mu(mapping_click_time + t_start_MW_mapping_mu) underflow unless
      t_start_MW_mapping_mu is kept large.
    - parity_10 drained only after a valid single-detector event (detector >= 0). Here every
      channel that clicked is drained in ALL outcomes, including multi-detector coincidences
      (detector == -1), so no edge survives into the next excitation attempt.
    - The parity readout itself was never contaminated: atom_parity_shot counts on the
      separate ttl_SPCM*_counter channels, not on the timestamp channels drained here.
    - Goal: with false early counts gone, t_start_MW_mapping_mu can be reduced.

    The sequence:
    while self.measurement < self.n_measurements:
        O.P.
        excitation
        MW mapping
        Blow away
        Atom_parity_RO
        measurement += 1
        excitation_cycle += 1

    """

    self.core.reset()
    delay(1 * ms)

    move_to_target_deg(self, name="780_HWP", target_deg=self.target_780_HWP)
    move_to_target_deg(self, name="780_QWP", target_deg=self.target_780_QWP)
    delay(10 * ms)
    self.core.reset()

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    #### recording DMA
    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    # record_recooling(self)
    record_excitation_and_photon_collection(self)
    record_parity_mapping(self)

    #### getting DMA handles
    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    # recooling_dma_handle = self.core_dma.get_handle("recooling")
    excitation_dma_handle = self.core_dma.get_handle("excitation_and_photon_collection")
    parity_mapping_dma_handle = self.core_dma.get_handle("parity_mapping")
    delay(10 * ms)

    self.measurement = 0  # advances in end_measurement

    AllSPCMs_parity_RO = [-1] * self.n_measurements
    SPCM0_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_SinglePhoton = [-1.0] * self.n_measurements
    SPCM0_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    angle_780_HWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    angle_780_QWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        # load_until_atom_smooth_FORT_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        excitation_cycle = 0  ### just for initialization.

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            ### with cw pumping:
            ### TODO: Make sure this works fine in this experiment. I have not run this experiment with CW OP yet.
            ### Akbar 2026-03-26
            if self.t_pumping > 0.0:
                # delay(10 * us)
                # CW_optical_pumping_node2(self)
                self.core_dma.playback_handle(CW_OP_handle)
            # t_after_OP_dma = now_mu()

            # if self.which_node == "alice":
            #     ### Changing the bias field.
            #     self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
            #                           self.AX_volts_microwave, self.AY_volts_microwave],
            #                          channels=self.coil_channels)
            #     delay(1 * ms)

            #
            # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            # delay(10 * us)

            ############################### excitation phase - excite F=1,m=0 -> F'=0,m'=0, detect photon
            for excitation_attempt in range(self.n_excitation_attempts):
                # self.ttl_exc0_switch.off()  # turns on the excitation0 AOM

                # slack = now_mu() - self.core.get_rtio_counter_mu()
                # if slack < 1e5:
                #     # self.print_async("slack added in measurement:", self.measurement)
                #     self.core.break_realtime()

                self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
                delay(5 * us)

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_dma_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + int(self.gate_start_offset_mu) + self.core.seconds_to_mu(self.t_photon_collection_time)

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                detector = -1
                mapping_click_time = 0

                if SPCM0_click_time > 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 0, SPCM0_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time > 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 1, SPCM1_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time > 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 2, SPCM0_OtherNode_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time > 0:
                    detector, mapping_click_time = 3, SPCM1_OtherNode_click_time

                ### Drain all additional edges, including when the timestamp buffer is already full.
                ### With no valid single-detector event (detector == -1, e.g. two SPCMs clicked in the
                ### same gate), parity_10 never drained, so the leftover edges reappeared in the next
                ### attempt as false early counts. The valid-event path drains after atom_parity_shot
                ### below, keeping the time-critical at_mu() mapping jump free of extra input reads.
                if detector < 0:
                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                if detector >= 0:
                    at_mu(mapping_click_time + self.t_start_MW_mapping_mu)
                    # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
                    ##todo: I am setting FORT drop in dma because FORT power barely drifts.

                    # delay(2 * us)
                    self.core_dma.playback_handle(parity_mapping_dma_handle)

                    # delay(5 * us)
                    # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
                    ##todo: I am setting FORT drop in dma because FORT power barely drifts.
                    # t_after_parity_mapping = now_mu()

                    self.core.break_realtime()

                    delay(5 * us)
                    self.core_dma.playback_handle(ba_dma_handle)

                    delay(5 * us)
                    atom_parity_shot(self)

                    ### actually this is not necessary;
                    ### Drain the herald channel's additional edges from the photon gate.
                    ### Exactly one detector clicked in this branch, so only that channel can hold leftovers.
                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                    self.core.break_realtime()
                    delay(1 * ms)
                    AllSPCMs_parity_RO[self.measurement] = self.AllSPCMs_parity_RO
                    SPCM0_SinglePhoton[self.measurement] = 1.0 if detector == 0 else 0.0
                    SPCM1_SinglePhoton[self.measurement] = 1.0 if detector == 1 else 0.0
                    SPCM0_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 2 else 0.0
                    SPCM1_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 3 else 0.0
                    angle_780_HWP[self.measurement] = self.target_780_HWP
                    angle_780_QWP[self.measurement] = self.target_780_QWP

                    delay(1 * ms)

                    # t_delay_checker = (t_after_parity_mapping - t_after_OP_dma)
                    # print("t_delay_checker: ", t_delay_checker)

                    self.measurement += 1
                    break

            delay(20 * us)
            excitation_cycle += 1


        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        self.measurement -= 1
        end_measurement(self)

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        delay(1 * ms)

    # delay(15 * ms)
    self.core.break_realtime()
    for i in range(self.n_measurements):
        self.append_to_dataset('AllSPCMs_parity_RO', AllSPCMs_parity_RO[i])
        # self.append_to_dataset('SPCM0_SinglePhoton_parity', SPCM0_SinglePhoton[i])
        # self.append_to_dataset('SPCM1_SinglePhoton_parity', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton[i])
        self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', SPCM0_OtherNode_SinglePhoton[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', SPCM1_OtherNode_SinglePhoton[i])
        self.append_to_dataset('angle_780_HWP', angle_780_HWP[i])
        self.append_to_dataset('angle_780_QWP', angle_780_QWP[i])
    delay(5 * ms)


@kernel
def record_recooling_light(self):
    """
    DMA "recooling_light": record_recooling without its PGC coil writes and 0.4 ms coil wait.

    atom_photon_parity_12_AllSPCM_experiment sets the PGC coils once between two excitation
    cycles and plays this before the atom check and again after a passed one.
    """
    with self.core_dma.record("recooling_light"):
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)

        self.dds_cooling_DP.sw.on()
        self.ttl_repump_switch.off()
        delay(5 * us)

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.on()
            self.dds_AOM_A6.sw.on()
        else:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(5 * us)

        delay(self.t_recooling)

        self.dds_cooling_DP.sw.off()
        self.ttl_repump_switch.on()
        delay(5 * us)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(5 * us)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

@kernel
def atom_photon_parity_12_AllSPCM_experiment(self):
    """
    *** compatible with either node1 or node2
    *** DMA

    atom_photon_parity_11_AllSPCM_experiment with the excitation cycles of
    Two_nodes_atom_atom_ZZ_experiment: after the first shot, the same atom gets up to
    max_excitation_cycles cycles of O.P. and n_excitation_attempts excitation attempts,
    with recooling and atom checks between the cycles.

    The sequence:
    while self.measurement < self.n_measurements:
        load, first shot, recooling after first shot (as in parity_11)
        for excitation_cycle in range(max_excitation_cycles):
            O.P.
            for excitation_attempt in range(n_excitation_attempts):
                excitation
                exactly one SPCM clicked:
                    MW mapping
                    Blow away
                    Atom_parity_RO
                    measurement += 1
                    no more excitation cycles
                two or more SPCMs clicked: no more attempts in this cycle
            PGC coils, if the recooling or the atom check below is due
            recooling every recool_every_n_OP cycles (if t_recooling > 0)
            atom check every atom_check_every_n cycles (t_SPCM_recool_and_shot, single_atom_threshold)
                no atom: no more excitation cycles
                atom: recooling (if t_recooling > 0)
        second shot
        recooling after first shot

    Differences from parity_11:
        - an attempt starts only with >= 100 us of slack: timestamp_mu returns only when the
          photon gate closes, which is why parity_11 underflows at attempt 2
        - two or more SPCMs clicking ends the cycle's attempts (parity_11 goes on to the next attempt)
        - with atom_check_every_n = 1, the atom check (PGC coils 0.4 ms, recooling, readout,
          recooling) replaces parity_11's second shot, end_measurement and next first shot, so the
          coils sit at the PGC field for ~12 ms before the next O.P. instead of several tens of ms

    Datasets, one row per herald, saved at the end of each scan point:
        parity_11's rows, plus
        SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton_reduced_tStamps,
            reference_tStamps_t1: click times and t1 in seconds (-1.0: no click)
        excitation_attempt_of_row: the heralding attempt within its cycle, 0 = the first
        excitation_cycle_of_row: the heralding cycle, 0 = the first after the first shot
        (behind their seed, like AllSPCMs_parity_RO; angle_780_HWP/QWP have no seed)
    Per pass: n_excitation_cycles (cycles run, as in parity_11), n_photon_events (attempts with any
    click), AllSPCMs_RO_atom_check (passed atom checks). Per scan point: n_passes_per_iteration.
    """

    self.core.reset()
    delay(1 * ms)

    move_to_target_deg(self, name="780_HWP", target_deg=self.target_780_HWP)
    move_to_target_deg(self, name="780_QWP", target_deg=self.target_780_QWP)
    delay(10 * ms)
    self.core.reset()

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    #### recording DMA
    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    record_recooling_light(self)
    record_excitation_and_photon_collection(self)
    record_parity_mapping(self)

    #### getting DMA handles
    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    recooling_light_handle = self.core_dma.get_handle("recooling_light")
    excitation_dma_handle = self.core_dma.get_handle("excitation_and_photon_collection")
    parity_mapping_dma_handle = self.core_dma.get_handle("parity_mapping")
    delay(10 * ms)

    ### int(): a scanned value arrives as a float
    n_excitation_attempts = int(self.n_excitation_attempts)
    max_excitation_cycles = int(self.max_excitation_cycles)
    atom_check_every_n = int(self.atom_check_every_n)
    recool_every_n_OP = int(self.recool_every_n_OP)

    self.measurement = 0  # advances in end_measurement
    n_passes = 0  ### n_measurements counts heralds; the shots are saved once per pass

    AllSPCMs_parity_RO = [-1] * self.n_measurements
    SPCM0_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_SinglePhoton = [-1.0] * self.n_measurements
    SPCM0_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    angle_780_HWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    angle_780_QWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    SPCM0_click_time_s = [-1.0] * self.n_measurements
    SPCM1_click_time_s = [-1.0] * self.n_measurements
    SPCM0_OtherNode_click_time_s = [-1.0] * self.n_measurements
    SPCM1_OtherNode_click_time_s = [-1.0] * self.n_measurements
    t1_s = [0.0] * self.n_measurements
    excitation_attempt_of_row = [0] * self.n_measurements
    excitation_cycle_of_row = [0] * self.n_measurements

    self.core.break_realtime()

    while self.measurement < self.n_measurements:
        n_passes += 1

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        n_excitation_cycles = 0
        n_photon_events = 0  ### attempts with any click
        heralded = False

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            for excitation_cycle in range(max_excitation_cycles):
                n_excitation_cycles += 1

                ### the last photon gate (or the atom check) of the previous cycle left no slack
                self.core.break_realtime()

                if self.t_pumping > 0.0:
                    self.core_dma.playback_handle(CW_OP_handle)

                ############################### excitation phase - excite F=1,m=0 -> F'=0,m'=0, detect photon
                for excitation_attempt in range(n_excitation_attempts):

                    ### timestamp_mu below returns only when the photon gate closes,
                    ### so an attempt after the first starts with no slack
                    slack = now_mu() - self.core.get_rtio_counter_mu()
                    if slack < 1e5:
                        self.core.break_realtime()

                    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
                    delay(5 * us)

                    dma_start_mu = now_mu()
                    self.core_dma.playback_handle(excitation_dma_handle)

                    t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                    t_end_SPCM = t1 + int(self.gate_start_offset_mu) + self.core.seconds_to_mu(self.t_photon_collection_time)

                    SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                    SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                    SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                    SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                    detector = -1
                    mapping_click_time = 0

                    if SPCM0_click_time > 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 0, SPCM0_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time > 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 1, SPCM1_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time > 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 2, SPCM0_OtherNode_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time > 0:
                        detector, mapping_click_time = 3, SPCM1_OtherNode_click_time

                    ### Drain all additional edges, including when the timestamp buffer is already full,
                    ### as in parity_11. The valid-event path drains after atom_parity_shot below,
                    ### keeping the time-critical at_mu() mapping jump free of extra input reads.
                    if detector < 0:
                        if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                        if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                        if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                        if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                        ### two or more SPCMs clicked: no more attempts in this cycle
                        if (SPCM0_click_time > 0 or SPCM1_click_time > 0
                                or SPCM0_OtherNode_click_time > 0 or SPCM1_OtherNode_click_time > 0):
                            n_photon_events += 1
                            break

                    if detector >= 0:
                        at_mu(mapping_click_time + self.t_start_MW_mapping_mu)
                        self.core_dma.playback_handle(parity_mapping_dma_handle)

                        self.core.break_realtime()

                        delay(5 * us)
                        self.core_dma.playback_handle(ba_dma_handle)

                        delay(5 * us)
                        atom_parity_shot(self)

                        ### Drain the herald channel's additional edges from the photon gate.
                        ### Exactly one detector clicked in this branch, so only that channel can hold leftovers.
                        if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                        if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                        if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                        if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                        self.core.break_realtime()
                        delay(1 * ms)
                        AllSPCMs_parity_RO[self.measurement] = self.AllSPCMs_parity_RO
                        SPCM0_SinglePhoton[self.measurement] = 1.0 if detector == 0 else 0.0
                        SPCM1_SinglePhoton[self.measurement] = 1.0 if detector == 1 else 0.0
                        SPCM0_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 2 else 0.0
                        SPCM1_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 3 else 0.0
                        angle_780_HWP[self.measurement] = self.target_780_HWP
                        angle_780_QWP[self.measurement] = self.target_780_QWP
                        SPCM0_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_click_time) if SPCM0_click_time > 0 else -1.0
                        SPCM1_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_click_time) if SPCM1_click_time > 0 else -1.0
                        SPCM0_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_OtherNode_click_time) if SPCM0_OtherNode_click_time > 0 else -1.0
                        SPCM1_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_OtherNode_click_time) if SPCM1_OtherNode_click_time > 0 else -1.0
                        t1_s[self.measurement] = self.core.mu_to_seconds(t1)
                        excitation_attempt_of_row[self.measurement] = excitation_attempt
                        excitation_cycle_of_row[self.measurement] = excitation_cycle

                        delay(1 * ms)

                        n_photon_events += 1
                        heralded = True
                        self.measurement += 1
                        break

                if heralded:
                    break

                ############################### between excitation cycles: recooling and atom check
                recooling_due = self.t_recooling > 0 and (excitation_cycle + 1) % recool_every_n_OP == 0
                atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

                if recooling_due or atom_check_due:
                    self.core.break_realtime()
                    ### set the coils to PGC settings, once for the recooling and the atom check
                    self.zotino0.set_dac(
                        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                        channels=self.coil_channels)
                    delay(0.4 * ms)  ## coils relaxation time

                if recooling_due:
                    self.core_dma.playback_handle(recooling_light_handle)
                    delay(5 * us)

                if atom_check_due:
                    ### set the cooling DP AOM to the readout settings
                    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)
                    self.dds_cooling_DP.sw.on()  ### Turn on cooling
                    self.ttl_repump_switch.off()  ### turn on MOT RP
                    delay(5 * us)

                    self.dds_AOM_A1.sw.on()
                    self.dds_AOM_A2.sw.on()
                    self.dds_AOM_A3.sw.on()
                    self.dds_AOM_A4.sw.on()
                    delay(5 * us)

                    if not self.PGC_and_RO_with_on_chip_beams:
                        self.dds_AOM_A5.sw.on()
                        self.dds_AOM_A6.sw.on()
                    else:
                        self.dds_AOM_A5.sw.off()
                        self.dds_AOM_A6.sw.off()
                    delay(5 * us)

                    with parallel:
                        self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)

                    AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                                 + self.ttl_SPCM1_counter.fetch_count()
                                                 + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                                 + self.ttl_SPCM1_OtherNode_counter.fetch_count())

                    delay(0.1 * ms)
                    self.dds_cooling_DP.sw.off()  ### turn off cooling
                    self.ttl_repump_switch.on()  ### turn off MOT RP
                    delay(5 * us)
                    self.dds_AOM_A1.sw.off()
                    self.dds_AOM_A2.sw.off()
                    delay(5 * us)
                    self.dds_AOM_A3.sw.off()
                    self.dds_AOM_A4.sw.off()
                    delay(5 * us)
                    if not self.PGC_and_RO_with_on_chip_beams:
                        self.dds_AOM_A5.sw.off()
                        self.dds_AOM_A6.sw.off()

                    ### no atom: no more excitation cycles
                    if AllSPCMs_RO_atom_check / self.t_SPCM_recool_and_shot < self.single_atom_threshold:
                        break

                    self.append_to_dataset('AllSPCMs_RO_atom_check', AllSPCMs_RO_atom_check)
                    self.core.break_realtime()

                    ### a passed atom check is always followed by recooling
                    if self.t_recooling > 0:
                        self.core_dma.playback_handle(recooling_light_handle)
                        delay(5 * us)

                delay(5 * us)

        self.core.break_realtime()
        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        self.measurement -= 1
        end_measurement(self)

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', n_excitation_cycles)
        self.append_to_dataset('n_photon_events', n_photon_events)
        delay(1 * ms)

    # delay(15 * ms)
    self.core.break_realtime()
    for i in range(self.n_measurements):
        self.append_to_dataset('AllSPCMs_parity_RO', AllSPCMs_parity_RO[i])
        self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton[i])
        self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', SPCM0_OtherNode_SinglePhoton[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', SPCM1_OtherNode_SinglePhoton[i])
        self.append_to_dataset('angle_780_HWP', angle_780_HWP[i])
        self.append_to_dataset('angle_780_QWP', angle_780_QWP[i])
        self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps', SPCM0_click_time_s[i])
        self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps', SPCM1_click_time_s[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps', SPCM0_OtherNode_click_time_s[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps', SPCM1_OtherNode_click_time_s[i])
        self.append_to_dataset('reference_tStamps_t1', t1_s[i])
        self.append_to_dataset('excitation_attempt_of_row', excitation_attempt_of_row[i])
        self.append_to_dataset('excitation_cycle_of_row', excitation_cycle_of_row[i])
    self.append_to_dataset('n_passes_per_iteration', n_passes)
    delay(5 * ms)


@kernel
def microwave_map01_map11_after_excitation_cycles_experiment(self):
    """
    *** compatible with either node1 or node2
    *** DMA

    microwave_map01_map11_experiment measured after max_excitation_cycles excitation cycles of
    atom_photon_parity_12_AllSPCM_experiment: follows the |1,0> -> |2,1> and |2,1> -> |1,1> MW
    lines as the cycles go on after the long PGC dwell of the first shot.

    Here max_excitation_cycles = N, the number of excitation cycles BEFORE the measured one. ALWAYS override it:
    the stored value (2000) means 2000 cycles (~11 s) per measurement here.
    N = 0 measures in the first O.P. after the first shot, the history of the MSO calibration.
    atom_check_every_n > N gives N check-free cycles (parity_12 with atom_check_every_n > N); with
    atom_check_every_n = n <= N the measured cycle is (N mod n) cycles after the last atom check.

    The sequence:
    while self.measurement < self.n_measurements:
        load, first shot, recooling after first shot, GRIN setup (as in parity_12)
        for excitation_cycle in range(N):
            O.P.
            n_excitation_attempts excitation attempts; clicks are drained and ignored
            PGC coils 0.4 ms if the recooling or the atom check below is due
            recooling every recool_every_n_OP cycles (if t_recooling > 0)
            atom check every atom_check_every_n cycles (as in parity_12)
                no atom: second shot, nothing recorded, the measurement is repeated with a new load
                atom: recooling (if t_recooling > 0)
        O.P.
        MW pi |1,0> -> |2,1> at f_microwaves_01_dds, MW pi |2,1> -> |1,1> at f_microwaves_11_dds,
            FORT at holding (as in microwave_map01_map11_experiment)
        Blow away F=2
        second shot

    Bright = the 1->1 pulse moved the atom to |1,1>, or the 0->1 pulse missed (|1,0> stays in F=1);
    dark = 0->1 transferred and 1->1 missed, or the atom was lost during the N cycles. Scanning
    f_microwaves_11_dds with f_microwaves_01_dds fixed (as in the MSO MW11 check) gives a peak at
    the 1->1 line; a 0->1 line moved by the cycles (half the 1->1 shift) only lowers the contrast.
    """

    self.core.reset()
    delay(1 * ms)

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch
    delay(1 * ms)

    #### recording DMA
    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    record_recooling_light(self)
    record_excitation_and_photon_collection(self)

    #### getting DMA handles
    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    recooling_light_handle = self.core_dma.get_handle("recooling_light")
    excitation_dma_handle = self.core_dma.get_handle("excitation_and_photon_collection")
    delay(10 * ms)

    ### int(): a scanned value arrives as a float
    n_excitation_attempts = int(self.n_excitation_attempts)
    n_cycles_before_MW = int(self.max_excitation_cycles)
    atom_check_every_n = int(self.atom_check_every_n)
    recool_every_n_OP = int(self.recool_every_n_OP)

    self.measurement = 0  # advances in end_measurement

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        delay(1 * ms)

        atom_lost = False

        ############################### N excitation cycles as in parity_12, without heralds
        for excitation_cycle in range(n_cycles_before_MW):

            ### the last photon gate of the previous cycle left no slack
            self.core.break_realtime()

            if self.t_pumping > 0.0:
                self.core_dma.playback_handle(CW_OP_handle)

            for excitation_attempt in range(n_excitation_attempts):

                ### timestamp_mu below returns only when the photon gate closes,
                ### so an attempt after the first starts with no slack
                slack = now_mu() - self.core.get_rtio_counter_mu()
                if slack < 1e5:
                    self.core.break_realtime()

                self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
                delay(5 * us)

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_dma_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + int(self.gate_start_offset_mu) + self.core.seconds_to_mu(self.t_photon_collection_time)

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                ### no herald here: drain every channel that clicked and go on
                if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

            ############################### between excitation cycles: recooling and atom check as in parity_12
            recooling_due = self.t_recooling > 0 and (excitation_cycle + 1) % recool_every_n_OP == 0
            atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

            if recooling_due or atom_check_due:
                self.core.break_realtime()
                ### set the coils to PGC settings, once for the recooling and the atom check
                self.zotino0.set_dac(
                    [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                    channels=self.coil_channels)
                delay(0.4 * ms)  ## coils relaxation time

            if recooling_due:
                self.core_dma.playback_handle(recooling_light_handle)
                delay(5 * us)

            if atom_check_due:
                ### set the cooling DP AOM to the readout settings
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)
                delay(5 * us)

                self.dds_AOM_A1.sw.on()
                self.dds_AOM_A2.sw.on()
                delay(5 * us)
                self.dds_AOM_A3.sw.on()
                self.dds_AOM_A4.sw.on()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams:
                    self.dds_AOM_A5.sw.on()
                    self.dds_AOM_A6.sw.on()
                else:
                    self.dds_AOM_A5.sw.off()
                    self.dds_AOM_A6.sw.off()
                delay(5 * us)

                self.dds_cooling_DP.sw.on()  ### Turn on cooling
                self.ttl_repump_switch.off()  ### turn on MOT RP
                delay(1 * us)

                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_recool_and_shot)
                    self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_recool_and_shot)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)

                AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                             + self.ttl_SPCM1_counter.fetch_count()
                                             + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                             + self.ttl_SPCM1_OtherNode_counter.fetch_count())

                delay(0.1 * ms)
                self.dds_cooling_DP.sw.off()  ### turn off cooling
                self.ttl_repump_switch.on()  ### turn off MOT RP
                delay(5 * us)
                self.dds_AOM_A1.sw.off()
                self.dds_AOM_A2.sw.off()
                delay(5 * us)
                self.dds_AOM_A3.sw.off()
                self.dds_AOM_A4.sw.off()
                delay(5 * us)
                if not self.PGC_and_RO_with_on_chip_beams:
                    self.dds_AOM_A5.sw.off()
                    self.dds_AOM_A6.sw.off()

                ### no atom: no MW measurement for this load
                if AllSPCMs_RO_atom_check / self.t_SPCM_recool_and_shot < self.single_atom_threshold:
                    atom_lost = True
                    break

                self.append_to_dataset('AllSPCMs_RO_atom_check', AllSPCMs_RO_atom_check)
                self.core.break_realtime()

                ### a passed atom check is always followed by recooling
                if self.t_recooling > 0:
                    self.core_dma.playback_handle(recooling_light_handle)
                    delay(5 * us)

            delay(5 * us)

        if atom_lost:
            ### leave the hardware as after a measurement, but record nothing: the first shot wrote no
            ### datasets and end_measurement is skipped, so the next pass repeats this measurement
            self.core.break_realtime()
            delay(5 * us)
            self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
            self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)
            delay(0.1 * ms)
            second_shot(self)
            self.dds_AOM_A1.sw.off()
            self.dds_AOM_A2.sw.off()
            self.dds_AOM_A3.sw.off()
            self.dds_AOM_A4.sw.off()
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
            delay(1 * ms)
            continue

        ############################### the measured cycle: O.P., then the two MW pulses
        self.core.break_realtime()

        if self.t_pumping > 0.0:
            self.core_dma.playback_handle(CW_OP_handle)

        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(2 * us)

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        ##### Mapping from |1,0> to |2,1>
        if self.t_microwave_01_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_01_pulse)
            self.ttl_microwave_switch.on()
            delay(2 * us)

        self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        ##### Mapping from |2,1> to |1,1>
        if self.t_microwave_11_pulse > 0.0:
            self.ttl_microwave_switch.off()
            delay(self.t_microwave_11_pulse)
            self.ttl_microwave_switch.on()

        delay(5 * us)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        self.core.break_realtime()
        ############################ blow-away phase - push out atoms in F=2 only
        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(1 * ms)

    delay(10 * ms)
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()

### MW 1->1 line vs the coil history, for atom_photon_parity_13_AllSPCM_experiment (2026-11-13)
### and atom_photon_parity_14_AllSPCM_experiment (2026-11-15).
### Two field components lag the PGC <-> O.P. coil steps, a slow and a fast one, each with its own time
### constant, so the 1->1 line at the mapping depends on the cycles since the last long PGC dwell and on
### t_OP_coil_relax_time. Node2, recooling every cycle (microwave_map01_map11_after_excitation_cycles_experiment):
###   OP relax 4 ms, no atom checks (RIDs 41053-41066): the line moves +117 kHz from the first cycle after the
###   first shot to the steady state, within 10 kHz from the 6th cycle (FWHM ~100 kHz);
###   OP relax 4 ms, atom check every 10 cycles (RIDs 41069-41079): the first cycle after a check +44 kHz and
###   the second +76 kHz, the ~12 ms check dwell resets the line only partly;
###   OP relax 2 ms, no atom checks (RIDs 41082-41095): the second cycle +56 kHz, the steady state +140 kHz,
###   and the first cycle about -83 kHz from the first-cycle line at 4 ms.
### One component (tau 11.9 ms) describes the 4 ms sets only. Constants: one two-component fit to all three
### sets (chi2 27/23): slow 15.2 +- 1.0 ms, 165 +- 10 kHz; fast 2.05 +- 0.24 ms, 266 +- 36 kHz (correlated).
### Measured at OP relax 2-4 ms with a 10 ms atom check; other relax times and check lengths extrapolate.
### f_microwaves_11_dds must be the first-cycle line at the run's t_OP_coil_relax_time (MSO Frequency_11_Scan
### at that relax time): the shifts are relative to the first cycle.
### MW11_COIL_MEMORY_SHIFT_* is the shift for the full PGC -> O.P. step of that component (Hz).
MW11_COIL_MEMORY_TAU_SLOW = 15.172e-3
MW11_COIL_MEMORY_TAU_FAST = 2.048e-3
MW11_COIL_MEMORY_SHIFT_SLOW_NODE2 = 164.64e3
MW11_COIL_MEMORY_SHIFT_FAST_NODE2 = 265.77e3
MW11_COIL_MEMORY_SHIFT_SLOW_NODE1 = 0.0  ### not measured
MW11_COIL_MEMORY_SHIFT_FAST_NODE1 = 0.0  ### not measured


@kernel
def atom_photon_parity_13_AllSPCM_experiment(self):
    """
    *** compatible with either node1 or node2
    *** DMA

    atom_photon_parity_12_AllSPCM_experiment with the MW 1->1 mapping frequency following the
    line through the excitation cycles (see MW11_COIL_MEMORY_* above). parity_12 maps every
    cycle at f_microwaves_11_dds, the line of the first cycle after the first shot, where the MSO
    Frequency_11_Scan calibrates it; on Node2 the line is 1-1.2 FWHM higher from the 5th-6th
    check-free cycle on, so heralds from those cycles were hardly mapped.

    The rest is parity_12: after the first shot, the same atom gets up to max_excitation_cycles
    cycles of O.P. and n_excitation_attempts excitation attempts, with recooling and atom checks
    between the cycles.

    The sequence:
    while self.measurement < self.n_measurements:
        load, first shot, recooling after first shot (as in parity_11)
        for excitation_cycle in range(max_excitation_cycles):
            O.P.
            for excitation_attempt in range(n_excitation_attempts):
                excitation
                exactly one SPCM clicked:
                    MW mapping
                    Blow away
                    Atom_parity_RO
                    measurement += 1
                    no more excitation cycles
                two or more SPCMs clicked: no more attempts in this cycle
            PGC coils, if the recooling or the atom check below is due
            recooling every recool_every_n_OP cycles (if t_recooling > 0)
            atom check every atom_check_every_n cycles (t_SPCM_recool_and_shot, single_atom_threshold)
                no atom: no more excitation cycles
                atom: recooling (if t_recooling > 0)
        second shot
        recooling after first shot

    Differences from parity_12:
        - each cycle's 1->1 pulse runs at f_microwaves_11_dds
          + MW11_COIL_MEMORY_SHIFT_SLOW_<node> * (z_slow_ref - z_slow)
          + MW11_COIL_MEMORY_SHIFT_FAST_<node> * (z_fast_ref - z_fast),
          z_slow and z_fast the slow and the fast field component (1 = settled at the PGC coils,
          0 = at the O.P. coils; time constants MW11_COIL_MEMORY_TAU_SLOW/_FAST) at the end of this
          cycle's O.P. trace, from the timeline of this pass's coil steps (O.P. coils at each O.P.
          trace, PGC coils before a recooling or an atom check), and z_ref their values in the first
          cycle, whose coils come from the first shot (taken as settled at PGC). An atom check
          (PGC coils for t_SPCM_recool_and_shot + ~2 ms) resets the fast component and part of the
          slow one. Node1: shifts 0 (not measured), the same frequencies as parity_12.
        - not modelled: later attempts of a cycle use the cycle's frequency (the line moves
          1-4 kHz per attempt at OP relax 4 ms, 5-9 kHz at 1.5 ms); the MW+RF pulse
          (t_MW_RF_pulse > 0) keeps f_microwaves_m11_dds; t_pumping = 0 (no O.P. trace, so no
          O.P. coils) still counts each cycle as an O.P. step.

    Differences from parity_11 (as parity_12):
        - an attempt starts only with >= 100 us of slack: timestamp_mu returns only when the
          photon gate closes, which is why parity_11 underflows at attempt 2
        - two or more SPCMs clicking ends the cycle's attempts (parity_11 goes on to the next attempt)
        - with atom_check_every_n = 1, the atom check (PGC coils 0.4 ms, recooling, readout,
          recooling) replaces parity_11's second shot, end_measurement and next first shot, so the
          coils sit at the PGC field for ~12 ms before the next O.P. instead of several tens of ms

    Datasets, one row per herald, saved at the end of each scan point:
        parity_11's rows, plus
        SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton_reduced_tStamps,
            reference_tStamps_t1: click times and t1 in seconds (-1.0: no click)
        excitation_attempt_of_row: the heralding attempt within its cycle, 0 = the first
        excitation_cycle_of_row: the heralding cycle, 0 = the first after the first shot
        (behind their seed, like AllSPCMs_parity_RO; angle_780_HWP/QWP have no seed)
    Per pass: n_excitation_cycles (cycles run, as in parity_11), n_photon_events (attempts with any
    click), AllSPCMs_RO_atom_check (passed atom checks). Per scan point: n_passes_per_iteration.
    """

    self.core.reset()
    delay(1 * ms)

    move_to_target_deg(self, name="780_HWP", target_deg=self.target_780_HWP)
    move_to_target_deg(self, name="780_QWP", target_deg=self.target_780_QWP)
    delay(10 * ms)
    self.core.reset()

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    #### recording DMA
    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    record_recooling_light(self)
    record_excitation_and_photon_collection(self)
    record_parity_mapping(self)

    #### getting DMA handles
    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    recooling_light_handle = self.core_dma.get_handle("recooling_light")
    excitation_dma_handle = self.core_dma.get_handle("excitation_and_photon_collection")
    parity_mapping_dma_handle = self.core_dma.get_handle("parity_mapping")
    delay(10 * ms)

    ### int(): a scanned value arrives as a float
    n_excitation_attempts = int(self.n_excitation_attempts)
    max_excitation_cycles = int(self.max_excitation_cycles)
    atom_check_every_n = int(self.atom_check_every_n)
    recool_every_n_OP = int(self.recool_every_n_OP)

    self.measurement = 0  # advances in end_measurement
    n_passes = 0  ### n_measurements counts heralds; the shots are saved once per pass

    AllSPCMs_parity_RO = [-1] * self.n_measurements
    SPCM0_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_SinglePhoton = [-1.0] * self.n_measurements
    SPCM0_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    angle_780_HWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    angle_780_QWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    SPCM0_click_time_s = [-1.0] * self.n_measurements
    SPCM1_click_time_s = [-1.0] * self.n_measurements
    SPCM0_OtherNode_click_time_s = [-1.0] * self.n_measurements
    SPCM1_OtherNode_click_time_s = [-1.0] * self.n_measurements
    t1_s = [0.0] * self.n_measurements
    excitation_attempt_of_row = [0] * self.n_measurements
    excitation_cycle_of_row = [0] * self.n_measurements

    ### MW 1->1 line shifts for the full PGC -> O.P. coil step of the slow and the fast field component
    ### which_node is the legacy name in the GVS: "alice" = Node1, "bob" = Node2
    mw11_shift_slow = MW11_COIL_MEMORY_SHIFT_SLOW_NODE2 if self.which_node == "bob" else MW11_COIL_MEMORY_SHIFT_SLOW_NODE1
    mw11_shift_fast = MW11_COIL_MEMORY_SHIFT_FAST_NODE2 if self.which_node == "bob" else MW11_COIL_MEMORY_SHIFT_FAST_NODE1

    self.core.break_realtime()

    while self.measurement < self.n_measurements:
        n_passes += 1

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        n_excitation_cycles = 0
        n_photon_events = 0  ### attempts with any click
        heralded = False

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            ### the slow and the fast field component z at this pass's coil steps, for the 1->1 frequency
            mw11_z_slow = 1.0  ### at the first O.P. coils: settled at PGC by the first shot
            mw11_z_fast = 1.0
            mw11_z_slow_ref = 1.0
            mw11_z_fast_ref = 1.0
            t_OP_coils = now_mu()
            t_PGC_coils = now_mu()
            coils_at_PGC = False

            for excitation_cycle in range(max_excitation_cycles):
                n_excitation_cycles += 1

                ### the last photon gate (or the atom check) of the previous cycle left no slack
                self.core.break_realtime()

                t_last_OP_coils = t_OP_coils
                t_OP_coils = now_mu()  ### the O.P. trace sets the O.P. coils at its start
                if self.t_pumping > 0.0:
                    self.core_dma.playback_handle(CW_OP_handle)

                ### the 1->1 line at this cycle's mapping; computed here, where the O.P. trace leaves slack
                if excitation_cycle > 0:
                    if coils_at_PGC:
                        mw11_z_slow = mw11_z_slow * np.exp(-self.core.mu_to_seconds(t_PGC_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                        mw11_z_slow = 1.0 - (1.0 - mw11_z_slow) * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_PGC_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                        mw11_z_fast = mw11_z_fast * np.exp(-self.core.mu_to_seconds(t_PGC_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_FAST)
                        mw11_z_fast = 1.0 - (1.0 - mw11_z_fast) * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_PGC_coils) / MW11_COIL_MEMORY_TAU_FAST)
                    else:
                        mw11_z_slow = mw11_z_slow * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                        mw11_z_fast = mw11_z_fast * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_FAST)
                coils_at_PGC = False
                mw11_z_slow_map = mw11_z_slow * np.exp(-self.core.mu_to_seconds(now_mu() - t_OP_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                mw11_z_fast_map = mw11_z_fast * np.exp(-self.core.mu_to_seconds(now_mu() - t_OP_coils) / MW11_COIL_MEMORY_TAU_FAST)
                if excitation_cycle == 0:
                    mw11_z_slow_ref = mw11_z_slow_map  ### f_microwaves_11_dds is the line in the first cycle
                    mw11_z_fast_ref = mw11_z_fast_map
                f_microwaves_11 = (self.f_microwaves_11_dds + mw11_shift_slow * (mw11_z_slow_ref - mw11_z_slow_map)
                                   + mw11_shift_fast * (mw11_z_fast_ref - mw11_z_fast_map))

                ############################### excitation phase - excite F=1,m=0 -> F'=0,m'=0, detect photon
                for excitation_attempt in range(n_excitation_attempts):

                    ### timestamp_mu below returns only when the photon gate closes,
                    ### so an attempt after the first starts with no slack
                    slack = now_mu() - self.core.get_rtio_counter_mu()
                    if slack < 1e5:
                        self.core.break_realtime()

                    self.dds_microwaves.set(frequency=f_microwaves_11, amplitude=dB_to_V(self.p_microwaves))
                    delay(5 * us)

                    dma_start_mu = now_mu()
                    self.core_dma.playback_handle(excitation_dma_handle)

                    t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                    t_end_SPCM = t1 + int(self.gate_start_offset_mu) + self.core.seconds_to_mu(self.t_photon_collection_time)

                    SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                    SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                    SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                    SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                    detector = -1
                    mapping_click_time = 0

                    if SPCM0_click_time > 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 0, SPCM0_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time > 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 1, SPCM1_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time > 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 2, SPCM0_OtherNode_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time > 0:
                        detector, mapping_click_time = 3, SPCM1_OtherNode_click_time

                    ### Drain all additional edges, including when the timestamp buffer is already full,
                    ### as in parity_11. The valid-event path drains after atom_parity_shot below,
                    ### keeping the time-critical at_mu() mapping jump free of extra input reads.
                    if detector < 0:
                        if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                        if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                        if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                        if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                        ### two or more SPCMs clicked: no more attempts in this cycle
                        if (SPCM0_click_time > 0 or SPCM1_click_time > 0
                                or SPCM0_OtherNode_click_time > 0 or SPCM1_OtherNode_click_time > 0):
                            n_photon_events += 1
                            break

                    if detector >= 0:
                        at_mu(mapping_click_time + self.t_start_MW_mapping_mu)
                        self.core_dma.playback_handle(parity_mapping_dma_handle)

                        self.core.break_realtime()

                        delay(5 * us)
                        self.core_dma.playback_handle(ba_dma_handle)

                        delay(5 * us)
                        atom_parity_shot(self)

                        ### Drain the herald channel's additional edges from the photon gate.
                        ### Exactly one detector clicked in this branch, so only that channel can hold leftovers.
                        if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                        if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                        if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                        if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                        self.core.break_realtime()
                        delay(1 * ms)
                        AllSPCMs_parity_RO[self.measurement] = self.AllSPCMs_parity_RO
                        SPCM0_SinglePhoton[self.measurement] = 1.0 if detector == 0 else 0.0
                        SPCM1_SinglePhoton[self.measurement] = 1.0 if detector == 1 else 0.0
                        SPCM0_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 2 else 0.0
                        SPCM1_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 3 else 0.0
                        angle_780_HWP[self.measurement] = self.target_780_HWP
                        angle_780_QWP[self.measurement] = self.target_780_QWP
                        SPCM0_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_click_time) if SPCM0_click_time > 0 else -1.0
                        SPCM1_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_click_time) if SPCM1_click_time > 0 else -1.0
                        SPCM0_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_OtherNode_click_time) if SPCM0_OtherNode_click_time > 0 else -1.0
                        SPCM1_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_OtherNode_click_time) if SPCM1_OtherNode_click_time > 0 else -1.0
                        t1_s[self.measurement] = self.core.mu_to_seconds(t1)
                        excitation_attempt_of_row[self.measurement] = excitation_attempt
                        excitation_cycle_of_row[self.measurement] = excitation_cycle

                        delay(1 * ms)

                        n_photon_events += 1
                        heralded = True
                        self.measurement += 1
                        break

                if heralded:
                    break

                ############################### between excitation cycles: recooling and atom check
                recooling_due = self.t_recooling > 0 and (excitation_cycle + 1) % recool_every_n_OP == 0
                atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

                if recooling_due or atom_check_due:
                    self.core.break_realtime()
                    ### set the coils to PGC settings, once for the recooling and the atom check
                    t_PGC_coils = now_mu()
                    coils_at_PGC = True
                    self.zotino0.set_dac(
                        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                        channels=self.coil_channels)
                    delay(0.4 * ms)  ## coils relaxation time

                if recooling_due:
                    self.core_dma.playback_handle(recooling_light_handle)
                    delay(5 * us)

                if atom_check_due:
                    ### set the cooling DP AOM to the readout settings
                    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)
                    self.dds_cooling_DP.sw.on()  ### Turn on cooling
                    self.ttl_repump_switch.off()  ### turn on MOT RP
                    delay(5 * us)

                    self.dds_AOM_A1.sw.on()
                    self.dds_AOM_A2.sw.on()
                    self.dds_AOM_A3.sw.on()
                    self.dds_AOM_A4.sw.on()
                    delay(5 * us)

                    if not self.PGC_and_RO_with_on_chip_beams:
                        self.dds_AOM_A5.sw.on()
                        self.dds_AOM_A6.sw.on()
                    else:
                        self.dds_AOM_A5.sw.off()
                        self.dds_AOM_A6.sw.off()
                    delay(5 * us)

                    with parallel:
                        self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)

                    AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                                 + self.ttl_SPCM1_counter.fetch_count()
                                                 + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                                 + self.ttl_SPCM1_OtherNode_counter.fetch_count())

                    delay(0.1 * ms)
                    self.dds_cooling_DP.sw.off()  ### turn off cooling
                    self.ttl_repump_switch.on()  ### turn off MOT RP
                    delay(5 * us)
                    self.dds_AOM_A1.sw.off()
                    self.dds_AOM_A2.sw.off()
                    delay(5 * us)
                    self.dds_AOM_A3.sw.off()
                    self.dds_AOM_A4.sw.off()
                    delay(5 * us)
                    if not self.PGC_and_RO_with_on_chip_beams:
                        self.dds_AOM_A5.sw.off()
                        self.dds_AOM_A6.sw.off()

                    ### no atom: no more excitation cycles
                    if AllSPCMs_RO_atom_check / self.t_SPCM_recool_and_shot < self.single_atom_threshold:
                        break

                    self.append_to_dataset('AllSPCMs_RO_atom_check', AllSPCMs_RO_atom_check)
                    self.core.break_realtime()

                    ### a passed atom check is always followed by recooling
                    if self.t_recooling > 0:
                        self.core_dma.playback_handle(recooling_light_handle)
                        delay(5 * us)

                delay(5 * us)

        self.core.break_realtime()
        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        self.measurement -= 1
        end_measurement(self)

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', n_excitation_cycles)
        self.append_to_dataset('n_photon_events', n_photon_events)
        delay(1 * ms)

    # delay(15 * ms)
    self.core.break_realtime()
    for i in range(self.n_measurements):
        self.append_to_dataset('AllSPCMs_parity_RO', AllSPCMs_parity_RO[i])
        self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton[i])
        self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', SPCM0_OtherNode_SinglePhoton[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', SPCM1_OtherNode_SinglePhoton[i])
        self.append_to_dataset('angle_780_HWP', angle_780_HWP[i])
        self.append_to_dataset('angle_780_QWP', angle_780_QWP[i])
        self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps', SPCM0_click_time_s[i])
        self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps', SPCM1_click_time_s[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps', SPCM0_OtherNode_click_time_s[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps', SPCM1_OtherNode_click_time_s[i])
        self.append_to_dataset('reference_tStamps_t1', t1_s[i])
        self.append_to_dataset('excitation_attempt_of_row', excitation_attempt_of_row[i])
        self.append_to_dataset('excitation_cycle_of_row', excitation_cycle_of_row[i])
    self.append_to_dataset('n_passes_per_iteration', n_passes)
    delay(5 * ms)


@kernel
def atom_photon_parity_14_AllSPCM_experiment(self):
    """
    *** compatible with either node1 or node2
    *** DMA

    atom_photon_parity_13_AllSPCM_experiment with the MW 1->1 mapping frequency also following the
    line between the attempts of a cycle (2026-11-15). The O.P. coils stay on during the attempts,
    so both field components keep relaxing towards the O.P. field and the line keeps rising after
    the O.P. trace: at OP relax 1.5 ms and atom check every cycle about +9 kHz at the second attempt
    and +18 kHz at the third (an attempt that heralds nothing costs ~140 us: the photon gate, then
    break_realtime). parity_13 maps every attempt at its cycle's frequency.

    Each attempt k > 0 of a cycle sets
        f_microwaves_11 + dt * (a1 + dt * (a2 + dt * a3)),
    dt = the time since this cycle's first attempt set the frequency (from now_mu()), a1..a3 the
    Taylor coefficients at dt = 0 of the line's further rise
        shift_slow * z_slow * (1 - exp(-dt / tau_slow)) + shift_fast * z_fast * (1 - exp(-dt / tau_fast)),
    with z the components at the end of this cycle's O.P. trace (as for f_microwaves_11).
    The cubic stays within ~0.1 kHz of the exponentials up to dt ~0.5 ms (3-4 attempts) and ~1 kHz
    up to ~1.3 ms (10 attempts); it costs a few float operations per attempt, no exp in the
    attempt loop. Node1: shifts 0, so every attempt keeps the cycle's frequency, as in parity_13.

    The rest is parity_13:

    atom_photon_parity_12_AllSPCM_experiment with the MW 1->1 mapping frequency following the
    line through the excitation cycles (see MW11_COIL_MEMORY_* above). parity_12 maps every
    cycle at f_microwaves_11_dds, the line of the first cycle after the first shot, where the MSO
    Frequency_11_Scan calibrates it; on Node2 the line is 1-1.2 FWHM higher from the 5th-6th
    check-free cycle on, so heralds from those cycles were hardly mapped.

    The rest is parity_12: after the first shot, the same atom gets up to max_excitation_cycles
    cycles of O.P. and n_excitation_attempts excitation attempts, with recooling and atom checks
    between the cycles.

    The sequence:
    while self.measurement < self.n_measurements:
        load, first shot, recooling after first shot (as in parity_11)
        for excitation_cycle in range(max_excitation_cycles):
            O.P.
            for excitation_attempt in range(n_excitation_attempts):
                excitation
                exactly one SPCM clicked:
                    MW mapping
                    Blow away
                    Atom_parity_RO
                    measurement += 1
                    no more excitation cycles
                two or more SPCMs clicked: no more attempts in this cycle
            PGC coils, if the recooling or the atom check below is due
            recooling every recool_every_n_OP cycles (if t_recooling > 0)
            atom check every atom_check_every_n cycles (t_SPCM_recool_and_shot, single_atom_threshold)
                no atom: no more excitation cycles
                atom: recooling (if t_recooling > 0)
        second shot
        recooling after first shot

    Differences from parity_12:
        - each cycle's 1->1 pulse runs at f_microwaves_11_dds
          + MW11_COIL_MEMORY_SHIFT_SLOW_<node> * (z_slow_ref - z_slow)
          + MW11_COIL_MEMORY_SHIFT_FAST_<node> * (z_fast_ref - z_fast),
          z_slow and z_fast the slow and the fast field component (1 = settled at the PGC coils,
          0 = at the O.P. coils; time constants MW11_COIL_MEMORY_TAU_SLOW/_FAST) at the end of this
          cycle's O.P. trace, from the timeline of this pass's coil steps (O.P. coils at each O.P.
          trace, PGC coils before a recooling or an atom check), and z_ref their values in the first
          cycle, whose coils come from the first shot (taken as settled at PGC). An atom check
          (PGC coils for t_SPCM_recool_and_shot + ~2 ms) resets the fast component and part of the
          slow one. Node1: shifts 0 (not measured), the same frequencies as parity_12.
        - not modelled: the MW+RF pulse
          (t_MW_RF_pulse > 0) keeps f_microwaves_m11_dds; t_pumping = 0 (no O.P. trace, so no
          O.P. coils) still counts each cycle as an O.P. step.

    Differences from parity_11 (as parity_12):
        - an attempt starts only with >= 100 us of slack: timestamp_mu returns only when the
          photon gate closes, which is why parity_11 underflows at attempt 2
        - two or more SPCMs clicking ends the cycle's attempts (parity_11 goes on to the next attempt)
        - with atom_check_every_n = 1, the atom check (PGC coils 0.4 ms, recooling, readout,
          recooling) replaces parity_11's second shot, end_measurement and next first shot, so the
          coils sit at the PGC field for ~12 ms before the next O.P. instead of several tens of ms

    Datasets, one row per herald, saved at the end of each scan point:
        parity_11's rows, plus
        SPCM0/SPCM1/SPCM0_OtherNode/SPCM1_OtherNode_SinglePhoton_reduced_tStamps,
            reference_tStamps_t1: click times and t1 in seconds (-1.0: no click)
        excitation_attempt_of_row: the heralding attempt within its cycle, 0 = the first
        excitation_cycle_of_row: the heralding cycle, 0 = the first after the first shot
        (behind their seed, like AllSPCMs_parity_RO; angle_780_HWP/QWP have no seed)
    Per pass: n_excitation_cycles (cycles run, as in parity_11), n_photon_events (attempts with any
    click), AllSPCMs_RO_atom_check (passed atom checks). Per scan point: n_passes_per_iteration.
    """

    self.core.reset()
    delay(1 * ms)

    move_to_target_deg(self, name="780_HWP", target_deg=self.target_780_HWP)
    move_to_target_deg(self, name="780_QWP", target_deg=self.target_780_QWP)
    delay(10 * ms)
    self.core.reset()

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    #### recording DMA
    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    record_recooling_light(self)
    record_excitation_and_photon_collection(self)
    record_parity_mapping(self)

    #### getting DMA handles
    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    recooling_light_handle = self.core_dma.get_handle("recooling_light")
    excitation_dma_handle = self.core_dma.get_handle("excitation_and_photon_collection")
    parity_mapping_dma_handle = self.core_dma.get_handle("parity_mapping")
    delay(10 * ms)

    ### int(): a scanned value arrives as a float
    n_excitation_attempts = int(self.n_excitation_attempts)
    max_excitation_cycles = int(self.max_excitation_cycles)
    atom_check_every_n = int(self.atom_check_every_n)
    recool_every_n_OP = int(self.recool_every_n_OP)

    self.measurement = 0  # advances in end_measurement
    n_passes = 0  ### n_measurements counts heralds; the shots are saved once per pass

    AllSPCMs_parity_RO = [-1] * self.n_measurements
    SPCM0_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_SinglePhoton = [-1.0] * self.n_measurements
    SPCM0_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    angle_780_HWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    angle_780_QWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    SPCM0_click_time_s = [-1.0] * self.n_measurements
    SPCM1_click_time_s = [-1.0] * self.n_measurements
    SPCM0_OtherNode_click_time_s = [-1.0] * self.n_measurements
    SPCM1_OtherNode_click_time_s = [-1.0] * self.n_measurements
    t1_s = [0.0] * self.n_measurements
    excitation_attempt_of_row = [0] * self.n_measurements
    excitation_cycle_of_row = [0] * self.n_measurements

    ### MW 1->1 line shifts for the full PGC -> O.P. coil step of the slow and the fast field component
    ### which_node is the legacy name in the GVS: "alice" = Node1, "bob" = Node2
    mw11_shift_slow = MW11_COIL_MEMORY_SHIFT_SLOW_NODE2 if self.which_node == "bob" else MW11_COIL_MEMORY_SHIFT_SLOW_NODE1
    mw11_shift_fast = MW11_COIL_MEMORY_SHIFT_FAST_NODE2 if self.which_node == "bob" else MW11_COIL_MEMORY_SHIFT_FAST_NODE1

    self.core.break_realtime()

    while self.measurement < self.n_measurements:
        n_passes += 1

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        n_excitation_cycles = 0
        n_photon_events = 0  ### attempts with any click
        heralded = False

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            ### the slow and the fast field component z at this pass's coil steps, for the 1->1 frequency
            mw11_z_slow = 1.0  ### at the first O.P. coils: settled at PGC by the first shot
            mw11_z_fast = 1.0
            mw11_z_slow_ref = 1.0
            mw11_z_fast_ref = 1.0
            t_OP_coils = now_mu()
            t_PGC_coils = now_mu()
            coils_at_PGC = False

            for excitation_cycle in range(max_excitation_cycles):
                n_excitation_cycles += 1

                ### the last photon gate (or the atom check) of the previous cycle left no slack
                self.core.break_realtime()

                t_last_OP_coils = t_OP_coils
                t_OP_coils = now_mu()  ### the O.P. trace sets the O.P. coils at its start
                if self.t_pumping > 0.0:
                    self.core_dma.playback_handle(CW_OP_handle)

                ### the 1->1 line at this cycle's mapping; computed here, where the O.P. trace leaves slack
                if excitation_cycle > 0:
                    if coils_at_PGC:
                        mw11_z_slow = mw11_z_slow * np.exp(-self.core.mu_to_seconds(t_PGC_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                        mw11_z_slow = 1.0 - (1.0 - mw11_z_slow) * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_PGC_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                        mw11_z_fast = mw11_z_fast * np.exp(-self.core.mu_to_seconds(t_PGC_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_FAST)
                        mw11_z_fast = 1.0 - (1.0 - mw11_z_fast) * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_PGC_coils) / MW11_COIL_MEMORY_TAU_FAST)
                    else:
                        mw11_z_slow = mw11_z_slow * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                        mw11_z_fast = mw11_z_fast * np.exp(-self.core.mu_to_seconds(t_OP_coils - t_last_OP_coils) / MW11_COIL_MEMORY_TAU_FAST)
                coils_at_PGC = False
                mw11_z_slow_map = mw11_z_slow * np.exp(-self.core.mu_to_seconds(now_mu() - t_OP_coils) / MW11_COIL_MEMORY_TAU_SLOW)
                mw11_z_fast_map = mw11_z_fast * np.exp(-self.core.mu_to_seconds(now_mu() - t_OP_coils) / MW11_COIL_MEMORY_TAU_FAST)
                if excitation_cycle == 0:
                    mw11_z_slow_ref = mw11_z_slow_map  ### f_microwaves_11_dds is the line in the first cycle
                    mw11_z_fast_ref = mw11_z_fast_map
                f_microwaves_11 = (self.f_microwaves_11_dds + mw11_shift_slow * (mw11_z_slow_ref - mw11_z_slow_map)
                                   + mw11_shift_fast * (mw11_z_fast_ref - mw11_z_fast_map))
                ### the line moves on during the attempts (the O.P. coils stay on): its further rise
                ### sum of shift * z * (1 - exp(-dt / tau)) after this cycle's first attempt, as the cubic
                ### a1 dt + a2 dt^2 + a3 dt^3 (Taylor coefficients), for the later attempts' frequency below
                mw11_rate_slow = mw11_shift_slow * mw11_z_slow_map / MW11_COIL_MEMORY_TAU_SLOW
                mw11_rate_fast = mw11_shift_fast * mw11_z_fast_map / MW11_COIL_MEMORY_TAU_FAST
                mw11_a1 = mw11_rate_slow + mw11_rate_fast
                mw11_a2 = -0.5 * (mw11_rate_slow / MW11_COIL_MEMORY_TAU_SLOW + mw11_rate_fast / MW11_COIL_MEMORY_TAU_FAST)
                mw11_a3 = (mw11_rate_slow / (MW11_COIL_MEMORY_TAU_SLOW * MW11_COIL_MEMORY_TAU_SLOW)
                           + mw11_rate_fast / (MW11_COIL_MEMORY_TAU_FAST * MW11_COIL_MEMORY_TAU_FAST)) / 6.0
                t_first_attempt = now_mu()
                f_microwaves_11_attempt = f_microwaves_11

                ############################### excitation phase - excite F=1,m=0 -> F'=0,m'=0, detect photon
                for excitation_attempt in range(n_excitation_attempts):

                    ### timestamp_mu below returns only when the photon gate closes,
                    ### so an attempt after the first starts with no slack
                    slack = now_mu() - self.core.get_rtio_counter_mu()
                    if slack < 1e5:
                        self.core.break_realtime()

                    ### the line at this attempt: dt from the first attempt's frequency set, after any break_realtime
                    if excitation_attempt == 0:
                        t_first_attempt = now_mu()
                        f_microwaves_11_attempt = f_microwaves_11
                    else:
                        mw11_dt = self.core.mu_to_seconds(now_mu() - t_first_attempt)
                        f_microwaves_11_attempt = f_microwaves_11 + mw11_dt * (mw11_a1 + mw11_dt * (mw11_a2 + mw11_dt * mw11_a3))
                    self.dds_microwaves.set(frequency=f_microwaves_11_attempt, amplitude=dB_to_V(self.p_microwaves))
                    delay(5 * us)

                    dma_start_mu = now_mu()
                    self.core_dma.playback_handle(excitation_dma_handle)

                    t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                    t_end_SPCM = t1 + int(self.gate_start_offset_mu) + self.core.seconds_to_mu(self.t_photon_collection_time)

                    SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                    SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                    SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                    SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                    detector = -1
                    mapping_click_time = 0

                    if SPCM0_click_time > 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 0, SPCM0_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time > 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 1, SPCM1_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time > 0 and SPCM1_OtherNode_click_time < 0:
                        detector, mapping_click_time = 2, SPCM0_OtherNode_click_time
                    elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time > 0:
                        detector, mapping_click_time = 3, SPCM1_OtherNode_click_time

                    ### Drain all additional edges, including when the timestamp buffer is already full,
                    ### as in parity_11. The valid-event path drains after atom_parity_shot below,
                    ### keeping the time-critical at_mu() mapping jump free of extra input reads.
                    if detector < 0:
                        if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                        if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                        if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                        if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                        ### two or more SPCMs clicked: no more attempts in this cycle
                        if (SPCM0_click_time > 0 or SPCM1_click_time > 0
                                or SPCM0_OtherNode_click_time > 0 or SPCM1_OtherNode_click_time > 0):
                            n_photon_events += 1
                            break

                    if detector >= 0:
                        at_mu(mapping_click_time + self.t_start_MW_mapping_mu)
                        self.core_dma.playback_handle(parity_mapping_dma_handle)

                        self.core.break_realtime()

                        delay(5 * us)
                        self.core_dma.playback_handle(ba_dma_handle)

                        delay(5 * us)
                        atom_parity_shot(self)

                        ### Drain the herald channel's additional edges from the photon gate.
                        ### Exactly one detector clicked in this branch, so only that channel can hold leftovers.
                        if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                        if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                        if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                        if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                        self.core.break_realtime()
                        delay(1 * ms)
                        AllSPCMs_parity_RO[self.measurement] = self.AllSPCMs_parity_RO
                        SPCM0_SinglePhoton[self.measurement] = 1.0 if detector == 0 else 0.0
                        SPCM1_SinglePhoton[self.measurement] = 1.0 if detector == 1 else 0.0
                        SPCM0_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 2 else 0.0
                        SPCM1_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 3 else 0.0
                        angle_780_HWP[self.measurement] = self.target_780_HWP
                        angle_780_QWP[self.measurement] = self.target_780_QWP
                        SPCM0_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_click_time) if SPCM0_click_time > 0 else -1.0
                        SPCM1_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_click_time) if SPCM1_click_time > 0 else -1.0
                        SPCM0_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_OtherNode_click_time) if SPCM0_OtherNode_click_time > 0 else -1.0
                        SPCM1_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_OtherNode_click_time) if SPCM1_OtherNode_click_time > 0 else -1.0
                        t1_s[self.measurement] = self.core.mu_to_seconds(t1)
                        excitation_attempt_of_row[self.measurement] = excitation_attempt
                        excitation_cycle_of_row[self.measurement] = excitation_cycle

                        delay(1 * ms)

                        n_photon_events += 1
                        heralded = True
                        self.measurement += 1
                        break

                if heralded:
                    break

                ############################### between excitation cycles: recooling and atom check
                recooling_due = self.t_recooling > 0 and (excitation_cycle + 1) % recool_every_n_OP == 0
                atom_check_due = (excitation_cycle + 1) % atom_check_every_n == 0

                if recooling_due or atom_check_due:
                    self.core.break_realtime()
                    ### set the coils to PGC settings, once for the recooling and the atom check
                    t_PGC_coils = now_mu()
                    coils_at_PGC = True
                    self.zotino0.set_dac(
                        [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                        channels=self.coil_channels)
                    delay(0.4 * ms)  ## coils relaxation time

                if recooling_due:
                    self.core_dma.playback_handle(recooling_light_handle)
                    delay(5 * us)

                if atom_check_due:
                    ### set the cooling DP AOM to the readout settings
                    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)
                    self.dds_cooling_DP.sw.on()  ### Turn on cooling
                    self.ttl_repump_switch.off()  ### turn on MOT RP
                    delay(5 * us)

                    self.dds_AOM_A1.sw.on()
                    self.dds_AOM_A2.sw.on()
                    self.dds_AOM_A3.sw.on()
                    self.dds_AOM_A4.sw.on()
                    delay(5 * us)

                    if not self.PGC_and_RO_with_on_chip_beams:
                        self.dds_AOM_A5.sw.on()
                        self.dds_AOM_A6.sw.on()
                    else:
                        self.dds_AOM_A5.sw.off()
                        self.dds_AOM_A6.sw.off()
                    delay(5 * us)

                    with parallel:
                        self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)
                        self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_recool_and_shot)

                    AllSPCMs_RO_atom_check = int(self.ttl_SPCM0_counter.fetch_count()
                                                 + self.ttl_SPCM1_counter.fetch_count()
                                                 + self.ttl_SPCM0_OtherNode_counter.fetch_count()
                                                 + self.ttl_SPCM1_OtherNode_counter.fetch_count())

                    delay(0.1 * ms)
                    self.dds_cooling_DP.sw.off()  ### turn off cooling
                    self.ttl_repump_switch.on()  ### turn off MOT RP
                    delay(5 * us)
                    self.dds_AOM_A1.sw.off()
                    self.dds_AOM_A2.sw.off()
                    delay(5 * us)
                    self.dds_AOM_A3.sw.off()
                    self.dds_AOM_A4.sw.off()
                    delay(5 * us)
                    if not self.PGC_and_RO_with_on_chip_beams:
                        self.dds_AOM_A5.sw.off()
                        self.dds_AOM_A6.sw.off()

                    ### no atom: no more excitation cycles
                    if AllSPCMs_RO_atom_check / self.t_SPCM_recool_and_shot < self.single_atom_threshold:
                        break

                    self.append_to_dataset('AllSPCMs_RO_atom_check', AllSPCMs_RO_atom_check)
                    self.core.break_realtime()

                    ### a passed atom check is always followed by recooling
                    if self.t_recooling > 0:
                        self.core_dma.playback_handle(recooling_light_handle)
                        delay(5 * us)

                delay(5 * us)

        self.core.break_realtime()
        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        self.measurement -= 1
        end_measurement(self)

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', n_excitation_cycles)
        self.append_to_dataset('n_photon_events', n_photon_events)
        delay(1 * ms)

    # delay(15 * ms)
    self.core.break_realtime()
    for i in range(self.n_measurements):
        self.append_to_dataset('AllSPCMs_parity_RO', AllSPCMs_parity_RO[i])
        self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton[i])
        self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', SPCM0_OtherNode_SinglePhoton[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', SPCM1_OtherNode_SinglePhoton[i])
        self.append_to_dataset('angle_780_HWP', angle_780_HWP[i])
        self.append_to_dataset('angle_780_QWP', angle_780_QWP[i])
        self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps', SPCM0_click_time_s[i])
        self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps', SPCM1_click_time_s[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps', SPCM0_OtherNode_click_time_s[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps', SPCM1_OtherNode_click_time_s[i])
        self.append_to_dataset('reference_tStamps_t1', t1_s[i])
        self.append_to_dataset('excitation_attempt_of_row', excitation_attempt_of_row[i])
        self.append_to_dataset('excitation_cycle_of_row', excitation_cycle_of_row[i])
    self.append_to_dataset('n_passes_per_iteration', n_passes)
    delay(5 * ms)


# =====================================================================================================================
# atom_photon_parity_11_AllSPCM_2_experiment (2026-11-26): parity_11 with a programmed MW+RF analysis phase (Node1
# phase-validation pilot of the pre-mapping-delay study). Append-only: atom_photon_parity_11_AllSPCM_experiment and
# record_parity_mapping above are unchanged. Public name has the _2 suffix (user rule 2026-11-14).
# =====================================================================================================================

@kernel
def record_parity_mapping_2(self):
    """record_parity_mapping with the MW+RF analysis phase programmed; used only by
    atom_photon_parity_11_AllSPCM_2_experiment (2026-11-26).

    The events of record_parity_mapping with t_MW_RF_pulse > 0, except:
    - the analysis pulse is always played, for self._parity_MW_RF_pulse_s (half the calibrated
      t_MW_RF_pi_pulse, checked > 0 by the host entry point); t_MW_RF_pulse is not read;
    - dds_MW_RF is set with phase=self._parity_MW_RF_phase_turns in PHASE_MODE_ABSOLUTE: the phase
      accumulator clears at this set's IO_UPDATE and the phase offset word (phase * 2**16) then applies,
      so the RF phase is referenced to this set, at a fixed offset after the MW11 mapping pulse;
    - dds_microwaves is set in PHASE_MODE_CONTINUOUS, as the kernel setup already sets it: the MW phase
      runs on from the MW11 mapping pulse through the switch to f_microwaves_m11_dds.
    Both modes are passed explicitly; with the kernel setup's modes the SPI words are the same as in
    record_parity_mapping, so at phase 0 this trace equals record_parity_mapping with the same pulse.
    Returns the offsets after the DMA start (mu): MW11 pulse on, MW11 off, analysis pulse on, analysis
    off, end of the trace.
    """
    with self.core_dma.record("parity_mapping_2"):
        t_start = now_mu()

        ###todo: if FORT power drifts a lot involving feedcback, FORT power setting should be outside dma
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2*us)

        t_mapping = now_mu()
        self.ttl_microwave_switch.off()

        at_mu(t_mapping + int(self.t_microwave_11_pulse / ns))
        self.ttl_microwave_switch.on()
        t_mapping_end = now_mu()

        at_mu(t_mapping + 500 + int(self.t_microwave_11_pulse / ns))
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase_mode=PHASE_MODE_CONTINUOUS)
        self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds),
                           phase=self._parity_MW_RF_phase_turns, phase_mode=PHASE_MODE_ABSOLUTE)

        delay(2 * us)
        t_analysis = now_mu()
        with parallel:
            self.ttl_microwave_switch.off()
            self.dds_MW_RF.sw.on()
        delay(self._parity_MW_RF_pulse_s)
        t_analysis_end = now_mu()
        with parallel:
            self.ttl_microwave_switch.on()
            self.dds_MW_RF.sw.off()

        delay(2*us)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        t_end = now_mu()
    return (t_mapping - t_start, t_mapping_end - t_start, t_analysis - t_start,
            t_analysis_end - t_start, t_end - t_start)


@kernel
def _atom_photon_parity_11_AllSPCM_2_kernel(self):
    """
    Kernel of atom_photon_parity_11_AllSPCM_2_experiment (the host entry point, below): a copy of
    atom_photon_parity_11_AllSPCM_experiment with exactly these changes, each marked ### parity_11_2:
    - the mapping trace is record_parity_mapping_2: the MW+RF analysis pulse is always played, for half the
      calibrated pi time, with the programmed dds_MW_RF phase;
    - per herald it also keeps the click times (seconds; -1.0 for the detectors that did not click) and t1, as
      parity_14 does, and appends them to the existing *_SinglePhoton_reduced_tStamps and reference_tStamps_t1;
    - per herald it appends the programmed phase, the pulse, the pi time and t_start_MW_mapping_mu to the lists
      the host entry point creates;
    - once per point it stores the mapping-trace offsets in parity_mapping_dma_offsets_mu.
    Excitation, herald logic, mapping timing (click + t_start_MW_mapping_mu), MW11 pulse, blow-away, readout and
    every parity_11 dataset are unchanged. parity_11's docstring follows.

    *** compatible with either node1 or node2
    *** DMA

    Same sequence as atom_photon_parity_10_AllSPCM_experiment, plus complete draining of
    leftover SPCM edges, ported from single_photon_experiment_9_atom_loading_advance_AllSPCM:

    - ttl.timestamp_mu() pops only ONE edge per channel from the RTIO input FIFO. Any extra
      edge in the same gate (double click, afterpulse, dark count) stays buffered and is
      returned by a later attempt's timestamp_mu() as a false early count, whose stale
      timestamp makes at_mu(mapping_click_time + t_start_MW_mapping_mu) underflow unless
      t_start_MW_mapping_mu is kept large.
    - parity_10 drained only after a valid single-detector event (detector >= 0). Here every
      channel that clicked is drained in ALL outcomes, including multi-detector coincidences
      (detector == -1), so no edge survives into the next excitation attempt.
    - The parity readout itself was never contaminated: atom_parity_shot counts on the
      separate ttl_SPCM*_counter channels, not on the timestamp channels drained here.
    - Goal: with false early counts gone, t_start_MW_mapping_mu can be reduced.

    The sequence:
    while self.measurement < self.n_measurements:
        O.P.
        excitation
        MW mapping
        Blow away
        Atom_parity_RO
        measurement += 1
        excitation_cycle += 1

    """

    self.core.reset()
    delay(1 * ms)

    move_to_target_deg(self, name="780_HWP", target_deg=self.target_780_HWP)
    move_to_target_deg(self, name="780_QWP", target_deg=self.target_780_QWP)
    delay(10 * ms)
    self.core.reset()

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    #### recording DMA
    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    # record_recooling(self)
    record_excitation_and_photon_collection(self)
    ### parity_11_2: record_parity_mapping_2, offsets after the DMA start (mu)
    t_MW11_on_mu, t_MW11_off_mu, t_analysis_on_mu, t_analysis_off_mu, t_trace_end_mu = record_parity_mapping_2(self)

    #### getting DMA handles
    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    # recooling_dma_handle = self.core_dma.get_handle("recooling")
    excitation_dma_handle = self.core_dma.get_handle("excitation_and_photon_collection")
    parity_mapping_dma_handle = self.core_dma.get_handle("parity_mapping_2")  ### parity_11_2
    delay(10 * ms)

    self.measurement = 0  # advances in end_measurement

    AllSPCMs_parity_RO = [-1] * self.n_measurements
    SPCM0_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_SinglePhoton = [-1.0] * self.n_measurements
    SPCM0_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    angle_780_HWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    angle_780_QWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    ### parity_11_2: click times (s; -1.0 = that detector did not click) and t1 (s), as parity_14
    SPCM0_click_time_s = [-1.0] * self.n_measurements
    SPCM1_click_time_s = [-1.0] * self.n_measurements
    SPCM0_OtherNode_click_time_s = [-1.0] * self.n_measurements
    SPCM1_OtherNode_click_time_s = [-1.0] * self.n_measurements
    t1_s = [0.0] * self.n_measurements

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        # load_until_atom_smooth_FORT_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        excitation_cycle = 0  ### just for initialization.

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            ### with cw pumping:
            ### TODO: Make sure this works fine in this experiment. I have not run this experiment with CW OP yet.
            ### Akbar 2026-03-26
            if self.t_pumping > 0.0:
                # delay(10 * us)
                # CW_optical_pumping_node2(self)
                self.core_dma.playback_handle(CW_OP_handle)
            # t_after_OP_dma = now_mu()

            # if self.which_node == "alice":
            #     ### Changing the bias field.
            #     self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
            #                           self.AX_volts_microwave, self.AY_volts_microwave],
            #                          channels=self.coil_channels)
            #     delay(1 * ms)

            #
            # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            # delay(10 * us)

            ############################### excitation phase - excite F=1,m=0 -> F'=0,m'=0, detect photon
            for excitation_attempt in range(self.n_excitation_attempts):
                # self.ttl_exc0_switch.off()  # turns on the excitation0 AOM

                # slack = now_mu() - self.core.get_rtio_counter_mu()
                # if slack < 1e5:
                #     # self.print_async("slack added in measurement:", self.measurement)
                #     self.core.break_realtime()

                self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
                delay(5 * us)

                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_dma_handle)

                t1 = dma_start_mu + self.core.seconds_to_mu(5 * us)
                t_end_SPCM = t1 + int(self.gate_start_offset_mu) + self.core.seconds_to_mu(self.t_photon_collection_time)

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                detector = -1
                mapping_click_time = 0

                if SPCM0_click_time > 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 0, SPCM0_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time > 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 1, SPCM1_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time > 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 2, SPCM0_OtherNode_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time > 0:
                    detector, mapping_click_time = 3, SPCM1_OtherNode_click_time

                ### Drain all additional edges, including when the timestamp buffer is already full.
                ### With no valid single-detector event (detector == -1, e.g. two SPCMs clicked in the
                ### same gate), parity_10 never drained, so the leftover edges reappeared in the next
                ### attempt as false early counts. The valid-event path drains after atom_parity_shot
                ### below, keeping the time-critical at_mu() mapping jump free of extra input reads.
                if detector < 0:
                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                if detector >= 0:
                    at_mu(mapping_click_time + self.t_start_MW_mapping_mu)
                    # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
                    ##todo: I am setting FORT drop in dma because FORT power barely drifts.

                    # delay(2 * us)
                    self.core_dma.playback_handle(parity_mapping_dma_handle)

                    # delay(5 * us)
                    # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
                    ##todo: I am setting FORT drop in dma because FORT power barely drifts.
                    # t_after_parity_mapping = now_mu()

                    self.core.break_realtime()

                    delay(5 * us)
                    self.core_dma.playback_handle(ba_dma_handle)

                    delay(5 * us)
                    atom_parity_shot(self)

                    ### actually this is not necessary;
                    ### Drain the herald channel's additional edges from the photon gate.
                    ### Exactly one detector clicked in this branch, so only that channel can hold leftovers.
                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                    self.core.break_realtime()
                    delay(1 * ms)
                    AllSPCMs_parity_RO[self.measurement] = self.AllSPCMs_parity_RO
                    SPCM0_SinglePhoton[self.measurement] = 1.0 if detector == 0 else 0.0
                    SPCM1_SinglePhoton[self.measurement] = 1.0 if detector == 1 else 0.0
                    SPCM0_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 2 else 0.0
                    SPCM1_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 3 else 0.0
                    angle_780_HWP[self.measurement] = self.target_780_HWP
                    angle_780_QWP[self.measurement] = self.target_780_QWP
                    ### parity_11_2: click times and t1, as parity_14
                    SPCM0_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_click_time) if SPCM0_click_time > 0 else -1.0
                    SPCM1_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_click_time) if SPCM1_click_time > 0 else -1.0
                    SPCM0_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM0_OtherNode_click_time) if SPCM0_OtherNode_click_time > 0 else -1.0
                    SPCM1_OtherNode_click_time_s[self.measurement] = self.core.mu_to_seconds(SPCM1_OtherNode_click_time) if SPCM1_OtherNode_click_time > 0 else -1.0
                    t1_s[self.measurement] = self.core.mu_to_seconds(t1)

                    delay(1 * ms)

                    # t_delay_checker = (t_after_parity_mapping - t_after_OP_dma)
                    # print("t_delay_checker: ", t_delay_checker)

                    self.measurement += 1
                    break

            delay(20 * us)
            excitation_cycle += 1


        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        self.measurement -= 1
        end_measurement(self)

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        delay(1 * ms)

    # delay(15 * ms)
    self.core.break_realtime()
    for i in range(self.n_measurements):
        self.append_to_dataset('AllSPCMs_parity_RO', AllSPCMs_parity_RO[i])
        # self.append_to_dataset('SPCM0_SinglePhoton_parity', SPCM0_SinglePhoton[i])
        # self.append_to_dataset('SPCM1_SinglePhoton_parity', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton[i])
        self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', SPCM0_OtherNode_SinglePhoton[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', SPCM1_OtherNode_SinglePhoton[i])
        self.append_to_dataset('angle_780_HWP', angle_780_HWP[i])
        self.append_to_dataset('angle_780_QWP', angle_780_QWP[i])
        ### parity_11_2
        self.append_to_dataset('SPCM0_SinglePhoton_reduced_tStamps', SPCM0_click_time_s[i])
        self.append_to_dataset('SPCM1_SinglePhoton_reduced_tStamps', SPCM1_click_time_s[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton_reduced_tStamps', SPCM0_OtherNode_click_time_s[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton_reduced_tStamps', SPCM1_OtherNode_click_time_s[i])
        self.append_to_dataset('reference_tStamps_t1', t1_s[i])
        self.append_to_dataset('parity_MW_RF_phase_turns', self._parity_MW_RF_phase_turns)
        self.append_to_dataset('parity_MW_RF_pulse_s', self._parity_MW_RF_pulse_s)
        self.append_to_dataset('parity_MW_RF_pi_pulse_s', self.t_MW_RF_pi_pulse)
        self.append_to_dataset('parity_t_start_MW_mapping_mu', self.t_start_MW_mapping_mu)
    ### parity_11_2: mapping-trace offsets, mu after the DMA start (= click + t_start_MW_mapping_mu):
    ### MW11 pulse on, MW11 off, analysis pulse on, analysis off, end of the trace
    self.set_dataset('parity_mapping_dma_offsets_mu', [t_MW11_on_mu, t_MW11_off_mu, t_analysis_on_mu,
                                                       t_analysis_off_mu, t_trace_end_mu])
    delay(5 * ms)


def atom_photon_parity_11_AllSPCM_2_experiment(self):
    """atom_photon_parity_11_AllSPCM_experiment with a programmed MW+RF analysis phase; host entry point
    called by the existing single-node GVS (2026-11-26: Node1 phase-validation pilot of the
    pre-mapping-delay study).

    Append-only interface, as Two_nodes_atom_atom_parity_experiment:
    - scan the EXISTING dummy_variable: the MW+RF analysis phase in TURNS, 0 <= phase < 1
      (0, 0.125, ..., 0.875; degrees are refused);
    - the analysis pulse is half the calibrated t_MW_RF_pi_pulse and is always played;
      t_MW_RF_pulse is not read and keeps its stored value;
    - scan_variable2, if any, may only be t_start_MW_mapping_mu (the mapping delay);
    - everything else is parity_11: excitation, herald logic, mapping at click + t_start_MW_mapping_mu,
      MW11 pulse, blow-away, readout and datasets.
    Phase coordinate: the programmed phase is the dds_MW_RF phase offset (POW = phase * 2**16) applied
    after the accumulator clears at the IO_UPDATE of the dds_MW_RF set in record_parity_mapping_2
    (PHASE_MODE_ABSOLUTE); dds_microwaves stays PHASE_MODE_CONTINUOUS from the MW11 mapping pulse on.
    The qubit phase is this plus an unknown fixed offset, so fringes are reported in this coordinate.
    Per herald (no leading dummy row): parity_MW_RF_phase_turns, parity_MW_RF_pulse_s,
    parity_MW_RF_pi_pulse_s, parity_t_start_MW_mapping_mu; the click times go to the existing
    *_SinglePhoton_reduced_tStamps and reference_tStamps_t1 (seconds, as parity_14).
    Per point: parity_mapping_dma_offsets_mu.
    The kernel appends all of these after its loop, so an underflow leaves them as they were; the length
    check below refuses a misaligned point.
    Do not add @kernel here: validation and metadata initialization are host-side.
    """
    import math

    phase = float(self.dummy_variable)
    if not math.isfinite(phase) or not 0.0 <= phase < 1.0:
        raise ValueError("dummy_variable is the MW+RF analysis phase in TURNS: "
                         "use 0, 0.125, ..., 0.875, not degrees.")
    # Existing GVS resolves these names before calling the host entry point.
    if getattr(self, "scan_variable1", None) not in (None, "dummy_variable"):
        raise ValueError("For this entry point scan dummy_variable (the analysis phase) as scan variable 1.")
    variable2 = getattr(self, "scan_variable2", None)
    if variable2 is not None and not str(variable2).startswith("t_start_MW_mapping_mu"):
        raise ValueError("scan_variable2 may only be t_start_MW_mapping_mu (the mapping delay).")

    pi = float(self.t_MW_RF_pi_pulse)
    if not math.isfinite(pi) or pi <= 0.0:
        raise ValueError("Calibrate a positive t_MW_RF_pi_pulse first.")
    pulse = 0.5 * pi
    if self.core.seconds_to_mu(pulse) <= 0:
        raise ValueError("The pi/2 analysis pulse must span at least one machine unit.")

    metadata = ("parity_MW_RF_phase_turns", "parity_MW_RF_pulse_s",
                "parity_MW_RF_pi_pulse_s", "parity_t_start_MW_mapping_mu")
    # angle_780_HWP has no leading dummy row (Base seeds it empty for every run): its length is the
    # number of heralds so far, which tells a run's first point from the next scan point.
    n_before = len(self.get_dataset("angle_780_HWP", archive=False))
    if n_before == 0:
        # Reset stale master-side arrays from any earlier RID as well.
        for key in metadata:
            self.set_dataset(key, [], broadcast=True, persist=False, archive=True)
    else:
        for key in metadata:
            value = self.get_dataset(key, default=None, archive=False)
            if value is None or len(value) != n_before:
                raise ValueError("Per-herald phase metadata is absent or misaligned: " + key)

    # Private, run-local inputs to the kernel and its recorder; not experiment variables.
    self._parity_MW_RF_phase_turns = phase
    self._parity_MW_RF_pulse_s = pulse
    for key, value in (
        ("atomic_parity_basis", "photon_superposition_basis_MW_RF_phase_scan"),
        ("atomic_parity_phase_source", "dummy_variable_in_turns"),
        ("atomic_parity_phase_reference",
         "dds_MW_RF PHASE_MODE_ABSOLUTE, cleared at its set IO_UPDATE in record_parity_mapping_2; "
         "dds_microwaves PHASE_MODE_CONTINUOUS"),
        ("atomic_parity_code_version", "20261126_parity_11_2_v1"),
        ("atomic_parity_base_function", "atom_photon_parity_11_AllSPCM_experiment"),
    ):
        self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
    _atom_photon_parity_11_AllSPCM_2_kernel(self)

@kernel
def microwave_Rabi_2_FORT_off_experiment(self):
    """
    FORT-OFF microwave spectroscopy: microwave_Rabi_2_experiment with the FORT RF switched OFF while the microwave
    pulse plays, so the line is measured without any FORT light shift (scalar or vector). Same use as the parent:
    scan f_microwaves_dds around f_microwaves_00_dds / f_microwaves_01_dds with t_microwave_pulse set to the pi time
    of that line; resonance = retention dip (F=2 is blown away).

    Identical to microwave_Rabi_2_experiment in every respect - loading and recycling, first shot and the
    confirm-by-first-shot loop, recooling, the OP DMA "CW_optical_pumping" (PGC->OP coil switch at its LDAC,
    delay(t_OP_coil_relax_time), D1 pumping), the 10 us, the MW DDS frequency/amplitude, the t_FORT_drop branch,
    the chopped blow-away DMA, the second shot, end_measurement and every dataset - except EXACTLY three statements
    of the `if self.t_microwave_pulse > 0.0:` block:

      1. the pre-pulse FORT set writes amplitudes[1] (SCIENCE) instead of amplitudes[2] (holding). Same AD9910 SPI
         transaction (write64 + IO_UPDATE, ~1.256 us of timeline), same IO_UPDATE instant, so every later event keeps
         its timestamp; the DDS simply stays at the science amplitude first_shot left it at, so the FORT comes back
         at science after the pulse (recapture at the deepest available level, the K1 configuration below).
      2. dds_FORT.sw.off() 1 us before the MW switch opens (the parent's delay(2 * us) split into 1 + 1 us).
      3. dds_FORT.sw.on() 1 us after the MW switch closes (the parent's second delay(2 * us) split into 1 + 1 us).

    The MW-open edge therefore keeps EXACTLY the parent's time after the OP DMA, i.e. the same coil-to-probe time:
    OP-coil LDAC -> MW open = t_OP_coil_relax_time + t_pumping + t_depumping + 19.029 us (1.621029 ms at 1.5 ms /
    100 us / 2 us, both nodes). The field is still settling there (Node1: +22 mG between 1.5 and 2.5 ms after the
    switch, ~15 Hz of f01 per us; S:/re1/thermal/step2/REPORT_20261125_night.md), so this matters at the 10 Hz level.
    Event count per shot: the parent's + 2 (one sw.off, one sw.on, each on its own timestamp, each followed by
    delay(1 * us): no shared timestamps, no at_mu rewinds).

    Programmed timeline from the pre-pulse FORT set call E (AD9910 set = 3 SPI words at div 2 = 1.248 us, then the
    IO_UPDATE, cursor E + 1.256 us; plus the per-channel io_update_delay from the Urukul EEPROM, identical in parent
    and child):
        E               dds_FORT.set(science)              IO_UPDATE ~E + 1.248 us (no-op: already at science)
        E + 2.256 us    dds_FORT.sw.off()                  FORT RF off: RELEASE (from science)
        E + 3.256 us    ttl_microwave_switch.off()         MW on (parent: same instant)
        + t             ttl_microwave_switch.on()          MW off, t = t_microwave_pulse
        + 1 us          dds_FORT.sw.on()                   FORT RF on: RECAPTURE at science
        + 2 us          dds_FORT.set(science)              unchanged (no-op), then delay(2 us) as the parent
    Commanded FORT-off window = t_microwave_pulse + 2.000 us. With the stored pulses (archive of RID 42363,
    2026-11-30): Node1 MW00 4.2 us -> 6.2 us, MW01 14.9 us -> 16.9 us; Node2 MW00 7.3 us -> 9.3 us,
    MW01 5.4 us -> 7.4 us. (The parent holds the atom at HOLDING for t + 5.256 us instead.)

    Why 1 us margins: both FORT edges go through the same Urukul sw path (~150 ns, documentation/upgrade_notes/
    chopped_RO_ideas.md 8.2) and the FORT AOM (fall ~100 ns, comment at experiment_functions_obsolete.py:1263; the
    chopped blow-away already relies on 0.35-0.42 us FORT-off windows), so the light is gone well before the MW
    switch, whose own turn-on lags its TTL by ~0.42 us (Rabi-fit dead time, MSO audit 2026-11-11). Not yet measured
    optically for this sequence: check once on a scope (FORT monitor photodiode, trigger on the MW TTL).

    Survival cost (measured with the parent's t_FORT_drop release at science after OP, recapture at science,
    blow-away light off): Node1, relax 1.5 ms: 10 us -> 0.43 of the 0 us retention (RIDs 41981, 42019-42021);
    relax 100 ms: 10 us 0.40-0.47, 20 us 0.13-0.22, 100 us <= 0.01 (RID 41978). Node2 has release curves only
    right after the first shot (RID 41766: 10 us 0.77, 20 us 0.43) - measure the OP-context curve first (control E1
    of the plan). Losses are state-independent, so they lower the contrast but do not move the line centre.

    Use (GVS single node; nothing is written back):
        GeneralVariableScan_master_satellite_single_node, selected_node NodeX, experiment_function this name,
        scan_variable1_name 'f_microwaves_dds', run_health_check False, health_check_optimize_directly False,
        override_ExperimentVariables_NodeX = the acquisition overrides of that node (e.g. Node2 "{'AY_volts_OP':
        6.651, 't_OP_coil_relax_time': 0.0015, 'p_microwaves': -1.0, ...}") plus 't_microwave_pulse': the pi time
        of the line (t_microwave_00_pulse or t_microwave_01_pulse value) and 't_FORT_drop': 0.0.
    Controls with no new code: a far-detuned f_microwaves_dds (f_microwaves_00_dds +- 12 MHz, beyond every
    F=1 <-> F=2 line at ~3.2 G for either LO sign) in this function = OFF-window survival without transfer, and the
    same point in microwave_Rabi_2_experiment = the FORT-ON (holding) reference; t_microwave_pulse 0 = no MW block
    at all (then this function plays exactly the parent's events).

    self is the experiment instance to which ExperimentVariables are bound. Master-satellite single-node.
    """

    self.core.reset()

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()
    self.core.reset()

    self.dds_microwaves.set(frequency=self.f_microwaves_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()
    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)

                delay(1 * ms)
                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)

            delay(1 * ms)
            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        ### with cw pumping (the OP DMA holds the PGC->OP coil switch and delay(t_OP_coil_relax_time)):
        if self.t_pumping > 0.0:
            self.core_dma.playback_handle(CW_OP_handle)

        ##todo: this is hardcoded delay to acount for coil drift- set it smaller so that mapping is tuned correclty
        delay(10*us)

        ############################
        # microwave phase, FORT OFF
        ############################

        if self.t_microwave_pulse > 0.0:
            ### FORT_OFF 1/3: SCIENCE, not holding. Same SPI transaction and IO_UPDATE time as the parent's holding
            ### set, so the MW edge below keeps the parent's timestamp; the DDS stays where first_shot set it, and
            ### the trap comes back at science after the pulse.
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
            delay(1 * us)
            self.dds_FORT.sw.off()  ### FORT_OFF 2/3: release, 1 us before the MW opens (light gone in < ~0.3 us)
            delay(1 * us)

            self.ttl_microwave_switch.off()
            delay(self.t_microwave_pulse)
            self.ttl_microwave_switch.on()
            delay(1 * us)
            self.dds_FORT.sw.on()  ### FORT_OFF 3/3: recapture at science, 1 us after the MW closes
            delay(1 * us)

            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
            delay(2 * us)

        if self.t_FORT_drop > 0:
            self.dds_FORT.sw.off()
            delay(self.t_FORT_drop)
            self.dds_FORT.sw.on()

        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms)  ### hopefully to avoid underflow.

    delay(1 * ms)
    self.dds_microwaves.sw.off()
    self.dds_FORT.sw.off()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)


@kernel
def microwave_Rabi_2_FORT_off_lead1_experiment(self):
    """FORT-OFF microwave spectroscopy, FORT RF off 1 us before the MW opens, FORT restored at a fixed time
    MW-open + max(t_microwave_pulse + 1 us, t_FORT_drop). Body: _microwave_Rabi_2_FORT_off_window (lead_us = 1).
    Delay test of 2026-12-01: documentation/upgrade_notes/microwave_FORT_off_lead.md."""
    _microwave_Rabi_2_FORT_off_window(self, 1)


@kernel
def microwave_Rabi_2_FORT_off_lead3_experiment(self):
    """As microwave_Rabi_2_FORT_off_lead1_experiment with the FORT RF off 3 us before the MW opens (lead_us = 3)."""
    _microwave_Rabi_2_FORT_off_window(self, 3)


@kernel
def microwave_Rabi_2_FORT_off_lead5_experiment(self):
    """As microwave_Rabi_2_FORT_off_lead1_experiment with the FORT RF off 5 us before the MW opens (lead_us = 5)."""
    _microwave_Rabi_2_FORT_off_window(self, 5)


@kernel
def _microwave_Rabi_2_FORT_off_window(self, lead_us):
    """
    Body of microwave_Rabi_2_FORT_off_lead{1,3,5}_experiment. It is microwave_Rabi_2_FORT_off_experiment (deployed
    2026-11-30) with exactly three edits to the FORT-off window; everything else is identical: loading and recycling,
    first shot and the confirm loop, recooling, the OP DMA, the MW DDS, the chopped blow-away, the second shot,
    end_measurement and every dataset.

      1. FORT RF off lead_us before the MW switch opens. The MW-open instant is NOT moved: it stays the parent's,
         C + 13.256 us after the end C of the OP DMA (OP-coil LDAC -> MW open = t_OP_coil_relax_time + t_pumping +
         t_depumping + 19.029 us, the coil-referenced probe time of every earlier run). Only the switch-off moves:
             lead 1:  C+10 us dds_FORT.set (science, no-op) | +1 us sw.off (MW-1 us)  | +1 us  MW open
             lead 3:  C+10.256 us sw.off (MW-3 us) | +0.504 us dds_FORT.set, its IO_UPDATE 0.76 us later than the
                      parent's (RF already off; the DDS is already at science) | +1.24 us MW open
                      (all three delays are multiples of the 8 ns coarse RTIO period, so the set lands on the same
                      grid phase as the parent's and the MW edge keeps its timestamp exactly)
             lead 5:  C+8.256 us sw.off (MW-5 us), inside the 10 us gap after the OP DMA | +1.744 us dds_FORT.set |
                      +2 us MW open
      2. FORT RF on at a FIXED time after the MW opens: MW-open + window, window = max(t_microwave_pulse + 1 us,
         t_FORT_drop). Set t_FORT_drop (run-only override) to the longest pulse of the run + 1 us and every pulse
         length of the run gets the same restore instant, the same dark time (lead + window) and the same timing of
         everything after it (recapture, blow-away, second shot). t_FORT_drop = 0: 1 us after the pulse, as deployed.
      3. No separate t_FORT_drop release after the pulse: in these versions t_FORT_drop only sets the window above.

    Programmed only: the optical FORT extinction and the MW turn-on are NOT measured by this code. t_microwave_pulse
    = 0 plays the parent's events (no FORT switching). No new ExperimentVariable, dataset or DMA name; no timeline
    rewind; each switch event on its own timestamp.
    """

    self.core.reset()

    self.n_feedback_per_iteration = 2  ### number of times the feedback runs in each iteration. Updates in atom loading subroutines.
    ### Required only for averaging RF powers over iterations in analysis. Starts with 2 because RF is measured at least 2 times
    ### in each iteration.
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()
    self.core.reset()

    self.dds_microwaves.set(frequency=self.f_microwaves_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()
    delay(1 * ms)

    self.measurement = 0
    while self.measurement < self.n_measurements:

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)

                delay(1 * ms)
                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)

            delay(1 * ms)
            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        ### with cw pumping (the OP DMA holds the PGC->OP coil switch and delay(t_OP_coil_relax_time)):
        if self.t_pumping > 0.0:
            self.core_dma.playback_handle(CW_OP_handle)

        ##todo: this is hardcoded delay to acount for coil drift- set it smaller so that mapping is tuned correclty
        if self.t_microwave_pulse > 0.0 and lead_us == 5:
            delay(8.256 * us)
            self.dds_FORT.sw.off()  ### FORT_OFF lead 5: release 5 us before the MW opens (MW instant unchanged)
            delay(1.744 * us)
        else:
            delay(10*us)

        ############################
        # microwave phase, FORT OFF
        ############################

        if self.t_microwave_pulse > 0.0:
            ### FORT set at SCIENCE (no-op: first_shot left it there); the MW edge keeps the parent's timestamp
            if lead_us == 3:
                delay(0.256 * us)
                self.dds_FORT.sw.off()  ### FORT_OFF lead 3: release 3 us before the MW opens
                delay(0.504 * us)
                self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
                delay(1.24 * us)
            elif lead_us == 5:
                self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
                delay(2 * us)
            else:
                self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
                delay(1 * us)
                self.dds_FORT.sw.off()  ### FORT_OFF lead 1: release 1 us before the MW opens
                delay(1 * us)

            self.ttl_microwave_switch.off()
            delay(self.t_microwave_pulse)
            self.ttl_microwave_switch.on()
            delay(1 * us)
            ### FORT back at MW-open + max(t_microwave_pulse + 1 us, t_FORT_drop): one restore instant per run
            if self.t_FORT_drop > self.t_microwave_pulse + 1 * us:
                delay(self.t_FORT_drop - self.t_microwave_pulse - 1 * us)
            self.dds_FORT.sw.on()  ### recapture at science
            delay(1 * us)

            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
            delay(2 * us)

        if self.t_blowaway > 0.0:
            self.core_dma.playback_handle(ba_dma_handle)

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)
        delay(5 * ms)  ### hopefully to avoid underflow.

    delay(1 * ms)
    self.dds_microwaves.sw.off()
    self.dds_FORT.sw.off()

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)


@kernel
def holding_echo_DD_MWRFm11_experiment(self):
    """
    Node1 coherence extension (2026-12-03): MW+RF Hahn echo, XY4 and XY8 on the magic pair F=1,mF=-1 <-> F=2,mF=+1
    at the HOLDING FORT set point, with an interleaved final-pulse phase scan and matched survival and population
    controls in every scan point.

    Built from holding_Ramsey_echo_MWRFm11_experiment (Stage B, 11-25), which stays unchanged: the same loading and
    first shot, OP DMA "CW_optical_pumping" (coil switch + t_OP_coil_relax_time at the SCIENCE set point), holding
    entry and exit, MW01 preparation, state-selective blow-away (dark twin for the survival control), 0.1 ms and second
    shot, and the same per-row and per-point datasets. Every difference is marked ###.

    1- loads an atom; first shot at the science set point (amplitudes[1])
    2- OP DMA: PGC->OP coil switch (Zotino LDAC), delay(t_OP_coil_relax_time) at the SCIENCE set point, D1 pumping
       into F=1,mF=0
    3- holding entry: dds_FORT.set(amplitudes[2]) (abrupt step, as Stage B)
    4- MW01 pi pulse F=1,mF=0 -> F=2,mF=+1 (t_microwave_01_pulse)
    5- pi/2 (POW prep) - storage T with N refocusing pi pulses (POW per pulse) - analysis pi/2 (POW phi)
    6- holding exit: dds_FORT.set(amplitudes[1]); blow away F=2 (dark twin for the survival control); 0.1 ms; second
       shot; end_measurement. bright = population in F=1 (|1,-1>) among survivors, times survival.

    Scan variables (no new ExperimentVariables):
        T = t_delay_between_shots (s, global): STORAGE time, from the switch-off of the first pi/2 to the switch-on
            of the analysis pi/2, refocusing pulses included. Free evolution = T - N * t_pi (recorded per row).
        dummy_variable (global) = condition code c = 100 * init + seq, an integer:
            seq  N  refocusing pi phases (turns)         name
             0   0  -                                   Ramsey
             1   1  0.25                                Hahn (pi about Y, Stage B's echo)
             2   2  0, 0.25                             X-Y   (short-time axis test: the fringe moves by 2 x angle(X, Y))
             3   2  0, 0                                X-X   (its reference: identity up to pulse errors)
             4   4  0, 0.25, 0, 0.25                    XY4
             8   8  0, 0.25, 0, 0.25, 0.25, 0, 0.25, 0  XY8
            init 0: first pi/2 at POW 0    -> state along the Y axis of the drive frame (Stage B's preparation)
            init 1: first pi/2 at POW 0.25 -> state along the X axis
            (the sign along each axis and the two-photon phase sign are not calibrated: only phase differences count)

    Timing, in RTIO mu, anchored with at_mu from t1 = the first pulse's switch-off:
        pi pulse k (k = 0..N-1) switches on at t1 + (T_mu (2k+1)) // (2N) - t_pi_mu // 2 and lasts t_pi_mu, so its
            centre sits at T (2k+1)/(2N) (finite-width pulses centred on the ideal instants; Hahn: T/2)
        analysis pi/2 switches on at t1 + T_mu and lasts t_half_mu
        every phase write sits in a dark gap: the first-pulse write follows the MW01 switch-off directly (its
        IO_UPDATE ~1.24 us later, switches closed), every later write starts 2 us after the preceding switch-off
        (~1.26 us long). Asserted: every gap >= 10 us (10000 mu), i.e. T >= N (t_pi + 20 us) for N > 0,
        T >= 10 us for N = 0.
        T_mu, t_pi_mu and t_half_mu = int64(x / ref_period + 0.5) (rounded, as delay() rounds), played with delay_mu so
        the schedule and the pulses use the same numbers.
    Phase reference: dds_microwaves and dds_MW_RF in PHASE_MODE_CONTINUOUS. One frequency word
        (f_microwaves_m11_dds) from the first pi/2 to the analysis pi/2, so no accumulator is cleared inside the
        coherent window and every pulse of a shot sees the same running phase; axes are set only by the POW offset
        (turns): X = 0 (16384 x 0), Y = 0.25 (16384), analysis j/8 (8192 j). dds_MW_RF is never set here (only by
        Base initialize_hardware, once per scan point), so its phase runs free and is common to all pulses.

    Shot cycle (k = measurement % 12, measurement only advances in end_measurement):
        k              0  1  2   3  4  5   6  7  8   9 10 11
        shot           A  A  Cs  A  A  C2  A  A  C1  A  A  Cs
        phase j, even  0  4  -   2  6  -   1  5  -   3  7  -    (cycle = measurement // 12 even)
        phase j, odd   4  0  -   6  2  -   5  1  -   7  3  -    (odd cycles swap each opposite pair)
        A  = the point's sequence with the analysis pi/2 at j/8 turn (all 8 phases per cycle). The swap gives the
             phases j and j+4 the same mix of predecessor shots over two cycles, so a survival that depends on
             atom reuse (fresh load vs reused after a bright shot) cannot tilt the first-harmonic fringe.
        Cs = survival: no MW01, no MW+RF, dark blow-away twin
        C2 = |2,+1> retention: MW01, no MW+RF, real blow-away (bright = preparation error or F=2 -> F=1 over T)
        C1 = |1,-1> retention: MW01, then a pi (t_pi) in the first-pulse slot, no other MW+RF, real blow-away
        Every shot plays the identical timeline (every DDS set, phase write, anchor and delay); controls only leave
        switches closed, except C1, whose first pulse is t_pi long, so its schedule (anchored from its own switch-off)
        runs 0.5 t_pi later.

    Datasets (all seeded in Base.initialize_result_state; appended under end_measurement's in_health_check guard, so
    row i matches row i of AllSPCMs_RO1/RO2 after the seed):
        holding_shot_type_of_row   (int)   c for A shots; 1000 Cs, 1100 C1, 1200 C2
        holding_phase_turns_of_row (float) analysis POW in turns (A shots; 0.0 for controls)
        holding_dark_time_of_row   (float) programmed free evolution in s: T_mu - N t_pi_mu (A), T_mu (controls)
        holding_exposure_of_row    (float) holding-entry FORT set call -> holding-exit FORT set call, s
        holding_entry_mu_of_row    (int)   now_mu() at the holding-entry FORT set call
        per scan point, after the feedback: holding_set_point_V, holding_APD_V, holding_APD_dark_V, holding_amplitude

    Asserted: the condition code is one of the table's, the gaps above, t_MW_RF_pi_pulse > 0, t_microwave_01_pulse > 0,
    t_pumping > 0, t_blowaway >= t_BA_chop_period, enable_laser_feedback, set_point_FORT_APD_holding > 0,
    not blowaway_light_off, n_measurements % 12 == 0 (whole shot cycles).

    Master-satellite single-node only (Base seeds); not for the standalone stack.
    """

    ### NEW: the condition code (dummy_variable) and the refocusing table
    c = int32(self.dummy_variable + 0.5)
    init = c // 100
    seq = c % 100
    assert self.dummy_variable > -0.001 and abs(self.dummy_variable - float(c)) < 0.001, \
        "dummy_variable must be an integer condition code 100 * init + seq"
    assert init == 0 or init == 1, "init (dummy_variable // 100) must be 0 or 1"
    assert seq == 0 or seq == 1 or seq == 2 or seq == 3 or seq == 4 or seq == 8, "seq must be 0, 1, 2, 3, 4 or 8"
    n_pi = seq
    if seq == 3:
        n_pi = 2
    prep_turns = 0.25 * float(init)
    xy8_turns = [0.0, 0.25, 0.0, 0.25, 0.25, 0.0, 0.25, 0.0]  ### XY8; XY4 and X-Y are its first 4 and 2 entries
    analysis_j = [0, 4, 2, 6, 1, 5, 3, 7]  ### bit-reversed order of the 8 analysis phases j/8 turn

    ### NEW: pulse lengths and the storage schedule, computed once, in mu
    t_pi_mu = int64(self.t_MW_RF_pi_pulse / self.core.ref_period + 0.5)  ### rounded like delay()
    t_half_mu = int64(0.5 * self.t_MW_RF_pi_pulse / self.core.ref_period + 0.5)  ### rounded like delay()
    T_mu = int64(self.t_delay_between_shots / self.core.ref_period + 0.5)  ### rounded, all in int64
    gap_mu = int64(10 * us / self.core.ref_period + 0.5)  ### 10000 mu (seconds_to_mu would floor to 9999)
    if n_pi > 0:
        assert T_mu >= int64(n_pi) * (t_pi_mu + 2 * gap_mu), "T too short: need T >= N (t_pi + 20 us)"
    else:
        assert T_mu >= gap_mu, "T too short: need T >= 10 us"
    free_A_s = self.core.mu_to_seconds(T_mu - int64(n_pi) * t_pi_mu)
    free_C_s = self.core.mu_to_seconds(T_mu)

    assert self.t_MW_RF_pi_pulse > 0.0, "t_MW_RF_pi_pulse must be > 0 (pi/2 = 0.5 * t_MW_RF_pi_pulse)"
    assert self.t_microwave_01_pulse > 0.0, "t_microwave_01_pulse must be > 0 (MW01 state preparation)"
    assert self.t_pumping > 0.0, "t_pumping must be > 0 (else no optical pumping and no OP coil switch)"
    assert self.t_blowaway >= self.t_BA_chop_period, "t_blowaway must be >= t_BA_chop_period"
    assert self.enable_laser_feedback, "enable_laser_feedback must be True (else the holding amplitude is 0)"
    assert self.set_point_FORT_APD_holding > 0.0, "set_point_FORT_APD_holding must be > 0"
    assert not self.blowaway_light_off, "blowaway_light_off must be False (state-selective blow-away needed)"
    assert self.n_measurements % 12 == 0, "n_measurements must be a multiple of 12 (whole shot cycles)"

    self.core.reset()
    delay(1 * ms)

    ### this scan point's holding set point, written before the feedback (as Stage B: the stabilizer copied the stored
    ### set points at prepare, so an overridden set_point_FORT_APD_holding would not reach the loop otherwise)
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    ### holding-level FORT APD readings, once per scan point, right after the feedback (as Stage B)
    if self.enable_laser_feedback:
        APD_buf = np.array([0.0] * 8)
        holding_APD_V = 0.0
        holding_APD_dark_V = 0.0
        APD_avgs = 200

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        self.dds_FORT.sw.on()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_V += APD_buf[6]
        holding_APD_V /= APD_avgs

        self.dds_FORT.sw.off()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_dark_V += APD_buf[6]
        holding_APD_dark_V /= APD_avgs

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()
        delay(0.1 * ms)

        self.append_to_dataset('holding_set_point_V', self.stabilizer_FORT.set_points[2])
        self.append_to_dataset('holding_APD_V', holding_APD_V)
        self.append_to_dataset('holding_APD_dark_V', holding_APD_dark_V)
        self.append_to_dataset('holding_amplitude', self.stabilizer_FORT.amplitudes[2])
        self.core.break_realtime()
        delay(1 * ms)

    record_chopped_blow_away(self)
    record_chopped_blow_away_dark(self)
    record_CW_optical_pumping(self)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    ba_dark_dma_handle = self.core_dma.get_handle("chopped_blow_away_dark")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    ### both qubit DDSes in PHASE_MODE_CONTINUOUS; the phase-carrying sets below also pass it explicitly
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF.set_phase_mode(PHASE_MODE_CONTINUOUS)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.
    self.dds_MW_RF.sw.off()  ### turn off RF

    delay(1 * ms)

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        ### NEW: shot cycle of 12 (see the docstring table)
        k = self.measurement % 12
        shot = 0  ### 0 A (analysis shot), 1 Cs survival, 2 C2 |2,+1> retention, 3 C1 |1,-1> retention
        if k == 2 or k == 11:
            shot = 1
        elif k == 5:
            shot = 2
        elif k == 8:
            shot = 3
        phase_turns = 0.0
        if shot == 0:
            i_j = k - (k + 1) // 3
            if (self.measurement // 12) % 2 == 1:
                i_j = i_j + 1 - 2 * (i_j % 2)  ### odd cycles swap each opposite pair: 0<->4, 2<->6, 1<->5, 3<->7
            phase_turns = float(analysis_j[i_j]) * 0.125
        mw01_on = shot != 1
        first_on = shot == 0 or shot == 3
        rest_on = shot == 0  ### refocusing pi pulses and the analysis pi/2
        first_mu = t_half_mu
        if shot == 3:
            first_mu = t_pi_mu
        if shot == 0:
            shot_type = c
            dark_time_s = free_A_s
        elif shot == 1:
            shot_type = 1000  ### Cs
            dark_time_s = free_C_s
        elif shot == 3:
            shot_type = 1100  ### C1
            dark_time_s = free_C_s
        else:
            shot_type = 1200  ### C2
            dark_time_s = free_C_s

        self.ttl_exc0_switch.on()  # turns off the excitation

        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom (as Stage B).
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs.
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################ optical pumping phase - pumps atoms into F=1,m_F=0 (coil wait inside the DMA)
        if self.t_pumping > 0.0:
            delay(10 * us)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        t_hold_entry = now_mu()
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(2 * us)

        if mw01_on:
            self.ttl_microwave_switch.off()
        delay(self.t_microwave_01_pulse)
        if mw01_on:
            self.ttl_microwave_switch.on()

        ############################ NEW: pi/2 - storage T with N refocusing pi pulses - analysis pi/2
        ####### first pulse (pi/2 at POW prep_turns; C1: a pi)
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=prep_turns, phase_mode=PHASE_MODE_CONTINUOUS)
        delay(2 * us)

        if first_on:
            with parallel:
                self.ttl_microwave_switch.off()  ### turn on MW
                self.dds_MW_RF.sw.on()  ### turn on RF
        delay_mu(first_mu)
        if first_on:
            with parallel:
                self.ttl_microwave_switch.on()  ### turn off MW
                self.dds_MW_RF.sw.off()  ### turn off RF

        t1 = now_mu()  ### the storage clock: every later pulse is anchored from this switch-off

        ####### refocusing pi pulses, centred at T (2i+1)/(2N); each phase write in the dark gap before its pulse
        for i in range(n_pi):
            pi_turns = xy8_turns[i]
            if seq == 1:
                pi_turns = 0.25
            elif seq == 3:
                pi_turns = 0.0
            delay(2 * us)
            self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                    phase=pi_turns, phase_mode=PHASE_MODE_CONTINUOUS)
            at_mu(t1 + (T_mu * int64(2 * i + 1)) // int64(2 * n_pi) - t_pi_mu // 2)
            if rest_on:
                with parallel:
                    self.ttl_microwave_switch.off()  ### turn on MW
                    self.dds_MW_RF.sw.on()  ### turn on RF
            delay_mu(t_pi_mu)
            if rest_on:
                with parallel:
                    self.ttl_microwave_switch.on()  ### turn off MW
                    self.dds_MW_RF.sw.off()  ### turn off RF

        ####### analysis pi/2 at POW phase_turns, switched on at t1 + T
        delay(2 * us)
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=phase_turns, phase_mode=PHASE_MODE_CONTINUOUS)
        at_mu(t1 + T_mu)

        if rest_on:
            with parallel:
                self.ttl_microwave_switch.off()  ### turn on MW
                self.dds_MW_RF.sw.on()  ### turn on RF
        delay_mu(t_half_mu)
        if rest_on:
            with parallel:
                self.ttl_microwave_switch.on()  ### turn off MW
                self.dds_MW_RF.sw.off()  ### turn off RF

        t_hold_exit = now_mu()
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        ############################ blow-away phase - push out atoms in F=2 only (Cs: dark twin)
        if self.t_blowaway > 0.0:
            if shot == 1:
                self.core_dma.playback_handle(ba_dark_dma_handle)
            else:
                self.core_dma.playback_handle(ba_dma_handle)

        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)

        if not self.in_health_check:
            self.append_to_dataset('holding_shot_type_of_row', shot_type)
            self.append_to_dataset('holding_phase_turns_of_row', phase_turns)
            self.append_to_dataset('holding_dark_time_of_row', dark_time_s)
            self.append_to_dataset('holding_exposure_of_row', self.core.mu_to_seconds(t_hold_exit - t_hold_entry))
            self.append_to_dataset('holding_entry_mu_of_row', t_hold_entry)
            self.core.break_realtime()
        delay(1 * ms)

    self.core.break_realtime()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.dds_microwaves.sw.off()


###############################################################################
# FORT trap frequency by parametric amplitude modulation from the FORT DDS RAM (2026-12-04)
###############################################################################

### artiq.coredevice.ad9910.RAM_MODE_CONT_RAMPUP ("continuous recirculate"); RAM_DEST_ASF is imported at the top
TF_RAM_MODE_CONT_RAMPUP = 4
### constant amplitude words at each end of the RAM table; the unmodulated control plays words 0..3
TF_N_CONST_WORDS = 4
### at most 264 words per write_ram: the CPU writes ~0.71 us per word against 0.536 us of timeline (emulated slack >= 31 us at 0.8 us per word)
TF_N_MOD_WORDS_MAX = 256
TF_MIN_WORDS_PER_PERIOD = 24
### row i of a scan point is an unmodulated control iff i % TF_CONTROL_PERIOD == TF_CONTROL_SLOT
TF_CONTROL_PERIOD = 5
TF_CONTROL_SLOT = 2
### time at the modulation level before the window (single tone)
TF_DWELL_S = 1e-3
### timeline from the end of the entry set() to the exit IO_UPDATE that is not in the delay (exit SPI writes)
TF_EXIT_LEAD_MU = 1960
TF_CODE_VERSION = "20261204_trap_frequency_RAM_AM_v1"

TF_POINT_DATASETS_HOST = (
    "tf_level_of_point", "tf_f_mod_target_Hz_of_point", "tf_f_mod_Hz_of_point", "tf_ram_periods_of_point",
    "tf_ram_mod_words_of_point", "tf_ram_step_of_point", "tf_ram_words_of_point", "tf_m_RF_of_point",
    "tf_t_mod_requested_s_of_point", "tf_t_window_s_of_point", "tf_n_periods_of_point",
)
TF_POINT_DATASETS_KERNEL = (
    "tf_ram_amplitude_of_point", "tf_amplitude_loading_of_point", "tf_amplitude_science_of_point",
    "tf_amplitude_holding_of_point", "tf_APD_V_of_point", "tf_APD_plus_V_of_point", "tf_APD_minus_V_of_point",
    "tf_APD_dark_V_of_point", "tf_n_stale_rows_of_point", "tf_first_stale_row_of_point",
)


def tf_ram_plan(f_target, t_dds):
    """RAM synthesis for a target modulation frequency: P periods in Nm words played at a step of M t_DDS, so
    f = P / (Nm M t_DDS). Returns (P, Nm, M, f_actual) with the smallest frequency error, ties broken by more words
    per period; Nm <= TF_N_MOD_WORDS_MAX and Nm / P >= TF_MIN_WORDS_PER_PERIOD."""
    best = None
    for P in range(1, 5):
        for Nm in range(TF_MIN_WORDS_PER_PERIOD * P, TF_N_MOD_WORDS_MAX + 1):
            M = int(round(P / (f_target * Nm * t_dds)))
            if M < 1 or M > 65535:
                continue
            f = P / (Nm * M * t_dds)
            key = (round(abs(f / f_target - 1.0), 7), -Nm / P)
            if best is None or key < best[0]:
                best = (key, P, Nm, M, f)
    if best is None:
        raise ValueError("No RAM plan for f_mod = %g Hz" % f_target)
    return best[1], best[2], best[3], best[4]


def tf_ram_table(P, Nm):
    """Relative modulation of every RAM word: 0 for the TF_N_CONST_WORDS constant words at each end, sin(2 pi P
    (j + 1/2) / Nm) for the Nm modulated words. The layout is symmetric, so the regions keep their addresses whichever
    end of the profile range write_ram fills first; the half-word offset keeps the first and last modulated words near
    the mean."""
    mod = [math.sin(2.0 * math.pi * P * (j + 0.5) / Nm) for j in range(Nm)]
    return [0.0] * TF_N_CONST_WORDS + mod + [0.0] * TF_N_CONST_WORDS


def trap_frequency_RAM_AM_science_experiment(self):
    """FORT trap-frequency spectroscopy at the SCIENCE set point (amplitudes[1]) by parametric amplitude
    modulation from the FORT DDS RAM. Host entry point; see _trap_frequency_RAM_AM_host. Do not add @kernel."""
    _trap_frequency_RAM_AM_host(self, 1)


def trap_frequency_RAM_AM_holding_experiment(self):
    """FORT trap-frequency spectroscopy at the HOLDING set point (amplitudes[2], the Hahn storage level) by
    parametric amplitude modulation from the FORT DDS RAM. Host entry point; see _trap_frequency_RAM_AM_host.
    Do not add @kernel."""
    _trap_frequency_RAM_AM_host(self, 2)


def _trap_frequency_RAM_AM_host(self, level):
    """Host part of trap_frequency_RAM_AM_{science,holding}_experiment (no new ExperimentVariables):
        f_Rigol_modulation (Hz, per node; scan variable 1): target modulation frequency f_mod
        dummy_variable (global): RF amplitude modulation fraction m (peak), 0 < m <= 0.3. The FORT DDS amplitude is
            a0 (1 + m sin(2 pi f t)); m is NOT the optical modulation depth (the AOM chain is non-linear): every point
            records the static APD at a0 and a0 (1 +- m) to map it
        t_FORT_modulation (s, per node): requested window; the played window is a whole number of periods
        t_FORT_drop (s, per node, optional): release after the window (energy filter), as atom_loading_2
    Per scan point: feedback (set points written first), APD at a0 / a0 (1 + m) / a0 (1 - m) / dark, RAM load with the
    FORT RF switched off (no atom is held: the loader starts fresh), then n_measurements rows. Row i is an unmodulated
    control iff i % TF_CONTROL_PERIOD == TF_CONTROL_SLOT: the same RAM entry, window and exit playing the constant
    words. Per row: load (confirm loop), first shot (science), cooling beams off, [holding: abrupt step to
    amplitudes[2]], TF_DWELL_S, RAM window, exit straight to the science single tone (amplitudes[1]), [t_FORT_drop],
    t_delay_between_shots, second shot, end_measurement.
    RAM entry: set_profile_ram (profile 7, continuous recirculate) + set_cfr1(RAM on, ASF destination) + set(f_FORT,
    ram_destination=RAM_DEST_ASF) (FTW / POW registers): one IO_UPDATE applies all three and starts the playback.
    RAM exit: set_cfr1(RAM off) + set(f_FORT, amplitudes[1]): one IO_UPDATE. Nothing else is written to the FORT's
    Urukul between the two (a board-mate IO_UPDATE would restart the playback). The RAM amplitude a0 is baked in after
    the point's feedback; rows after a loader feedback re-run are counted as stale (tf_n_stale_rows_of_point)."""
    f_target = float(self.f_Rigol_modulation)
    m = float(self.dummy_variable)
    t_mod = float(self.t_FORT_modulation)
    if not (math.isfinite(f_target) and 5e3 <= f_target <= 1e6):
        raise ValueError("f_Rigol_modulation is the modulation frequency in Hz: 5 kHz to 1 MHz.")
    if not (math.isfinite(m) and 0.0 < m <= 0.3):
        raise ValueError("dummy_variable is the RF amplitude modulation fraction m: 0 < m <= 0.3.")
    if not (math.isfinite(t_mod) and 50e-6 <= t_mod <= 0.1):
        raise ValueError("t_FORT_modulation is the modulation window in s: 50 us to 100 ms.")
    if not self.enable_laser_feedback:
        raise ValueError("enable_laser_feedback must be True (else the science and holding amplitudes are 0).")
    if level == 2 and not self.set_point_FORT_APD_holding > 0.0:
        raise ValueError("set_point_FORT_APD_holding must be > 0.")
    if self.n_measurements % TF_CONTROL_PERIOD != 0:
        raise ValueError("n_measurements must be a multiple of %d (one control per %d rows)."
                         % (TF_CONTROL_PERIOD, TF_CONTROL_PERIOD))
    if not str(getattr(self, "scan_variable1", None) or "f_Rigol_modulation").startswith("f_Rigol_modulation"):
        raise ValueError("Scan f_Rigol_modulation (the modulation frequency) as scan variable 1.")

    t_dds = 4.0 / float(self.dds_FORT.sysclk)
    P, Nm, M, f_act = tf_ram_plan(f_target, t_dds)
    table = tf_ram_table(P, Nm)
    n_periods = max(1, int(round(t_mod * f_act)))
    t_window = n_periods / f_act
    window_mu = int(round(t_window * 1e9)) - TF_EXIT_LEAD_MU
    if window_mu <= 0:
        raise ValueError("Modulation window shorter than the RAM exit.")

    if not getattr(self, "_tf_initialized", False):
        for key in TF_POINT_DATASETS_HOST + TF_POINT_DATASETS_KERNEL:
            self.set_dataset(key, [], broadcast=False, persist=False, archive=True)
        for key, value in (
            ("tf_code_version", TF_CODE_VERSION),
            ("tf_control_rule", "row i of a scan point is an unmodulated control iff i %% %d == %d"
             % (TF_CONTROL_PERIOD, TF_CONTROL_SLOT)),
            ("tf_waveform", "RAM words a0 (1 + m s_k): s_k = 0 for %d constant words at each end, sin(2 pi P (j + 1/2)"
             " / Nm) for the Nm modulated words; continuous recirculate at step M; f = P / (Nm M t_DDS); the"
             " control plays words 0..%d" % (TF_N_CONST_WORDS, TF_N_CONST_WORDS - 1)),
            ("tf_t_DDS_s", t_dds),
            ("tf_exit_lead_mu", TF_EXIT_LEAD_MU),
            ("tf_dwell_s", TF_DWELL_S),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        self._tf_initialized = True

    # Private, run-local inputs to the kernel; not experiment variables.
    self._tf_level = int(level)
    self._tf_m = m
    self._tf_table = table
    self._tf_n_words = len(table)
    self._tf_step = int(M)
    self._tf_mod_start = TF_N_CONST_WORDS
    self._tf_mod_end = TF_N_CONST_WORDS + Nm - 1
    self._tf_ctrl_end = TF_N_CONST_WORDS - 1
    self._tf_window_mu = np.int64(window_mu)
    self._tf_dwell = TF_DWELL_S
    self._tf_ctrl_period = TF_CONTROL_PERIOD
    self._tf_ctrl_slot = TF_CONTROL_SLOT

    _trap_frequency_RAM_AM_kernel(self)

    # Per-point records, after the kernel returned (an underflow retry appends nothing twice).
    for key, value in (
        ("tf_level_of_point", int(level)), ("tf_f_mod_target_Hz_of_point", f_target), ("tf_f_mod_Hz_of_point", f_act),
        ("tf_ram_periods_of_point", int(P)), ("tf_ram_mod_words_of_point", int(Nm)), ("tf_ram_step_of_point", int(M)),
        ("tf_ram_words_of_point", len(table)), ("tf_m_RF_of_point", m), ("tf_t_mod_requested_s_of_point", t_mod),
        ("tf_t_window_s_of_point", t_window), ("tf_n_periods_of_point", n_periods),
    ):
        self.append_to_dataset(key, value)


@kernel
def _trap_frequency_RAM_AM_kernel(self):
    """Kernel of trap_frequency_RAM_AM_{science,holding}_experiment; inputs from _trap_frequency_RAM_AM_host."""
    self.core.reset()
    delay(1 * ms)
    self.require_D1_lock_to_advance = False  # override experiment variable

    ### this scan point's set points, written before the feedback (the stabilizer copied the stored ones at prepare,
    ### so an overridden set point would not reach the loop otherwise)
    self.stabilizer_FORT.set_points[1] = self.set_point_FORT_APD_science
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    delay(0.1 * ms)  ### necessary to avoid underflow
    ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
    delay(0.1 * ms)
    run_feedback_and_record_FORT_MM_power(self)
    delay(1 * ms)

    level = self._tf_level
    m = self._tf_m
    a0 = self.stabilizer_FORT.amplitudes[level]
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]
    if a0 <= 0.0:
        raise ValueError("The stabilized FORT amplitude at the modulation level is not positive.")
    if a0 * (1.0 + m) > self.stabilizer_FORT.max_ampl:
        raise ValueError("The RAM peak amplitude a0 (1 + m) exceeds the FORT max_ampl.")

    ### static FORT APD at a0, a0 (1 + m), a0 (1 - m) and dark (RF off, MOT AOMs on), 200 samples each: the local
    ### RF -> optical response that maps m to the optical modulation depth
    APD_buf = np.array([0.0] * 8)
    apd = [0.0, 0.0, 0.0, 0.0]
    for j in range(4):
        if j < 3:
            amp = a0
            if j == 1:
                amp = a0 * (1.0 + m)
            if j == 2:
                amp = a0 * (1.0 - m)
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=amp)
            self.dds_FORT.sw.on()
        else:
            self.dds_FORT.sw.off()
        delay(1 * ms)
        acc = 0.0
        for i in range(200):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            acc += APD_buf[6]
        apd[j] = acc / 200
    self.core.break_realtime()
    delay(1 * ms)

    ### RAM load with the FORT RF switched off: profile 7 holds the RAM range from this IO_UPDATE until the single
    ### tone below (read as a single tone it is ~0 amplitude). No atom is held at this point.
    n = self._tf_n_words
    ram_amp = [0.0] * n
    for i in range(n):
        ram_amp[i] = a0 * (1.0 + m * self._tf_table[i])
    ram_words = [0] * n
    self.dds_FORT.amplitude_to_ram(ram_amp, ram_words)
    self.core.break_realtime()
    delay(1 * ms)
    self.dds_FORT.sw.off()
    self.dds_FORT.set_cfr1(ram_enable=0)
    self.dds_FORT.set_profile_ram(start=0, end=n - 1, step=self._tf_step, profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
    self.dds_FORT.cpld.io_update.pulse_mu(8)
    self.dds_FORT.write_ram(ram_words)
    self.core.break_realtime()  ### write_ram leaves <= 67 us of slack
    delay(1 * ms)
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)  ### single tone (loading)
    self.dds_FORT.sw.on()
    self.AllSPCMs_RO2 = 0  ### the trap was dark: the loader must not recycle
    delay(1 * ms)

    n_stale = 0
    first_stale = -1
    self.measurement = 0  # advances in end_measurement
    try:
        while self.measurement < self.n_measurements:
            delay(10 * ms)

            if self.advance_if_atom_in_first_shot:
                ### as atom_loading_2_experiment: keep a measurement only once the first shot saw an atom
                atom_confirmed = False
                confirm_tries = 0
                while (not atom_confirmed
                       and confirm_tries < self.max_loading_rounds):
                    confirm_tries += 1

                    load_until_atom_smooth_FORT_recycle(self)

                    delay(1 * ms)
                    first_shot(self)

                    if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                            > self.single_atom_threshold):
                        atom_confirmed = True
                    else:
                        self.AllSPCMs_RO2 = 0
                        self.core.break_realtime()

                self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
                self.core.break_realtime()

            else:
                load_until_atom_smooth_FORT_recycle(self)

                delay(1 * ms)
                first_shot(self)

            ### first_shot doesn't turn off the fiber AOMs
            self.dds_AOM_A1.sw.off()
            self.dds_AOM_A2.sw.off()
            self.dds_AOM_A3.sw.off()
            self.dds_AOM_A4.sw.off()
            delay(0.1 * ms)
            if not self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()

            is_control = (self.measurement % self._tf_ctrl_period) == self._tf_ctrl_slot
            if self.stabilizer_FORT.amplitudes[level] != a0:
                n_stale += 1
                if first_stale < 0:
                    first_stale = self.measurement

            if level == 2:
                ### holding entry: abrupt step, as holding_echo_DD_MWRFm11_experiment
                self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            delay(self._tf_dwell)

            ### RAM entry: profile 7 = the modulated (or, for a control, the constant) word range, CFR1 RAM on with
            ### the ASF destination, FTW / POW registers = f_FORT / 0; the set's IO_UPDATE applies all three and the
            ### playback starts there
            if is_control:
                self.dds_FORT.set_profile_ram(start=0, end=self._tf_ctrl_end, step=self._tf_step, profile=7,
                                              mode=TF_RAM_MODE_CONT_RAMPUP)
            else:
                self.dds_FORT.set_profile_ram(start=self._tf_mod_start, end=self._tf_mod_end, step=self._tf_step,
                                              profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
            self.dds_FORT.set_cfr1(ram_enable=1, ram_destination=RAM_DEST_ASF)
            self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)
            delay_mu(self._tf_window_mu)
            ### RAM exit straight to the science single tone: CFR1 RAM off (buffered), then the profile 7 single tone;
            ### one IO_UPDATE applies both (for holding this is also the abrupt holding exit)
            self.dds_FORT.set_cfr1(ram_enable=0)
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

            if self.t_FORT_drop > 0:
                self.dds_FORT.sw.off()
                delay(self.t_FORT_drop)
                self.dds_FORT.sw.on()

            delay(self.t_delay_between_shots)
            second_shot(self)

            end_measurement(self)
    finally:
        ### leave the FORT DDS in single-tone mode, also when the loop raised
        self.core.break_realtime()
        delay(1 * ms)
        self.dds_FORT.set_cfr1(ram_enable=0)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('tf_ram_amplitude_of_point', a0)
    self.append_to_dataset('tf_amplitude_loading_of_point', a_fb0)
    self.append_to_dataset('tf_amplitude_science_of_point', a_fb1)
    self.append_to_dataset('tf_amplitude_holding_of_point', a_fb2)
    self.append_to_dataset('tf_APD_V_of_point', apd[0])
    self.append_to_dataset('tf_APD_plus_V_of_point', apd[1])
    self.append_to_dataset('tf_APD_minus_V_of_point', apd[2])
    self.append_to_dataset('tf_APD_dark_V_of_point', apd[3])
    self.append_to_dataset('tf_n_stale_rows_of_point', n_stale)
    self.append_to_dataset('tf_first_stale_row_of_point', first_stale)


###############################################################################
# FORT trap frequency, v2 (2026-12-04): v1 plus a per-point no-atom check of the RAM exit restoration and timing
###############################################################################

### Reuses every TF_ constant and tf_ram_plan / tf_ram_table of v1 (above); new names only.
TF2_CODE_VERSION = "20261204_trap_frequency_RAM_AM_v2"
### strobe: TF2_N_STROBE Sampler reads inside one modulated RAM window, at TF2_N_BINS phase bins of the RAM table period,
### the first TF2_STROBE_LEAD_MU after the entry; the read spacing Ts is a whole number of table periods chosen so
### that every gap, the bin wrap included, is >= TF2_STROBE_MIN_SPACING_MU (sampler.sample blocks on its SPI read,
### as in the 0.1 ms APD loops)
TF2_N_STROBE = 128
TF2_N_BINS = 16
TF2_STROBE_LEAD_MU = 50000
TF2_STROBE_MIN_SPACING_MU = 100000
TF2_STROBE_TAIL_MU = 50000
### APD samples at the science single tone before the check's RAM entry and after its exit
TF2_N_APD_CHECK = 100
TF2_POINT_DATASETS_HOST = (
    "tf2_strobe_period_mu_of_point", "tf2_strobe_spacing_mu_of_point", "tf2_check_window_mu_of_point",
)
TF2_POINT_DATASETS_KERNEL = (
    "tf2_APD_before_exit_V_of_point", "tf2_APD_after_exit_V_of_point", "tf2_APD_in_window_V_of_point",
    "tf2_APD_bins_V_of_point",
)


def trap_frequency_RAM_AM_science_2_experiment(self):
    """trap_frequency_RAM_AM_science_experiment plus the per-point no-atom RAM exit / strobe check
    (_trap_frequency_RAM_AM_2_host). Host entry point. Do not add @kernel."""
    _trap_frequency_RAM_AM_2_host(self, 1)


def trap_frequency_RAM_AM_holding_2_experiment(self):
    """trap_frequency_RAM_AM_holding_experiment plus the per-point no-atom RAM exit / strobe check
    (_trap_frequency_RAM_AM_2_host). Host entry point. Do not add @kernel."""
    _trap_frequency_RAM_AM_2_host(self, 2)


def _trap_frequency_RAM_AM_2_host(self, level):
    """Host part of trap_frequency_RAM_AM_{science,holding}_2_experiment: v1 (_trap_frequency_RAM_AM_host, unchanged
    above) plus, per scan point, a no-atom check of the RAM path right after the RAM load (see the v2 kernel). Per point
    it also records tf2_strobe_period_mu (one RAM table period = P modulation periods: bin b of tf2_APD_bins_V is the
    modulation phase P b / 16), tf2_strobe_spacing_mu and tf2_check_window_mu.
    v1 description (no new ExperimentVariables):
        f_Rigol_modulation (Hz, per node; scan variable 1): target modulation frequency f_mod
        dummy_variable (global): RF amplitude modulation fraction m (peak), 0 < m <= 0.3. The FORT DDS amplitude is
            a0 (1 + m sin(2 pi f t)); m is NOT the optical modulation depth (the AOM chain is non-linear): every point
            records the static APD at a0 and a0 (1 +- m) to map it
        t_FORT_modulation (s, per node): requested window; the played window is a whole number of periods
        t_FORT_drop (s, per node, optional): release after the window (energy filter), as atom_loading_2
    Per scan point: feedback (set points written first), APD at a0 / a0 (1 + m) / a0 (1 - m) / dark, RAM load with the
    FORT RF switched off (no atom is held: the loader starts fresh), then n_measurements rows. Row i is an unmodulated
    control iff i % TF_CONTROL_PERIOD == TF_CONTROL_SLOT: the same RAM entry, window and exit playing the constant
    words. Per row: load (confirm loop), first shot (science), cooling beams off, [holding: abrupt step to
    amplitudes[2]], TF_DWELL_S, RAM window, exit straight to the science single tone (amplitudes[1]), [t_FORT_drop],
    t_delay_between_shots, second shot, end_measurement.
    RAM entry: set_profile_ram (profile 7, continuous recirculate) + set_cfr1(RAM on, ASF destination) + set(f_FORT,
    ram_destination=RAM_DEST_ASF) (FTW / POW registers): one IO_UPDATE applies all three and starts the playback.
    RAM exit: set_cfr1(RAM off) + set(f_FORT, amplitudes[1]): one IO_UPDATE. Nothing else is written to the FORT's
    Urukul between the two (a board-mate IO_UPDATE would restart the playback). The RAM amplitude a0 is baked in after
    the point's feedback; rows after a loader feedback re-run are counted as stale (tf_n_stale_rows_of_point)."""
    f_target = float(self.f_Rigol_modulation)
    m = float(self.dummy_variable)
    t_mod = float(self.t_FORT_modulation)
    if not (math.isfinite(f_target) and 5e3 <= f_target <= 1e6):
        raise ValueError("f_Rigol_modulation is the modulation frequency in Hz: 5 kHz to 1 MHz.")
    if not (math.isfinite(m) and 0.0 < m <= 0.3):
        raise ValueError("dummy_variable is the RF amplitude modulation fraction m: 0 < m <= 0.3.")
    if not (math.isfinite(t_mod) and 50e-6 <= t_mod <= 0.1):
        raise ValueError("t_FORT_modulation is the modulation window in s: 50 us to 100 ms.")
    if not self.enable_laser_feedback:
        raise ValueError("enable_laser_feedback must be True (else the science and holding amplitudes are 0).")
    if level == 2 and not self.set_point_FORT_APD_holding > 0.0:
        raise ValueError("set_point_FORT_APD_holding must be > 0.")
    if self.n_measurements % TF_CONTROL_PERIOD != 0:
        raise ValueError("n_measurements must be a multiple of %d (one control per %d rows)."
                         % (TF_CONTROL_PERIOD, TF_CONTROL_PERIOD))
    if not str(getattr(self, "scan_variable1", None) or "f_Rigol_modulation").startswith("f_Rigol_modulation"):
        raise ValueError("Scan f_Rigol_modulation (the modulation frequency) as scan variable 1.")

    t_dds = 4.0 / float(self.dds_FORT.sysclk)
    P, Nm, M, f_act = tf_ram_plan(f_target, t_dds)
    table = tf_ram_table(P, Nm)
    n_periods = max(1, int(round(t_mod * f_act)))
    t_window = n_periods / f_act
    window_mu = int(round(t_window * 1e9)) - TF_EXIT_LEAD_MU
    if window_mu <= 0:
        raise ValueError("Modulation window shorter than the RAM exit.")

    ### v2: the check's strobe in RTIO mu (1 ns): T = one RAM table period (P modulation periods), the reads a whole number
    ### of periods apart, the window a whole number of periods (its exit lands TF_EXIT_LEAD_MU after the delay, as a row's)
    T_mu = int(round(Nm * M * t_dds * 1e9))
    ### every gap between successive reads >= TF2_STROBE_MIN_SPACING_MU, including the bin wrap 15 -> 0 (Ts - 15 T / 16)
    Ts_mu = -(-(TF2_STROBE_MIN_SPACING_MU + ((TF2_N_BINS - 1) * T_mu) // TF2_N_BINS) // T_mu) * T_mu
    offsets = [TF2_STROBE_LEAD_MU + j * Ts_mu + ((j % TF2_N_BINS) * T_mu) // TF2_N_BINS for j in range(TF2_N_STROBE)]
    W_mu = TF2_STROBE_LEAD_MU + TF2_N_STROBE * Ts_mu + TF2_STROBE_TAIL_MU + TF_EXIT_LEAD_MU
    W_mu = -(-W_mu // T_mu) * T_mu

    if not getattr(self, "_tf2_initialized", False):
        for key in TF_POINT_DATASETS_HOST + TF_POINT_DATASETS_KERNEL + TF2_POINT_DATASETS_HOST + TF2_POINT_DATASETS_KERNEL:
            self.set_dataset(key, [], broadcast=False, persist=False, archive=True)
        for key, value in (
            ("tf_code_version", TF2_CODE_VERSION),
            ("tf2_check_rule", "per scan point, no atom held, after the RAM load: APD at the science single tone "
             "(%d samples), [holding: step to amplitudes[2]], dwell, RAM entry on the modulated words as a row, %d Sampler "
             "reads at %d phase bins of the RAM table period (bin b = modulation phase P b / %d), exit to amplitudes[1] "
             "as a row, 1 ms, APD at the science single tone again (%d samples); nothing but Sampler events inside the "
             "window" % (TF2_N_APD_CHECK, TF2_N_STROBE, TF2_N_BINS, TF2_N_BINS, TF2_N_APD_CHECK)),
            ("tf_control_rule", "row i of a scan point is an unmodulated control iff i %% %d == %d"
             % (TF_CONTROL_PERIOD, TF_CONTROL_SLOT)),
            ("tf_waveform", "RAM words a0 (1 + m s_k): s_k = 0 for %d constant words at each end, sin(2 pi P (j + 1/2)"
             " / Nm) for the Nm modulated words; continuous recirculate at step M; f = P / (Nm M t_DDS); the"
             " control plays words 0..%d" % (TF_N_CONST_WORDS, TF_N_CONST_WORDS - 1)),
            ("tf_t_DDS_s", t_dds),
            ("tf_exit_lead_mu", TF_EXIT_LEAD_MU),
            ("tf_dwell_s", TF_DWELL_S),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        self._tf2_initialized = True

    # Private, run-local inputs to the kernel; not experiment variables.
    self._tf_level = int(level)
    self._tf_m = m
    self._tf_table = table
    self._tf_n_words = len(table)
    self._tf_step = int(M)
    self._tf_mod_start = TF_N_CONST_WORDS
    self._tf_mod_end = TF_N_CONST_WORDS + Nm - 1
    self._tf_ctrl_end = TF_N_CONST_WORDS - 1
    self._tf_window_mu = np.int64(window_mu)
    self._tf_dwell = TF_DWELL_S
    self._tf_ctrl_period = TF_CONTROL_PERIOD
    self._tf_ctrl_slot = TF_CONTROL_SLOT
    self._tf2_n_strobe = TF2_N_STROBE
    self._tf2_strobe_off_mu = np.array(offsets, dtype=np.int64)
    self._tf2_exit_at_mu = np.int64(W_mu - TF_EXIT_LEAD_MU)

    _trap_frequency_RAM_AM_2_kernel(self)

    # Per-point records, after the kernel returned (an underflow retry appends nothing twice).
    for key, value in (
        ("tf_level_of_point", int(level)), ("tf_f_mod_target_Hz_of_point", f_target), ("tf_f_mod_Hz_of_point", f_act),
        ("tf_ram_periods_of_point", int(P)), ("tf_ram_mod_words_of_point", int(Nm)), ("tf_ram_step_of_point", int(M)),
        ("tf_ram_words_of_point", len(table)), ("tf_m_RF_of_point", m), ("tf_t_mod_requested_s_of_point", t_mod),
        ("tf_t_window_s_of_point", t_window), ("tf_n_periods_of_point", n_periods),
        ("tf2_strobe_period_mu_of_point", T_mu), ("tf2_strobe_spacing_mu_of_point", Ts_mu),
        ("tf2_check_window_mu_of_point", W_mu),
    ):
        self.append_to_dataset(key, value)


@kernel
def _trap_frequency_RAM_AM_2_kernel(self):
    """Kernel of trap_frequency_RAM_AM_{science,holding}_2_experiment; inputs from _trap_frequency_RAM_AM_2_host.
    The v1 kernel line for line, plus the no-atom RAM check block after the RAM load (### v2) and its four appends."""
    self.core.reset()
    delay(1 * ms)
    self.require_D1_lock_to_advance = False  # override experiment variable

    ### this scan point's set points, written before the feedback (the stabilizer copied the stored ones at prepare,
    ### so an overridden set point would not reach the loop otherwise)
    self.stabilizer_FORT.set_points[1] = self.set_point_FORT_APD_science
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    delay(0.1 * ms)  ### necessary to avoid underflow
    ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
    delay(0.1 * ms)
    run_feedback_and_record_FORT_MM_power(self)
    delay(1 * ms)

    level = self._tf_level
    m = self._tf_m
    a0 = self.stabilizer_FORT.amplitudes[level]
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]
    if a0 <= 0.0:
        raise ValueError("The stabilized FORT amplitude at the modulation level is not positive.")
    if a0 * (1.0 + m) > self.stabilizer_FORT.max_ampl:
        raise ValueError("The RAM peak amplitude a0 (1 + m) exceeds the FORT max_ampl.")

    ### static FORT APD at a0, a0 (1 + m), a0 (1 - m) and dark (RF off, MOT AOMs on), 200 samples each: the local
    ### RF -> optical response that maps m to the optical modulation depth
    APD_buf = np.array([0.0] * 8)
    apd = [0.0, 0.0, 0.0, 0.0]
    for j in range(4):
        if j < 3:
            amp = a0
            if j == 1:
                amp = a0 * (1.0 + m)
            if j == 2:
                amp = a0 * (1.0 - m)
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=amp)
            self.dds_FORT.sw.on()
        else:
            self.dds_FORT.sw.off()
        delay(1 * ms)
        acc = 0.0
        for i in range(200):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            acc += APD_buf[6]
        apd[j] = acc / 200
    self.core.break_realtime()
    delay(1 * ms)

    ### RAM load with the FORT RF switched off: profile 7 holds the RAM range from this IO_UPDATE until the single
    ### tone below (read as a single tone it is ~0 amplitude). No atom is held at this point.
    n = self._tf_n_words
    ram_amp = [0.0] * n
    for i in range(n):
        ram_amp[i] = a0 * (1.0 + m * self._tf_table[i])
    ram_words = [0] * n
    self.dds_FORT.amplitude_to_ram(ram_amp, ram_words)
    self.core.break_realtime()
    delay(1 * ms)
    self.dds_FORT.sw.off()
    self.dds_FORT.set_cfr1(ram_enable=0)
    self.dds_FORT.set_profile_ram(start=0, end=n - 1, step=self._tf_step, profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
    self.dds_FORT.cpld.io_update.pulse_mu(8)
    self.dds_FORT.write_ram(ram_words)
    self.core.break_realtime()  ### write_ram leaves <= 67 us of slack
    delay(1 * ms)
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)  ### single tone (loading)
    self.dds_FORT.sw.on()
    ### v2: no-atom check of the RAM path, once per point (no atom is held: the trap was dark during the RAM load).
    ### APD at the science single tone; [holding: the row's abrupt step]; the row's dwell and RAM entry on the modulated
    ### words; inside the window only Sampler reads (stroboscopic, 16 phase bins of the RAM table period); the row's exit
    ### to the science single tone; APD at the science single tone again. The finally block leaves the FORT DDS in single
    ### tone at loading with RAM off, as before this block, also when the check raised.
    bins = [0.0] * 16
    v_before = 0.0
    v_after = 0.0
    v_window = 0.0
    try:
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        self.dds_FORT.sw.on()
        delay(1 * ms)
        for i in range(TF2_N_APD_CHECK):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            v_before += APD_buf[6]
        v_before /= TF2_N_APD_CHECK

        if level == 2:
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(self._tf_dwell)
        self.dds_FORT.set_profile_ram(start=self._tf_mod_start, end=self._tf_mod_end, step=self._tf_step,
                                      profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
        self.dds_FORT.set_cfr1(ram_enable=1, ram_destination=RAM_DEST_ASF)
        self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)
        t_entry = now_mu()
        for j in range(self._tf2_n_strobe):
            at_mu(t_entry + self._tf2_strobe_off_mu[j])
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            bins[j % 16] += APD_buf[6]
            v_window += APD_buf[6]
        at_mu(t_entry + self._tf2_exit_at_mu)
        self.dds_FORT.set_cfr1(ram_enable=0)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

        delay(1 * ms)
        for i in range(TF2_N_APD_CHECK):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            v_after += APD_buf[6]
        v_after /= TF2_N_APD_CHECK
        v_window /= self._tf2_n_strobe
        for b in range(16):
            bins[b] /= self._tf2_n_strobe // 16
    finally:
        self.core.break_realtime()
        delay(1 * ms)
        self.dds_FORT.set_cfr1(ram_enable=0)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)  ### single tone (loading)
    delay(1 * ms)
    self.AllSPCMs_RO2 = 0  ### the trap was dark: the loader must not recycle
    delay(1 * ms)

    n_stale = 0
    first_stale = -1
    self.measurement = 0  # advances in end_measurement
    try:
        while self.measurement < self.n_measurements:
            delay(10 * ms)

            if self.advance_if_atom_in_first_shot:
                ### as atom_loading_2_experiment: keep a measurement only once the first shot saw an atom
                atom_confirmed = False
                confirm_tries = 0
                while (not atom_confirmed
                       and confirm_tries < self.max_loading_rounds):
                    confirm_tries += 1

                    load_until_atom_smooth_FORT_recycle(self)

                    delay(1 * ms)
                    first_shot(self)

                    if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                            > self.single_atom_threshold):
                        atom_confirmed = True
                    else:
                        self.AllSPCMs_RO2 = 0
                        self.core.break_realtime()

                self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
                self.core.break_realtime()

            else:
                load_until_atom_smooth_FORT_recycle(self)

                delay(1 * ms)
                first_shot(self)

            ### first_shot doesn't turn off the fiber AOMs
            self.dds_AOM_A1.sw.off()
            self.dds_AOM_A2.sw.off()
            self.dds_AOM_A3.sw.off()
            self.dds_AOM_A4.sw.off()
            delay(0.1 * ms)
            if not self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()

            is_control = (self.measurement % self._tf_ctrl_period) == self._tf_ctrl_slot
            if self.stabilizer_FORT.amplitudes[level] != a0:
                n_stale += 1
                if first_stale < 0:
                    first_stale = self.measurement

            if level == 2:
                ### holding entry: abrupt step, as holding_echo_DD_MWRFm11_experiment
                self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            delay(self._tf_dwell)

            ### RAM entry: profile 7 = the modulated (or, for a control, the constant) word range, CFR1 RAM on with
            ### the ASF destination, FTW / POW registers = f_FORT / 0; the set's IO_UPDATE applies all three and the
            ### playback starts there
            if is_control:
                self.dds_FORT.set_profile_ram(start=0, end=self._tf_ctrl_end, step=self._tf_step, profile=7,
                                              mode=TF_RAM_MODE_CONT_RAMPUP)
            else:
                self.dds_FORT.set_profile_ram(start=self._tf_mod_start, end=self._tf_mod_end, step=self._tf_step,
                                              profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
            self.dds_FORT.set_cfr1(ram_enable=1, ram_destination=RAM_DEST_ASF)
            self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)
            delay_mu(self._tf_window_mu)
            ### RAM exit straight to the science single tone: CFR1 RAM off (buffered), then the profile 7 single tone;
            ### one IO_UPDATE applies both (for holding this is also the abrupt holding exit)
            self.dds_FORT.set_cfr1(ram_enable=0)
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

            if self.t_FORT_drop > 0:
                self.dds_FORT.sw.off()
                delay(self.t_FORT_drop)
                self.dds_FORT.sw.on()

            delay(self.t_delay_between_shots)
            second_shot(self)

            end_measurement(self)
    finally:
        ### leave the FORT DDS in single-tone mode, also when the loop raised
        self.core.break_realtime()
        delay(1 * ms)
        self.dds_FORT.set_cfr1(ram_enable=0)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('tf_ram_amplitude_of_point', a0)
    self.append_to_dataset('tf_amplitude_loading_of_point', a_fb0)
    self.append_to_dataset('tf_amplitude_science_of_point', a_fb1)
    self.append_to_dataset('tf_amplitude_holding_of_point', a_fb2)
    self.append_to_dataset('tf_APD_V_of_point', apd[0])
    self.append_to_dataset('tf_APD_plus_V_of_point', apd[1])
    self.append_to_dataset('tf_APD_minus_V_of_point', apd[2])
    self.append_to_dataset('tf_APD_dark_V_of_point', apd[3])
    self.append_to_dataset('tf_n_stale_rows_of_point', n_stale)
    self.append_to_dataset('tf_first_stale_row_of_point', first_stale)
    self.append_to_dataset('tf2_APD_before_exit_V_of_point', v_before)
    self.append_to_dataset('tf2_APD_after_exit_V_of_point', v_after)
    self.append_to_dataset('tf2_APD_in_window_V_of_point', v_window)
    self.append_to_dataset('tf2_APD_bins_V_of_point', bins)


###############################################################################
# Baseline temperature by release-recapture (2026-12-04; Documents/reports/20261204_baseline_temperature/PROTOCOL.md)
###############################################################################

### row i of a scan point is a zero-release control iff i % BT_CONTROL_PERIOD == BT_CONTROL_SLOT (as TF_CONTROL_*)
BT_CONTROL_PERIOD = 5
BT_CONTROL_SLOT = 2
### release time bounds (s): 0 (no release) or BT_MIN_RELEASE_S..BT_MAX_RELEASE_S (holding_release_recapture asserts 200 us)
BT_MIN_RELEASE_S = 1e-06
BT_MAX_RELEASE_S = 200e-06
### wait diagnostic bound (s)
BT_MAX_WAIT_S = 5e-03
### holding: post-recapture hold at the holding depth, t_delay_between_shots (s)
BT_MIN_POST_S = 10e-06
BT_MAX_POST_S = 5e-03
BT_CODE_VERSION = "20261204_bt_release_recapture_v1"
BT_ROW_DATASETS = ("bt_control_of_row", "bt_gate_of_row", "bt_release_mu_of_row", "bt_release_start_mu_of_row",
                   "bt_loads_of_row", "bt_level_amplitude_of_row")
BT_ATTEMPT_DATASETS = ("bt_rejected_RO1", "bt_rejected_mu")
BT_POINT_DATASETS_KERNEL = ("bt_amplitude_loading_of_point", "bt_amplitude_science_of_point", "bt_amplitude_holding_of_point",
                            "bt_APD_level_V_of_point", "bt_APD_dark_V_of_point")
BT_POINT_DATASETS_HOST = ("bt_t_release_s_of_point", "bt_release_mu_of_point", "bt_level_of_point", "bt_wait_mu_of_point")
### operating levels and plates may not be overridden in these runs (an overridden FORT set point never reaches the
### stabilizer, aom_feedback.py:398; and the campaign keeps B, PGC, polarization and the levels fixed)
BT_FORBIDDEN_OVERRIDE_PREFIXES = ("set_point_FORT_", "p_FORT_", "f_FORT", "best_852", "target_852", "move_852",
                                  "set_point_PD", "p_AOM_A", "p_cooling_DP_", "f_cooling_DP_", "AZ_bottom_volts_PGC",
                                  "AX_volts_PGC", "AY_volts_PGC", "t_PGC_after_loading", "do_PGC_after_loading")


def science_release_recapture_parity_11_experiment(self):
    """Release-recapture at the SCIENCE point of atom_photon_parity_11_AllSPCM_experiment: the release starts where the
    first excitation attempt's FORT blank would (see _science_release_recapture_parity_11_kernel). Scan t_FORT_drop
    (s) as scan variable 1; rows i % 5 == 2 are zero-release controls. Host entry point. Do not add @kernel."""
    _bt_release_recapture_host(self, 1, False)


def holding_release_recapture_MWRFm11_2_experiment(self):
    """Release-recapture at the HOLDING point of holding_echo_DD_MWRFm11_experiment: the Hahn A-shot preparation through
    the first MW+RF pi/2, release at its switch-off t1 (the start of storage), recapture at the holding depth, a hold of
    t_delay_between_shots at holding, exit to science and the second shot without blow-away (see
    _holding_release_recapture_MWRFm11_2_kernel). Scan t_FORT_drop (s) as scan variable 1; rows i % 5 == 2 are
    zero-release controls. Host entry point. Do not add @kernel."""
    _bt_release_recapture_host(self, 2, False)


def holding_release_recapture_wait_MWRFm11_2_experiment(self):
    """WAIT DIAGNOSTIC (separate from the primary sequence): as holding_release_recapture_MWRFm11_2_experiment with an
    extra wait of dummy_variable seconds at the holding depth between t1 and the release. Scan t_FORT_drop or
    dummy_variable as scan variable 1. Host entry point. Do not add @kernel."""
    _bt_release_recapture_host(self, 2, True)


def _bt_release_recapture_host(self, level, wait_diag):
    """Host part (no new ExperimentVariables): validation, the run's bt_* datasets at its first point, the private
    run-local kernel inputs, the kernel, then the per-point host records."""
    t = float(self.t_FORT_drop)
    wait_s = float(self.dummy_variable) if wait_diag else 0.0
    if not (math.isfinite(t) and (t == 0.0 or BT_MIN_RELEASE_S <= t <= BT_MAX_RELEASE_S)):
        raise ValueError("t_FORT_drop is the release time in s: 0, or 1 us to 200 us.")
    if not (math.isfinite(wait_s) and 0.0 <= wait_s <= BT_MAX_WAIT_S):
        raise ValueError("the diagnostic wait (dummy_variable, s) must be 0 to 5 ms.")
    allowed = ("t_FORT_drop", "dummy_variable") if wait_diag else ("t_FORT_drop",)
    if not str(getattr(self, "scan_variable1", None) or "t_FORT_drop").startswith(allowed):
        raise ValueError("Scan " + " or ".join(allowed) + " as scan variable 1.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("No second scan variable in the baseline-temperature runs.")
    if self.n_measurements % BT_CONTROL_PERIOD != 0:
        raise ValueError("n_measurements must be a multiple of %d (one zero-release control per %d rows)."
                         % (BT_CONTROL_PERIOD, BT_CONTROL_PERIOD))
    if not self.enable_laser_feedback:
        raise ValueError("enable_laser_feedback must be True (else the science and holding amplitudes are 0).")
    if not self.advance_if_atom_in_first_shot:
        raise ValueError("advance_if_atom_in_first_shot must be True, as in the reference preparation runs.")
    if not self.t_pumping > 0.0:
        raise ValueError("t_pumping must be > 0 (the preparation includes the OP DMA).")
    bad = sorted(k for k in (getattr(self, "authoritative_overrides", None) or {})
                 if k.startswith(BT_FORBIDDEN_OVERRIDE_PREFIXES))
    if bad:
        raise ValueError("Operating levels, PGC and plates stay at their stored values; remove the overrides " + str(bad))
    if level == 2 and not BT_MIN_POST_S <= self.t_delay_between_shots <= BT_MAX_POST_S:
        raise ValueError("t_delay_between_shots (the post-recapture hold at holding, s) must be 10 us to 5 ms.")

    if not getattr(self, "_bt_initialized", False):
        for key in BT_ROW_DATASETS + BT_ATTEMPT_DATASETS + BT_POINT_DATASETS_KERNEL + BT_POINT_DATASETS_HOST:
            self.set_dataset(key, [], broadcast=False, persist=False, archive=True)
        for key, value in (
            ("bt_code_version", BT_CODE_VERSION),
            ("bt_control_rule", "row i of a scan point is a zero-release control iff i %% %d == %d: identical timeline, "
             "FORT RF switch left on" % (BT_CONTROL_PERIOD, BT_CONTROL_SLOT)),
            ("bt_release_point", "science: parity_11's first FORT blank (first excitation attempt dma start + 5 us)"
             if level == 1 else "holding: t1 = switch-off of the first MW+RF pi/2 of the Hahn A shot, the start of "
             "storage (+ the diagnostic wait)"),
            ("bt_readout_path", "science: parity_11's no-herald path (recapture at science, second shot)" if level == 1
             else "holding: recapture at holding, t_delay_between_shots at holding, exit to science, 2 us + 0.1 ms, "
             "second shot (no blow-away)"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        self._bt_initialized = True

    # Private, run-local inputs to the kernel; not experiment variables.
    self._bt_release_mu = np.int64(int(round(t / self.core.ref_period)))
    self._bt_wait_mu = np.int64(int(round(wait_s / self.core.ref_period)))
    self._bt_ctrl_period = BT_CONTROL_PERIOD
    self._bt_ctrl_slot = BT_CONTROL_SLOT

    if level == 1:
        _science_release_recapture_parity_11_kernel(self)
    else:
        _holding_release_recapture_MWRFm11_2_kernel(self)

    # Per-point records, after the kernel returned (an underflow retry appends nothing twice).
    for key, value in (("bt_t_release_s_of_point", t), ("bt_release_mu_of_point", int(self._bt_release_mu)),
                       ("bt_level_of_point", int(level)), ("bt_wait_mu_of_point", int(self._bt_wait_mu))):
        self.append_to_dataset(key, value)


@kernel
def _science_release_recapture_parity_11_kernel(self):
    """Kernel of science_release_recapture_parity_11_experiment (host entry point above).

    atom_photon_parity_11_AllSPCM_experiment with exactly these changes (### BT):
    - no 780 waveplate moves (no photon is collected; the 780 path does not touch the atom);
    - per point, after the feedback: the FORT amplitudes and the FORT APD at the science amplitude and dark (the holding
      kernels' 200-sample block, at amplitudes[1]); only the optical-pumping DMA is recorded;
    - the measurement-loop text from its first statement through the OP DMA playback is parity_11's, verbatim, plus two
      record-only appends in the rejected-first-shot branch;
    - the excitation-attempt loop is replaced by ONE release slot at the instant of the first attempt's FORT blank: the
      f11 DDS write and delay(5 us) of the attempt, then the 5 us that record_excitation_and_photon_collection spends
      between opening the exc0 AOM and its FORT RF switch-off (t1); the exc0 AOM is NOT opened and nothing else of the
      trace (GRIN2 pulse, SPCM gates and timestamps) is played. Release rows switch the FORT RF off for t_release and on
      again (the DDS keeps amplitudes[1]: release from and recapture at the SCIENCE depth); zero-release control rows
      (row % BT_CONTROL_PERIOD == BT_CONTROL_SLOT) wait the same t_release with the FORT on;
    - every row then takes parity_11's no-herald path verbatim (delay(20 us), excitation_cycle += 1, delay(5 us), A5/A6
      restore, 1 ms, second shot, recooling if set, 1 ms, AOMs off), end_measurement WITHOUT `measurement -= 1` (a row
      is one measurement), then the per-row records;
    - measurement advances every row, so load_MOT_and_FORT_until_atom_recycle may recycle from row 1 on (parity_11: only
      after the point's first herald).
    """

    self.core.reset()
    delay(1 * ms)

    ### BT: parity_11 moves the 780 waveplates here (move_to_target_deg x 2, delay(10 ms)); not done
    self.core.reset()

    self.n_feedback_per_iteration = 2  ### BT (record only, as the holding kernels)
    self.n_atom_loaded_per_iteration = 0  ### BT (record only)

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    ### BT: the point's FORT amplitudes after the feedback, and the FORT APD at the science amplitude and with the FORT RF
    ### off (200 samples each, 1 ms settling; the holding kernels' block at amplitudes[1]). No atom is held here. Placed
    ### after the last core.reset() so no reset can discard its events. Leaves the FORT on at the loading amplitude.
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]
    APD_buf = np.array([0.0] * 8)
    level_APD_V = 0.0
    level_APD_dark_V = 0.0
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
    self.dds_FORT.sw.on()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_V += APD_buf[6]
    level_APD_V /= 200
    self.dds_FORT.sw.off()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_dark_V += APD_buf[6]
    level_APD_dark_V /= 200
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
    self.dds_FORT.sw.on()
    delay(0.1 * ms)
    self.core.break_realtime()
    delay(1 * ms)

    #### recording DMA  ### BT: only the optical-pumping trace is played (no excitation, mapping or blow-away trace)
    record_CW_optical_pumping(self)

    #### getting DMA handles
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    delay(10 * ms)

    self.measurement = 0  # advances in end_measurement

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        ### BT (CPU only, no RTIO event): the row type, the loader count before this row, and the row records' defaults
        is_control = (self.measurement % self._bt_ctrl_period) == self._bt_ctrl_slot
        loads_before = self.n_atom_loaded_per_iteration
        gate = 0
        t_release = int64(0)
        release_mu = int64(0)

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        # load_until_atom_smooth_FORT_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.append_to_dataset('bt_rejected_RO1', self.AllSPCMs_RO1)  ### BT (record only)
                    self.append_to_dataset('bt_rejected_mu', now_mu())  ### BT (record only)
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        excitation_cycle = 0  ### just for initialization.

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            ### with cw pumping:
            ### TODO: Make sure this works fine in this experiment. I have not run this experiment with CW OP yet.
            ### Akbar 2026-03-26
            if self.t_pumping > 0.0:
                # delay(10 * us)
                # CW_optical_pumping_node2(self)
                self.core_dma.playback_handle(CW_OP_handle)

            ### BT: parity_11's excitation attempts (for excitation_attempt in range(self.n_excitation_attempts): ...) are
            ### replaced by ONE release slot. The first attempt's f11 DDS write and delay(5 us) are kept; parity_11 then
            ### starts the excitation DMA (dma_start_mu), whose FORT RF switch-off (t1) comes 5 us later
            ### (record_excitation_and_photon_collection: exc0 AOM on, delay(5 * us), FORT off). The release starts at t1.
            self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
            delay(5 * us)
            delay(5 * us)  ### BT: the excitation trace's exc0-on -> t1 interval; the exc0 AOM is NOT opened
            t_release = now_mu()  ### BT: = parity_11's t1 (first FORT blank) of the first attempt
            gate = 1
            ### BT: release (FORT RF switch only; the DDS keeps amplitudes[1]) or, for a control row, the same wait with
            ### the FORT on. One event per edge, nothing inside the interval; t_release 0 plays no event.
            if self._bt_release_mu > 0:
                if not is_control:
                    self.dds_FORT.sw.off()
                delay_mu(self._bt_release_mu)
                if not is_control:
                    self.dds_FORT.sw.on()
            if not is_control:
                release_mu = self._bt_release_mu

            delay(20 * us)
            excitation_cycle += 1


        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()


        end_measurement(self)  ### BT: no `self.measurement -= 1` before it (parity_11 counts heralds; here a row is one)

        ### BT (record only): per-row records under end_measurement's guard, so row i matches row i of AllSPCMs_RO1/RO2
        ### (after their seed rows)
        if not self.in_health_check:
            self.append_to_dataset('bt_control_of_row', 1 if is_control else 0)
            self.append_to_dataset('bt_gate_of_row', gate)
            self.append_to_dataset('bt_release_mu_of_row', release_mu)
            self.append_to_dataset('bt_release_start_mu_of_row', t_release)
            self.append_to_dataset('bt_loads_of_row', self.n_atom_loaded_per_iteration - loads_before)
            self.append_to_dataset('bt_level_amplitude_of_row', self.stabilizer_FORT.amplitudes[1])
            self.core.break_realtime()

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        delay(1 * ms)

    self.core.break_realtime()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('bt_amplitude_loading_of_point', a_fb0)
    self.append_to_dataset('bt_amplitude_science_of_point', a_fb1)
    self.append_to_dataset('bt_amplitude_holding_of_point', a_fb2)
    self.append_to_dataset('bt_APD_level_V_of_point', level_APD_V)
    self.append_to_dataset('bt_APD_dark_V_of_point', level_APD_dark_V)
    delay(5 * ms)


@kernel
def _holding_release_recapture_MWRFm11_2_kernel(self):
    """Kernel of holding_release_recapture_MWRFm11_2_experiment (host entry point above).

    holding_release_recapture_MWRFm11_experiment (11-25), whose loop text through R (the m11 DDS write + 2 us) is the
    Hahn A-shot preparation of holding_echo_DD_MWRFm11_experiment (load + first shot, OP DMA with t_OP_coil_relax_time at
    SCIENCE, the abrupt holding step dds_FORT.set(amplitudes[2]), the MW01 pi, the m11 DDS write + 2 us), with exactly
    these changes (### BT):
    - at R the first MW+RF pi/2 is PLAYED as in the Hahn A shot (MW switch and RF on, delay_mu(t_half_mu), off; t_half_mu
      rounded as holding_echo_DD rounds it), so the release starts at its switch-off t1, the start of storage;
    - release at t1: FORT RF switch off for the host-rounded t_FORT_drop (self._bt_release_mu) and on again (the DDS keeps
      amplitudes[2]: recapture at the HOLDING depth); zero-release control rows (row % BT_CONTROL_PERIOD ==
      BT_CONTROL_SLOT) wait the same time with the FORT on;
    - after recapture: t_delay_between_shots at holding (no MW), the exit dds_FORT.set(amplitudes[1]), 2 us, 0.1 ms and the
      second shot; NO blow-away (the dark chop train is an energy filter; without it the count is 'bound at science after
      the exit'), so the dark blow-away DMA is not recorded and the t_blowaway assert is dropped;
    - delay_mu(self._bt_wait_mu) just before the release: 0 in the primary function, > 0 only in the separate wait
      diagnostic holding_release_recapture_wait_MWRFm11_2_experiment;
    - the stale AllSPCMs_RO2 of the previous point is cleared before the loop (the FORT went off between points; as the
      trap-frequency kernels), so row 0 loads directly instead of first 'reusing' an empty trap;
    - record-only statements: the point's FORT amplitudes after the feedback, rejected first shots, per-row bt_* records;
      holding_shot_type_of_row / holding_phase_turns_of_row are not appended.
    Everything else, the parent's other asserts included, is the parent's text.
    """

    ### NEW: guards. The matched timeline needs nonzero slots (a zero pulse time would shorten it silently), the
    ### holding amplitude only exists after feedback, and the shortest dark interval must hold a phase write.
    assert self.t_delay_between_shots >= 10 * us, "t_delay_between_shots must be >= 10 us"
    assert self.t_MW_RF_pi_pulse > 0.0, "t_MW_RF_pi_pulse must be > 0 (it sets the pi/2 slots)"
    assert self.t_microwave_01_pulse > 0.0, "t_microwave_01_pulse must be > 0 (it sets the MW01 slot)"
    assert self.t_pumping > 0.0, "t_pumping must be > 0 (else no optical pumping and no OP coil switch)"
    assert self.enable_laser_feedback, "enable_laser_feedback must be True (else the holding amplitude is 0)"
    assert self.set_point_FORT_APD_holding > 0.0, "set_point_FORT_APD_holding must be > 0"
    assert self.t_FORT_drop >= 0.0 and self.t_FORT_drop <= 200 * us, "t_FORT_drop must be 0-200 us (in s)"  ### RELEASE

    self.core.reset()
    delay(1 * ms)

    ### NEW: this scan point's holding set point. The FORT FeedbackChannel copied the STORED set points when the
    ### stabilizer was built at prepare (aom_feedback.py), so a scanned or overridden set_point_FORT_APD_holding
    ### never reaches the loop otherwise. Written before the feedback, so the feedback below and the loader's
    ### feedback re-runs servo amplitudes[2] to it. Index 2 (holding) only. Nothing is persisted: the stabilizer is
    ### rebuilt from the stored value every run. Precedent: AtomLoadingOptimizer_load_until_atom_master_satellite.py.
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    ### overwritten below but initialized here so they are always initialized
    # self.SPCM0_RO1 = 0
    # self.SPCM0_RO2 = 0
    # self.SPCM1_RO1 = 0
    # self.SPCM1_RO2 = 0
    # SPCM0_SinglePhoton = 0
    # SPCM1_SinglePhoton = 0

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    max_clicks = 2  ### maximum number of clicks that will be time tagged in each gate window.
    ### Have to change SPCM0_SinglePhoton_tStamps in BaseExperiment accordingly.

    if self.enable_laser_feedback:
        delay(0.1 * ms)  ### necessary to avoid underflow
        ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        delay(1 * ms)

    ### NEW: holding-level FORT APD readings, once per scan point, right after the feedback set amplitudes[2]:
    ### (a) FORT at the holding amplitude, (b) FORT RF switch off (APD dark reading). 200 averages each, the loop of
    ### record_FORT_APD_power (k10cr1_functions.py), 1 ms settling before each. A ratio of holding readings is an
    ### optical-power ratio only after subtracting the dark reading. Both readings see the state the feedback left
    ### (MOT beams on: laser_stabilizer leaves the MOT AOMs on), so their difference is the FORT-only signal.
    ### Then the FORT goes back to that state: on, at the loading amplitude (laser_stabilizer.run + record_power).
    if self.enable_laser_feedback:
        APD_buf = np.array([0.0] * 8)
        holding_APD_V = 0.0
        holding_APD_dark_V = 0.0
        APD_avgs = 200

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        self.dds_FORT.sw.on()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_V += APD_buf[6]
        holding_APD_V /= APD_avgs

        self.dds_FORT.sw.off()
        delay(1 * ms)
        for i in range(APD_avgs):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            holding_APD_dark_V += APD_buf[6]
        holding_APD_dark_V /= APD_avgs

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()
        delay(0.1 * ms)

        self.append_to_dataset('holding_set_point_V', self.stabilizer_FORT.set_points[2])
        self.append_to_dataset('holding_APD_V', holding_APD_V)
        self.append_to_dataset('holding_APD_dark_V', holding_APD_dark_V)
        self.append_to_dataset('holding_amplitude', self.stabilizer_FORT.amplitudes[2])
        self.core.break_realtime()
        delay(1 * ms)

    ### BT (record only): the point's FORT amplitudes after the feedback
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]

    ### BT: only the optical-pumping DMA is recorded (no blow-away is played)
    record_CW_optical_pumping(self)

    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")

    self.core.break_realtime()

    delay(1 * ms)

    ### NEW: both qubit DDSes in PHASE_MODE_CONTINUOUS (parity_11 precedent): the mode persists across the kernels of
    ### a run by attribute writeback. The sets below also pass it explicitly.
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_MW_RF.set_phase_mode(PHASE_MODE_CONTINUOUS)

    self.dds_microwaves.sw.on()  ### turns on the DDS not the switches.
    self.dds_MW_RF.sw.off()  ### turn off RF

    delay(1 * ms)

    ### NEW: slot lengths and the dark time, computed once. pi/2 = 0.5 * t_MW_RF_pi_pulse (t_MW_RF_pulse is not
    ### read). T_mu is rounded like delay() rounds (seconds_to_mu floors: 2 ms -> 1999999 mu).
    t_half_mu = int64(0.5 * self.t_MW_RF_pi_pulse / self.core.ref_period + 0.5)  ### BT: as holding_echo_DD rounds it
    T_mu = int64(self.t_delay_between_shots / self.core.ref_period + 0.5)  ### rounded, all in int64
    dark_time_s = self.core.mu_to_seconds(T_mu)

    self.AllSPCMs_RO2 = 0  ### BT: the previous point's last RO2 is stale (initialize_hardware switched the FORT off)

    self.measurement = 0  # advances in end_measurement

    while self.measurement < self.n_measurements:

        ### BT (CPU only, no RTIO event): the row type and the loader count before this row
        is_control = (self.measurement % self._bt_ctrl_period) == self._bt_ctrl_slot
        loads_before = self.n_atom_loaded_per_iteration
        release_mu = int64(0)

        self.ttl_exc0_switch.on()  # turns off the excitation

        # load_MOT_and_FORT_until_atom(self)
        # load_MOT_and_FORT_until_atom_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_until_atom_smooth_FORT_recycle(self)
                delay(10 * us)

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.append_to_dataset('bt_rejected_RO1', self.AllSPCMs_RO1)  ### BT (record only)
                    self.append_to_dataset('bt_rejected_mu', now_mu())  ### BT (record only)
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_until_atom_smooth_FORT_recycle(self)
            delay(10 * us)

            first_shot(self)

        delay(1 * ms)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        ### first_shot doesn't turn off the fiber AOMs. thus, PR was actually being done with all 6 beams!!!! :(
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        delay(0.1 * ms)
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()

        ############################
        # optical pumping phase - pumps atoms into F=1,m_F=0
        ############################
        # ### With chopped pumping:
        # if self.t_pumping > 0.0:
        #     chopped_optical_pumping(self)
        #     delay(1 * ms)

        ### with cw pumping:
        if self.t_pumping > 0.0:
            delay(10 * us)
            # CW_optical_pumping_node2(self)
            self.core_dma.playback_handle(CW_OP_handle)
            delay(10 * us)

        # ### Changing the bias field
        # self.zotino0.set_dac([self.AZ_bottom_volts_microwave, -self.AZ_bottom_volts_microwave,
        #                       self.AX_volts_microwave, self.AY_volts_microwave],
        #                      channels=self.coil_channels)
        # delay(1 * ms)

        ############################ microwave phase to transfer population from F=1,mF=0 to F=2,mF=1
        ### RELEASE: the MW01 pi is played, as in the Stage B Ramsey and echo shots (Stage A: the slot only)
        self.dds_microwaves.set(frequency=self.f_microwaves_01_dds, amplitude=dB_to_V(self.p_microwaves))
        delay(5 * us)

        t_hold_entry = now_mu()  ### NEW: holding entry = this FORT set call (holding_entry_mu_of_row)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        # FORT_ramp2_smoothstep(self, direction="down")
        delay(2 * us)

        ### RELEASE: the MW01 pi F=1,mF=0 -> F=2,mF=+1, the parent's block (t_microwave_01_pulse > 0 asserted)
        self.ttl_microwave_switch.off()  ### turn on MW
        delay(self.t_microwave_01_pulse)
        self.ttl_microwave_switch.on()  ### turn off MW

        ############################################### Ramsey-timed survival slots   ### RELEASE: no MW/RF switch below
        ####### First MW+RF pi/2 slot
        ### NEW: no t_MW_RF_pulse guard (t_MW_RF_pi_pulse > 0 asserted); explicit POW 0 and CONTINUOUS mode
        self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds, amplitude=dB_to_V(self.p_microwaves),
                                phase=0.0, phase_mode=PHASE_MODE_CONTINUOUS)
        delay(2 * us)

        ### BT: the first MW+RF pi/2 of the Hahn A shot (holding_echo_DD_MWRFm11_experiment, shot 0: first_mu = t_half_mu),
        ### switched on at R = the holding step + 5.260 us + t_microwave_01_pulse. Its switch-off is t1, the start of storage.
        with parallel:
            self.ttl_microwave_switch.off()  ### turn on MW
            self.dds_MW_RF.sw.on()  ### turn on RF
        delay_mu(t_half_mu)
        with parallel:
            self.ttl_microwave_switch.on()  ### turn off MW
            self.dds_MW_RF.sw.off()  ### turn off RF

        ### BT: release-and-recapture at t1. The existing release idiom, FORT RF switch only: the DDS keeps amplitudes[2],
        ### so the trap comes back at the HOLDING depth. One event per edge, nothing inside the release interval;
        ### t_FORT_drop = 0 plays no event; a control row waits the same time with the FORT on.
        delay_mu(self._bt_wait_mu)  ### BT: 0 in the primary function (wait diagnostic only)
        t_release = now_mu()  ### BT: t1 (+ the diagnostic wait)
        if self._bt_release_mu > 0:
            if not is_control:
                self.dds_FORT.sw.off()
            delay_mu(self._bt_release_mu)
            if not is_control:
                self.dds_FORT.sw.on()
        if not is_control:
            release_mu = self._bt_release_mu

        ### BT: post-recapture hold at the holding depth, t_delay_between_shots (rounded), no MW
        delay_mu(T_mu)

        t_hold_exit = now_mu()  ### NEW: holding exit = this FORT set call
        # FORT_ramp2_smoothstep(self, direction="up")
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        delay(2 * us)

        ### BT: no blow-away (state-insensitive readout without the chop filter)
        delay(0.1 * ms)

        second_shot(self)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        end_measurement(self)

        ### NEW: per-shot records, under end_measurement's guard for AllSPCMs_RO1/RO2, so row i of each matches
        ### row i of AllSPCMs_RO1/RO2 (after the seeds)
        if not self.in_health_check:
            self.append_to_dataset('holding_dark_time_of_row', dark_time_s)
            self.append_to_dataset('holding_exposure_of_row', self.core.mu_to_seconds(t_hold_exit - t_hold_entry))
            self.append_to_dataset('holding_entry_mu_of_row', t_hold_entry)
            self.append_to_dataset('bt_control_of_row', 1 if is_control else 0)  ### BT (record only)
            self.append_to_dataset('bt_gate_of_row', 1)  ### BT (record only)
            self.append_to_dataset('bt_release_mu_of_row', release_mu)  ### BT (record only)
            self.append_to_dataset('bt_release_start_mu_of_row', t_release)  ### BT (record only)
            self.append_to_dataset('bt_loads_of_row', self.n_atom_loaded_per_iteration - loads_before)  ### BT
            self.append_to_dataset('bt_level_amplitude_of_row', self.stabilizer_FORT.amplitudes[2])  ### BT
            self.core.break_realtime()
        # delay(6 * ms)  ### hopefully to avoid underflow.
        # self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton)
        # self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton)
        delay(1 * ms)

    self.core.break_realtime()
    # self.dds_FORT.sw.off()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('bt_amplitude_loading_of_point', a_fb0)  ### BT (record only)
    self.append_to_dataset('bt_amplitude_science_of_point', a_fb1)  ### BT (record only)
    self.append_to_dataset('bt_amplitude_holding_of_point', a_fb2)  ### BT (record only)
    self.dds_microwaves.sw.off()



###############################################################################
# Node2 PGC beam balance, science endpoint (2026-12-05; Documents/reports/20261205_node2_pgc_balance/PROTOCOL.md)
###############################################################################

PGCB_CODE_VERSION = "20261205_pgcb_science_v1"
### the per-beam relative-power calibration (atom-free photodiode scan C0) written by the study driver; read at the
### run's first point, validated, recorded in the run's datasets (run-only input; nothing stored)
PGCB_CALIBRATION_PATH = "C:/Users/QC/Documents/reports/20261205_node2_pgc_balance/calibration/C0_latest.json"
PGCB_X_MAX = 0.30
### the coarse cycle: x / x_max of each row in a 6-row cycle (reference twice); 6 and BT_CONTROL_PERIOD 5 are coprime, so
### every arm gets one zero-release control row in five
PGCB_COARSE_FRACTIONS = (0.0, -1.0, -0.5, 0.0, 0.5, 1.0)
PGCB_PAIRS = {13: ("A1", "A3"), 24: ("A2", "A4")}
PGCB_FACTOR_MIN = 0.5
PGCB_FACTOR_MAX = 1.6
PGCB_ROW_DATASETS = ("pgcb_arm_of_row",)
PGCB_ATTEMPT_DATASETS = ("pgcb_rejected_arm",)
PGCB_POINT_DATASETS_KERNEL = ("pgcb_A1_amplitude_of_point", "pgcb_A2_amplitude_of_point", "pgcb_A3_amplitude_of_point",
                              "pgcb_A4_amplitude_of_point")
### everything the comparison keeps at its stored value (the BT list plus the fiber-AOM, readout, loading and on-chip keys)
PGCB_FORBIDDEN_OVERRIDE_PREFIXES = BT_FORBIDDEN_OVERRIDE_PREFIXES + (
    "AOM_A", "PGC_and_RO_with_on_chip_beams", "t_recooling_after_first_shot", "t_SPCM_first_shot", "t_SPCM_second_shot",
    "use_chopped_readout", "single_atom_threshold", "max_loading_rounds", "t_MOT_dissipation", "t_atom_check_time",
    "AZ_bottom_volts_MOT", "AZ_top_volts_MOT", "AX_volts_MOT", "AY_volts_MOT", "t_FORT_step", "monitors_for_atom_loading")


def science_PGC_balance_13_experiment(self):
    """Node2 PGC beam balance, pair A1 / A3 (counterpropagating), science endpoint: the 12-04 science release-recapture
    (parity_11 preparation) with the post-loading PGC's A1 / A3 relative powers set to (1 + x) / (1 - x) for the row's
    arm only during the PGC light. dummy_variable = x_max (0 < x_max <= 0.30, run-only global override); rows cycle
    through x = x_max * (0, -1, -0.5, 0, +0.5, +1). Scan t_FORT_drop (s) as scan variable 1; rows i % 5 == 2 are
    zero-release controls. Host entry point. Do not add @kernel."""
    _pgcb_science_host(self, 13)


def science_PGC_balance_24_experiment(self):
    """As science_PGC_balance_13_experiment for the pair A2 / A4. Host entry point. Do not add @kernel."""
    _pgcb_science_host(self, 24)


def _pgcb_factor_for(curve, rel):
    """DDS amplitude factor giving relative optical power rel on one beam, from its measured monotonic curve."""
    f = [float(x) for x in curve["factor"]]
    r = [float(x) for x in curve["rel"]]
    if len(f) != len(r) or len(f) < 4 or any(b <= a for a, b in zip(f, f[1:])) or any(b <= a for a, b in zip(r, r[1:])):
        raise ValueError("PGCB calibration curve must be >= 4 points, strictly increasing in factor and relative power")
    if not r[0] <= rel <= r[-1]:
        raise ValueError("PGCB: relative power %.4f is outside the calibrated range [%.4f, %.4f]" % (rel, r[0], r[-1]))
    for k in range(len(r) - 1):
        if r[k] <= rel <= r[k + 1]:
            return f[k] + (rel - r[k]) * (f[k + 1] - f[k]) / (r[k + 1] - r[k])
    raise ValueError("PGCB: interpolation failed")


def _pgcb_science_host(self, pair):
    """Host part (no new ExperimentVariables): Node2 only; the BT validation plus the PGCB checks; the arms' factors from
    the calibration file; run-local datasets at the first point; the private kernel inputs; the kernel; the per-point
    host records (as the BT host)."""
    import hashlib
    import json as _json
    if getattr(self, "which_node", None) != "bob":
        raise ValueError("The PGC beam-balance runs are Node2 only (which_node 'bob').")
    t = float(self.t_FORT_drop)
    if not (math.isfinite(t) and (t == 0.0 or BT_MIN_RELEASE_S <= t <= BT_MAX_RELEASE_S)):
        raise ValueError("t_FORT_drop is the release time in s: 0, or 1 us to 200 us.")
    if not str(getattr(self, "scan_variable1", None) or "t_FORT_drop").startswith("t_FORT_drop"):
        raise ValueError("Scan t_FORT_drop as scan variable 1.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("No second scan variable in the PGC beam-balance runs.")
    if self.n_measurements % (BT_CONTROL_PERIOD * len(PGCB_COARSE_FRACTIONS)) != 0:
        raise ValueError("n_measurements must be a multiple of %d." % (BT_CONTROL_PERIOD * len(PGCB_COARSE_FRACTIONS)))
    if not self.enable_laser_feedback:
        raise ValueError("enable_laser_feedback must be True (the factors multiply the feedback amplitudes).")
    if not self.advance_if_atom_in_first_shot:
        raise ValueError("advance_if_atom_in_first_shot must be True, as in the reference preparation runs.")
    if not self.t_pumping > 0.0:
        raise ValueError("t_pumping must be > 0 (the preparation includes the OP DMA).")
    if not (self.do_PGC_after_loading and self.PGC_and_RO_with_on_chip_beams):
        raise ValueError("do_PGC_after_loading and PGC_and_RO_with_on_chip_beams must both be True (the Node2 PGC uses A1-A4).")
    bad = sorted(k for k in (getattr(self, "authoritative_overrides", None) or {})
                 if k.startswith(PGCB_FORBIDDEN_OVERRIDE_PREFIXES))
    if bad:
        raise ValueError("FORT, plates, PGC, readout, loading and beam settings stay at their stored values; remove " + str(bad))
    x_max = float(self.dummy_variable)
    if not (math.isfinite(x_max) and 0.0 < x_max <= PGCB_X_MAX):
        raise ValueError("dummy_variable is x_max of the coarse cycle: 0 < x_max <= %.2f." % PGCB_X_MAX)
    if getattr(self, "_pgcb_initialized", False) and x_max != self._pgcb_x_max:
        raise ValueError("dummy_variable (x_max) must stay constant within a run.")

    if not getattr(self, "_pgcb_initialized", False):
        text = open(PGCB_CALIBRATION_PATH, encoding="utf-8").read()
        cal = _json.loads(text)
        if cal.get("node") != "Node2" or not all(b in cal.get("beams", {}) for b in ("A1", "A2", "A3", "A4")):
            raise ValueError("PGCB calibration file must be Node2's with curves for A1-A4: " + PGCB_CALIBRATION_PATH)
        beam_a, beam_b = PGCB_PAIRS[pair]
        xs, table = [], []
        for fr in PGCB_COARSE_FRACTIONS:
            x = x_max * fr
            fac = {"A1": 1.0, "A2": 1.0, "A3": 1.0, "A4": 1.0}
            if x != 0.0:
                fac[beam_a] = _pgcb_factor_for(cal["beams"][beam_a], 1.0 + x)
                fac[beam_b] = _pgcb_factor_for(cal["beams"][beam_b], 1.0 - x)
            if not all(PGCB_FACTOR_MIN <= v <= PGCB_FACTOR_MAX for v in fac.values()):
                raise ValueError("PGCB factor outside [%.2f, %.2f]: %s" % (PGCB_FACTOR_MIN, PGCB_FACTOR_MAX, fac))
            xs.append(x)
            table.append([fac["A1"], fac["A2"], fac["A3"], fac["A4"]])
        self._pgcb_f1 = [float(r[0]) for r in table]
        self._pgcb_f2 = [float(r[1]) for r in table]
        self._pgcb_f3 = [float(r[2]) for r in table]
        self._pgcb_f4 = [float(r[3]) for r in table]
        self._pgcb_n_arms = len(table)
        self._pgcb_x_max = x_max
        for key in (BT_ROW_DATASETS + BT_ATTEMPT_DATASETS + BT_POINT_DATASETS_KERNEL + BT_POINT_DATASETS_HOST
                    + PGCB_ROW_DATASETS + PGCB_ATTEMPT_DATASETS + PGCB_POINT_DATASETS_KERNEL):
            self.set_dataset(key, [], broadcast=False, persist=False, archive=True)
        for key, value in (
            ("bt_code_version", BT_CODE_VERSION + " via " + PGCB_CODE_VERSION),
            ("bt_control_rule", "row i of a scan point is a zero-release control iff i %% %d == %d: identical timeline, "
             "FORT RF switch left on" % (BT_CONTROL_PERIOD, BT_CONTROL_SLOT)),
            ("bt_release_point", "science: parity_11's first FORT blank (first excitation attempt dma start + 5 us)"),
            ("bt_readout_path", "science: parity_11's no-herald path (recapture at science, second shot)"),
            ("pgcb_code_version", PGCB_CODE_VERSION),
            ("pgcb_pair", int(pair)),
            ("pgcb_beams", "%s / %s" % (beam_a, beam_b)),
            ("pgcb_x_max", x_max),
            ("pgcb_arm_x", xs),
            ("pgcb_arm_factors_A1_A2_A3_A4", table),
            ("pgcb_arm_rule", "row i of a scan point plays arm i %% %d" % len(table)),
            ("pgcb_calibration_json", text),
            ("pgcb_calibration_sha256", hashlib.sha256(text.encode("utf-8")).hexdigest()),
            ("pgcb_window", "factors applied right after the post-loading PGC cooling-DP set and restored right after the "
             "PGC light-off, in both loader branches; every other stage at the live feedback amplitudes. The MOT repump is "
             "mixed into the cooling light upstream of A1-A4 (inferred), so each candidate also scales that beam's repump by "
             "the same factor during the 1 ms PGC only; repump AOM, TTL and timing unchanged"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)

    # Private, run-local inputs to the kernel; not experiment variables.
    self._bt_release_mu = np.int64(int(round(t / self.core.ref_period)))
    self._bt_wait_mu = np.int64(0)
    self._bt_ctrl_period = BT_CONTROL_PERIOD
    self._bt_ctrl_slot = BT_CONTROL_SLOT

    for _b, _col in (("A1", self._pgcb_f1), ("A2", self._pgcb_f2), ("A3", self._pgcb_f3), ("A4", self._pgcb_f4)):
        _ch = getattr(self, "stabilizer_AOM_" + _b)
        if max(_col) * float(_ch.amplitude) > 0.9 * float(_ch.max_ampl):
            raise ValueError("PGCB: %s factor %.3f x amplitude %.4f > 0.9 x max_ampl %.4f (refused, never clamped)"
                             % (_b, max(_col), float(_ch.amplitude), float(_ch.max_ampl)))

    _pgcb_science_kernel(self)
    self._pgcb_initialized = True  ### only after a completed kernel call: a GVS-retried first attempt re-creates the lists

    # Per-point records, after the kernel returned (an underflow retry appends nothing twice).
    for key, value in (("bt_t_release_s_of_point", t), ("bt_release_mu_of_point", int(self._bt_release_mu)),
                       ("bt_level_of_point", 1), ("bt_wait_mu_of_point", 0)):
        self.append_to_dataset(key, value)


@kernel
def load_MOT_and_FORT_until_atom_recycle_pgcb(self, f1, f2, f3, f4):
    """
    PGCB COPY (Node2 PGC beam balance, 2026-12-05) of load_MOT_and_FORT_until_atom_recycle: identical except the ### PGCB
    lines in the two PGC blocks, which set the fiber AOMs A1-A4 to (live feedback amplitude x f1..f4) right after the PGC
    cooling-DP set and back to the live feedback amplitudes right after the PGC light-off. Nothing outside the PGC light
    window changes; the stabilizer itself is never written, so nothing can persist.

    Before attempting to load MOT and FORT, it checks if there is already an atom in the FORT. If not, then it turns on the MOT and FORT
    light at the same time and monitor SPCM0. Turn off the MOT as soon as an atom is trapped.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP

    :param self: the experiment instance
    :return:
    """

    ### First check if there is already an atom in the FORT based on RO2
    delay(100 * us)
    if self.measurement > 0:
        if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.single_atom_threshold:
            atom_loaded = True

            ### Lower the FORT to science setpoint
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

            ###########  PGC on the trapped atom  #############
            if self.do_PGC_after_loading:
                ### Set the coils to PGC setting
                self.zotino0.set_dac(
                    [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                    channels=self.coil_channels)
                delay(0.4 * ms)
                ### set the cooling DP AOM to the PGC settings
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
                ### PGCB: this PGC's fiber-AOM amplitudes = the live feedback amplitude x factor (1.0 = original); the
                ### cooling DP is still off, so no light reaches the atom while they change
                self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude * f1)
                self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude * f2)
                self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude * f3)
                self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude * f4)
                delay(5 * us)  ### PGCB

                self.dds_AOM_A1.sw.on()
                self.dds_AOM_A2.sw.on()
                self.dds_AOM_A3.sw.on()
                self.dds_AOM_A4.sw.on()
                delay(0.1 * ms)
                if not self.PGC_and_RO_with_on_chip_beams:
                    self.dds_AOM_A5.sw.on()
                    self.dds_AOM_A6.sw.on()

                self.dds_cooling_DP.sw.on()  ### turn on cooling
                self.ttl_repump_switch.off()  ### turn on MOT RP
                delay(self.t_PGC_after_loading)  ### this is the PGC time
                self.dds_cooling_DP.sw.off()  ### turn off cooling
                self.ttl_repump_switch.on()  ### turn off MOT RP
                ### PGCB: back to the live feedback amplitudes before anything else (the light is off)
                self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
                self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
                self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)
                self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)
                delay(5 * us)  ### PGCB
            ###################################################
        else:
            atom_loaded = False
    else:
        atom_loaded = False


    ### load an atom if atom_loaded = False
    if not atom_loaded:

        if self.monitors_for_atom_loading:
            measure_Magnetometer(self)
            delay(1*ms)
            Sampler_test(self)
            delay(1*ms)

        ### Set the coils to MOT loading setting
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
            channels=self.coil_channels)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)

        self.dds_cooling_DP.sw.on()  ### turn on cooling
        self.ttl_repump_switch.off()  ### turn on MOT RP

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        delay(0.1 * ms)
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()

        if self.which_node == 'alice':
            delay(1 * ms)
            self.zotino0.set_dac([3.5], self.UV_trig_channel)

        max_tries = 100  ### Maximum number of attempts before running the feedback
        atom_check_time = self.t_atom_check_time
        try_n = 0
        t_before_atom = now_mu() ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
        t_after_atom = now_mu()
        time_without_atom = 0.0

        AllSPCMs_atom_check_loaded = 0 ### for initilization
        AllSPCMs_atom_check_not_loaded = 0

        while True:
            while not atom_loaded and try_n < max_tries:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

                # AllSPCMs_atom_check = int((self.ttl_SPCM0_counter.fetch_count() + self.ttl_SPCM1_counter.fetch_count()) / 2)
                AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                           self.ttl_SPCM1_counter.fetch_count() + \
                                           self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                           self.ttl_SPCM1_OtherNode_counter.fetch_count())
                try_n += 1

                ### To save only one photon counts of unloaded case for each loaded atom. Otherwise, the unloaded counts
                ### would overwhelm the dataset.
                if try_n==1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

                if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                    delay(100 * us)  ### Needs a delay of about 100us or maybe less
                    atom_loaded = True
                    AllSPCMs_atom_check_loaded = AllSPCMs_atom_check


            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True) ### resetting time_without_atom when we load an atom
                t_after_atom = now_mu()

                ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_loaded)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
                delay(1 * ms)
                break  ### Exit the outer loop if an atom is loaded

            #### time_without_atom shows how long is passed from the previous atom loading. Calculated only when try_n > max_tries
            delay(0.1 * ms)
            t_no_atom = now_mu()
            time_without_atom = self.core.mu_to_seconds(t_no_atom - t_before_atom)
            self.set_dataset("time_without_atom", time_without_atom, broadcast=True)

            ### If max_tries reached and still no atom, run feedback
            if self.enable_laser_feedback:
                delay(0.1 * ms) ### necessary to avoid underflow

                ### Same as load_until_atom_smooth_FORT_recycle: the slack is
                ### eaten by the set_dataset RPC above, NOT by the DRTIO
                ### crossing -- both destinations measured the same 1 us
                ### minimum lead, so Node1 is exposed here too. This branch has
                ### already given up on the current loading attempt, so nothing
                ### here is timing-critical.
                self.core.break_realtime()

                ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
                ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
                delay(0.1 * ms)
                run_feedback_and_record_FORT_MM_power(self, record_power = False)
                self.n_feedback_per_iteration += 1
                # bug -- microwave dds and FORT are off after AOM feedback; not clear why yet. for now, just turn them back on
                self.dds_microwaves.sw.on()
                self.dds_FORT.sw.on()
                delay(0.1 * ms)

                try_n = 0

        ### The loading loop above drains a few us of slack per iteration:
        ### host RPCs advance wall clock while the timeline cursor does not
        ### (set_dataset(broadcast) measured at ~4 us through this master,
        ### plus print_async and the per-try CPU work), and nothing in the
        ### loop ever restores it. After a few hundred tries the deficit
        ### reaches milliseconds and the first RTIO event after the loop --
        ### this Zotino write, channel 33 -- is submitted in the past.
        ### Seen at -0.51 ms and -3.58 ms. The loop has just ended and
        ### nothing here is timing-critical, so restore the slack.
        self.core.break_realtime()

        if self.which_node == 'alice':
            self.zotino0.set_dac([0.0], self.UV_trig_channel)
        delay(100*us)

        ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(0.4 * ms)

        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling

        delay(1 * ms)
        delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate

        ### Lower the FORT to science setpoint
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])


        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
            ### PGCB: this PGC's fiber-AOM amplitudes = the live feedback amplitude x factor (1.0 = original); the
            ### cooling DP is still off, so no light reaches the atom while they change
            self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude * f1)
            self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude * f2)
            self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude * f3)
            self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude * f4)
            delay(5 * us)  ### PGCB
            if self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()
            self.ttl_repump_switch.off()  ### turn on MOT RP
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            # delay(10 * us)

            delay(self.t_PGC_after_loading)  ### this is the PGC time
            self.ttl_repump_switch.on()  ### turn off MOT RP
            self.dds_cooling_DP.sw.off()  ### turn off cooling
            ### PGCB: back to the live feedback amplitudes before anything else (the light is off)
            self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
            self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
            self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)
            self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)
            delay(5 * us)  ### PGCB
        ###################################################

        ### I don't know what this SPCM0_FORT_science is used for. Set to 0 for now:
        self.SPCM0_FORT_science = 0
        # t_gate_end = self.ttl_SPCM0.gate_rising(self.t_SPCM_first_shot)
        # self.SPCM0_FORT_science = self.ttl_SPCM0.count(t_gate_end)

        ### saving the atom loading time for each loaded atom.
        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
        delay(1 * ms)
        self.append_to_dataset("atom_loading_wall_clock", now_mu()) ### just to plot Atom_loading_time vs actual time in analysis
        self.n_atom_loaded_per_iteration += 1
        delay(10 * ms)


@kernel
def _pgcb_science_kernel(self):
    """PGCB COPY (Node2 PGC beam balance, 2026-12-05) of _science_release_recapture_parity_11_kernel: identical except
    the ### PGCB lines: the row's candidate arm (row % _pgcb_n_arms, CPU only), its factors passed to
    load_MOT_and_FORT_until_atom_recycle_pgcb (the PGC-only copy of the loader), and the arm / factor records.

    Kernel of science_release_recapture_parity_11_experiment (host entry point above).

    atom_photon_parity_11_AllSPCM_experiment with exactly these changes (### BT):
    - no 780 waveplate moves (no photon is collected; the 780 path does not touch the atom);
    - per point, after the feedback: the FORT amplitudes and the FORT APD at the science amplitude and dark (the holding
      kernels' 200-sample block, at amplitudes[1]); only the optical-pumping DMA is recorded;
    - the measurement-loop text from its first statement through the OP DMA playback is parity_11's, verbatim, plus two
      record-only appends in the rejected-first-shot branch;
    - the excitation-attempt loop is replaced by ONE release slot at the instant of the first attempt's FORT blank: the
      f11 DDS write and delay(5 us) of the attempt, then the 5 us that record_excitation_and_photon_collection spends
      between opening the exc0 AOM and its FORT RF switch-off (t1); the exc0 AOM is NOT opened and nothing else of the
      trace (GRIN2 pulse, SPCM gates and timestamps) is played. Release rows switch the FORT RF off for t_release and on
      again (the DDS keeps amplitudes[1]: release from and recapture at the SCIENCE depth); zero-release control rows
      (row % BT_CONTROL_PERIOD == BT_CONTROL_SLOT) wait the same t_release with the FORT on;
    - every row then takes parity_11's no-herald path verbatim (delay(20 us), excitation_cycle += 1, delay(5 us), A5/A6
      restore, 1 ms, second shot, recooling if set, 1 ms, AOMs off), end_measurement WITHOUT `measurement -= 1` (a row
      is one measurement), then the per-row records;
    - measurement advances every row, so load_MOT_and_FORT_until_atom_recycle may recycle from row 1 on (parity_11: only
      after the point's first herald).
    """

    self.core.reset()
    delay(1 * ms)

    ### BT: parity_11 moves the 780 waveplates here (move_to_target_deg x 2, delay(10 ms)); not done
    self.core.reset()

    self.n_feedback_per_iteration = 2  ### BT (record only, as the holding kernels)
    self.n_atom_loaded_per_iteration = 0  ### BT (record only)

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    ### BT: the point's FORT amplitudes after the feedback, and the FORT APD at the science amplitude and with the FORT RF
    ### off (200 samples each, 1 ms settling; the holding kernels' block at amplitudes[1]). No atom is held here. Placed
    ### after the last core.reset() so no reset can discard its events. Leaves the FORT on at the loading amplitude.
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]
    APD_buf = np.array([0.0] * 8)
    level_APD_V = 0.0
    level_APD_dark_V = 0.0
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
    self.dds_FORT.sw.on()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_V += APD_buf[6]
    level_APD_V /= 200
    self.dds_FORT.sw.off()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_dark_V += APD_buf[6]
    level_APD_dark_V /= 200
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
    self.dds_FORT.sw.on()
    delay(0.1 * ms)
    self.core.break_realtime()
    delay(1 * ms)

    #### recording DMA  ### BT: only the optical-pumping trace is played (no excitation, mapping or blow-away trace)
    record_CW_optical_pumping(self)

    #### getting DMA handles
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    delay(10 * ms)

    self.measurement = 0  # advances in end_measurement

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        ### BT (CPU only, no RTIO event): the row type, the loader count before this row, and the row records' defaults
        is_control = (self.measurement % self._bt_ctrl_period) == self._bt_ctrl_slot
        loads_before = self.n_atom_loaded_per_iteration
        gate = 0
        t_release = int64(0)
        release_mu = int64(0)
        arm = self.measurement % self._pgcb_n_arms  ### PGCB (CPU only): this row's candidate arm and its factors
        f1 = self._pgcb_f1[arm]  ### PGCB
        f2 = self._pgcb_f2[arm]  ### PGCB
        f3 = self._pgcb_f3[arm]  ### PGCB
        f4 = self._pgcb_f4[arm]  ### PGCB

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        # load_until_atom_smooth_FORT_recycle(self)
        if self.advance_if_atom_in_first_shot:
            ### Keep a measurement only once the FIRST SHOT really saw an atom.
            ### Safe to retry because first_shot writes NO datasets -- every
            ### append happens in end_measurement -- so a rejected attempt
            ### leaves no trace in any histogram or h5.
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle_pgcb(self, f1, f2, f3, f4)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                ### counts/s on BOTH sides: AllSPCMs_RO1 is raw counts over
                ### t_SPCM_first_shot and the threshold is a rate.
                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    ### The loader's already-loaded pre-check reads AllSPCMs_RO2.
                    ### The shot above just proved the trap empty, so a stale value
                    ### would make the loader return without loading and this loop
                    ### would spin. Only on a retry: clearing it before attempt 1
                    ### would defeat the recycle path and force a full MOT load
                    ### every measurement.
                    self.append_to_dataset('bt_rejected_RO1', self.AllSPCMs_RO1)  ### BT (record only)
                    self.append_to_dataset('bt_rejected_mu', now_mu())  ### BT (record only)
                    self.append_to_dataset('pgcb_rejected_arm', arm)  ### PGCB (record only)
                    self.AllSPCMs_RO2 = 0
                    ### the rejected attempt's host RPCs advanced the wall clock
                    ### while the timeline cursor stood still
                    self.core.break_realtime()

            ### Loading probability is 1 / mean(this series): the confirm loop
            ### makes n_atom_loaded_per_iteration count loads across attempts
            ### rather than measurements, so this is where that goes.
            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle_pgcb(self, f1, f2, f3, f4)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        ### GRIN1 RF (D1 tone) and GRIN2 RF (excitation tone) stay on for the entire excitation + OP loop;
        ### the GRIN1 and GRIN2 switches turn the D1 and Exc light on and off
        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        excitation_cycle = 0  ### just for initialization.

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            ### with cw pumping:
            ### TODO: Make sure this works fine in this experiment. I have not run this experiment with CW OP yet.
            ### Akbar 2026-03-26
            if self.t_pumping > 0.0:
                # delay(10 * us)
                # CW_optical_pumping_node2(self)
                self.core_dma.playback_handle(CW_OP_handle)

            ### BT: parity_11's excitation attempts (for excitation_attempt in range(self.n_excitation_attempts): ...) are
            ### replaced by ONE release slot. The first attempt's f11 DDS write and delay(5 us) are kept; parity_11 then
            ### starts the excitation DMA (dma_start_mu), whose FORT RF switch-off (t1) comes 5 us later
            ### (record_excitation_and_photon_collection: exc0 AOM on, delay(5 * us), FORT off). The release starts at t1.
            self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
            delay(5 * us)
            delay(5 * us)  ### BT: the excitation trace's exc0-on -> t1 interval; the exc0 AOM is NOT opened
            t_release = now_mu()  ### BT: = parity_11's t1 (first FORT blank) of the first attempt
            gate = 1
            ### BT: release (FORT RF switch only; the DDS keeps amplitudes[1]) or, for a control row, the same wait with
            ### the FORT on. One event per edge, nothing inside the interval; t_release 0 plays no event.
            if self._bt_release_mu > 0:
                if not is_control:
                    self.dds_FORT.sw.off()
                delay_mu(self._bt_release_mu)
                if not is_control:
                    self.dds_FORT.sw.on()
            if not is_control:
                release_mu = self._bt_release_mu

            delay(20 * us)
            excitation_cycle += 1


        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()


        end_measurement(self)  ### BT: no `self.measurement -= 1` before it (parity_11 counts heralds; here a row is one)

        ### BT (record only): per-row records under end_measurement's guard, so row i matches row i of AllSPCMs_RO1/RO2
        ### (after their seed rows)
        if not self.in_health_check:
            self.append_to_dataset('bt_control_of_row', 1 if is_control else 0)
            self.append_to_dataset('bt_gate_of_row', gate)
            self.append_to_dataset('bt_release_mu_of_row', release_mu)
            self.append_to_dataset('bt_release_start_mu_of_row', t_release)
            self.append_to_dataset('bt_loads_of_row', self.n_atom_loaded_per_iteration - loads_before)
            self.append_to_dataset('bt_level_amplitude_of_row', self.stabilizer_FORT.amplitudes[1])
            self.append_to_dataset('pgcb_arm_of_row', arm)  ### PGCB (record only)
            self.core.break_realtime()

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        delay(1 * ms)

    self.core.break_realtime()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('bt_amplitude_loading_of_point', a_fb0)
    self.append_to_dataset('bt_amplitude_science_of_point', a_fb1)
    self.append_to_dataset('bt_amplitude_holding_of_point', a_fb2)
    self.append_to_dataset('bt_APD_level_V_of_point', level_APD_V)
    self.append_to_dataset('bt_APD_dark_V_of_point', level_APD_dark_V)
    self.append_to_dataset('pgcb_A1_amplitude_of_point', self.stabilizer_AOM_A1.amplitude)  ### PGCB (record only)
    self.append_to_dataset('pgcb_A2_amplitude_of_point', self.stabilizer_AOM_A2.amplitude)  ### PGCB (record only)
    self.append_to_dataset('pgcb_A3_amplitude_of_point', self.stabilizer_AOM_A3.amplitude)  ### PGCB (record only)
    self.append_to_dataset('pgcb_A4_amplitude_of_point', self.stabilizer_AOM_A4.amplitude)  ### PGCB (record only)
    delay(5 * ms)


###############################################################################
### PGC2: Node2 2 x 2 diagnostic, 2026-12-05. Is a PGC-stage temperature difference erased by the first readout?
### Balance {original, test A2/A4 x = +0.30} x endpoint {(a) right after the 1 ms post-loading PGC, (b) right after the
### unchanged first readout}; conditional control (c) = (b) with the readout light off. Full release-recapture curves with
### zero-release controls and background cells in seeded random order per point; every trial kept (no confirm loop).
### Protocol: Documents/reports/20261205_node2_pgc_ro1_2x2/PROTOCOL.md. Self-contained apart from the shared routines it
### calls (first_shot, second_shot, end_measurement, the feedback) and the deployed PGCB/BT constants and helpers.
###############################################################################
PGC2_CODE_VERSION = "20261205_pgc2_ro1_2x2_v1"
PGC2_CALIBRATION_PATH = "C:/Users/QC/Documents/reports/20261205_node2_pgc_ro1_2x2/calibration/C0_latest.json"
PGC2_TEST_PAIR = ("A2", "A4")
PGC2_TEST_X = 0.30
PGC2_DESIGNS = {"ab": ((0, 0), (1, 0), (0, 1), (1, 1)),   # (balance 0 original / 1 test, endpoint 0 (a) / 1 (b) / 2 (c))
                "abc": ((0, 0), (1, 0), (0, 1), (1, 1), (0, 2), (1, 2))}
PGC2_RELEASE_US = (3.0, 4.0, 6.0, 8.5, 11.0, 14.0, 18.0, 23.0, 32.5, 50.0)
PGC2_N_CONTROLS = 3            # zero-release controls per condition per block (windows taken from the release grid)
PGC2_N_BACKGROUND = 1          # background cells per condition per block
PGC2_BACKGROUND_US = 1000.0    # FORT off 1.0 ms: model recapture < 1e-4
PGC2_ROWS_PER_CONDITION = len(PGC2_RELEASE_US) + PGC2_N_CONTROLS + PGC2_N_BACKGROUND
PGC2_BLOCK_ROWS = {d: len(a) * PGC2_ROWS_PER_CONDITION for d, a in PGC2_DESIGNS.items()}   # ab 56, abc 84 rows = one point
PGC2_SEED_BASE = 20261205
PGC2_MAX_BLOCK_INDEX = 100000
PGC2_ROW_DATASETS = ("pgc2_arm_of_row", "pgc2_ctrl_of_row", "pgc2_pgc_off_mu_of_row", "pgc2_ro1_end_mu_of_row")
PGC2_POINT_DATASETS_KERNEL = ("pgc2_A1_amplitude_of_point", "pgc2_A2_amplitude_of_point", "pgc2_A3_amplitude_of_point",
                              "pgc2_A4_amplitude_of_point")
PGC2_POINT_DATASETS_HOST = ("pgc2_block_of_point", "pgc2_seed_of_point")
PGC2_FORBIDDEN_OVERRIDE_PREFIXES = PGCB_FORBIDDEN_OVERRIDE_PREFIXES + (
    "t_recooling", "use_chopped", "monitor_magnetometer", "t_PGC", "do_PGC", "f_cooling", "p_cooling", "t_SPCM",
    "single_atom_threshold", "t_MOT_dissipation", "AZ", "AX", "AY")


def science_PGC_RO1_2x2_experiment(self):
    """
    Host entry point (no @kernel): Node2 2 x 2, balance {original, test} x endpoint {(a) post-PGC, (b) post-first-readout}.
    Scan dummy_variable over the block indices (0, 1, 2, ...): each point is one 56-row block in a seeded random order
    (n_measurements 56).
    """
    _pgc2_host(self, "ab")


def science_PGC_RO1_2x2_control_experiment(self):
    """
    Host entry point (no @kernel): the conditional control (run only on the protocol's trigger), balance {original, test} x
    endpoint {(a) post-PGC, (b) post-first-readout, (c) the same with the readout light off}, 84-row blocks. Scan
    dummy_variable as for the 2 x 2.
    """
    _pgc2_host(self, "abc")


def _pgc2_schedule(block, design):
    """The point's rows (56 for design ab, 84 for abc): per condition 10 release rows (one per grid time), 3 zero-release
    controls (windows from the grid) and 1 background cell, in a random order seeded by the block index.
    Returns (arm, ctrl, window_us, seed)."""
    seed = PGC2_SEED_BASE + int(block)
    rng = np.random.RandomState(seed)
    rows = []
    for arm in range(len(PGC2_DESIGNS[design])):
        for t in PGC2_RELEASE_US:
            rows.append((arm, 0, t))
        for j in range(PGC2_N_CONTROLS):
            rows.append((arm, 1, PGC2_RELEASE_US[(int(block) + arm + 3 * j) % len(PGC2_RELEASE_US)]))
        for j in range(PGC2_N_BACKGROUND):
            rows.append((arm, 2, PGC2_BACKGROUND_US))
    order = rng.permutation(len(rows))
    rows = [rows[k] for k in order]
    return [r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows], seed


def _pgc2_host(self, design):
    """Host part (no new ExperimentVariables): Node2 only; checks and refusals; the balances' factors from this study's
    calibration file; run-local datasets at the first point; the point's schedule; the kernel; per-point host records."""
    import hashlib
    import json as _json
    if getattr(self, "which_node", None) != "bob":
        raise ValueError("The PGC2 runs are Node2 only (which_node 'bob').")
    if design not in PGC2_DESIGNS:
        raise ValueError("unknown PGC2 design " + str(design))
    if not str(getattr(self, "scan_variable1", None) or "dummy_variable").startswith("dummy_variable"):
        raise ValueError("Scan dummy_variable (the block index) as scan variable 1.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("No second scan variable in the PGC2 runs.")
    if self.n_measurements != PGC2_BLOCK_ROWS[design]:
        raise ValueError("n_measurements must be %d for design %s (one block per point)." % (PGC2_BLOCK_ROWS[design], design))
    if not self.enable_laser_feedback:
        raise ValueError("enable_laser_feedback must be True (the factors multiply the feedback amplitudes).")
    if not (self.do_PGC_after_loading and self.PGC_and_RO_with_on_chip_beams):
        raise ValueError("do_PGC_after_loading and PGC_and_RO_with_on_chip_beams must both be True.")
    if self.use_chopped_readout:
        raise ValueError("use_chopped_readout must be False (the first shot and its dark copy use the gated readout).")
    if self.t_recooling_after_first_shot > 0:
        raise ValueError("t_recooling_after_first_shot must be 0 (nothing may sit between the first shot and the release).")
    if getattr(self, "monitor_magnetometer_in_end_measurement", False):
        raise ValueError("monitor_magnetometer_in_end_measurement must be False (it would add ~223 ms per row).")
    bad = sorted(k for k in (getattr(self, "authoritative_overrides", None) or {})
                 if k.startswith(PGC2_FORBIDDEN_OVERRIDE_PREFIXES))
    if bad:
        raise ValueError("FORT, plates, PGC, readout, loading, coil and beam settings stay at their stored values; remove "
                         + str(bad))
    block = float(self.dummy_variable)
    if not (math.isfinite(block) and block == int(block) and 0 <= block < PGC2_MAX_BLOCK_INDEX):
        raise ValueError("dummy_variable is the block index: an integer 0 <= index < %d." % PGC2_MAX_BLOCK_INDEX)
    block = int(block)

    arms = PGC2_DESIGNS[design]
    if not getattr(self, "_pgc2_initialized", False):
        text = open(PGC2_CALIBRATION_PATH, encoding="utf-8").read()
        cal = _json.loads(text)
        if cal.get("node") != "Node2" or not all(b in cal.get("beams", {}) for b in ("A1", "A2", "A3", "A4")):
            raise ValueError("PGC2 calibration file must be Node2's with curves for A1-A4: " + PGC2_CALIBRATION_PATH)
        fac = {"A1": 1.0, "A2": 1.0, "A3": 1.0, "A4": 1.0}
        fac[PGC2_TEST_PAIR[0]] = _pgcb_factor_for(cal["beams"][PGC2_TEST_PAIR[0]], 1.0 + PGC2_TEST_X)
        fac[PGC2_TEST_PAIR[1]] = _pgcb_factor_for(cal["beams"][PGC2_TEST_PAIR[1]], 1.0 - PGC2_TEST_X)
        if not all(PGCB_FACTOR_MIN <= v <= PGCB_FACTOR_MAX for v in fac.values()):
            raise ValueError("PGC2 factor outside [%.2f, %.2f]: %s" % (PGCB_FACTOR_MIN, PGCB_FACTOR_MAX, fac))
        bal = ([1.0, 1.0, 1.0, 1.0], [fac["A1"], fac["A2"], fac["A3"], fac["A4"]])
        self._pgc2_f1 = [float(bal[b][0]) for b, e in arms]
        self._pgc2_f2 = [float(bal[b][1]) for b, e in arms]
        self._pgc2_f3 = [float(bal[b][2]) for b, e in arms]
        self._pgc2_f4 = [float(bal[b][3]) for b, e in arms]
        self._pgc2_endpoint = [int(e) for b, e in arms]
        self._pgc2_design = design
        for key in (BT_ROW_DATASETS + BT_POINT_DATASETS_KERNEL + PGC2_ROW_DATASETS + PGC2_POINT_DATASETS_KERNEL
                    + PGC2_POINT_DATASETS_HOST):
            self.set_dataset(key, [], broadcast=False, persist=False, archive=True)
        for key, value in (
            ("pgc2_code_version", PGC2_CODE_VERSION),
            ("pgc2_design", design),
            ("pgc2_arms_balance_endpoint", [list(a) for a in arms]),
            ("pgc2_arm_factors_A1_A2_A3_A4", [[self._pgc2_f1[k], self._pgc2_f2[k], self._pgc2_f3[k], self._pgc2_f4[k]]
                                             for k in range(len(arms))]),
            ("pgc2_test_pair", "%s / %s" % PGC2_TEST_PAIR),
            ("pgc2_test_x", PGC2_TEST_X),
            ("pgc2_release_us", list(PGC2_RELEASE_US)),
            ("pgc2_background_us", PGC2_BACKGROUND_US),
            ("pgc2_rows_rule", "per point (one block): per arm %d release rows (one per grid time), %d zero-release controls "
             "(FORT on through a grid window), %d background cell(s) (FORT off %.0f us), in a random order seeded by %d + "
             "block index; ctrl codes 0 release, 1 zero-release control, 2 background. In PGC2 runs the bt_* row datasets "
             "differ from bt runs: bt_release_mu_of_row is the row's window for every row (controls and background "
             "cells included), bt_control_of_row is 0 for background cells and bt_gate_of_row is always 1; key every "
             "analysis on pgc2_ctrl_of_row and never feed these runs to bt_fit or pgcb_gate" % (
                 len(PGC2_RELEASE_US), PGC2_N_CONTROLS, PGC2_N_BACKGROUND, PGC2_BACKGROUND_US, PGC2_SEED_BASE)),
            ("pgc2_endpoints", "(a) released 30 us after the post-loading PGC light-off inside the loader copy, no first "
             "shot; (b) the unchanged first shot, recorded and not gating, then the release 30 us after its light-off; "
             "(c) the same with the first shot's light off (conditional control). A1-A4 closed 10 us before every "
             "release; recapture and second shot by the bt science path in every arm"),
            ("pgc2_fresh_branch_records", "the fresh branch's Atom_loading_time / atom_loading_wall_clock appends sit before "
             "the MOT-dissipation wait and their 11 ms of slack delays are dropped; the fresh atoms' PGC-to-first-shot gap "
             "is 1.03 ms as for reused atoms (deployed pgcb loader: 12.03 ms)"),
            ("pgc2_calibration_json", text),
            ("pgc2_calibration_sha256", hashlib.sha256(text.encode("utf-8")).hexdigest()),
            ("pgc2_window", "test factors applied right after the post-loading PGC cooling-DP set and restored right after "
             "the PGC light-off, in both loader branches; every other stage at the live feedback amplitudes. The MOT "
             "repump is mixed into the cooling light upstream of A1-A4 (inferred), so the test also scales that beam's "
             "repump during the 1 ms PGC only"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)

    if getattr(self, "_pgc2_design", design) != design:
        raise ValueError("the PGC2 design must stay constant within a run")
    arm_s, ctrl_s, win_us, seed = _pgc2_schedule(block, design)
    self._pgc2_sched_arm = [int(v) for v in arm_s]
    self._pgc2_sched_ctrl = [int(v) for v in ctrl_s]
    self._pgc2_sched_window_mu = [np.int64(int(round(w * 1e-6 / self.core.ref_period))) for w in win_us]
    self._bt_release_mu = np.int64(self._pgc2_sched_window_mu[0])
    self._bt_wait_mu = np.int64(0)
    self._bt_ctrl_period = BT_CONTROL_PERIOD
    self._bt_ctrl_slot = BT_CONTROL_SLOT
    self._pgc2_t_release = np.int64(0)
    self._pgc2_t_pgc_off = np.int64(0)

    for _b, _col in (("A1", self._pgc2_f1), ("A2", self._pgc2_f2), ("A3", self._pgc2_f3), ("A4", self._pgc2_f4)):
        _ch = getattr(self, "stabilizer_AOM_" + _b)
        if max(_col) * float(_ch.amplitude) > 0.9 * float(_ch.max_ampl):
            raise ValueError("PGC2: %s factor %.3f x amplitude %.4f > 0.9 x max_ampl %.4f (refused, never clamped)"
                             % (_b, max(_col), float(_ch.amplitude), float(_ch.max_ampl)))

    _pgc2_kernel(self)
    self._pgc2_initialized = True  ### only after a completed kernel call: a GVS-retried first attempt re-creates the lists

    for key, value in (("pgc2_block_of_point", block), ("pgc2_seed_of_point", seed)):
        self.append_to_dataset(key, value)


@kernel
def load_MOT_and_FORT_until_atom_recycle_pgc2(self, f1, f2, f3, f4, rel_a, ctrl):
    """
    PGC2 COPY (Node2 2 x 2 PGC vs first readout, 2026-12-05) of load_MOT_and_FORT_until_atom_recycle_pgcb: identical
    except the ### PGC2 lines: the PGC light-off instant is recorded (CPU only); in both PGC blocks the arm-(a)
    release slot follows the restore group when rel_a is True (ctrl: zero-release control, FORT left on); the fresh
    branch's post-PGC records sit before the MOT-dissipation wait, without their slack delays, so the loader returns
    right after the PGC block in both branches. The PGCB COPY it derives from reads:
    PGCB COPY (Node2 PGC beam balance, 2026-12-05) of load_MOT_and_FORT_until_atom_recycle: identical except the ### PGCB
    lines in the two PGC blocks, which set the fiber AOMs A1-A4 to (live feedback amplitude x f1..f4) right after the PGC
    cooling-DP set and back to the live feedback amplitudes right after the PGC light-off. Nothing outside the PGC light
    window changes; the stabilizer itself is never written, so nothing can persist.

    Before attempting to load MOT and FORT, it checks if there is already an atom in the FORT. If not, then it turns on the MOT and FORT
    light at the same time and monitor SPCM0. Turn off the MOT as soon as an atom is trapped.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP

    :param self: the experiment instance
    :return:
    """

    ### First check if there is already an atom in the FORT based on RO2
    delay(100 * us)
    if self.measurement > 0:
        if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.single_atom_threshold:
            atom_loaded = True

            ### Lower the FORT to science setpoint
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

            ###########  PGC on the trapped atom  #############
            if self.do_PGC_after_loading:
                ### Set the coils to PGC setting
                self.zotino0.set_dac(
                    [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                    channels=self.coil_channels)
                delay(0.4 * ms)
                ### set the cooling DP AOM to the PGC settings
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
                ### PGCB: this PGC's fiber-AOM amplitudes = the live feedback amplitude x factor (1.0 = original); the
                ### cooling DP is still off, so no light reaches the atom while they change
                self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude * f1)
                self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude * f2)
                self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude * f3)
                self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude * f4)
                delay(5 * us)  ### PGCB

                self.dds_AOM_A1.sw.on()
                self.dds_AOM_A2.sw.on()
                self.dds_AOM_A3.sw.on()
                self.dds_AOM_A4.sw.on()
                delay(0.1 * ms)
                if not self.PGC_and_RO_with_on_chip_beams:
                    self.dds_AOM_A5.sw.on()
                    self.dds_AOM_A6.sw.on()

                self.dds_cooling_DP.sw.on()  ### turn on cooling
                self.ttl_repump_switch.off()  ### turn on MOT RP
                delay(self.t_PGC_after_loading)  ### this is the PGC time
                self.dds_cooling_DP.sw.off()  ### turn off cooling
                self.ttl_repump_switch.on()  ### turn off MOT RP
                self._pgc2_t_pgc_off = now_mu()  ### PGC2 (CPU only): the PGC light-off instant
                ### PGCB: back to the live feedback amplitudes before anything else (the light is off)
                self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
                self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
                self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)
                self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)
                delay(5 * us)  ### PGCB
                ### PGC2: arm (a) release slot, right after the PGC light-off and the restore group; no readout, check or light
                ### PGC2: before it. A1-A4 closed as at the bt release; FORT RF off for this row's window (the DDS keeps the science
                ### PGC2: amplitude); a zero-release control waits the same window with the FORT on.
                if rel_a:  ### PGC2
                    delay(10 * us)  ### PGC2
                    self.dds_AOM_A1.sw.off()  ### PGC2
                    self.dds_AOM_A2.sw.off()  ### PGC2
                    self.dds_AOM_A3.sw.off()  ### PGC2
                    self.dds_AOM_A4.sw.off()  ### PGC2
                    delay(10 * us)  ### PGC2
                    self._pgc2_t_release = now_mu()  ### PGC2 (CPU only)
                    if not ctrl:  ### PGC2
                        self.dds_FORT.sw.off()  ### PGC2
                    delay_mu(self._bt_release_mu)  ### PGC2
                    if not ctrl:  ### PGC2
                        self.dds_FORT.sw.on()  ### PGC2
            ###################################################
        else:
            atom_loaded = False
    else:
        atom_loaded = False


    ### load an atom if atom_loaded = False
    if not atom_loaded:

        if self.monitors_for_atom_loading:
            measure_Magnetometer(self)
            delay(1*ms)
            Sampler_test(self)
            delay(1*ms)

        ### Set the coils to MOT loading setting
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
            channels=self.coil_channels)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)

        self.dds_cooling_DP.sw.on()  ### turn on cooling
        self.ttl_repump_switch.off()  ### turn on MOT RP

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        delay(0.1 * ms)
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()

        if self.which_node == 'alice':
            delay(1 * ms)
            self.zotino0.set_dac([3.5], self.UV_trig_channel)

        max_tries = 100  ### Maximum number of attempts before running the feedback
        atom_check_time = self.t_atom_check_time
        try_n = 0
        t_before_atom = now_mu() ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
        t_after_atom = now_mu()
        time_without_atom = 0.0

        AllSPCMs_atom_check_loaded = 0 ### for initilization
        AllSPCMs_atom_check_not_loaded = 0

        while True:
            while not atom_loaded and try_n < max_tries:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

                # AllSPCMs_atom_check = int((self.ttl_SPCM0_counter.fetch_count() + self.ttl_SPCM1_counter.fetch_count()) / 2)
                AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                           self.ttl_SPCM1_counter.fetch_count() + \
                                           self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                           self.ttl_SPCM1_OtherNode_counter.fetch_count())
                try_n += 1

                ### To save only one photon counts of unloaded case for each loaded atom. Otherwise, the unloaded counts
                ### would overwhelm the dataset.
                if try_n==1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

                if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                    delay(100 * us)  ### Needs a delay of about 100us or maybe less
                    atom_loaded = True
                    AllSPCMs_atom_check_loaded = AllSPCMs_atom_check


            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True) ### resetting time_without_atom when we load an atom
                t_after_atom = now_mu()

                ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_loaded)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
                delay(1 * ms)
                break  ### Exit the outer loop if an atom is loaded

            #### time_without_atom shows how long is passed from the previous atom loading. Calculated only when try_n > max_tries
            delay(0.1 * ms)
            t_no_atom = now_mu()
            time_without_atom = self.core.mu_to_seconds(t_no_atom - t_before_atom)
            self.set_dataset("time_without_atom", time_without_atom, broadcast=True)

            ### If max_tries reached and still no atom, run feedback
            if self.enable_laser_feedback:
                delay(0.1 * ms) ### necessary to avoid underflow

                ### Same as load_until_atom_smooth_FORT_recycle: the slack is
                ### eaten by the set_dataset RPC above, NOT by the DRTIO
                ### crossing -- both destinations measured the same 1 us
                ### minimum lead, so Node1 is exposed here too. This branch has
                ### already given up on the current loading attempt, so nothing
                ### here is timing-critical.
                self.core.break_realtime()

                ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
                ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
                delay(0.1 * ms)
                run_feedback_and_record_FORT_MM_power(self, record_power = False)
                self.n_feedback_per_iteration += 1
                # bug -- microwave dds and FORT are off after AOM feedback; not clear why yet. for now, just turn them back on
                self.dds_microwaves.sw.on()
                self.dds_FORT.sw.on()
                delay(0.1 * ms)

                try_n = 0

        ### The loading loop above drains a few us of slack per iteration:
        ### host RPCs advance wall clock while the timeline cursor does not
        ### (set_dataset(broadcast) measured at ~4 us through this master,
        ### plus print_async and the per-try CPU work), and nothing in the
        ### loop ever restores it. After a few hundred tries the deficit
        ### reaches milliseconds and the first RTIO event after the loop --
        ### this Zotino write, channel 33 -- is submitted in the past.
        ### Seen at -0.51 ms and -3.58 ms. The loop has just ended and
        ### nothing here is timing-critical, so restore the slack.
        self.core.break_realtime()

        if self.which_node == 'alice':
            self.zotino0.set_dac([0.0], self.UV_trig_channel)
        delay(100*us)

        ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(0.4 * ms)

        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling

        ### PGC2: the fresh branch's post-PGC records, moved here from the end of the loader (async RPCs; their 1 ms +
        ### PGC2: 10 ms slack delays dropped: the 51 ms wait below gives the slack). The atom's history is unchanged.
        self.SPCM0_FORT_science = 0  ### PGC2 (moved)
        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)  ### PGC2 (moved)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)  ### PGC2 (moved)
        self.append_to_dataset("atom_loading_wall_clock", now_mu())  ### PGC2 (moved; stamped before the dissipation wait)
        self.n_atom_loaded_per_iteration += 1  ### PGC2 (moved)

        delay(1 * ms)
        delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate

        ### Lower the FORT to science setpoint
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])


        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
            ### PGCB: this PGC's fiber-AOM amplitudes = the live feedback amplitude x factor (1.0 = original); the
            ### cooling DP is still off, so no light reaches the atom while they change
            self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude * f1)
            self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude * f2)
            self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude * f3)
            self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude * f4)
            delay(5 * us)  ### PGCB
            if self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()
            self.ttl_repump_switch.off()  ### turn on MOT RP
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            # delay(10 * us)

            delay(self.t_PGC_after_loading)  ### this is the PGC time
            self.ttl_repump_switch.on()  ### turn off MOT RP
            self.dds_cooling_DP.sw.off()  ### turn off cooling
            self._pgc2_t_pgc_off = now_mu()  ### PGC2 (CPU only): the PGC light-off instant
            ### PGCB: back to the live feedback amplitudes before anything else (the light is off)
            self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
            self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
            self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)
            self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)
            delay(5 * us)  ### PGCB
            ### PGC2: arm (a) release slot, right after the PGC light-off and the restore group; no readout, check or light
            ### PGC2: before it. A1-A4 closed as at the bt release; FORT RF off for this row's window (the DDS keeps the science
            ### PGC2: amplitude); a zero-release control waits the same window with the FORT on.
            if rel_a:  ### PGC2
                delay(10 * us)  ### PGC2
                self.dds_AOM_A1.sw.off()  ### PGC2
                self.dds_AOM_A2.sw.off()  ### PGC2
                self.dds_AOM_A3.sw.off()  ### PGC2
                self.dds_AOM_A4.sw.off()  ### PGC2
                delay(10 * us)  ### PGC2
                self._pgc2_t_release = now_mu()  ### PGC2 (CPU only)
                if not ctrl:  ### PGC2
                    self.dds_FORT.sw.off()  ### PGC2
                delay_mu(self._bt_release_mu)  ### PGC2
                if not ctrl:  ### PGC2
                    self.dds_FORT.sw.on()  ### PGC2
        ###################################################

        ### PGC2: the post-PGC records were moved before the MOT-dissipation wait; the loader returns here


@kernel
def first_shot_dark_pgc2(self):
    """
    PGC2 DARK COPY of first_shot (Node2 2 x 2 conditional control (c), 2026-12-05): the same instants, A1-A4 RF,
    FORT write, SPCM gates and delays, but the cooling DP and the MOT repump stay OFF (their two light-on edges are
    replaced by off writes at the same instants) and there is no chopped-readout branch (the host refuses
    use_chopped_readout). The gates count the dark background. first_shot reads:
    first atom readout.

    Turns on:
        Cooling DP
        MOT RP
        All 6 fiber AOMs

    Turns off at the end:
        Cooling DP
        MOT RP

    :return:
    """

    ### set the FORT AOM to the science settings
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

    ### set the cooling DP AOM to the readout settings
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_RO, amplitude=self.ampl_cooling_DP_RO)

    self.ttl_repump_switch.on()  ### PGC2 DARK: repump stays blocked (first_shot: .off() = repump on)
    self.dds_cooling_DP.sw.off()  ### PGC2 DARK: cooling stays off (first_shot: .on())
    delay(0.1 * ms)

    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope

    self.dds_AOM_A1.sw.on()
    self.dds_AOM_A2.sw.on()
    self.dds_AOM_A3.sw.on()
    self.dds_AOM_A4.sw.on()
    if not self.PGC_and_RO_with_on_chip_beams:
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
    delay(0.1 * ms)

    ### PGC2 DARK: first_shot's non-chopped branch, unchanged
    # self.ttl_repump_switch.off()  ### turn on MOT RP
    # self.dds_cooling_DP.sw.on()  ### Turn on cooling
    # delay(0.1 * ms)
    # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
    # delay(0.1 * ms)
    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)
    # delay(1 * ms)
    with parallel:
        self.ttl_SPCM0_counter.gate_rising(self.t_SPCM_first_shot)
        self.ttl_SPCM1_counter.gate_rising(self.t_SPCM_first_shot)
        self.ttl_SPCM0_OtherNode_counter.gate_rising(self.t_SPCM_first_shot)
        self.ttl_SPCM1_OtherNode_counter.gate_rising(self.t_SPCM_first_shot)

    self.SPCM0_RO1 = self.ttl_SPCM0_counter.fetch_count()
    self.SPCM1_RO1 = self.ttl_SPCM1_counter.fetch_count()
    self.SPCM0_OtherNode_RO1 = self.ttl_SPCM0_OtherNode_counter.fetch_count()
    self.SPCM1_OtherNode_RO1 = self.ttl_SPCM1_OtherNode_counter.fetch_count()
    self.AllSPCMs_RO1 = self.SPCM0_RO1 + self.SPCM1_RO1 + self.SPCM0_OtherNode_RO1 + self.SPCM1_OtherNode_RO1
    delay(0.1 * ms)
    self.dds_cooling_DP.sw.off() ### turn off cooling
    self.ttl_repump_switch.on() ### turn off MOT RP
    delay(10 * us)

    # self.zotino0.set_dac([0.0], self.Osc_trig_channel)


@kernel
def _pgc2_kernel(self):
    """
    PGC2 KERNEL (Node2 2 x 2: is a PGC-stage temperature difference erased by the first readout? 2026-12-05) = the PGCB
    science kernel with these changes (### PGC2): no DMA (no optical pumping in this diagnostic); each row's arm
    (balance x endpoint), control type (0 release, 1 zero-release control, 2 background cell) and window come from the
    host's per-point schedule; one load per row and no confirm loop, so no readout gates a row and every trial is kept;
    arm (a): released inside load_MOT_and_FORT_until_atom_recycle_pgc2 30 us after the PGC light-off (no first shot in
    the row; RO1 recorded as -1); arm (b): the science kernel's pre-RO1 lines, first_shot unchanged (recorded, not
    gating), 10 us, A1-A4 closed, 10 us, the release; arm (c): the same with first_shot_dark_pgc2; then the bt kernel's
    post-release path verbatim in every arm (recapture at science, second shot); per-row records (arm, control type,
    window, release start, PGC light-off, first-shot end, loads) and per-point records.
    """

    self.core.reset()
    delay(1 * ms)

    ### BT: parity_11 moves the 780 waveplates here (move_to_target_deg x 2, delay(10 ms)); not done
    self.core.reset()

    self.n_feedback_per_iteration = 2  ### BT (record only, as the holding kernels)
    self.n_atom_loaded_per_iteration = 0  ### BT (record only)

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    ### BT: the point's FORT amplitudes after the feedback, and the FORT APD at the science amplitude and with the FORT RF
    ### off (200 samples each, 1 ms settling; the holding kernels' block at amplitudes[1]). No atom is held here. Placed
    ### after the last core.reset() so no reset can discard its events. Leaves the FORT on at the loading amplitude.
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]
    APD_buf = np.array([0.0] * 8)
    level_APD_V = 0.0
    level_APD_dark_V = 0.0
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
    self.dds_FORT.sw.on()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_V += APD_buf[6]
    level_APD_V /= 200
    self.dds_FORT.sw.off()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_dark_V += APD_buf[6]
    level_APD_dark_V /= 200
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
    self.dds_FORT.sw.on()
    delay(0.1 * ms)
    self.core.break_realtime()
    delay(1 * ms)

    delay(10 * ms)  ### PGC2: no DMA (no optical pumping in this diagnostic)

    self.measurement = 0  # advances in end_measurement

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        ### BT (CPU only, no RTIO event): the row type, the loader count before this row, and the row records' defaults
        ### PGC2 (CPU only, no RTIO event): this row's arm, control type and window from the per-point schedule
        arm = self._pgc2_sched_arm[self.measurement]
        ctype = self._pgc2_sched_ctrl[self.measurement]
        self._bt_release_mu = self._pgc2_sched_window_mu[self.measurement]
        is_control = ctype == 1
        endpoint = self._pgc2_endpoint[arm]
        t_ro1_end = int64(-1)
        loads_before = self.n_atom_loaded_per_iteration
        gate = 0
        t_release = int64(0)
        release_mu = int64(0)
        f1 = self._pgc2_f1[arm]  ### PGC2
        f2 = self._pgc2_f2[arm]  ### PGC2
        f3 = self._pgc2_f3[arm]  ### PGC2
        f4 = self._pgc2_f4[arm]  ### PGC2
        rel_a = endpoint == 0  ### PGC2

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        ### PGC2: one load per row, no confirm loop (no readout gates the row; every trial is kept)
        load_MOT_and_FORT_until_atom_recycle_pgc2(self, f1, f2, f3, f4, rel_a, is_control)
        if rel_a:
            ### PGC2 arm (a): released inside the loader 30 us after the PGC light-off; no first shot in this row
            t_release = self._pgc2_t_release
            self.SPCM0_RO1 = -1
            self.SPCM1_RO1 = -1
            self.SPCM0_OtherNode_RO1 = -1
            self.SPCM1_OtherNode_RO1 = -1
            self.AllSPCMs_RO1 = -1
        else:
            ### PGC2 arms (b) and (c): the science kernel's pre-RO1 lines, then the unchanged first_shot (b) or its dark
            ### copy (c), recorded and not gating; the release 30 us after the first-shot light-off
            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            if endpoint == 1:
                first_shot(self)
            else:
                first_shot_dark_pgc2(self)
            t_ro1_end = now_mu()  ### PGC2 (CPU only): first-shot light-off + 10 us

            delay(10 * us)
            self.dds_AOM_A1.sw.off()
            self.dds_AOM_A2.sw.off()
            self.dds_AOM_A3.sw.off()
            self.dds_AOM_A4.sw.off()
            delay(10 * us)

            ### PGC2 arms (b)/(c) release slot (first-shot light-off + 30 us)
            t_release = now_mu()
            if not is_control:
                self.dds_FORT.sw.off()
            delay_mu(self._bt_release_mu)
            if not is_control:
                self.dds_FORT.sw.on()
        gate = 1
        release_mu = self._bt_release_mu

        ### PGC2: the bt kernel's post-release path, verbatim, in every arm
        delay(20 * us)
        excitation_cycle = 1

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()


        end_measurement(self)  ### BT: no `self.measurement -= 1` before it (parity_11 counts heralds; here a row is one)

        ### BT (record only): per-row records under end_measurement's guard, so row i matches row i of AllSPCMs_RO1/RO2
        ### (after their seed rows)
        if not self.in_health_check:
            self.append_to_dataset('bt_control_of_row', 1 if is_control else 0)
            self.append_to_dataset('bt_gate_of_row', gate)
            self.append_to_dataset('bt_release_mu_of_row', release_mu)
            self.append_to_dataset('bt_release_start_mu_of_row', t_release)
            self.append_to_dataset('bt_loads_of_row', self.n_atom_loaded_per_iteration - loads_before)
            self.append_to_dataset('bt_level_amplitude_of_row', self.stabilizer_FORT.amplitudes[1])
            self.append_to_dataset('pgc2_arm_of_row', arm)  ### PGC2 (record only)
            self.append_to_dataset('pgc2_ctrl_of_row', ctype)  ### PGC2 (record only)
            self.append_to_dataset('pgc2_pgc_off_mu_of_row', self._pgc2_t_pgc_off)  ### PGC2 (record only)
            self.append_to_dataset('pgc2_ro1_end_mu_of_row', t_ro1_end)  ### PGC2 (record only)
            self.core.break_realtime()

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        delay(1 * ms)

    self.core.break_realtime()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('bt_amplitude_loading_of_point', a_fb0)
    self.append_to_dataset('bt_amplitude_science_of_point', a_fb1)
    self.append_to_dataset('bt_amplitude_holding_of_point', a_fb2)
    self.append_to_dataset('bt_APD_level_V_of_point', level_APD_V)
    self.append_to_dataset('bt_APD_dark_V_of_point', level_APD_dark_V)
    self.append_to_dataset('pgc2_A1_amplitude_of_point', self.stabilizer_AOM_A1.amplitude)  ### PGC2 (record only)
    self.append_to_dataset('pgc2_A2_amplitude_of_point', self.stabilizer_AOM_A2.amplitude)  ### PGC2 (record only)
    self.append_to_dataset('pgc2_A3_amplitude_of_point', self.stabilizer_AOM_A3.amplitude)  ### PGC2 (record only)
    self.append_to_dataset('pgc2_A4_amplitude_of_point', self.stabilizer_AOM_A4.amplitude)  ### PGC2 (record only)
    delay(5 * ms)


###############################################################################
# FORT trap frequency, v3 (2026-12-05): v2 plus the FORT DDS RAM re-record after every loader feedback re-run that
# moved the stabilized modulation level, and per-row RAM provenance (upgrade note trap_frequency_RAM_AM_3.md)
###############################################################################

### Reuses every TF_ / TF2_ constant and tf_ram_plan / tf_ram_table (above); new names only.
TF3_CODE_VERSION = "20261205_trap_frequency_RAM_AM_v3"
### capacity of the per-point re-record log; a re-record beyond it still happens (only its log entry is dropped:
### tf3_n_rebakes_of_point counts every re-record and the provenance checker reports the overflow)
TF3_REBAKE_LOG_CAP = 256
### per point, recorded by the kernel: three scalars, then three lists of n_measurements (row i = measurement i, at its
### RAM window entry)
TF3_POINT_DATASETS_KERNEL = (
    "tf3_n_rebakes_of_point", "tf3_ram_amplitude_last_of_point", "tf3_ram_checksum_of_point",
    "tf3_row_baseline_of_point", "tf3_row_level_amplitude_of_point", "tf3_row_ram_version_of_point",
)
### one entry per re-record, all points in order (tf3_rebake_point = position of the point in the *_of_point datasets)
TF3_REBAKE_DATASETS = (
    "tf3_rebake_point", "tf3_rebake_row", "tf3_rebake_feedback_count", "tf3_rebake_old_amplitude",
    "tf3_rebake_new_amplitude", "tf3_rebake_checksum",
)


def trap_frequency_RAM_AM_science_3_experiment(self):
    """trap_frequency_RAM_AM_science_2_experiment plus the RAM re-record after a loader feedback re-run that moved
    amplitudes[1], and per-row RAM provenance (_trap_frequency_RAM_AM_3_host). Host entry point. Do not add @kernel."""
    _trap_frequency_RAM_AM_3_host(self, 1)


def trap_frequency_RAM_AM_holding_3_experiment(self):
    """trap_frequency_RAM_AM_holding_2_experiment plus the RAM re-record after a loader feedback re-run that moved
    amplitudes[2], and per-row RAM provenance (_trap_frequency_RAM_AM_3_host). Host entry point. Do not add @kernel."""
    _trap_frequency_RAM_AM_3_host(self, 2)


def _trap_frequency_RAM_AM_3_host(self, level):
    """Host part of trap_frequency_RAM_AM_{science,holding}_3_experiment (2026-12-05): _trap_frequency_RAM_AM_2_host
    (unchanged above; it and v1 describe the scan variables, the waveform and the per-point records) plus the ### TF3
    lines. v2 bakes the FORT RAM once per scan point from a0 = stabilizer_FORT.amplitudes[level] right after the point's
    feedback, but a loading attempt that reaches max_tries without an atom re-runs the feedback inside the loader, which
    can move amplitudes[level]: every later window of that point played words built from the old a0 (v2 counted those
    rows in tf_n_stale_rows_of_point). v3 re-records the RAM right after every loader feedback re-run that moved
    amplitudes[level] (load_until_atom_smooth_FORT_recycle_tf3: no atom is held there and the FORT RF is off) with the
    point's RAM-load sequence, so every window plays a waveform built from the latest feedback baseline; the stale count
    compares with the baseline the RAM holds (expected 0). No new ExperimentVariables; feedback stays enabled.
    Provenance, from kernel lists recorded once per point (no per-row RPC): per row (one list of n_measurements per
    point) tf3_row_baseline_of_point (the baseline the RAM held at the row's window entry),
    tf3_row_level_amplitude_of_point (amplitudes[level] there) and tf3_row_ram_version_of_point (re-records so far; 0 =
    the point-start load); per point tf3_n_rebakes_of_point, tf3_ram_amplitude_last_of_point and
    tf3_ram_checksum_of_point (of the point-start words); per re-record, flat and in order, tf3_rebake_point / _row /
    _feedback_count / _old_amplitude / _new_amplitude / _checksum (tf3_checksum_rule)."""
    f_target = float(self.f_Rigol_modulation)
    m = float(self.dummy_variable)
    t_mod = float(self.t_FORT_modulation)
    if not (math.isfinite(f_target) and 5e3 <= f_target <= 1e6):
        raise ValueError("f_Rigol_modulation is the modulation frequency in Hz: 5 kHz to 1 MHz.")
    if not (math.isfinite(m) and 0.0 < m <= 0.3):
        raise ValueError("dummy_variable is the RF amplitude modulation fraction m: 0 < m <= 0.3.")
    if not (math.isfinite(t_mod) and 50e-6 <= t_mod <= 0.1):
        raise ValueError("t_FORT_modulation is the modulation window in s: 50 us to 100 ms.")
    if not self.enable_laser_feedback:
        raise ValueError("enable_laser_feedback must be True (else the science and holding amplitudes are 0).")
    if level == 2 and not self.set_point_FORT_APD_holding > 0.0:
        raise ValueError("set_point_FORT_APD_holding must be > 0.")
    if self.n_measurements % TF_CONTROL_PERIOD != 0:
        raise ValueError("n_measurements must be a multiple of %d (one control per %d rows)."
                         % (TF_CONTROL_PERIOD, TF_CONTROL_PERIOD))
    if not str(getattr(self, "scan_variable1", None) or "f_Rigol_modulation").startswith("f_Rigol_modulation"):
        raise ValueError("Scan f_Rigol_modulation (the modulation frequency) as scan variable 1.")

    t_dds = 4.0 / float(self.dds_FORT.sysclk)
    P, Nm, M, f_act = tf_ram_plan(f_target, t_dds)
    table = tf_ram_table(P, Nm)
    n_periods = max(1, int(round(t_mod * f_act)))
    t_window = n_periods / f_act
    window_mu = int(round(t_window * 1e9)) - TF_EXIT_LEAD_MU
    if window_mu <= 0:
        raise ValueError("Modulation window shorter than the RAM exit.")

    ### v2: the check's strobe in RTIO mu (1 ns): T = one RAM table period (P modulation periods), the reads a whole number
    ### of periods apart, the window a whole number of periods (its exit lands TF_EXIT_LEAD_MU after the delay, as a row's)
    T_mu = int(round(Nm * M * t_dds * 1e9))
    ### every gap between successive reads >= TF2_STROBE_MIN_SPACING_MU, including the bin wrap 15 -> 0 (Ts - 15 T / 16)
    Ts_mu = -(-(TF2_STROBE_MIN_SPACING_MU + ((TF2_N_BINS - 1) * T_mu) // TF2_N_BINS) // T_mu) * T_mu
    offsets = [TF2_STROBE_LEAD_MU + j * Ts_mu + ((j % TF2_N_BINS) * T_mu) // TF2_N_BINS for j in range(TF2_N_STROBE)]
    W_mu = TF2_STROBE_LEAD_MU + TF2_N_STROBE * Ts_mu + TF2_STROBE_TAIL_MU + TF_EXIT_LEAD_MU
    W_mu = -(-W_mu // T_mu) * T_mu

    if not getattr(self, "_tf3_initialized", False):  ### TF3
        for key in (TF_POINT_DATASETS_HOST + TF_POINT_DATASETS_KERNEL + TF2_POINT_DATASETS_HOST  ### TF3
                    + TF2_POINT_DATASETS_KERNEL + TF3_POINT_DATASETS_KERNEL + TF3_REBAKE_DATASETS):  ### TF3
            self.set_dataset(key, [], broadcast=False, persist=False, archive=True)
        for key, value in (
            ("tf_code_version", TF3_CODE_VERSION),  ### TF3
            ("tf2_check_rule", "per scan point, no atom held, after the RAM load: APD at the science single tone "
             "(%d samples), [holding: step to amplitudes[2]], dwell, RAM entry on the modulated words as a row, %d Sampler "
             "reads at %d phase bins of the RAM table period (bin b = modulation phase P b / %d), exit to amplitudes[1] "
             "as a row, 1 ms, APD at the science single tone again (%d samples); nothing but Sampler events inside the "
             "window" % (TF2_N_APD_CHECK, TF2_N_STROBE, TF2_N_BINS, TF2_N_BINS, TF2_N_APD_CHECK)),
            ("tf_control_rule", "row i of a scan point is an unmodulated control iff i %% %d == %d"
             % (TF_CONTROL_PERIOD, TF_CONTROL_SLOT)),
            ("tf_waveform", "RAM words a0 (1 + m s_k): s_k = 0 for %d constant words at each end, sin(2 pi P (j + 1/2)"
             " / Nm) for the Nm modulated words; continuous recirculate at step M; f = P / (Nm M t_DDS); the"
             " control plays words 0..%d" % (TF_N_CONST_WORDS, TF_N_CONST_WORDS - 1)),
            ("tf_t_DDS_s", t_dds),
            ("tf_exit_lead_mu", TF_EXIT_LEAD_MU),
            ("tf_dwell_s", TF_DWELL_S),
            ("tf3_checksum_rule", "per RAM load (the point start and every re-record): chk = sum over k = 0..n-1 "  ### TF3
             "of (k + 1) u_k (int64), u_k = RAM word k as an unsigned 32-bit value = ASF_k << 18, ASF_k = "  ### TF3
             "round half away from zero of a (1 + m s_k) x 16383 (amplitude_to_ram as compiled), a = that "  ### TF3
             "load's baseline"),  ### TF3
            ("tf3_rebake_rule", "after every loader feedback re-run (max_tries without an atom) that moved "  ### TF3
             "stabilizer_FORT.amplitudes[level] away from the baseline the RAM holds: the point's RAM-load "  ### TF3
             "sequence at the new amplitude, RF off, no atom held; row i plays the RAM version "  ### TF3
             "tf3_row_ram_version_of_point[i] (0 = the point-start load)"),  ### TF3
            ("tf3_rebake_log_cap", TF3_REBAKE_LOG_CAP),  ### TF3
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)
        self._tf3_initialized = True  ### TF3
        self._tf3_points_done = 0  ### TF3: completed points = position of the next point in the *_of_point datasets
        self._tf3_n_rows = int(self.n_measurements)  ### TF3

    if int(self.n_measurements) != self._tf3_n_rows:  ### TF3: per-row records: one list of n_measurements per point
        raise ValueError("n_measurements must stay the same within a trap_frequency_RAM_AM v3 run.")  ### TF3
    # Private, run-local inputs to the kernel; not experiment variables.
    self._tf_level = int(level)
    self._tf_m = m
    self._tf_table = table
    self._tf_n_words = len(table)
    self._tf_step = int(M)
    self._tf_mod_start = TF_N_CONST_WORDS
    self._tf_mod_end = TF_N_CONST_WORDS + Nm - 1
    self._tf_ctrl_end = TF_N_CONST_WORDS - 1
    self._tf_window_mu = np.int64(window_mu)
    self._tf_dwell = TF_DWELL_S
    self._tf_ctrl_period = TF_CONTROL_PERIOD
    self._tf_ctrl_slot = TF_CONTROL_SLOT
    self._tf2_n_strobe = TF2_N_STROBE
    self._tf2_strobe_off_mu = np.array(offsets, dtype=np.int64)
    self._tf2_exit_at_mu = np.int64(W_mu - TF_EXIT_LEAD_MU)

    ### TF3: per-call kernel state and buffers (fresh lists every call: an underflow retry starts clean)
    self._tf3_a0 = 0.0  ### TF3
    self._tf3_n_rebake = 0  ### TF3
    self._tf3_point_index = self._tf3_points_done  ### TF3
    self._tf3_ram_amp = [0.0] * len(table)  ### TF3
    self._tf3_ram_words = [0] * len(table)  ### TF3
    self._tf3_row_baseline = [-1.0] * int(self.n_measurements)  ### TF3
    self._tf3_row_level_amplitude = [-1.0] * int(self.n_measurements)  ### TF3
    self._tf3_row_ram_version = [-1] * int(self.n_measurements)  ### TF3
    self._tf3_rb_cap = TF3_REBAKE_LOG_CAP  ### TF3
    self._tf3_rb_row = [-1] * TF3_REBAKE_LOG_CAP  ### TF3
    self._tf3_rb_feedback = [-1] * TF3_REBAKE_LOG_CAP  ### TF3
    self._tf3_rb_old = [0.0] * TF3_REBAKE_LOG_CAP  ### TF3
    self._tf3_rb_new = [0.0] * TF3_REBAKE_LOG_CAP  ### TF3
    self._tf3_rb_checksum = [np.int64(0)] * TF3_REBAKE_LOG_CAP  ### TF3
    _trap_frequency_RAM_AM_3_kernel(self)  ### TF3

    # Per-point records, after the kernel returned (an underflow retry appends nothing twice).
    for key, value in (
        ("tf_level_of_point", int(level)), ("tf_f_mod_target_Hz_of_point", f_target), ("tf_f_mod_Hz_of_point", f_act),
        ("tf_ram_periods_of_point", int(P)), ("tf_ram_mod_words_of_point", int(Nm)), ("tf_ram_step_of_point", int(M)),
        ("tf_ram_words_of_point", len(table)), ("tf_m_RF_of_point", m), ("tf_t_mod_requested_s_of_point", t_mod),
        ("tf_t_window_s_of_point", t_window), ("tf_n_periods_of_point", n_periods),
        ("tf2_strobe_period_mu_of_point", T_mu), ("tf2_strobe_spacing_mu_of_point", Ts_mu),
        ("tf2_check_window_mu_of_point", W_mu),
    ):
        self.append_to_dataset(key, value)
    self._tf3_points_done += 1  ### TF3: after a completed kernel only (an underflow retry keeps the index)


@kernel
def _trap_frequency_RAM_AM_3_kernel(self):
    """Kernel of trap_frequency_RAM_AM_{science,holding}_3_experiment; inputs from _trap_frequency_RAM_AM_3_host. The v2
    kernel line for line plus the ### TF3 lines: the checksum of the point-start words, self._tf3_a0 (the baseline the RAM
    holds; the loader copy's re-record updates it), the loader copy, the stale count against self._tf3_a0, the per-row
    provenance at the window entry and the per-point TF3 records."""
    self.core.reset()
    delay(1 * ms)
    self.require_D1_lock_to_advance = False  # override experiment variable

    ### this scan point's set points, written before the feedback (the stabilizer copied the stored ones at prepare,
    ### so an overridden set point would not reach the loop otherwise)
    self.stabilizer_FORT.set_points[1] = self.set_point_FORT_APD_science
    self.stabilizer_FORT.set_points[2] = self.set_point_FORT_APD_holding

    self.n_feedback_per_iteration = 2
    self.n_atom_loaded_per_iteration = 0

    delay(0.1 * ms)  ### necessary to avoid underflow
    ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
    self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
    delay(0.1 * ms)
    run_feedback_and_record_FORT_MM_power(self)
    delay(1 * ms)

    level = self._tf_level
    m = self._tf_m
    a0 = self.stabilizer_FORT.amplitudes[level]
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]
    if a0 <= 0.0:
        raise ValueError("The stabilized FORT amplitude at the modulation level is not positive.")
    if a0 * (1.0 + m) > self.stabilizer_FORT.max_ampl:
        raise ValueError("The RAM peak amplitude a0 (1 + m) exceeds the FORT max_ampl.")

    ### static FORT APD at a0, a0 (1 + m), a0 (1 - m) and dark (RF off, MOT AOMs on), 200 samples each: the local
    ### RF -> optical response that maps m to the optical modulation depth
    APD_buf = np.array([0.0] * 8)
    apd = [0.0, 0.0, 0.0, 0.0]
    for j in range(4):
        if j < 3:
            amp = a0
            if j == 1:
                amp = a0 * (1.0 + m)
            if j == 2:
                amp = a0 * (1.0 - m)
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=amp)
            self.dds_FORT.sw.on()
        else:
            self.dds_FORT.sw.off()
        delay(1 * ms)
        acc = 0.0
        for i in range(200):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            acc += APD_buf[6]
        apd[j] = acc / 200
    self.core.break_realtime()
    delay(1 * ms)

    ### RAM load with the FORT RF switched off: profile 7 holds the RAM range from this IO_UPDATE until the single
    ### tone below (read as a single tone it is ~0 amplitude). No atom is held at this point.
    n = self._tf_n_words
    ram_amp = [0.0] * n
    for i in range(n):
        ram_amp[i] = a0 * (1.0 + m * self._tf_table[i])
    ram_words = [0] * n
    self.dds_FORT.amplitude_to_ram(ram_amp, ram_words)
    chk = int64(0)  ### TF3: checksum of the words written (tf3_checksum_rule)
    for i in range(n):  ### TF3
        chk += int64(i + 1) * (int64((ram_words[i] >> 16) & 0xffff) * 65536  ### TF3
                               + int64(ram_words[i] & 0xffff))  ### TF3
    self.core.break_realtime()
    delay(1 * ms)
    self.dds_FORT.sw.off()
    self.dds_FORT.set_cfr1(ram_enable=0)
    self.dds_FORT.set_profile_ram(start=0, end=n - 1, step=self._tf_step, profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
    self.dds_FORT.cpld.io_update.pulse_mu(8)
    self.dds_FORT.write_ram(ram_words)
    self.core.break_realtime()  ### write_ram leaves <= 67 us of slack
    delay(1 * ms)
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)  ### single tone (loading)
    self.dds_FORT.sw.on()
    self._tf3_a0 = a0  ### TF3: the baseline the RAM holds from here on (the loader copy re-records and updates it)
    self._tf3_n_rebake = 0  ### TF3
    ### v2: no-atom check of the RAM path, once per point (no atom is held: the trap was dark during the RAM load).
    ### APD at the science single tone; [holding: the row's abrupt step]; the row's dwell and RAM entry on the modulated
    ### words; inside the window only Sampler reads (stroboscopic, 16 phase bins of the RAM table period); the row's exit
    ### to the science single tone; APD at the science single tone again. The finally block leaves the FORT DDS in single
    ### tone at loading with RAM off, as before this block, also when the check raised.
    bins = [0.0] * 16
    v_before = 0.0
    v_after = 0.0
    v_window = 0.0
    try:
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        self.dds_FORT.sw.on()
        delay(1 * ms)
        for i in range(TF2_N_APD_CHECK):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            v_before += APD_buf[6]
        v_before /= TF2_N_APD_CHECK

        if level == 2:
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
        delay(self._tf_dwell)
        self.dds_FORT.set_profile_ram(start=self._tf_mod_start, end=self._tf_mod_end, step=self._tf_step,
                                      profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
        self.dds_FORT.set_cfr1(ram_enable=1, ram_destination=RAM_DEST_ASF)
        self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)
        t_entry = now_mu()
        for j in range(self._tf2_n_strobe):
            at_mu(t_entry + self._tf2_strobe_off_mu[j])
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            bins[j % 16] += APD_buf[6]
            v_window += APD_buf[6]
        at_mu(t_entry + self._tf2_exit_at_mu)
        self.dds_FORT.set_cfr1(ram_enable=0)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

        delay(1 * ms)
        for i in range(TF2_N_APD_CHECK):
            if self.which_node == 'alice':
                self.sampler1.sample(APD_buf)
            elif self.which_node == 'bob':
                self.sampler0.sample(APD_buf)
            delay(0.1 * ms)
            v_after += APD_buf[6]
        v_after /= TF2_N_APD_CHECK
        v_window /= self._tf2_n_strobe
        for b in range(16):
            bins[b] /= self._tf2_n_strobe // 16
    finally:
        self.core.break_realtime()
        delay(1 * ms)
        self.dds_FORT.set_cfr1(ram_enable=0)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)  ### single tone (loading)
    delay(1 * ms)
    self.AllSPCMs_RO2 = 0  ### the trap was dark: the loader must not recycle
    delay(1 * ms)

    n_stale = 0
    first_stale = -1
    self.measurement = 0  # advances in end_measurement
    try:
        while self.measurement < self.n_measurements:
            delay(10 * ms)

            if self.advance_if_atom_in_first_shot:
                ### as atom_loading_2_experiment: keep a measurement only once the first shot saw an atom
                atom_confirmed = False
                confirm_tries = 0
                while (not atom_confirmed
                       and confirm_tries < self.max_loading_rounds):
                    confirm_tries += 1

                    load_until_atom_smooth_FORT_recycle_tf3(self)  ### TF3

                    delay(1 * ms)
                    first_shot(self)

                    if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                            > self.single_atom_threshold):
                        atom_confirmed = True
                    else:
                        self.AllSPCMs_RO2 = 0
                        self.core.break_realtime()

                self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
                self.core.break_realtime()

            else:
                load_until_atom_smooth_FORT_recycle_tf3(self)  ### TF3

                delay(1 * ms)
                first_shot(self)

            ### first_shot doesn't turn off the fiber AOMs
            self.dds_AOM_A1.sw.off()
            self.dds_AOM_A2.sw.off()
            self.dds_AOM_A3.sw.off()
            self.dds_AOM_A4.sw.off()
            delay(0.1 * ms)
            if not self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()

            is_control = (self.measurement % self._tf_ctrl_period) == self._tf_ctrl_slot
            if self.stabilizer_FORT.amplitudes[level] != self._tf3_a0:  ### TF3
                n_stale += 1
                if first_stale < 0:
                    first_stale = self.measurement
            ### TF3: per-row provenance at the window entry (kernel lists, recorded once per point)
            self._tf3_row_baseline[self.measurement] = self._tf3_a0  ### TF3
            self._tf3_row_level_amplitude[self.measurement] = self.stabilizer_FORT.amplitudes[level]  ### TF3
            self._tf3_row_ram_version[self.measurement] = self._tf3_n_rebake  ### TF3

            if level == 2:
                ### holding entry: abrupt step, as holding_echo_DD_MWRFm11_experiment
                self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[2])
            delay(self._tf_dwell)

            ### RAM entry: profile 7 = the modulated (or, for a control, the constant) word range, CFR1 RAM on with
            ### the ASF destination, FTW / POW registers = f_FORT / 0; the set's IO_UPDATE applies all three and the
            ### playback starts there
            if is_control:
                self.dds_FORT.set_profile_ram(start=0, end=self._tf_ctrl_end, step=self._tf_step, profile=7,
                                              mode=TF_RAM_MODE_CONT_RAMPUP)
            else:
                self.dds_FORT.set_profile_ram(start=self._tf_mod_start, end=self._tf_mod_end, step=self._tf_step,
                                              profile=7, mode=TF_RAM_MODE_CONT_RAMPUP)
            self.dds_FORT.set_cfr1(ram_enable=1, ram_destination=RAM_DEST_ASF)
            self.dds_FORT.set(frequency=self.f_FORT, ram_destination=RAM_DEST_ASF)
            delay_mu(self._tf_window_mu)
            ### RAM exit straight to the science single tone: CFR1 RAM off (buffered), then the profile 7 single tone;
            ### one IO_UPDATE applies both (for holding this is also the abrupt holding exit)
            self.dds_FORT.set_cfr1(ram_enable=0)
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

            if self.t_FORT_drop > 0:
                self.dds_FORT.sw.off()
                delay(self.t_FORT_drop)
                self.dds_FORT.sw.on()

            delay(self.t_delay_between_shots)
            second_shot(self)

            end_measurement(self)
    finally:
        ### leave the FORT DDS in single-tone mode, also when the loop raised
        self.core.break_realtime()
        delay(1 * ms)
        self.dds_FORT.set_cfr1(ram_enable=0)
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('tf_ram_amplitude_of_point', a0)
    self.append_to_dataset('tf_amplitude_loading_of_point', a_fb0)
    self.append_to_dataset('tf_amplitude_science_of_point', a_fb1)
    self.append_to_dataset('tf_amplitude_holding_of_point', a_fb2)
    self.append_to_dataset('tf_APD_V_of_point', apd[0])
    self.append_to_dataset('tf_APD_plus_V_of_point', apd[1])
    self.append_to_dataset('tf_APD_minus_V_of_point', apd[2])
    self.append_to_dataset('tf_APD_dark_V_of_point', apd[3])
    self.append_to_dataset('tf_n_stale_rows_of_point', n_stale)
    self.append_to_dataset('tf_first_stale_row_of_point', first_stale)
    self.append_to_dataset('tf2_APD_before_exit_V_of_point', v_before)
    self.append_to_dataset('tf2_APD_after_exit_V_of_point', v_after)
    self.append_to_dataset('tf2_APD_in_window_V_of_point', v_window)
    self.append_to_dataset('tf2_APD_bins_V_of_point', bins)
    self.append_to_dataset('tf3_n_rebakes_of_point', self._tf3_n_rebake)  ### TF3
    self.append_to_dataset('tf3_ram_amplitude_last_of_point', self._tf3_a0)  ### TF3
    self.append_to_dataset('tf3_ram_checksum_of_point', chk)  ### TF3
    self.append_to_dataset('tf3_row_baseline_of_point', self._tf3_row_baseline)  ### TF3
    self.append_to_dataset('tf3_row_level_amplitude_of_point', self._tf3_row_level_amplitude)  ### TF3
    self.append_to_dataset('tf3_row_ram_version_of_point', self._tf3_row_ram_version)  ### TF3
    for k in range(min(self._tf3_n_rebake, self._tf3_rb_cap)):  ### TF3
        self.append_to_dataset('tf3_rebake_point', self._tf3_point_index)  ### TF3
        self.append_to_dataset('tf3_rebake_row', self._tf3_rb_row[k])  ### TF3
        self.append_to_dataset('tf3_rebake_feedback_count', self._tf3_rb_feedback[k])  ### TF3
        self.append_to_dataset('tf3_rebake_old_amplitude', self._tf3_rb_old[k])  ### TF3
        self.append_to_dataset('tf3_rebake_new_amplitude', self._tf3_rb_new[k])  ### TF3
        self.append_to_dataset('tf3_rebake_checksum', self._tf3_rb_checksum[k])  ### TF3


@kernel
def load_until_atom_smooth_FORT_recycle_tf3(self):
    """
    TF3 COPY (trap frequency v3, 2026-12-05) of load_until_atom_smooth_FORT_recycle, called only by
    _trap_frequency_RAM_AM_3_kernel: identical except the ### TF3 lines, which re-record the FORT DDS RAM table right
    after the loader's feedback re-run whenever that re-run moved stabilizer_FORT.amplitudes[self._tf_level] away from
    the baseline the RAM holds (self._tf3_a0), with the point's RAM-load sequence. No atom is held there (this attempt
    found none in max_tries checks) and the stabilizer has left the FORT RF switched off; the re-record leaves the FORT
    as the feedback left it (single tone at the loading amplitude, RF off) and the loader's next lines switch it on.
    The original description follows.

    Based on load_MOT_and_FORT_until_atom_recycle but lowering FORT smoothly to Science set point instead of step function.

    Before attempting to load MOT and FORT, it checks if there is already an atom in the FORT. If not, then it turns on the MOT and FORT
    light at the same time and monitor SPCM0. Turn off the MOT as soon as an atom is trapped.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP

    :param self: the experiment instance
    :return:
    """

    ### First check if there is already an atom in the FORT based on RO2
    ### This will miss the first measurement of each iteration (except the first iteration)
    ### and results in the first RO1 to be less than threshold. But it is OK.
    delay(100 * us)
    if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.single_atom_threshold:
        atom_loaded = True

        # ### Lower the FORT to science setpoint
        # if self.which_node == 'alice':
        #     # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        # elif self.which_node == 'bob':
        #     self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude * self.p_FORT_RO)

        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            ### Set the coils to PGC setting
            self.zotino0.set_dac(
                [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                channels=self.coil_channels)
            delay(1 * ms)
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)

            self.dds_AOM_A1.sw.on()
            self.dds_AOM_A2.sw.on()
            self.dds_AOM_A3.sw.on()
            self.dds_AOM_A4.sw.on()
            delay(0.1 * ms)
            if self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()

            self.dds_cooling_DP.sw.on()  ### turn on cooling
            self.ttl_repump_switch.off()  ### turn on MOT RP
            delay(self.t_PGC_after_loading)  ### this is the PGC time
            self.dds_cooling_DP.sw.off()  ### turn off cooling
            self.ttl_repump_switch.on()  ### turn off MOT RP
        ###################################################
    else:
        atom_loaded = False

    ### load an atom if atom_loaded = False
    if not atom_loaded:

        if self.monitors_for_atom_loading:
            measure_Magnetometer(self)
            delay(1*ms)
            Sampler_test(self)
            delay(1*ms)
            measure_GRIN1(self)
            delay(1 * ms)

        ### Set the coils to MOT loading setting
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
            channels=self.coil_channels)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(1 * ms)

        self.dds_cooling_DP.sw.on()  ### turn on cooling
        self.ttl_repump_switch.off()  ### turn on MOT RP
        delay(0.1 * ms)

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()
        delay(0.1 * ms)

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()

        delay(1 * ms)
        self.zotino0.set_dac([3.5], self.UV_trig_channel)

        max_tries = 100  ### Maximum number of attempts before running the feedback
        atom_check_time = self.t_atom_check_time
        try_n = 0
        t_before_atom = now_mu() ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
        t_after_atom = now_mu()
        time_without_atom = 0.0

        AllSPCMs_atom_check_loaded = 0  ### for initilization
        AllSPCMs_atom_check_not_loaded = 0

        shim_tune_runs = 0

        while True:
            while not atom_loaded and try_n < max_tries:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

                AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                          self.ttl_SPCM1_counter.fetch_count() + \
                                          self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                          self.ttl_SPCM1_OtherNode_counter.fetch_count())

                try_n += 1

                ### To save only one photon counts of unloaded case for each loaded atom. Otherwise, the unloaded counts
                ### would overwhelm the dataset.
                if try_n == 1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

                if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                    delay(100 * us)  ### Needs a delay of about 100us or maybe less
                    atom_loaded = True
                    AllSPCMs_atom_check_loaded = AllSPCMs_atom_check


            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True) ### resetting time_without_atom when we load an atom
                t_after_atom = now_mu()

                ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_loaded)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
                delay(1 * ms)
                break  ### Exit the outer loop if an atom is loaded

            #### time_without_atom shows how long is passed from the previous atom loading. Calculated only when try_n > max_tries
            delay(0.1 * ms)
            t_no_atom = now_mu()
            time_without_atom = self.core.mu_to_seconds(t_no_atom - t_before_atom)
            self.set_dataset("time_without_atom", time_without_atom, broadcast=True)

            ### If max_tries reached and atom loading is too bad, run shim tuning.
            t_shim_tune_trigger = 10.0  # seconds
            max_shim_tune_runs = 3  # prevents infinite tuning loop

            if self.tune_shims_when_loading_is_bad and (time_without_atom > t_shim_tune_trigger) and (shim_tune_runs < max_shim_tune_runs):
                self.print_async("Atom loading is bad. Tuning X and Y shims.")
                tune_shims_for_atom_loading(self)
                shim_tune_runs += 1

                ### Shim tuning is host-heavy for the same reason; restore
                ### before going back round the loading loop.
                self.core.break_realtime()

                ### restart the loading attempt with the (possibly) improved shims
                try_n = 0
                t_before_atom = now_mu()
                delay(0.1 * ms)
                continue

            ### If max_tries reached and still no atom, run feedback
            if self.enable_laser_feedback:
                delay(0.1 * ms) ### necessary to avoid underflow

                ### NOT a DRTIO penalty. measure_drtio_event_cost (2026-09-10)
                ### showed master and satellite behave identically: both accept
                ### a 1 us lead and both underflow at 0.5 us. The slack is spent
                ### BEFORE this call -- the set_dataset RPC above and the loop's
                ### host-side work advance wall clock while the cursor stands
                ### still. The observed failure was 0.586 ms behind, ~500x past
                ### that floor, so no plausible delay() would have covered it.
                ### Nothing here is timing-critical (the loop has given up and
                ### feedback is wall-clock work), so restore the slack instead.
                self.core.break_realtime()

                # self.zotino0.set_dac([3.5], self.Osc_trig_channel)  ### for triggering oscilloscope
                # delay(0.1 * ms)
                # self.zotino0.set_dac([0.0], self.Osc_trig_channel)

                ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
                ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
                delay(0.1 * ms)
                run_feedback_and_record_FORT_MM_power(self, record_power = False)
                self.n_feedback_per_iteration += 1
                ### TF3: the re-run may have moved the stabilized amplitude of the modulation level. No atom is held
                ### TF3: here: this attempt found none in max_tries checks and the stabilizer left the FORT RF off.
                ### TF3: Re-record the RAM at the new level with the point's RAM-load sequence
                ### TF3: (_trap_frequency_RAM_AM_3_kernel), before the FORT is switched back on below.
                if self.stabilizer_FORT.amplitudes[self._tf_level] != self._tf3_a0:  ### TF3
                    a0 = self.stabilizer_FORT.amplitudes[self._tf_level]  ### TF3
                    m = self._tf_m  ### TF3
                    if a0 <= 0.0:  ### TF3
                        raise ValueError("The stabilized FORT amplitude at the modulation level is not positive.")  ### TF3
                    if a0 * (1.0 + m) > self.stabilizer_FORT.max_ampl:  ### TF3
                        raise ValueError("The RAM peak amplitude a0 (1 + m) exceeds the FORT max_ampl.")  ### TF3
                    n = self._tf_n_words  ### TF3
                    ram_amp = self._tf3_ram_amp  ### TF3: preallocated by the host (no list allocation inside this loop)
                    for i in range(n):  ### TF3
                        ram_amp[i] = a0 * (1.0 + m * self._tf_table[i])  ### TF3
                    ram_words = self._tf3_ram_words  ### TF3
                    self.dds_FORT.amplitude_to_ram(ram_amp, ram_words)  ### TF3
                    chk = int64(0)  ### TF3
                    for i in range(n):  ### TF3
                        chk += int64(i + 1) * (int64((ram_words[i] >> 16) & 0xffff) * 65536  ### TF3
                                               + int64(ram_words[i] & 0xffff))  ### TF3
                    self.core.break_realtime()  ### TF3
                    delay(1 * ms)  ### TF3
                    self.dds_FORT.sw.off()  ### TF3
                    self.dds_FORT.set_cfr1(ram_enable=0)  ### TF3
                    self.dds_FORT.set_profile_ram(start=0, end=n - 1, step=self._tf_step, profile=7,  ### TF3
                                                  mode=TF_RAM_MODE_CONT_RAMPUP)  ### TF3
                    self.dds_FORT.cpld.io_update.pulse_mu(8)  ### TF3
                    self.dds_FORT.write_ram(ram_words)  ### TF3
                    self.core.break_realtime()  ### TF3: write_ram leaves <= 67 us of slack
                    delay(1 * ms)  ### TF3
                    ### TF3: single tone at the loading amplitude, RF still off: the state the feedback left
                    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)  ### TF3
                    ### TF3: provenance in kernel lists (the kernel records them once per point)
                    k = self._tf3_n_rebake  ### TF3
                    if k < self._tf3_rb_cap:  ### TF3
                        self._tf3_rb_row[k] = self.measurement  ### TF3
                        self._tf3_rb_feedback[k] = self.n_feedback_per_iteration  ### TF3
                        self._tf3_rb_old[k] = self._tf3_a0  ### TF3
                        self._tf3_rb_new[k] = a0  ### TF3
                        self._tf3_rb_checksum[k] = chk  ### TF3
                    self._tf3_a0 = a0  ### TF3: the RAM now holds a0 (1 + m s_k)
                    self._tf3_n_rebake = k + 1  ### TF3
                # bug -- microwave dds and FORT are off after AOM feedback; not clear why yet. for now, just turn them back on
                self.dds_microwaves.sw.on()
                self.dds_FORT.sw.on()
                delay(0.1 * ms)

                try_n = 0

        ### The loading loop above drains a few us of slack per iteration:
        ### host RPCs advance wall clock while the timeline cursor does not
        ### (set_dataset(broadcast) measured at ~4 us through this master,
        ### plus print_async and the per-try CPU work), and nothing in the
        ### loop ever restores it. After a few hundred tries the deficit
        ### reaches milliseconds and the first RTIO event after the loop --
        ### this Zotino write, channel 33 -- is submitted in the past.
        ### Seen at -0.51 ms and -3.58 ms. The loop has just ended and
        ### nothing here is timing-critical, so restore the slack.
        self.core.break_realtime()

        self.zotino0.set_dac([0.0], self.UV_trig_channel)
        delay(100*us)

        ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(1 * ms)

        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling

        delay(1 * ms)
        delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate

        ### Lower the FORT to science setpoint
        FORT_ramp1_smoothstep(self, direction="down")
        # if self.which_node == 'alice':
        #     # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
        #     FORT_ramp1_smoothstep(self, direction="down")
        # elif self.which_node == 'bob':
        #     # self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude * self.p_FORT_RO)
        #     FORT_ramp1_smoothstep(self, direction="down")

        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)
            self.ttl_repump_switch.off()  ### turn on MOT RP
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            # delay(10 * us)
            if self.PGC_and_RO_with_on_chip_beams:
                self.dds_AOM_A5.sw.off()
                self.dds_AOM_A6.sw.off()
            delay(self.t_PGC_after_loading)  ### this is the PGC time
            self.ttl_repump_switch.on()  ### turn off MOT RP
            self.dds_cooling_DP.sw.off()  ### turn off cooling
        ###################################################

        ### I don't know what this SPCM0_FORT_science is used for. Set to 0 for now:
        self.SPCM0_FORT_science = 0
        # t_gate_end = self.ttl_SPCM0.gate_rising(self.t_SPCM_first_shot)
        # self.SPCM0_FORT_science = self.ttl_SPCM0.count(t_gate_end)

        ### saving the atom loading time for each loaded atom.
        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)
        delay(1 * ms)
        self.append_to_dataset("atom_loading_wall_clock", now_mu()) ### just to plot Atom_loading_time vs actual time in analysis
        self.n_atom_loaded_per_iteration += 1
        delay(10 * ms)


###############################################################################
### PGC3: Node2 cooling optimization, stage 1 (n2opt), 2026-12-06. 2D, weak-z and 3D PGC, each optimized on its own.
### Per row, the post-loading PGC runs one arm of a stage JSON (written by the n2opt driver at an empty schedule): the
### cooling-DP frequency and amplitude, the A1-A6 relative powers through calibrated per-point factor tables at the live
### feedback amplitudes, the z (A5/A6) and in-plane (A1-A4) RF switches and the PGC duration; all restored right after
### the PGC light-off. Endpoints (a) right after the PGC and (b) after the unchanged first readout; release-recapture
### rows, zero-release controls and background cells in seeded random blocks; every trial kept (no confirm loop).
### Upgrade note documentation/upgrade_notes/pgc3_cooling_optimization.md; plan C:/Users/QC/Documents/reports/
### 20261205_node2_cooling_optimization_plan/PLAN_v3_draft.md. The _pgc3_* pure functions and the shared PGC3_*
### constants are the n2opt spec's shared reference, verbatim (the driver and the analysis execute them from this file).
### Self-contained apart from the shared routines it calls (first_shot, second_shot, end_measurement, the feedback) and
### the deployed PGC2 constant it references.
###############################################################################
import hashlib  ### PGC3: the shared pure functions below use json and hashlib as module globals
import json  ### PGC3
PGC3_SCHEMA = "pgc3_stage_v1"
PGC3_NODE = "Node2"
PGC3_POINT_STRIDE = 100000
PGC3_MAX_POINT = 1000000
PGC3_TABLE_N = 31
PGC3_TABLE_CENTRE = 15
PGC3_TABLE_STEP = 0.01
PGC3_MARGIN_STEPS = 8
PGC3_F_DP_MIN_HZ = 114.0e6
PGC3_F_DP_MAX_HZ = 150.0e6
PGC3_DP_CAP_FRACTION = 0.95
PGC3_T_MIN_S = 0.5e-3
PGC3_T_MAX_S = 4.0e-3
PGC3_CAP_FRACTION = 0.9
PGC3_MAX_ARMS = 64
PGC3_MAX_CONDS = 96
PGC3_MAX_REPLICATES = 50
PGC3_BEAMS = ("A1", "A2", "A3", "A4", "A5", "A6")
PGC3_ENDPOINTS = ("a", "b")
PGC3_BRANCHES = ("fresh", "reused")
PGC3_CLASSES = ("ref", "zsent", "2D", "weakz", "3D", "zshared", "t", "diag")
PGC3_ALLOWED_RELEASE_US = (3.0, 4.0, 6.0, 8.5, 11.0, 14.0, 18.0, 23.0, 32.5, 50.0)
PGC3_BACKGROUND_US = 1000.0
PGC3_ROWS_PER_POINT_ALLOWED = (56, 112)
PGC3_CODE_VERSION = "20261206_pgc3_n2opt_v1"
PGC3_STAGE_PATH = "C:/Users/QC/Documents/reports/20261205_node2_cooling_optimization/stage/PGC3_STAGE.json"
### PGC3 timing (mu, 1 ns): every row's PGC light-off - light-on = the row's T (pgc3_light_of_row[14]); b_ro1_end is the
### hardware value (PGC2 RID 42768: 11342536 = 1032536 + 10310000, a 10,000,000 mu gate; the emulator floors 0.01 / 1e-9
### and reads 1 mu less); fresh_fort_step_to_pgc_light_on from the FORT step write's first RTIO event (aligned to 8 mu)
PGC3_TIMING_MU = {"a_release_start_minus_pgc_off": 33792, "a_a1a4_off_minus_pgc_off": 23792,
                  "b_release_start_minus_ro1_end": 20000, "b_ro1_light_on_minus_pgc_off": 1036304,
                  "b_ro1_end_minus_pgc_off": 11346304, "deployed_t_mu": 1000000, "fresh_fort_step_to_pgc_light_on": 15048,
                  "restore_group": 13792, "apply_shift_before_light_on": 2512, "shift_after_light_off": 3768}
PGC3_ROW_DATASETS = ("pgc3_cond_of_row", "pgc3_ctrl_of_row", "bt_release_mu_of_row", "bt_release_start_mu_of_row",
                     "bt_loads_of_row", "bt_level_amplitude_of_row", "pgc3_pgc_on_mu_of_row", "pgc3_pgc_off_mu_of_row",
                     "pgc3_ro1_end_mu_of_row", "pgc3_flag_of_row", "pgc3_timeouts_of_row", "pgc3_light_of_row")
PGC3_POINT_DATASETS_KERNEL = ("bt_amplitude_loading_of_point", "bt_amplitude_science_of_point",
                              "bt_amplitude_holding_of_point", "bt_APD_level_V_of_point", "bt_APD_dark_V_of_point",
                              "pgc3_live_amp_of_point", "pgc3_monitor_of_point")
PGC3_POINT_DATASETS_HOST = ("pgc3_point_of_point", "pgc3_a0_of_point", "pgc3_fcentre_of_point")
PGC3_FORBIDDEN_OVERRIDE_PREFIXES = PGC2_FORBIDDEN_OVERRIDE_PREFIXES


def _pgc3_canonical(obj):
    """Canonical JSON text (sorted keys, no spaces, ASCII) used for the design sha256."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def _pgc3_design_sha256(stage):
    """sha256 (hex) of the canonical design section: equal designs give equal schedules."""
    return hashlib.sha256(_pgc3_canonical(stage["design"]).encode("ascii")).hexdigest()


def _pgc3_point_split(point):
    """Point index P (dummy_variable) -> (stage_code, local point p). Refuses non-integers and out-of-range values."""
    x = float(point)
    if not (math.isfinite(x) and x == int(x) and 0 <= x < PGC3_MAX_POINT):
        raise ValueError("PGC3 point index must be an integer 0 <= P < %d, got %r" % (PGC3_MAX_POINT, point))
    code, local = divmod(int(x), PGC3_POINT_STRIDE)
    return code, local


def _pgc3_parse_stage(text, ref=None):
    """Parse and validate a stage JSON text. ref (the host passes it; the driver passes the stored-derived values):
    {"f_dp_hz": f_cooling_DP_PGC, "a_dp": ampl_cooling_DP_PGC, "a_dp_mot": ampl_cooling_DP_MOT,
     "t_ref_s": t_PGC_after_loading, "max_ampl": [6 floats, A1..A6]}; with ref None the ref-dependent checks are skipped
    (offline schema check). Returns the stage dict; raises ValueError listing every problem (never repairs)."""
    try:
        stage = json.loads(text)
    except ValueError as error:
        raise ValueError("PGC3 stage JSON does not parse: %s" % error)
    p = []

    def need(cond, msg):
        if not cond:
            p.append(msg)
        return bool(cond)

    def is_num(v):
        return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v))

    def is_int(v):
        return isinstance(v, int) and not isinstance(v, bool)

    if not need(isinstance(stage, dict), "top level is not an object"):
        raise ValueError("PGC3 stage refused: " + "; ".join(p))
    need(stage.get("schema") == PGC3_SCHEMA, "schema %r != %r" % (stage.get("schema"), PGC3_SCHEMA))
    need(stage.get("node") == PGC3_NODE, "node %r != %r" % (stage.get("node"), PGC3_NODE))
    need(isinstance(stage.get("stage_id"), str) and stage.get("stage_id"), "stage_id missing")
    need(is_int(stage.get("stage_code")) and 1 <= stage.get("stage_code", 0) <= 9, "stage_code must be an int 1..9")
    need(is_int(stage.get("revision")) and stage.get("revision", -1) >= 0, "revision must be an int >= 0")
    d = stage.get("design")
    cal = stage.get("calibration")
    if not need(isinstance(d, dict), "design missing") or not need(isinstance(cal, dict), "calibration missing"):
        raise ValueError("PGC3 stage refused: " + "; ".join(p))
    need(d.get("rows_per_point") in PGC3_ROWS_PER_POINT_ALLOWED, "rows_per_point must be one of %s" %
         (PGC3_ROWS_PER_POINT_ALLOWED,))
    need(is_int(d.get("seed")) and 0 <= d.get("seed", -1) < 2 ** 31, "seed must be an int 0 <= seed < 2**31")
    need(is_int(d.get("n_blocks_planned")) and d.get("n_blocks_planned", 0) >= 1, "n_blocks_planned must be an int >= 1")
    sets = cal.get("curve_sets")
    need(isinstance(sets, dict), "calibration.curve_sets missing")
    sets = sets if isinstance(sets, dict) else {}
    if ref is not None:
        ma = cal.get("max_ampl")
        need(isinstance(ma, list) and len(ma) == 6 and all(is_num(v) for v in ma) and
             all(abs(float(u) - float(v)) <= 1e-9 for u, v in zip(ma, ref["max_ampl"])),
             "calibration.max_ampl %r != the live channels' max_ampl %r" % (ma, list(ref["max_ampl"])))
    for sid, cs in sets.items():
        beams = cs.get("beams") if isinstance(cs, dict) else None
        if not need(isinstance(beams, dict), "curve set %s has no beams" % sid):
            continue
        for b, c in beams.items():
            if not need(b in PGC3_BEAMS and isinstance(c, dict), "curve set %s: bad beam entry %r" % (sid, b)):
                continue
            a, g = c.get("a"), c.get("g")
            ok = (isinstance(a, list) and isinstance(g, list) and len(a) == len(g) and len(a) >= 4 and
                  all(is_num(v) for v in a + g))
            if need(ok, "curve %s/%s: a and g must be equal-length numeric lists (>= 4 points)" % (sid, b)):
                need(all(y > x for x, y in zip(a, a[1:])) and float(a[0]) > 0.0,
                     "curve %s/%s: a must be positive and strictly increasing" % (sid, b))
                need(all(y > x for x, y in zip(g, g[1:])) and float(g[0]) > 0.0,
                     "curve %s/%s: g must be positive and strictly increasing" % (sid, b))
    rds = d.get("release_designs")
    need(isinstance(rds, dict) and rds, "release_designs missing")
    rds = rds if isinstance(rds, dict) else {}
    for rid, rd in rds.items():
        if not need(isinstance(rd, dict), "release design %s is not an object" % rid):
            continue
        rel, wts, nz = rd.get("release_us"), rd.get("release_weight"), rd.get("zero_per_replicate")
        need(isinstance(rel, list) and rel and all(is_num(t) and float(t) in PGC3_ALLOWED_RELEASE_US for t in rel) and
             len(set(float(t) for t in rel)) == len(rel),
             "release design %s: release_us must be distinct values of %s" % (rid, PGC3_ALLOWED_RELEASE_US))
        need(isinstance(wts, list) and isinstance(rel, list) and len(wts) == len(rel) and
             all(is_int(w) and 1 <= w <= 100 for w in wts), "release design %s: release_weight ints 1..100" % rid)
        need(is_int(nz) and 1 <= nz <= 100, "release design %s: zero_per_replicate int 1..100" % rid)
    bg = d.get("background")
    need(isinstance(bg, dict) and bg.get("window_us") == PGC3_BACKGROUND_US and is_int(bg.get("per_block")) and
         bg.get("per_block", -1) >= 0, "background must be {window_us: %.1f, per_block: int >= 0}" % PGC3_BACKGROUND_US)
    arms = d.get("arms")
    conds = d.get("conditions")
    need(isinstance(arms, list) and 1 <= len(arms) <= PGC3_MAX_ARMS, "arms: 1..%d entries" % PGC3_MAX_ARMS)
    need(isinstance(conds, list) and 1 <= len(conds) <= PGC3_MAX_CONDS, "conditions: 1..%d entries" % PGC3_MAX_CONDS)
    arms = arms if isinstance(arms, list) else []
    conds = conds if isinstance(conds, list) else []
    ids = [a.get("id") if isinstance(a, dict) else None for a in arms]
    need(all(isinstance(i, str) and i for i in ids) and len(set(ids)) == len(ids), "arm ids must be distinct strings")
    for a in arms:
        if not isinstance(a, dict):
            p.append("an arm is not an object")
            continue
        aid = a.get("id")
        need(a.get("class") in PGC3_CLASSES, "arm %s: class %r not in %s" % (aid, a.get("class"), PGC3_CLASSES))
        need(isinstance(a.get("inplane"), bool) and isinstance(a.get("z"), bool), "arm %s: inplane / z must be bools" % aid)
        dp = a.get("dp") if isinstance(a.get("dp"), dict) else {}
        if dp.get("mode") == "explicit":
            f = dp.get("f_hz")
            amp = dp.get("ampl") if isinstance(dp.get("ampl"), dict) else {}
            need(is_num(f) and PGC3_F_DP_MIN_HZ <= float(f) <= PGC3_F_DP_MAX_HZ,
                 "arm %s: f_hz %r outside [%.0f, %.0f]" % (aid, f, PGC3_F_DP_MIN_HZ, PGC3_F_DP_MAX_HZ))
            for brn in PGC3_BRANCHES:
                v = amp.get(brn)
                if need(is_num(v) and float(v) > 0.0, "arm %s: dp ampl %s missing or <= 0" % (aid, brn)) and ref is not None:
                    need(float(v) <= PGC3_DP_CAP_FRACTION * float(ref["a_dp_mot"]) + 1e-12,
                         "arm %s: dp ampl %s %.5f > %.2f x ampl_cooling_DP_MOT %.5f (P3 not approved)" %
                         (aid, brn, float(v), PGC3_DP_CAP_FRACTION, float(ref["a_dp_mot"])))
        else:
            need(dp.get("mode") == "deployed", "arm %s: dp.mode must be 'deployed' or 'explicit'" % aid)
        tp = a.get("t_pgc") if isinstance(a.get("t_pgc"), dict) else {}
        if tp.get("mode") == "explicit":
            need(is_num(tp.get("s")) and PGC3_T_MIN_S - 1e-12 <= float(tp.get("s")) <= PGC3_T_MAX_S + 1e-12,
                 "arm %s: t_pgc.s %r outside [%.4f, %.4f] s" % (aid, tp.get("s"), PGC3_T_MIN_S, PGC3_T_MAX_S))
        else:
            need(tp.get("mode") == "deployed", "arm %s: t_pgc.mode must be 'deployed' or 'explicit'" % aid)
        rho = a.get("rho") if isinstance(a.get("rho"), dict) else {}
        rho_ok = all(isinstance(rho.get(brn), list) and len(rho.get(brn)) == 6 and
                     all(is_num(v) and float(v) > 0.0 for v in rho.get(brn)) for brn in PGC3_BRANCHES)
        if not need(rho_ok, "arm %s: rho.fresh / rho.reused must be 6 positive numbers each" % aid):
            continue
        for brn in PGC3_BRANCHES:
            r = [float(v) for v in rho[brn]]
            if not a.get("z"):
                need(r[4] == 1.0 and r[5] == 1.0, "arm %s: z off needs rho A5 = A6 = 1.0 exactly (%s)" % (aid, brn))
            if not a.get("inplane"):
                need(r[:4] == [1.0] * 4, "arm %s: in-plane off needs rho A1-A4 = 1.0 exactly (%s)" % (aid, brn))
            for b in range(6):
                if r[b] != 1.0:
                    cs = sets.get(a.get("curve_set")) if isinstance(a.get("curve_set"), str) else None
                    beams = cs.get("beams") if isinstance(cs, dict) else None
                    need(isinstance(beams, dict) and PGC3_BEAMS[b] in beams,
                         "arm %s: rho %s %s = %.4f needs curve set %r with a curve for %s" %
                         (aid, brn, PGC3_BEAMS[b], r[b], a.get("curve_set"), PGC3_BEAMS[b]))
        if a.get("class") == "ref":
            need(dp.get("mode") == "deployed" and tp.get("mode") == "deployed" and a.get("inplane") is True and
                 a.get("z") is False and all(float(v) == 1.0 for brn in PGC3_BRANCHES for v in rho[brn]),
                 "arm %s: a 'ref' arm must be the deployed recipe exactly (deployed DP and T, rho 1, z off, in-plane on)" % aid)
    cids = [c.get("id") if isinstance(c, dict) else None for c in conds]
    need(all(isinstance(i, str) and i for i in cids) and len(set(cids)) == len(cids), "condition ids must be distinct strings")
    used = set()
    ref_used = False
    for c in conds:
        if not isinstance(c, dict):
            p.append("a condition is not an object")
            continue
        need(c.get("arm") in ids, "condition %s: unknown arm %r" % (c.get("id"), c.get("arm")))
        need(c.get("endpoint") in PGC3_ENDPOINTS, "condition %s: endpoint %r not in %s" % (c.get("id"), c.get("endpoint"),
                                                                                            PGC3_ENDPOINTS))
        need(c.get("release_design") in rds, "condition %s: unknown release design %r" % (c.get("id"),
                                                                                           c.get("release_design")))
        need(is_int(c.get("replicates_per_block")) and 1 <= c.get("replicates_per_block", 0) <= PGC3_MAX_REPLICATES,
             "condition %s: replicates_per_block int 1..%d" % (c.get("id"), PGC3_MAX_REPLICATES))
        used.add(c.get("arm"))
        if c.get("arm") in ids and arms[ids.index(c.get("arm"))].get("class") == "ref":
            ref_used = True
    need(set(ids) <= used, "every arm must be used by a condition; unused %s" % sorted(set(ids) - used))
    need(ref_used, "no condition uses a 'ref' arm (every stage interleaves the deployed reference)")
    if p:
        raise ValueError("PGC3 stage refused (never repaired): " + "; ".join(p))
    return stage


def _pgc3_block_rows(design, block):
    """The rows (cond index, ctrl, window_us) of block `block`, in their seeded random order. ctrl: 0 release, 1 zero-release
    control (FORT on through a window of the condition's release grid), 2 background cell (FORT off 1000 us)."""
    conds = design["conditions"]
    rds = design["release_designs"]
    nc = len(conds)
    rows = []
    for c, cd in enumerate(conds):
        rd = rds[cd["release_design"]]
        rel = [float(t) for t in rd["release_us"]]
        wts = [int(w) for w in rd["release_weight"]]
        nz = int(rd["zero_per_replicate"])
        n_rel = len(rel)
        for r in range(int(cd["replicates_per_block"])):
            for t, w in zip(rel, wts):
                for _ in range(w):
                    rows.append((c, 0, t))
            for k in range(nz):
                rows.append((c, 1, rel[(int(block) + c + r * nz + k) % n_rel]))
    for j in range(int(design["background"]["per_block"])):
        rows.append(((int(block) + j) % nc, 2, float(design["background"]["window_us"])))
    rng = np.random.RandomState((int(design["seed"]) + int(block)) % 4294967296)
    order = rng.permutation(len(rows))
    return [rows[int(i)] for i in order]


def _pgc3_block_size(design):
    """Rows per block (the same for every block)."""
    n = int(design["background"]["per_block"])
    for cd in design["conditions"]:
        rd = design["release_designs"][cd["release_design"]]
        n += int(cd["replicates_per_block"]) * (sum(int(w) for w in rd["release_weight"]) + int(rd["zero_per_replicate"]))
    return n


def _pgc3_schedule(design, point_local):
    """Rows of local point p: rows [p R, (p + 1) R) of the concatenation of blocks 0, 1, 2, ... (R = rows_per_point).
    Returns (cond, ctrl, window_us, block) lists of length R."""
    R = int(design["rows_per_point"])
    B = _pgc3_block_size(design)
    r0 = int(point_local) * R
    cache = {}
    out_c, out_t, out_w, out_b = [], [], [], []
    for r in range(r0, r0 + R):
        b, i = divmod(r, B)
        if b not in cache:
            cache[b] = _pgc3_block_rows(design, b)
        c, t, w = cache[b][i]
        out_c.append(int(c))
        out_t.append(int(t))
        out_w.append(float(w))
        out_b.append(int(b))
    return out_c, out_t, out_w, out_b


def _pgc3_arm_tables(stage, ref, ref_period):
    """Per-arm kernel lists from a validated stage and the deployed values (ref as in _pgc3_parse_stage):
    dp_f [NA] (Hz), dp_a [2 NA] (index br * NA + arm), z [NA] (0/1), ip [NA] (0/1), t_mu [NA] (int), cond_arm [NC],
    cond_ep [NC] (0 a, 1 b), t_ref_mu. The deployed DP / T values are the attributes themselves (byte-identical O)."""
    arms = stage["design"]["arms"]
    conds = stage["design"]["conditions"]
    na = len(arms)
    dp_f, dp_a, z, ip, t_mu = [], [0.0] * (2 * na), [], [], []
    t_ref_mu = int(round(float(ref["t_ref_s"]) / float(ref_period)))
    for k, a in enumerate(arms):
        if a["dp"]["mode"] == "deployed":
            dp_f.append(float(ref["f_dp_hz"]))
            dp_a[k] = float(ref["a_dp"])
            dp_a[na + k] = float(ref["a_dp"])
        else:
            dp_f.append(float(a["dp"]["f_hz"]))
            dp_a[k] = float(a["dp"]["ampl"]["fresh"])
            dp_a[na + k] = float(a["dp"]["ampl"]["reused"])
        z.append(1 if a["z"] else 0)
        ip.append(1 if a["inplane"] else 0)
        t_mu.append(t_ref_mu if a["t_pgc"]["mode"] == "deployed" else int(round(float(a["t_pgc"]["s"]) / float(ref_period))))
    idx = {a["id"]: k for k, a in enumerate(arms)}
    return {"dp_f": dp_f, "dp_a": dp_a, "z": z, "ip": ip, "t_mu": t_mu, "t_ref_mu": t_ref_mu,
            "cond_arm": [idx[c["arm"]] for c in conds],
            "cond_ep": [PGC3_ENDPOINTS.index(c["endpoint"]) for c in conds]}


def _pgc3_factor_tables(stage, a0, max_ampl):
    """Per-point factor tables at the host-known live amplitudes a0 (A1..A6). Returns (mode, tab, centre, problems):
    mode [2 NA 6] (0 identity = the live amplitude exactly, 1 table), tab [2 NA 6 31] (factor = target / live at
    live = a0 (1 + 0.01 (j - 15)); -1.0 = invalid: live or target outside the curve, or target > 0.9 max_ampl),
    centre [2 NA 6] (the j = 15 factor, 1.0 for identity), problems (non-empty = the host refuses the point: an entry
    within +-8 % of a0 is invalid). Index m = (br * NA + arm) * 6 + beam; table entry m * 31 + j."""
    arms = stage["design"]["arms"]
    sets = stage["calibration"]["curve_sets"]
    na = len(arms)
    n = PGC3_TABLE_N
    mode = [0] * (2 * na * 6)
    tab = [1.0] * (2 * na * 6 * n)
    centre = [1.0] * (2 * na * 6)
    problems = []
    jj = np.arange(n, dtype=float)
    for b in range(6):
        if not (math.isfinite(float(a0[b])) and float(a0[b]) > 0.0):
            problems.append("live amplitude %s = %r is not positive" % (PGC3_BEAMS[b], a0[b]))
    if problems:
        return mode, tab, centre, problems
    for br, brn in enumerate(PGC3_BRANCHES):
        for k, a in enumerate(arms):
            for b in range(6):
                rho = float(a["rho"][brn][b])
                m = (br * na + k) * 6 + b
                if rho == 1.0:
                    continue
                c = sets[a["curve_set"]]["beams"][PGC3_BEAMS[b]]
                ca = np.asarray(c["a"], dtype=float)
                cg = np.asarray(c["g"], dtype=float)
                cap = PGC3_CAP_FRACTION * float(max_ampl[b])
                live = float(a0[b]) * (1.0 + PGC3_TABLE_STEP * (jj - PGC3_TABLE_CENTRE))
                y = rho * np.interp(live, ca, cg)
                at = np.interp(y, cg, ca)
                ok = (live >= ca[0]) & (live <= ca[-1]) & (y >= cg[0]) & (y <= cg[-1]) & (at > 0.0) & (at <= cap)
                f = np.where(ok, at / live, -1.0)
                mode[m] = 1
                tab[m * n:(m + 1) * n] = [float(v) for v in f]
                centre[m] = float(f[PGC3_TABLE_CENTRE])
                lo, hi = PGC3_TABLE_CENTRE - PGC3_MARGIN_STEPS, PGC3_TABLE_CENTRE + PGC3_MARGIN_STEPS
                if not bool(np.all(ok[lo:hi + 1])):
                    problems.append("arm %s %s %s rho %.4f: outside the calibrated envelope or above 0.9 max_ampl for a "
                                    "live amplitude within +-%d %% of %.5f (never clamped)" %
                                    (a["id"], brn, PGC3_BEAMS[b], rho, PGC3_MARGIN_STEPS, float(a0[b])))
    return mode, tab, centre, problems


def _pgc3_row_factor(mode, tab, a0, m, live, beam):
    """Python replica of the kernel's per-row lookup (one beam): returns (amplitude, valid). The kernel helper
    _pgc3_row_light must compute exactly this (same formula, same order of operations)."""
    if mode[m] == 0:
        return live, True
    u = (live / a0[beam] - 1.0) * 100.0 + 15.0
    if u < 0.0 or u > 30.0:
        return live, False
    k = int(u)
    if k > 29:
        k = 29
    f0 = tab[m * 31 + k]
    f1 = tab[m * 31 + k + 1]
    if f0 < 0.0 or f1 < 0.0:
        return live, False
    return live * (f0 + (u - k) * (f1 - f0)), True


def _pgc3_rho_of(curve, a_applied, a_live):
    """Achieved relative power of one beam (quasi-static, at the curve's DP setting): g(applied) / g(live)."""
    ca = np.asarray(curve["a"], dtype=float)
    cg = np.asarray(curve["g"], dtype=float)
    return float(np.interp(float(a_applied), ca, cg) / np.interp(float(a_live), ca, cg))


def science_PGC3_cooling_experiment(self):
    """
    Host entry point (no @kernel): Node2 cooling optimization, stage 1 (n2opt), PGC3. Scan dummy_variable over the point
    indices P = stage_code x 100000 + local point (scan variable 1; n_measurements = the stage JSON's rows_per_point).
    The stage JSON at PGC3_STAGE_PATH (written by the n2opt driver while the schedule is empty) defines the arms, the
    conditions, the release designs and the calibration; it is read once per run.
    """
    _pgc3_host(self)


def _pgc3_host(self):
    """Host part (no new ExperimentVariables, nothing persisted): Node2 only; the refusals; the stage JSON read once at the
    run's first point and kept in memory (a GVS-retried first attempt re-parses the same text and re-creates the lists);
    run-local datasets and constants at the first point; per point the schedule, the factor tables at the live feedback
    amplitudes (a problem is written to pgc3_refusal and refused, never clamped), the kernel lists, the kernel and the
    host point records."""
    if getattr(self, "which_node", None) != "bob":
        raise ValueError("The PGC3 runs are Node2 only (which_node 'bob').")
    if not str(getattr(self, "scan_variable1", None) or "dummy_variable").startswith("dummy_variable"):
        raise ValueError("Scan dummy_variable (the point index P = stage_code x 100000 + local point) as scan variable 1.")
    if getattr(self, "scan_variable2", None) is not None:
        raise ValueError("No second scan variable in the PGC3 runs.")
    if not self.enable_laser_feedback:
        raise ValueError("enable_laser_feedback must be True (the factor tables follow the feedback amplitudes).")
    if not (self.do_PGC_after_loading and self.PGC_and_RO_with_on_chip_beams):
        raise ValueError("do_PGC_after_loading and PGC_and_RO_with_on_chip_beams must both be True (z light only inside the "
                         "PGC window of z arms; RO1, RO2 and loading as deployed).")
    if self.use_chopped_readout:
        raise ValueError("use_chopped_readout must be False (the first shot uses the gated readout).")
    if self.t_recooling_after_first_shot != 0:
        raise ValueError("t_recooling_after_first_shot must be 0 (nothing may sit between the first shot and the release).")
    if getattr(self, "monitor_magnetometer_in_end_measurement", False):
        raise ValueError("monitor_magnetometer_in_end_measurement must be False (it would add ~223 ms per row).")
    bad = sorted(k for k in (getattr(self, "authoritative_overrides", None) or {})
                 if k.startswith(PGC3_FORBIDDEN_OVERRIDE_PREFIXES))
    if bad:
        raise ValueError("FORT, plates, PGC, readout, loading, coil and beam settings stay at their stored values; remove "
                         + str(bad))
    code, local = _pgc3_point_split(self.dummy_variable)
    point = code * PGC3_POINT_STRIDE + local

    first = not getattr(self, "_pgc3_initialized", False)
    if first:
        if getattr(self, "_pgc3_stage_text", None) is None:
            with open(PGC3_STAGE_PATH, encoding="utf-8") as fh:      # universal newlines: the driver's text sha256
                self._pgc3_stage_text = fh.read()
        ref = {"f_dp_hz": self.f_cooling_DP_PGC, "a_dp": self.ampl_cooling_DP_PGC, "a_dp_mot": self.ampl_cooling_DP_MOT,
               "t_ref_s": self.t_PGC_after_loading,
               "max_ampl": [float(getattr(self, "stabilizer_AOM_A%d" % k).max_ampl) for k in range(1, 7)]}
        self._pgc3_stage = _pgc3_parse_stage(self._pgc3_stage_text, ref)
        self._pgc3_ref = ref
    stage = self._pgc3_stage
    ref = self._pgc3_ref
    text = self._pgc3_stage_text
    design = stage["design"]
    if self.n_measurements != design["rows_per_point"]:
        raise ValueError("n_measurements must equal the stage's rows_per_point %d (got %r)."
                         % (design["rows_per_point"], self.n_measurements))
    if code != stage["stage_code"]:
        raise ValueError("point index %d belongs to stage code %d, but the stage file is %s (code %d): refused (a stale "
                         "stage file never runs under another stage's points)."
                         % (point, code, stage["stage_id"], stage["stage_code"]))
    arm_t = _pgc3_arm_tables(stage, ref, self.core.ref_period)

    if first:
        for key in PGC3_ROW_DATASETS + PGC3_POINT_DATASETS_KERNEL + PGC3_POINT_DATASETS_HOST:
            self.set_dataset(key, [], broadcast=False, persist=False, archive=True)
        for key, value in (
            ("pgc3_code_version", PGC3_CODE_VERSION),
            ("pgc3_stage_json", text),
            ("pgc3_stage_sha256", hashlib.sha256(text.encode("utf-8")).hexdigest()),
            ("pgc3_design_sha256", _pgc3_design_sha256(stage)),
            ("pgc3_stage_id", str(stage["stage_id"])),
            ("pgc3_stage_code", int(stage["stage_code"])),
            ("pgc3_revision", int(stage["revision"])),
            ("pgc3_conditions", [str(c["id"]) for c in design["conditions"]]),
            ("pgc3_cond_arm", [int(v) for v in arm_t["cond_arm"]]),
            ("pgc3_cond_endpoint", [int(v) for v in arm_t["cond_ep"]]),
            ("pgc3_arm_ids", [str(a["id"]) for a in design["arms"]]),
            ("pgc3_arm_dp_f_hz", [float(v) for v in arm_t["dp_f"]]),
            ("pgc3_arm_dp_ampl", [float(v) for v in arm_t["dp_a"]]),
            ("pgc3_arm_z", [int(v) for v in arm_t["z"]]),
            ("pgc3_arm_inplane", [int(v) for v in arm_t["ip"]]),
            ("pgc3_arm_t_mu", [int(v) for v in arm_t["t_mu"]]),
            ("pgc3_t_ref_mu", int(arm_t["t_ref_mu"])),
            ("pgc3_ref_dp", [float(ref["f_dp_hz"]), float(ref["a_dp"])]),
            ("pgc3_timing_mu", json.dumps(PGC3_TIMING_MU, sort_keys=True)),
            ("pgc3_endpoints", "(a) released inside the PGC3 loader copy: A1-A4 RF off 23.792 us and the FORT RF off "
             "33.792 us after the PGC light-off (no first shot, no other light; RO1 recorded -1); (b) the unchanged first "
             "shot (recorded, never gating; RO1 light-on 1036.304 us after the PGC light-off), then A1-A4 off 20 us and "
             "the FORT RF off 30.000 us after its light-off (release start = first-shot end stamp + 20000 mu); every row: "
             "PGC light-off - light-on = the row's T in mu; recapture and second shot by the bt science path in every "
             "row. Timing constants: pgc3_timing_mu"),
            ("pgc3_rows_rule", "per stage block: for each condition (list order) and replicate, release_weight[t] release "
             "rows at each release time t and zero_per_replicate zero-release controls (FORT on through a window of the "
             "condition's release grid, cycling), then per_block background cells (FORT off 1000 us), in a random order "
             "seeded by seed + block (np.random.RandomState); the row stream is blocks 0, 1, 2, ...; point P = stage_code "
             "x 100000 + p takes rows [R p, R (p + 1)), R = rows_per_point. ctrl codes 0 release, 1 zero-release control, "
             "2 background. bt_release_mu_of_row is the row's window for every row (controls and background cells "
             "included); bt_control_of_row and bt_gate_of_row are not written; key every analysis on pgc3_cond_of_row / "
             "pgc3_ctrl_of_row. A row with pgc3_flag_of_row bit 0 set ran the deployed recipe (its live amplitude left "
             "the factor table's valid range): exclude it from its arm"),
            ("pgc3_window", "the row's PGC light is applied right after the post-loading PGC cooling-DP write (the DP "
             "frequency and amplitude; A1-A6 at the live feedback amplitude x the per-point factor table interpolated at "
             "the row's live amplitude, or the live amplitude exactly; A1-A4 RF per the arm's in-plane switch; A5/A6 RF "
             "per its z switch; the PGC duration T) and restored right after the PGC light-off (A5/A6 RF off at the "
             "light-off; the DP back to f_cooling_DP_PGC / ampl_cooling_DP_PGC; A1-A6 back to the live feedback "
             "amplitudes; A1-A4 RF on), in both loader branches; every other stage (loading, RO1, RO2, feedback) at the "
             "deployed values. The uniform +2.512 us before the light-on (two more amplitude writes) and +3.768 us after "
             "the light-off (the DP and A5/A6 restore writes) apply to every arm, the reference included. The MOT repump "
             "is mixed into the cooling light upstream of the fiber AOMs (inferred), so the A1-A6 targets scale each "
             "beam's repump during the PGC while the DP knobs do not: G changes the cooling / repump ratio, and the "
             "repump window lengthens with T"),
        ):
            self.set_dataset(key, value, broadcast=False, persist=False, archive=True)

    cond_s, ctrl_s, win_us, blk_s = _pgc3_schedule(design, local)
    self._pgc3_sched_cond = [int(v) for v in cond_s]
    self._pgc3_sched_ctrl = [int(v) for v in ctrl_s]
    self._pgc3_sched_window_mu = [np.int64(int(round(w * 1e-6 / self.core.ref_period))) for w in win_us]
    self._bt_release_mu = np.int64(self._pgc3_sched_window_mu[0])

    a0 = [float(getattr(self, "stabilizer_AOM_A%d" % k).amplitude) for k in range(1, 7)]
    max_ampl = [float(getattr(self, "stabilizer_AOM_A%d" % k).max_ampl) for k in range(1, 7)]
    mode, tab, centre, problems = _pgc3_factor_tables(stage, a0, max_ampl)
    if problems:
        msg = ("PGC3 point %d refused (never clamped) at the live amplitudes %s: %s"
               % (point, ["%.5f" % v for v in a0], "; ".join(problems)))
        self.set_dataset("pgc3_refusal", msg, broadcast=False, persist=False, archive=True)
        raise ValueError(msg)

    na = len(design["arms"])
    self._pgc3_n_arms = na
    self._pgc3_cond_arm = [int(v) for v in arm_t["cond_arm"]]
    self._pgc3_cond_ep = [int(v) for v in arm_t["cond_ep"]]
    self._pgc3_dp_f = [float(v) for v in arm_t["dp_f"]]
    self._pgc3_dp_a = [float(v) for v in arm_t["dp_a"]]
    ### numpy bools: the ARTIQ 7 embedding types a list of Python bools as a list of int32 (fast_quote_list tests int first)
    self._pgc3_z = [np.bool_(v) for v in arm_t["z"]]
    self._pgc3_ip = [np.bool_(v) for v in arm_t["ip"]]
    self._pgc3_t_mu = [np.int64(v) for v in arm_t["t_mu"]]
    self._pgc3_t_ref_mu = np.int64(arm_t["t_ref_mu"])
    self._pgc3_mode = [int(v) for v in mode]
    self._pgc3_tab = [float(v) for v in tab]
    self._pgc3_a0 = [float(v) for v in a0]
    self._pgc3_ref_f = float(ref["f_dp_hz"])
    self._pgc3_ref_a = float(ref["a_dp"])
    ### row state written by _pgc3_row_light / the loader / the kernel (typed here for the compiler)
    self._pgc3_row_f = 0.0
    self._pgc3_row_a = 0.0
    self._pgc3_row_z = False
    self._pgc3_row_ip = False
    self._pgc3_row_t = np.int64(0)
    self._pgc3_row_flag = 0
    self._pgc3_l1, self._pgc3_l2, self._pgc3_l3, self._pgc3_l4, self._pgc3_l5, self._pgc3_l6 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    self._pgc3_a1, self._pgc3_a2, self._pgc3_a3, self._pgc3_a4, self._pgc3_a5, self._pgc3_a6 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    self._pgc3_t_pgc_on = np.int64(0)
    self._pgc3_t_pgc_off = np.int64(0)
    self._pgc3_t_release = np.int64(0)
    self._pgc3_t_ro1_end = np.int64(0)

    ### explicit 0.9 x max_ampl re-check of every table entry the kernel may apply (guaranteed by the tables; refused,
    ### never clamped)
    for m, md in enumerate(self._pgc3_mode):
        if md == 0:
            continue
        b = m % 6
        for jj in range(PGC3_TABLE_N):
            f = self._pgc3_tab[m * PGC3_TABLE_N + jj]
            live = a0[b] * (1.0 + PGC3_TABLE_STEP * (jj - PGC3_TABLE_CENTRE))
            if f >= 0.0 and f * live > PGC3_CAP_FRACTION * max_ampl[b] + 1e-12:
                raise ValueError("PGC3: table entry m %d j %d gives %s amplitude %.5f > %.2f x max_ampl %.5f (refused, never "
                                 "clamped)" % (m, jj, PGC3_BEAMS[b], f * live, PGC3_CAP_FRACTION, max_ampl[b]))

    _pgc3_kernel(self)
    self._pgc3_initialized = True  ### only after a completed kernel call: a GVS-retried first attempt re-creates the lists

    for key, value in (("pgc3_point_of_point", point), ("pgc3_a0_of_point", [float(v) for v in a0]),
                       ("pgc3_fcentre_of_point", [float(v) for v in centre])):
        self.append_to_dataset(key, value)


@kernel
def _pgc3_row_light(self, arm, br):
    """
    PGC3 ROW LIGHT (CPU only, no RTIO event; SPEC section 2.5): this row's PGC light for arm `arm` and branch `br`
    (0 fresh, 1 reused), computed per beam exactly as _pgc3_row_factor (same formula, same order of operations) at the
    live feedback amplitudes read now (so a loading-timeout feedback in the same loader call is followed). Identity beams
    (mode 0) take the live amplitude exactly. When any beam is invalid (live outside the table's range, or an invalid
    entry) the whole row reverts to the deployed recipe (deployed DP and T, live A1-A6, z off, in-plane on) and the row
    flag is 1. Stores the live and applied A1-A6 amplitudes and the row's DP, T, z and in-plane values.
    """
    na = self._pgc3_n_arms
    live = [self.stabilizer_AOM_A1.amplitude, self.stabilizer_AOM_A2.amplitude, self.stabilizer_AOM_A3.amplitude,
            self.stabilizer_AOM_A4.amplitude, self.stabilizer_AOM_A5.amplitude, self.stabilizer_AOM_A6.amplitude]
    amp = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    valid = True
    for b in range(6):
        m = (br * na + arm) * 6 + b
        amp[b] = live[b]
        if self._pgc3_mode[m] != 0:
            u = (live[b] / self._pgc3_a0[b] - 1.0) * 100.0 + 15.0
            if u < 0.0 or u > 30.0:
                valid = False
            else:
                k = int(u)
                if k > 29:
                    k = 29
                f0 = self._pgc3_tab[m * 31 + k]
                f1 = self._pgc3_tab[m * 31 + k + 1]
                if f0 < 0.0 or f1 < 0.0:
                    valid = False
                else:
                    amp[b] = live[b] * (f0 + (u - float(k)) * (f1 - f0))
    if valid:
        self._pgc3_row_f = self._pgc3_dp_f[arm]
        self._pgc3_row_a = self._pgc3_dp_a[br * na + arm]
        self._pgc3_row_z = self._pgc3_z[arm]
        self._pgc3_row_ip = self._pgc3_ip[arm]
        self._pgc3_row_t = self._pgc3_t_mu[arm]
        self._pgc3_row_flag = 0
    else:
        self._pgc3_row_f = self._pgc3_ref_f
        self._pgc3_row_a = self._pgc3_ref_a
        self._pgc3_row_z = False
        self._pgc3_row_ip = True
        self._pgc3_row_t = self._pgc3_t_ref_mu
        self._pgc3_row_flag = 1
        for b in range(6):
            amp[b] = live[b]
    self._pgc3_l1 = live[0]
    self._pgc3_l2 = live[1]
    self._pgc3_l3 = live[2]
    self._pgc3_l4 = live[3]
    self._pgc3_l5 = live[4]
    self._pgc3_l6 = live[5]
    self._pgc3_a1 = amp[0]
    self._pgc3_a2 = amp[1]
    self._pgc3_a3 = amp[2]
    self._pgc3_a4 = amp[3]
    self._pgc3_a5 = amp[4]
    self._pgc3_a6 = amp[5]


@kernel
def load_MOT_and_FORT_until_atom_recycle_pgc3(self, arm, rel_a, ctrl):
    """
    PGC3 COPY (Node2 cooling optimization, stage 1, 2026-12-06) of load_MOT_and_FORT_until_atom_recycle_pgc2:
    identical except the ### PGC3 statements in the two PGC blocks (SPEC section 2.3): _pgc3_row_light (CPU only)
    computes the row's PGC light for its arm and branch (0 fresh, 1 reused); the PGC cooling-DP write takes the row's
    DP frequency and amplitude (the deployed values for the reference arms); A1-A6 take the row's applied amplitudes
    (live feedback amplitude x the per-point factor table interpolated at the live amplitude, or the live amplitude
    exactly); A1-A4 RF follow the arm's in-plane switch and A5/A6 RF its z switch inside the PGC window only; the PGC
    time is the arm's T; the light-on and light-off instants are recorded (CPU only); right after the light-off
    A5/A6 RF go off, the DP returns to f_cooling_DP_PGC / ampl_cooling_DP_PGC, A1-A6 return to the live feedback
    amplitudes and A1-A4 RF go back on (the deployed post-PGC state), before the arm-(a) slot. Nothing outside the
    PGC light window changes; the stabilizer is never written, so nothing can persist. The PGC2 COPY it derives
    from reads:
    PGC2 COPY (Node2 2 x 2 PGC vs first readout, 2026-12-05) of load_MOT_and_FORT_until_atom_recycle_pgcb: identical
    except the ### PGC2 lines: the PGC light-off instant is recorded (CPU only); in both PGC blocks the arm-(a)
    release slot follows the restore group when rel_a is True (ctrl: zero-release control, FORT left on); the fresh
    branch's post-PGC records sit before the MOT-dissipation wait, without their slack delays, so the loader returns
    right after the PGC block in both branches. The PGCB COPY it derives from reads:
    PGCB COPY (Node2 PGC beam balance, 2026-12-05) of load_MOT_and_FORT_until_atom_recycle: identical except the ### PGCB
    lines in the two PGC blocks, which set the fiber AOMs A1-A4 to (live feedback amplitude x f1..f4) right after the PGC
    cooling-DP set and back to the live feedback amplitudes right after the PGC light-off. Nothing outside the PGC light
    window changes; the stabilizer itself is never written, so nothing can persist.

    Before attempting to load MOT and FORT, it checks if there is already an atom in the FORT. If not, then it turns on the MOT and FORT
    light at the same time and monitor SPCM0. Turn off the MOT as soon as an atom is trapped.

    Turns ON the following at the beginning:
        FORT AOM
        Cooling DP
        All fiber AOMs
        MOT RP

    Leaves the following OFF at the end:
        Cooling DP
        MOT RP

    :param self: the experiment instance
    :return:
    """

    ### First check if there is already an atom in the FORT based on RO2
    delay(100 * us)
    if self.measurement > 0:
        if self.AllSPCMs_RO2/self.t_SPCM_second_shot > self.single_atom_threshold:
            atom_loaded = True

            ### Lower the FORT to science setpoint
            self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])

            ###########  PGC on the trapped atom  #############
            if self.do_PGC_after_loading:
                _pgc3_row_light(self, arm, 1)  ### PGC3 NEW (CPU only, no RTIO event): this row's PGC light; branch 1 = reused
                ### Set the coils to PGC setting
                self.zotino0.set_dac(
                    [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
                    channels=self.coil_channels)
                delay(0.4 * ms)
                ### set the cooling DP AOM to the PGC settings
                self.dds_cooling_DP.set(frequency=self._pgc3_row_f, amplitude=self._pgc3_row_a)  ### PGC3 REPLACES the PGC DP set: the row's DP (the deployed values for the reference arms)
                ### PGCB: this PGC's fiber-AOM amplitudes = the live feedback amplitude x factor (1.0 = original); the
                ### cooling DP is still off, so no light reaches the atom while they change
                self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self._pgc3_a1)  ### PGC3 REPLACES (the row's applied amplitude)
                self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self._pgc3_a2)  ### PGC3 REPLACES (the row's applied amplitude)
                self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self._pgc3_a3)  ### PGC3 REPLACES (the row's applied amplitude)
                self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self._pgc3_a4)  ### PGC3 REPLACES (the row's applied amplitude)
                ### PGC3: the z pair's amplitudes for this PGC (the live amplitude exactly unless a z arm); the cooling DP is still off
                self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self._pgc3_a5)  ### PGC3 NEW (+1.256 us)
                self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self._pgc3_a6)  ### PGC3 NEW (+1.256 us)
                delay(5 * us)  ### PGCB

                self.dds_AOM_A1.sw.set_o(self._pgc3_row_ip)  ### PGC3 REPLACES sw.on() (same instant; off only in in-plane-off diagnostic arms)
                self.dds_AOM_A2.sw.set_o(self._pgc3_row_ip)  ### PGC3 REPLACES sw.on() (same instant; off only in in-plane-off diagnostic arms)
                self.dds_AOM_A3.sw.set_o(self._pgc3_row_ip)  ### PGC3 REPLACES sw.on() (same instant; off only in in-plane-off diagnostic arms)
                self.dds_AOM_A4.sw.set_o(self._pgc3_row_ip)  ### PGC3 REPLACES sw.on() (same instant; off only in in-plane-off diagnostic arms)
                delay(0.1 * ms)
                self.dds_AOM_A5.sw.set_o(self._pgc3_row_z)  ### PGC3 REPLACES the flag-False sw.on() pair: z RF on in z arms only
                self.dds_AOM_A6.sw.set_o(self._pgc3_row_z)  ### PGC3 REPLACES (with the line above)

                self.dds_cooling_DP.sw.on()  ### turn on cooling
                self._pgc3_t_pgc_on = now_mu()  ### PGC3 NEW (CPU only): the PGC light-on instant
                self.ttl_repump_switch.off()  ### turn on MOT RP
                delay_mu(self._pgc3_row_t)  ### PGC3 REPLACES delay(self.t_PGC_after_loading): the arm's PGC time (mu)
                self.dds_cooling_DP.sw.off()  ### turn off cooling
                self.ttl_repump_switch.on()  ### turn off MOT RP
                self.dds_AOM_A5.sw.off()  ### PGC3 NEW (same instant): z RF off with the PGC light
                self.dds_AOM_A6.sw.off()  ### PGC3 NEW (same instant)
                self._pgc3_t_pgc_off = now_mu()  ### PGC3 REPLACES the _pgc2 stamp (CPU only): the PGC light-off instant
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)  ### PGC3 NEW: the DP back to the deployed post-PGC setting
                ### PGCB: back to the live feedback amplitudes before anything else (the light is off)
                self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
                self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
                self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)
                self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)
                self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)  ### PGC3 NEW restore (live feedback amplitude)
                self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)  ### PGC3 NEW restore (live feedback amplitude)
                delay(5 * us)  ### PGCB
                self.dds_AOM_A1.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
                self.dds_AOM_A2.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
                self.dds_AOM_A3.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
                self.dds_AOM_A4.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
                ### PGC2: arm (a) release slot, right after the PGC light-off and the restore group; no readout, check or light
                ### PGC2: before it. A1-A4 closed as at the bt release; FORT RF off for this row's window (the DDS keeps the science
                ### PGC2: amplitude); a zero-release control waits the same window with the FORT on.
                if rel_a:  ### PGC2
                    delay(10 * us)  ### PGC2
                    self.dds_AOM_A1.sw.off()  ### PGC2
                    self.dds_AOM_A2.sw.off()  ### PGC2
                    self.dds_AOM_A3.sw.off()  ### PGC2
                    self.dds_AOM_A4.sw.off()  ### PGC2
                    delay(10 * us)  ### PGC2
                    self._pgc3_t_release = now_mu()  ### PGC3 REPLACES the _pgc2 stamp (CPU only)
                    if not ctrl:  ### PGC2
                        self.dds_FORT.sw.off()  ### PGC2
                    delay_mu(self._bt_release_mu)  ### PGC2
                    if not ctrl:  ### PGC2
                        self.dds_FORT.sw.on()  ### PGC2
            ###################################################
        else:
            atom_loaded = False
    else:
        atom_loaded = False


    ### load an atom if atom_loaded = False
    if not atom_loaded:

        if self.monitors_for_atom_loading:
            measure_Magnetometer(self)
            delay(1*ms)
            Sampler_test(self)
            delay(1*ms)

        ### Set the coils to MOT loading setting
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_MOT, self.AZ_top_volts_MOT, self.AX_volts_MOT, self.AY_volts_MOT],
            channels=self.coil_channels)

        ### set the cooling DP AOM to the MOT settings
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)

        self.dds_cooling_DP.sw.on()  ### turn on cooling
        self.ttl_repump_switch.off()  ### turn on MOT RP

        self.dds_AOM_A1.sw.on()
        self.dds_AOM_A2.sw.on()
        self.dds_AOM_A3.sw.on()
        self.dds_AOM_A4.sw.on()
        delay(0.1 * ms)
        self.dds_AOM_A5.sw.on()
        self.dds_AOM_A6.sw.on()

        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
        self.dds_FORT.sw.on()

        if self.which_node == 'alice':
            delay(1 * ms)
            self.zotino0.set_dac([3.5], self.UV_trig_channel)

        max_tries = 100  ### Maximum number of attempts before running the feedback
        atom_check_time = self.t_atom_check_time
        try_n = 0
        t_before_atom = now_mu() ### is used to calculate the loading time of atoms by atom_loading_time = t_after_atom - t_before_atom
        t_after_atom = now_mu()
        time_without_atom = 0.0

        AllSPCMs_atom_check_loaded = 0 ### for initilization
        AllSPCMs_atom_check_not_loaded = 0

        while True:
            while not atom_loaded and try_n < max_tries:
                delay(100 * us)  ### Needs a delay of about 100us or maybe less
                with parallel:
                    self.ttl_SPCM0_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM0_OtherNode_counter.gate_rising(atom_check_time)
                    self.ttl_SPCM1_OtherNode_counter.gate_rising(atom_check_time)

                # AllSPCMs_atom_check = int((self.ttl_SPCM0_counter.fetch_count() + self.ttl_SPCM1_counter.fetch_count()) / 2)
                AllSPCMs_atom_check = int(self.ttl_SPCM0_counter.fetch_count() + \
                                           self.ttl_SPCM1_counter.fetch_count() + \
                                           self.ttl_SPCM0_OtherNode_counter.fetch_count() + \
                                           self.ttl_SPCM1_OtherNode_counter.fetch_count())
                try_n += 1

                ### To save only one photon counts of unloaded case for each loaded atom. Otherwise, the unloaded counts
                ### would overwhelm the dataset.
                if try_n==1:
                    AllSPCMs_atom_check_not_loaded = AllSPCMs_atom_check

                if AllSPCMs_atom_check / atom_check_time > self.single_atom_threshold_for_loading:
                    delay(100 * us)  ### Needs a delay of about 100us or maybe less
                    atom_loaded = True
                    AllSPCMs_atom_check_loaded = AllSPCMs_atom_check


            if atom_loaded:
                self.set_dataset("time_without_atom", 0.0, broadcast=True) ### resetting time_without_atom when we load an atom
                t_after_atom = now_mu()

                ### just to check the histogram during atom loading to find a good single_atom_threshold_for_loading
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_loaded)
                self.append_to_dataset("AllSPCMs_atom_check_in_loading", AllSPCMs_atom_check_not_loaded)
                delay(1 * ms)
                break  ### Exit the outer loop if an atom is loaded

            #### time_without_atom shows how long is passed from the previous atom loading. Calculated only when try_n > max_tries
            delay(0.1 * ms)
            t_no_atom = now_mu()
            time_without_atom = self.core.mu_to_seconds(t_no_atom - t_before_atom)
            self.set_dataset("time_without_atom", time_without_atom, broadcast=True)

            ### If max_tries reached and still no atom, run feedback
            if self.enable_laser_feedback:
                delay(0.1 * ms) ### necessary to avoid underflow

                ### Same as load_until_atom_smooth_FORT_recycle: the slack is
                ### eaten by the set_dataset RPC above, NOT by the DRTIO
                ### crossing -- both destinations measured the same 1 us
                ### minimum lead, so Node1 is exposed here too. This branch has
                ### already given up on the current loading attempt, so nothing
                ### here is timing-critical.
                self.core.break_realtime()

                ### todo: set cooling_DP frequency to MOT loading in the stabilizer.
                ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_Ro setting during feedback.
                self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
                delay(0.1 * ms)
                run_feedback_and_record_FORT_MM_power(self, record_power = False)
                self.n_feedback_per_iteration += 1
                # bug -- microwave dds and FORT are off after AOM feedback; not clear why yet. for now, just turn them back on
                self.dds_microwaves.sw.on()
                self.dds_FORT.sw.on()
                delay(0.1 * ms)

                try_n = 0

        ### The loading loop above drains a few us of slack per iteration:
        ### host RPCs advance wall clock while the timeline cursor does not
        ### (set_dataset(broadcast) measured at ~4 us through this master,
        ### plus print_async and the per-try CPU work), and nothing in the
        ### loop ever restores it. After a few hundred tries the deficit
        ### reaches milliseconds and the first RTIO event after the loop --
        ### this Zotino write, channel 33 -- is submitted in the past.
        ### Seen at -0.51 ms and -3.58 ms. The loop has just ended and
        ### nothing here is timing-critical, so restore the slack.
        self.core.break_realtime()

        if self.which_node == 'alice':
            self.zotino0.set_dac([0.0], self.UV_trig_channel)
        delay(100*us)

        ### Set the coils to PGC setting even when we don't want PGC. Effectively, this is turning off coils.
        self.zotino0.set_dac(
            [self.AZ_bottom_volts_PGC, -self.AZ_bottom_volts_PGC, self.AX_volts_PGC, self.AY_volts_PGC],
            channels=self.coil_channels)
        delay(0.4 * ms)

        self.ttl_repump_switch.on()  ### turn off MOT RP
        self.dds_cooling_DP.sw.off()  ### turn off cooling

        ### PGC2: the fresh branch's post-PGC records, moved here from the end of the loader (async RPCs; their 1 ms +
        ### PGC2: 10 ms slack delays dropped: the 51 ms wait below gives the slack). The atom's history is unchanged.
        self.SPCM0_FORT_science = 0  ### PGC2 (moved)
        self.atom_loading_time = self.core.mu_to_seconds(t_after_atom - t_before_atom)  ### PGC2 (moved)
        self.append_to_dataset("Atom_loading_time", self.atom_loading_time)  ### PGC2 (moved)
        self.append_to_dataset("atom_loading_wall_clock", now_mu())  ### PGC2 (moved; stamped before the dissipation wait)
        self.n_atom_loaded_per_iteration += 1  ### PGC2 (moved)

        delay(1 * ms)
        delay(self.t_MOT_dissipation)  # should wait several ms for the MOT to dissipate

        ### Lower the FORT to science setpoint
        self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])


        ###########  PGC on the trapped atom  #############
        if self.do_PGC_after_loading:
            _pgc3_row_light(self, arm, 0)  ### PGC3 NEW (CPU only, no RTIO event): this row's PGC light; branch 0 = fresh
            ### set the cooling DP AOM to the PGC settings
            self.dds_cooling_DP.set(frequency=self._pgc3_row_f, amplitude=self._pgc3_row_a)  ### PGC3 REPLACES the PGC DP set: the row's DP (the deployed values for the reference arms)
            ### PGCB: this PGC's fiber-AOM amplitudes = the live feedback amplitude x factor (1.0 = original); the
            ### cooling DP is still off, so no light reaches the atom while they change
            self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self._pgc3_a1)  ### PGC3 REPLACES (the row's applied amplitude)
            self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self._pgc3_a2)  ### PGC3 REPLACES (the row's applied amplitude)
            self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self._pgc3_a3)  ### PGC3 REPLACES (the row's applied amplitude)
            self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self._pgc3_a4)  ### PGC3 REPLACES (the row's applied amplitude)
            ### PGC3: the z pair's amplitudes for this PGC (A5/A6 RF on since the MOT start; the cooling DP and the repump
            ### PGC3: are off, so no light passes); A1-A4 RF (on since the MOT start) follow the in-plane switch
            self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self._pgc3_a5)  ### PGC3 NEW (+1.256 us)
            self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self._pgc3_a6)  ### PGC3 NEW (+1.256 us)
            self.dds_AOM_A1.sw.set_o(self._pgc3_row_ip)  ### PGC3 NEW (A1-A4 RF on since the MOT start: off only in in-plane-off diagnostic arms)
            self.dds_AOM_A2.sw.set_o(self._pgc3_row_ip)  ### PGC3 NEW (A1-A4 RF on since the MOT start: off only in in-plane-off diagnostic arms)
            self.dds_AOM_A3.sw.set_o(self._pgc3_row_ip)  ### PGC3 NEW (A1-A4 RF on since the MOT start: off only in in-plane-off diagnostic arms)
            self.dds_AOM_A4.sw.set_o(self._pgc3_row_ip)  ### PGC3 NEW (A1-A4 RF on since the MOT start: off only in in-plane-off diagnostic arms)
            delay(5 * us)  ### PGCB
            self.dds_AOM_A5.sw.set_o(self._pgc3_row_z)  ### PGC3 REPLACES the on-chip sw.off() pair: z RF stays on in z arms only
            self.dds_AOM_A6.sw.set_o(self._pgc3_row_z)  ### PGC3 REPLACES (with the line above)
            self.ttl_repump_switch.off()  ### turn on MOT RP
            self.dds_cooling_DP.sw.on()  ### turn on cooling
            self._pgc3_t_pgc_on = now_mu()  ### PGC3 NEW (CPU only): the PGC light-on instant
            # delay(10 * us)

            delay_mu(self._pgc3_row_t)  ### PGC3 REPLACES delay(self.t_PGC_after_loading): the arm's PGC time (mu)
            self.ttl_repump_switch.on()  ### turn off MOT RP
            self.dds_cooling_DP.sw.off()  ### turn off cooling
            self.dds_AOM_A5.sw.off()  ### PGC3 NEW (same instant): z RF off with the PGC light
            self.dds_AOM_A6.sw.off()  ### PGC3 NEW (same instant)
            self._pgc3_t_pgc_off = now_mu()  ### PGC3 REPLACES the _pgc2 stamp (CPU only): the PGC light-off instant
            self.dds_cooling_DP.set(frequency=self.f_cooling_DP_PGC, amplitude=self.ampl_cooling_DP_PGC)  ### PGC3 NEW: the DP back to the deployed post-PGC setting
            ### PGCB: back to the live feedback amplitudes before anything else (the light is off)
            self.dds_AOM_A1.set(frequency=self.AOM_A1_freq, amplitude=self.stabilizer_AOM_A1.amplitude)
            self.dds_AOM_A2.set(frequency=self.AOM_A2_freq, amplitude=self.stabilizer_AOM_A2.amplitude)
            self.dds_AOM_A3.set(frequency=self.AOM_A3_freq, amplitude=self.stabilizer_AOM_A3.amplitude)
            self.dds_AOM_A4.set(frequency=self.AOM_A4_freq, amplitude=self.stabilizer_AOM_A4.amplitude)
            self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)  ### PGC3 NEW restore (live feedback amplitude)
            self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)  ### PGC3 NEW restore (live feedback amplitude)
            delay(5 * us)  ### PGCB
            self.dds_AOM_A1.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
            self.dds_AOM_A2.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
            self.dds_AOM_A3.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
            self.dds_AOM_A4.sw.on()  ### PGC3 NEW: A1-A4 RF back on (the deployed post-PGC state; a no-op unless in-plane off)
            ### PGC2: arm (a) release slot, right after the PGC light-off and the restore group; no readout, check or light
            ### PGC2: before it. A1-A4 closed as at the bt release; FORT RF off for this row's window (the DDS keeps the science
            ### PGC2: amplitude); a zero-release control waits the same window with the FORT on.
            if rel_a:  ### PGC2
                delay(10 * us)  ### PGC2
                self.dds_AOM_A1.sw.off()  ### PGC2
                self.dds_AOM_A2.sw.off()  ### PGC2
                self.dds_AOM_A3.sw.off()  ### PGC2
                self.dds_AOM_A4.sw.off()  ### PGC2
                delay(10 * us)  ### PGC2
                self._pgc3_t_release = now_mu()  ### PGC3 REPLACES the _pgc2 stamp (CPU only)
                if not ctrl:  ### PGC2
                    self.dds_FORT.sw.off()  ### PGC2
                delay_mu(self._bt_release_mu)  ### PGC2
                if not ctrl:  ### PGC2
                    self.dds_FORT.sw.on()  ### PGC2
        ###################################################

        ### PGC2: the post-PGC records were moved before the MOT-dissipation wait; the loader returns here


@kernel
def _pgc3_kernel(self):
    """
    PGC3 KERNEL (Node2 cooling optimization, stage 1 (n2opt), 2026-12-06; SPEC section 2.6) = the PGC2 kernel with these
    changes (### PGC3): each row's condition (arm x endpoint), control type (0 release, 1 zero-release control,
    2 background cell) and window come from the host's per-point schedule of the stage JSON; one load per row and no
    confirm loop, so no readout gates a row and every trial is kept; the PGC3 loader copy applies the row's arm in its
    PGC block and restores the deployed light right after the PGC light-off; endpoint (a): released inside the loader
    33.792 us after the PGC light-off (no first shot in the row; RO1 recorded as -1); endpoint (b): the PGC2 (b) path
    verbatim (first_shot unchanged, recorded, never gating; 10 us, A1-A4 closed, 10 us, the release); then the bt
    post-release path verbatim in every row (recapture at science, second shot); per-row records (condition, control
    type, window, release start, loads, FORT level, PGC light-on / light-off, first-shot end, revert flag, loading-timeout
    feedbacks, the row's light) and per-point records (FORT amplitudes and APD, live A1-A6 amplitudes, PD monitors).
    The (c) endpoint of PGC2 is not carried.
    """

    self.core.reset()
    delay(1 * ms)

    ### BT: parity_11 moves the 780 waveplates here (move_to_target_deg x 2, delay(10 ms)); not done
    self.core.reset()

    self.n_feedback_per_iteration = 2  ### BT (record only, as the holding kernels)
    self.n_atom_loaded_per_iteration = 0  ### BT (record only)

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        ### set the cooling DP AOM to the MOT settings. Otherwise, DP might be at f_cooling_RO setting during feedback.
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    ### BT: the point's FORT amplitudes after the feedback, and the FORT APD at the science amplitude and with the FORT RF
    ### off (200 samples each, 1 ms settling; the holding kernels' block at amplitudes[1]). No atom is held here. Placed
    ### after the last core.reset() so no reset can discard its events. Leaves the FORT on at the loading amplitude.
    a_fb0 = self.stabilizer_FORT.amplitudes[0]
    a_fb1 = self.stabilizer_FORT.amplitudes[1]
    a_fb2 = self.stabilizer_FORT.amplitudes[2]
    APD_buf = np.array([0.0] * 8)
    level_APD_V = 0.0
    level_APD_dark_V = 0.0
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitudes[1])
    self.dds_FORT.sw.on()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_V += APD_buf[6]
    level_APD_V /= 200
    self.dds_FORT.sw.off()
    delay(1 * ms)
    for i in range(200):
        if self.which_node == 'alice':
            self.sampler1.sample(APD_buf)
        elif self.which_node == 'bob':
            self.sampler0.sample(APD_buf)
        delay(0.1 * ms)
        level_APD_dark_V += APD_buf[6]
    level_APD_dark_V /= 200
    self.dds_FORT.set(frequency=self.f_FORT, amplitude=self.stabilizer_FORT.amplitude)
    self.dds_FORT.sw.on()
    delay(0.1 * ms)
    self.core.break_realtime()
    delay(1 * ms)

    delay(10 * ms)  ### PGC2: no DMA (no optical pumping in this diagnostic)

    self.measurement = 0  # advances in end_measurement

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        ### BT (CPU only, no RTIO event): the row type, the loader count before this row, and the row records' defaults
        ### PGC3 (CPU only, no RTIO event): this row's condition, control type and window from the per-point schedule
        cond = self._pgc3_sched_cond[self.measurement]  ### PGC3 REPLACES the arm lookup: the row's condition
        ctype = self._pgc3_sched_ctrl[self.measurement]  ### PGC3 REPLACES
        self._bt_release_mu = self._pgc3_sched_window_mu[self.measurement]  ### PGC3 REPLACES
        is_control = ctype == 1
        arm = self._pgc3_cond_arm[cond]  ### PGC3 NEW: the condition's arm
        endpoint = self._pgc3_cond_ep[cond]  ### PGC3 REPLACES: 0 (a), 1 (b)
        self._pgc3_t_ro1_end = int64(-1)  ### PGC3 REPLACES the local t_ro1_end (a row-state attribute; -1 in (a) rows)
        loads_before = self.n_atom_loaded_per_iteration
        fb_before = self.n_feedback_per_iteration  ### PGC3 NEW: loading-timeout feedbacks in this row's load
        t_release = int64(0)
        release_mu = int64(0)
        rel_a = endpoint == 0  ### PGC2

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        ### PGC2: one load per row, no confirm loop (no readout gates the row; every trial is kept)
        load_MOT_and_FORT_until_atom_recycle_pgc3(self, arm, rel_a, is_control)  ### PGC3 REPLACES the PGC2 loader call
        if rel_a:
            ### PGC2 arm (a): released inside the loader 30 us after the PGC light-off; no first shot in this row
            ### PGC3: 33.792 us after the PGC light-off in the PGC3 loader (the DP and A5/A6 restore writes)
            t_release = self._pgc3_t_release  ### PGC3 REPLACES
            self.SPCM0_RO1 = -1
            self.SPCM1_RO1 = -1
            self.SPCM0_OtherNode_RO1 = -1
            self.SPCM1_OtherNode_RO1 = -1
            self.AllSPCMs_RO1 = -1
        else:
            ### PGC2 arms (b) and (c): the science kernel's pre-RO1 lines, then the unchanged first_shot (b) or its dark
            ### copy (c), recorded and not gating; the release 30 us after the first-shot light-off
            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)  ### PGC3 REPLACES the (b) / (c) choice: endpoint (b) only, first_shot unchanged, never gating
            self._pgc3_t_ro1_end = now_mu()  ### PGC3 REPLACES (CPU only): first-shot light-off + 10 us

            delay(10 * us)
            self.dds_AOM_A1.sw.off()
            self.dds_AOM_A2.sw.off()
            self.dds_AOM_A3.sw.off()
            self.dds_AOM_A4.sw.off()
            delay(10 * us)

            ### PGC2 arms (b)/(c) release slot (first-shot light-off + 30 us)
            t_release = now_mu()
            if not is_control:
                self.dds_FORT.sw.off()
            delay_mu(self._bt_release_mu)
            if not is_control:
                self.dds_FORT.sw.on()
        release_mu = self._bt_release_mu

        ### PGC2: the bt kernel's post-release path, verbatim, in every arm
        delay(20 * us)
        excitation_cycle = 1

        delay(5*us)
        ### Restore feedback amplitudes while RF switches are off
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()


        end_measurement(self)  ### BT: no `self.measurement -= 1` before it (parity_11 counts heralds; here a row is one)

        ### BT (record only): per-row records under end_measurement's guard, so row i matches row i of AllSPCMs_RO1/RO2
        ### (after their seed rows)
        if not self.in_health_check:
            self.append_to_dataset('pgc3_cond_of_row', cond)  ### PGC3 NEW (record only)
            self.append_to_dataset('pgc3_ctrl_of_row', ctype)  ### PGC3 NEW (record only)
            self.append_to_dataset('bt_release_mu_of_row', release_mu)
            self.append_to_dataset('bt_release_start_mu_of_row', t_release)
            self.append_to_dataset('bt_loads_of_row', self.n_atom_loaded_per_iteration - loads_before)
            self.append_to_dataset('bt_level_amplitude_of_row', self.stabilizer_FORT.amplitudes[1])
            self.append_to_dataset('pgc3_pgc_on_mu_of_row', self._pgc3_t_pgc_on)  ### PGC3 NEW (record only)
            self.append_to_dataset('pgc3_pgc_off_mu_of_row', self._pgc3_t_pgc_off)  ### PGC3 NEW (record only)
            self.append_to_dataset('pgc3_ro1_end_mu_of_row', self._pgc3_t_ro1_end)  ### PGC3 NEW (record only)
            self.append_to_dataset('pgc3_flag_of_row', self._pgc3_row_flag)  ### PGC3 NEW (record only)
            self.append_to_dataset('pgc3_timeouts_of_row', self.n_feedback_per_iteration - fb_before)  ### PGC3 NEW (record only)
            self.append_to_dataset('pgc3_light_of_row', [self._pgc3_l1, self._pgc3_l2, self._pgc3_l3, self._pgc3_l4, self._pgc3_l5,  ### PGC3 NEW (record only)
                                                         self._pgc3_l6, self._pgc3_a1, self._pgc3_a2, self._pgc3_a3, self._pgc3_a4,
                                                         self._pgc3_a5, self._pgc3_a6, self._pgc3_row_f, self._pgc3_row_a,
                                                         float(self._pgc3_row_t), 1.0 if self._pgc3_row_z else 0.0,
                                                         1.0 if self._pgc3_row_ip else 0.0])
            self.core.break_realtime()

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        delay(1 * ms)

    self.core.break_realtime()
    delay(1 * ms)
    self.append_to_dataset('n_feedback_per_iteration', self.n_feedback_per_iteration)
    self.append_to_dataset('n_atom_loaded_per_iteration', self.n_atom_loaded_per_iteration)
    self.append_to_dataset('bt_amplitude_loading_of_point', a_fb0)
    self.append_to_dataset('bt_amplitude_science_of_point', a_fb1)
    self.append_to_dataset('bt_amplitude_holding_of_point', a_fb2)
    self.append_to_dataset('bt_APD_level_V_of_point', level_APD_V)
    self.append_to_dataset('bt_APD_dark_V_of_point', level_APD_dark_V)
    self.append_to_dataset('pgc3_live_amp_of_point', [self.stabilizer_AOM_A1.amplitude, self.stabilizer_AOM_A2.amplitude,  ### PGC3 NEW (record only)
                                                      self.stabilizer_AOM_A3.amplitude, self.stabilizer_AOM_A4.amplitude,
                                                      self.stabilizer_AOM_A5.amplitude, self.stabilizer_AOM_A6.amplitude])
    self.append_to_dataset('pgc3_monitor_of_point', [self.stabilizer_AOM_A1.value_normalized,  ### PGC3 NEW (record only)
                                                     self.stabilizer_AOM_A2.value_normalized,
                                                     self.stabilizer_AOM_A3.value_normalized,
                                                     self.stabilizer_AOM_A4.value_normalized,
                                                     self.stabilizer_AOM_A5.value_normalized,
                                                     self.stabilizer_AOM_A6.value_normalized])
    delay(5 * ms)


# Append to subroutines/experiment_functions.py; do not replace existing functions.
# Base: QuantumQuadrate/qn_artiq_routines, 20261020_GRIN_new_wiring,
# a44933c0a75c02e5ce0a672e8d231f6fd80a9758 (2026-12-05).
# Uses the imports and existing helpers already present in that module.
from artiq.coredevice.exceptions import RTIOUnderflow


@rpc
def prepare_direct_mapping_metadata(self) -> TNone:
    """Dataset bookkeeping only; no hardware, calibration, or hidden overrides."""
    columns = [
        "detector_0_to_3", "dma_start_s", "click_minus_t1_s",
        "click_reference_minus_t1_s", "detector_delay_s",
        "nominal_RF_phase_turns", "signed_phase_correction_Hz", "correction_turns",
        "programmed_RF_phase_turns_or_minus1",
        "FORT_on_minus_t1_s", "MW11_on_minus_t1_s", "MW11_off_minus_t1_s",
        "RF_set_call_minus_t1_s", "analysis_on_minus_t1_s_or_minus1",
        "analysis_off_minus_t1_s_or_minus1", "analysis_pulse_s", "MW11_pulse_s",
        "MW11_DDS_Hz", "MW_m11_DDS_Hz", "RF_DDS_Hz",
        "t1_minus_dma_start_s", "gate_end_minus_t1_s", "gate_duration_s",
        "requested_FORT_on_to_mapping_s", "actual_FORT_on_to_mapping_s"]
    n_before = len(self.get_dataset("angle_780_HWP", archive=False))
    if n_before == 0:
        self.set_dataset("direct_mapping_rows", [], broadcast=True,
                         persist=False, archive=True)
    else:
        rows = self.get_dataset("direct_mapping_rows", default=None, archive=False)
        if rows is None or len(rows) != n_before:
            raise ValueError("direct_mapping_rows is not aligned with herald rows")
        previous_columns = self.get_dataset("direct_mapping_columns", default=None, archive=False)
        if previous_columns != columns:
            raise ValueError("Direct-mapping schema changed; start a new run")
    self.set_dataset("direct_mapping_columns", columns, persist=False, archive=True)
    self.set_dataset("direct_mapping_version", "20261206_v2_preheld", persist=False, archive=True)


@kernel
def record_excitation_direct_mapping(self, fort_on_to_mapping_mu):
    """Original optical/gate timing, plus MW11 at FORT ON + scanned delay.

    t1 is the original FORT-off reference, 5 us after DMA start. It is NOT a
    measured emission time. GRIN's electrical trigger is t1+t_excitation_offset_mu.
    The caller has already set HOLDING power after OP and before this DMA.
    The scanned delay runs from the FORT switch ON event to the MW switch ON
    event, NOT from a click or a DDS.set call. No hidden 2 us is added.
    These are electrical event times; optical/RF propagation must be calibrated.
    """
    collection_mu = self.core.seconds_to_mu(self.t_photon_collection_time)
    excitation_pulse_mu = self.core.seconds_to_mu(self.t_excitation_pulse)
    if fort_on_to_mapping_mu < 0:
        raise ValueError("FORT-on-to-mapping delay cannot be negative")
    # Do not overlap the electrical excitation drive with MW11.
    if (50 + collection_mu + fort_on_to_mapping_mu
            < int(self.t_excitation_offset_mu) + excitation_pulse_mu):
        raise ValueError("Mapping precedes the end of the excitation drive")
    with self.core_dma.record("excitation_direct_mapping"):
        self.ttl_exc0_switch.off()
        delay(5 * us)
        t1 = now_mu()
        fort_on = t1 + 50 + collection_mu
        with parallel:
            with sequential:
                self.dds_FORT.sw.off()
                delay_mu(50 + collection_mu)
                self.dds_FORT.sw.on()
            with sequential:
                delay_mu(int(self.t_excitation_offset_mu))
                self.ttl_GRIN2_switch.off()
                delay_mu(excitation_pulse_mu)
                self.ttl_GRIN2_switch.on()
                delay_mu(1000)
                self.ttl_exc0_switch.on()
            with sequential:
                delay_mu(int(self.gate_start_offset_mu))
                with parallel:
                    self.ttl_SPCM0.gate_rising(self.t_photon_collection_time)
                    self.ttl_SPCM1.gate_rising(self.t_photon_collection_time)
                    self.ttl_SPCM0_OtherNode.gate_rising(self.t_photon_collection_time)
                    self.ttl_SPCM1_OtherNode.gate_rising(self.t_photon_collection_time)
            with sequential:
                # Scheduling in parallel allows a short delay without silently
                # stretching it until the photon detector gate has closed.
                delay_mu(50 + collection_mu + fort_on_to_mapping_mu)
                mapping_on = now_mu()
                self.ttl_microwave_switch.off()
                delay(self.t_microwave_11_pulse)
                self.ttl_microwave_switch.on()
                mapping_off = now_mu()
                if self.t_MW_RF_pulse > 0.0:
                    delay_mu(500)
                    # Fix the continuous MW phase history BEFORE input reads.
                    self.dds_microwaves.set(frequency=self.f_microwaves_m11_dds,
                                           amplitude=dB_to_V(self.p_microwaves))
        trace_end = now_mu()
        gate_end = t1 + int(self.gate_start_offset_mu) + collection_mu
    return t1, gate_end, fort_on, mapping_on, mapping_off, trace_end


@kernel
def atom_photon_parity_direct_mapping_experiment(self):
    """parity11 structure, one attempt per cycle, excitation-fixed MW11 mapping.

    Set n_excitation_attempts=1 explicitly. t_start_MW_mapping_mu is NOT used.
    Scan t_FORT_on_to_MW_mapping (SECONDS): FORT switch ON -> MW11 switch ON.
    FORT holding power is set AFTER OP, BEFORE excitation, on every attempt.
    t_MW_RF_pulse is used literally: 0 for Z; calibrated pi/2 for transverse parity.
    dummy_variable is the nominal RF phase in turns (0, .25, .5, .75).
    Existing photon-channel selection, loading, readout and result lists remain.
    """
    # The one new per-node variable is a delay in seconds (GUI unit: us).
    if not 0.0 <= self.t_FORT_on_to_MW_mapping <= 1.0:
        raise ValueError("t_FORT_on_to_MW_mapping must be in seconds, between 0 and 1")
    fort_on_to_mapping_mu = self.core.seconds_to_mu(self.t_FORT_on_to_MW_mapping)
    feedforward_wait_mu = self.core.seconds_to_mu(200 * us)
    deadline_margin_mu = self.core.seconds_to_mu(20 * us)
    # TTL input timestamps lag the programmed gate by the input latency: Node2 clicks arrive
    # 886-976 ns after t1 for a gate ending at t1 + 890 ns (12-02 parity data). The stale check
    # below therefore accepts timestamps up to this allowance past the programmed gate end.
    input_latency_allowance_mu = self.core.seconds_to_mu(200 * ns)
    nominal_phase_turns = self.dummy_variable
    # d(optimal programmed RF phase in turns)/d(click time in seconds).
    # Fit this slope from timestamp-binned fringes; do not guess its sign.
    # Node-specific GUI override direct_mapping_phase_correction_hz_NodeX (default 0.0): 0.0 = OFF,
    # a signed coefficient in Hz = ON (d programmed RF phase in turns / d click time in s).
    phase_correction_hz = self.direct_mapping_phase_correction_hz
    click_reference_s = (self.core.mu_to_seconds(int(self.gate_start_offset_mu))
                         + 0.5 * self.t_photon_collection_time)
    detector_delay_s = [0.0, 0.0, 0.0, 0.0]  # independently calibrated relative delays

    if self.n_excitation_attempts != 1:
        raise ValueError("Direct mapping requires n_excitation_attempts = 1")
    if not 0.0 <= nominal_phase_turns < 1.0:
        raise ValueError("dummy_variable is RF phase in turns, not degrees")
    if not (self.t_microwave_11_pulse > 0.0 and self.t_MW_RF_pulse >= 0.0):
        raise ValueError("Require positive MW11 pulse and nonnegative analysis pulse")
    if not self.t_pumping > 0.0:
        raise ValueError("Fresh optical pumping is required after every attempt")
    if feedforward_wait_mu <= deadline_margin_mu:
        raise ValueError("Feedforward wait must exceed the deadline margin")
    if self.core.seconds_to_mu(8 * ns) != 8:
        raise ValueError("This version assumes the repository's 1-ns core clock")
    prepare_direct_mapping_metadata(self)

    self.core.reset()
    delay(1 * ms)

    move_to_target_deg(self, name="780_HWP", target_deg=self.target_780_HWP)
    move_to_target_deg(self, name="780_QWP", target_deg=self.target_780_QWP)
    delay(10 * ms)
    self.core.reset()

    if self.enable_laser_feedback:
        delay(0.1 * ms)
        self.dds_cooling_DP.set(frequency=self.f_cooling_DP_MOT, amplitude=self.ampl_cooling_DP_MOT)
        delay(0.1 * ms)
        run_feedback_and_record_FORT_MM_power(self)
        self.dds_microwaves.sw.on()

    # Feedback has now had a chance to populate the holding amplitude.
    if not 0.0 < self.stabilizer_FORT.amplitudes[2] <= 1.0:
        raise ValueError("Direct mapping requires a calibrated nonzero holding amplitude")

    self.core.reset()
    self.dds_microwaves.set_phase_mode(PHASE_MODE_CONTINUOUS)
    self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
    delay(1 * ms)
    self.dds_microwaves.sw.on()  ### turns on the DDS not the switch
    self.ttl_microwave_switch.on()  ### close the switch

    self.dds_MW_RF.set_phase_mode(PHASE_MODE_ABSOLUTE)
    self.dds_MW_RF.set(frequency=self.f_MW_RF_dds, amplitude=dB_to_V(self.p_MW_RF_dds))
    self.dds_MW_RF.sw.off()
    delay(1 * ms)

    record_chopped_blow_away(self)
    record_CW_optical_pumping(self)
    # ARTIQ kernels cannot subscript a tuple, so the DMA offsets are unpacked by name.
    (offset_t1, offset_gate_end, offset_FORT_on, offset_mapping_on, offset_mapping_off,
     offset_trace_end) = record_excitation_direct_mapping(self, fort_on_to_mapping_mu)

    ba_dma_handle = self.core_dma.get_handle("chopped_blow_away")
    CW_OP_handle = self.core_dma.get_handle("CW_optical_pumping")
    excitation_dma_handle = self.core_dma.get_handle("excitation_direct_mapping")
    delay(10 * ms)

    self.measurement = 0  # advances in end_measurement

    AllSPCMs_parity_RO = [-1] * self.n_measurements
    SPCM0_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_SinglePhoton = [-1.0] * self.n_measurements
    SPCM0_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    SPCM1_OtherNode_SinglePhoton = [-1.0] * self.n_measurements
    angle_780_HWP = [-1.0] * self.n_measurements  ## in node2, this needs to be -1.0
    angle_780_QWP = [-1.0] * self.n_measurements
    click_relative_s = [-1.0] * self.n_measurements
    dma_start_s = [-1.0] * self.n_measurements
    rf_phase_word_turns = [-1.0] * self.n_measurements
    analysis_on_relative_s = [-1.0] * self.n_measurements
    analysis_off_relative_s = [-1.0] * self.n_measurements

    self.core.break_realtime()

    while self.measurement < self.n_measurements:

        self.core.break_realtime()
        self.ttl_exc0_switch.on()  # turns off the excitation
        delay(1 * ms)

        if self.advance_if_atom_in_first_shot:
            atom_confirmed = False
            confirm_tries = 0
            while (not atom_confirmed
                   and confirm_tries < self.max_loading_rounds):
                confirm_tries += 1

                load_MOT_and_FORT_until_atom_recycle(self)

                delay(1 * ms)
                self.ttl_microwave_switch.on()  ### close the switch
                delay(20*us)
                self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

                first_shot(self)

                if (self.AllSPCMs_RO1 / self.t_SPCM_first_shot
                        > self.single_atom_threshold):
                    atom_confirmed = True
                else:
                    self.AllSPCMs_RO2 = 0
                    self.core.break_realtime()

            self.append_to_dataset('n_first_shot_confirm_tries', confirm_tries)
            self.core.break_realtime()

        else:
            load_MOT_and_FORT_until_atom_recycle(self)

            delay(1 * ms)
            self.ttl_microwave_switch.on()  ### close the switch
            delay(20*us)
            self.dds_microwaves.sw.on()  ### turns on the DDS not the switch

            first_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(10 * us)
        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        if not self.PGC_and_RO_with_on_chip_beams:
            self.dds_AOM_A5.sw.off()
            self.dds_AOM_A6.sw.off()
        delay(10 * us)

        self.ttl_GRIN2_switch.on()  # turns off excitation ## make this global?

        self.dds_GRIN1.set(frequency=self.f_GRIN1_D1_pumping, amplitude=dB_to_V(self.p_GRIN1_D1_pumping))
        delay(5 * us)
        self.dds_GRIN2.set(frequency=self.f_GRIN2_excitation, amplitude=dB_to_V(self.p_GRIN2_excitation))
        delay(5 * us)
        self.dds_GRIN1.sw.on()  # GRIN1 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)
        self.dds_GRIN2.sw.on()  # GRIN2 RF ON, external sw not activated yet  # GRIN2 DDS ON
        delay(5 * us)

        excitation_cycle = 0  ### just for initialization.

        if self.AllSPCMs_RO1 / self.t_SPCM_first_shot > self.single_atom_threshold:
            delay(1 * ms)

            if self.t_pumping > 0.0:
                self.core_dma.playback_handle(CW_OP_handle)

            # OP finishes at science power. Set HOLDING before excitation,
            # while there is no atom-photon superposition yet. Existing MW
            # preparation + 5 us excitation-DMA lead provide pre-excitation time.
            # self.dds_FORT.set(frequency=self.f_FORT,
            #                  amplitude=self.stabilizer_FORT.amplitudes[2])

            # Exactly one attempt; a miss returns through second_shot/reset/OP.
            for excitation_attempt in range(1):

                self.dds_microwaves.set(frequency=self.f_microwaves_11_dds, amplitude=dB_to_V(self.p_microwaves))
                delay(5 * us)
                self.dds_FORT.set(frequency=self.f_FORT,
                                  amplitude=self.stabilizer_FORT.amplitudes[2])

                # DDS set() uses an 8-mu alignment on this core. Align the
                # DMA origin so its recorded DDS timing is reproduced exactly.
                at_mu((now_mu() + 7) & ~7)
                dma_start_mu = now_mu()
                self.core_dma.playback_handle(excitation_dma_handle)

                t1 = dma_start_mu + offset_t1
                t_end_SPCM = dma_start_mu + offset_gate_end
                rf_set_mu = dma_start_mu + offset_trace_end + feedforward_wait_mu

                SPCM0_click_time = self.ttl_SPCM0.timestamp_mu(t_end_SPCM)
                SPCM1_click_time = self.ttl_SPCM1.timestamp_mu(t_end_SPCM)
                SPCM0_OtherNode_click_time = self.ttl_SPCM0_OtherNode.timestamp_mu(t_end_SPCM)
                SPCM1_OtherNode_click_time = self.ttl_SPCM1_OtherNode.timestamp_mu(t_end_SPCM)

                detector = -1
                mapping_click_time = 0

                if SPCM0_click_time > 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 0, SPCM0_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time > 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 1, SPCM1_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time > 0 and SPCM1_OtherNode_click_time < 0:
                    detector, mapping_click_time = 2, SPCM0_OtherNode_click_time
                elif SPCM0_click_time < 0 and SPCM1_click_time < 0 and SPCM0_OtherNode_click_time < 0 and SPCM1_OtherNode_click_time > 0:
                    detector, mapping_click_time = 3, SPCM1_OtherNode_click_time

                if detector < 0:
                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                # Reject stale/out-of-gate timestamps rather than applying a
                # phase correction to a photon from a different attempt.
                if detector >= 0:
                    if (mapping_click_time < t1 + int(self.gate_start_offset_mu)
                            or mapping_click_time > t_end_SPCM + input_latency_allowance_mu):
                        if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                        if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                        if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                        if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)
                        detector = -1

                if detector >= 0:
                    dt_s = (self.core.mu_to_seconds(mapping_click_time - t1)
                            - click_reference_s - detector_delay_s[detector])
                    correction_turns = phase_correction_hz * dt_s
                    raw_phase = nominal_phase_turns + correction_turns
                    rf_phase_turns = raw_phase - int(raw_phase)
                    if rf_phase_turns < 0.0:
                        rf_phase_turns += 1.0

                    # No RPC/break_realtime between the DMA and analysis.
                    # A late decision fails explicitly; it never moves the pulse.
                    if self.core.get_rtio_counter_mu() + deadline_margin_mu >= rf_set_mu:
                        self.core.break_realtime()
                        self.dds_FORT.set(frequency=self.f_FORT,
                                         amplitude=self.stabilizer_FORT.amplitudes[1])
                        raise RTIOUnderflow("Direct mapping: fixed analysis deadline missed")
                    at_mu(rf_set_mu)
                    phase_word = -1.0
                    analysis_on_s = -1.0
                    analysis_off_s = -1.0
                    if self.t_MW_RF_pulse > 0.0:
                        phase_word = self.dds_MW_RF.set(
                            frequency=self.f_MW_RF_dds,
                            amplitude=dB_to_V(self.p_MW_RF_dds),
                            phase=rf_phase_turns,
                            phase_mode=PHASE_MODE_ABSOLUTE)
                        delay(2 * us)
                        analysis_on_s = self.core.mu_to_seconds(now_mu() - t1)
                        with parallel:
                            self.ttl_microwave_switch.off()
                            self.dds_MW_RF.sw.on()
                        delay(self.t_MW_RF_pulse)
                        with parallel:
                            self.ttl_microwave_switch.on()
                            self.dds_MW_RF.sw.off()
                        analysis_off_s = self.core.mu_to_seconds(now_mu() - t1)
                    delay(2 * us)
                    self.dds_FORT.set(frequency=self.f_FORT,
                                     amplitude=self.stabilizer_FORT.amplitudes[1])

                    self.core.break_realtime()

                    delay(5 * us)
                    self.core_dma.playback_handle(ba_dma_handle)

                    delay(5 * us)
                    atom_parity_shot(self)

                    if SPCM0_click_time > 0: self.ttl_SPCM0.count(t_end_SPCM)
                    if SPCM1_click_time > 0: self.ttl_SPCM1.count(t_end_SPCM)
                    if SPCM0_OtherNode_click_time > 0: self.ttl_SPCM0_OtherNode.count(t_end_SPCM)
                    if SPCM1_OtherNode_click_time > 0: self.ttl_SPCM1_OtherNode.count(t_end_SPCM)

                    self.core.break_realtime()
                    delay(1 * ms)
                    AllSPCMs_parity_RO[self.measurement] = self.AllSPCMs_parity_RO
                    SPCM0_SinglePhoton[self.measurement] = 1.0 if detector == 0 else 0.0
                    SPCM1_SinglePhoton[self.measurement] = 1.0 if detector == 1 else 0.0
                    SPCM0_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 2 else 0.0
                    SPCM1_OtherNode_SinglePhoton[self.measurement] = 1.0 if detector == 3 else 0.0
                    angle_780_HWP[self.measurement] = self.target_780_HWP
                    angle_780_QWP[self.measurement] = self.target_780_QWP
                    click_relative_s[self.measurement] = self.core.mu_to_seconds(mapping_click_time - t1)
                    dma_start_s[self.measurement] = self.core.mu_to_seconds(dma_start_mu)
                    rf_phase_word_turns[self.measurement] = phase_word
                    analysis_on_relative_s[self.measurement] = analysis_on_s
                    analysis_off_relative_s[self.measurement] = analysis_off_s

                    delay(1 * ms)

                    self.measurement += 1
                    break

                # No accepted photon: mapping still happened. Restore the FORT
                # and finish this cycle; do not excite again before fresh OP.
                self.core.break_realtime()
                self.dds_FORT.set(frequency=self.f_FORT,
                                 amplitude=self.stabilizer_FORT.amplitudes[1])

            delay(20 * us)
            excitation_cycle += 1

        delay(5*us)
        self.dds_AOM_A5.set(frequency=self.AOM_A5_freq, amplitude=self.stabilizer_AOM_A5.amplitude)
        self.dds_AOM_A6.set(frequency=self.AOM_A6_freq, amplitude=self.stabilizer_AOM_A6.amplitude)

        delay(1 * ms)
        second_shot(self)

        if self.t_recooling_after_first_shot > 0:
            recooling_after_first_shot(self)

        delay(1 * ms)

        self.dds_AOM_A1.sw.off()
        self.dds_AOM_A2.sw.off()
        self.dds_AOM_A3.sw.off()
        self.dds_AOM_A4.sw.off()
        self.dds_AOM_A5.sw.off()
        self.dds_AOM_A6.sw.off()

        self.measurement -= 1
        end_measurement(self)

        delay(5 * ms)

        self.append_to_dataset('n_excitation_cycles', excitation_cycle)
        delay(1 * ms)

    self.core.break_realtime()
    for i in range(self.n_measurements):
        self.append_to_dataset('AllSPCMs_parity_RO', AllSPCMs_parity_RO[i])
        self.append_to_dataset('SPCM0_SinglePhoton', SPCM0_SinglePhoton[i])
        self.append_to_dataset('SPCM1_SinglePhoton', SPCM1_SinglePhoton[i])
        self.append_to_dataset('SPCM0_OtherNode_SinglePhoton', SPCM0_OtherNode_SinglePhoton[i])
        self.append_to_dataset('SPCM1_OtherNode_SinglePhoton', SPCM1_OtherNode_SinglePhoton[i])
        self.append_to_dataset('angle_780_HWP', angle_780_HWP[i])
        self.append_to_dataset('angle_780_QWP', angle_780_QWP[i])
        detector_i = 0
        if SPCM1_SinglePhoton[i] > 0.0: detector_i = 1
        if SPCM0_OtherNode_SinglePhoton[i] > 0.0: detector_i = 2
        if SPCM1_OtherNode_SinglePhoton[i] > 0.0: detector_i = 3
        dt_s = click_relative_s[i] - click_reference_s - detector_delay_s[detector_i]
        self.append_to_dataset('direct_mapping_rows', [
            float(detector_i), dma_start_s[i], click_relative_s[i],
            click_reference_s, detector_delay_s[detector_i],
            nominal_phase_turns, phase_correction_hz, phase_correction_hz * dt_s,
            rf_phase_word_turns[i],
            self.core.mu_to_seconds(offset_FORT_on - offset_t1),
            self.core.mu_to_seconds(offset_mapping_on - offset_t1),
            self.core.mu_to_seconds(offset_mapping_off - offset_t1),
            self.core.mu_to_seconds(offset_trace_end + feedforward_wait_mu - offset_t1),
            analysis_on_relative_s[i], analysis_off_relative_s[i],
            self.t_MW_RF_pulse, self.t_microwave_11_pulse,
            self.f_microwaves_11_dds, self.f_microwaves_m11_dds, self.f_MW_RF_dds,
            self.core.mu_to_seconds(offset_t1),
            self.core.mu_to_seconds(offset_gate_end - offset_t1),
            self.t_photon_collection_time,
            self.t_FORT_on_to_MW_mapping,
            self.core.mu_to_seconds(offset_mapping_on - offset_FORT_on)])
    delay(5 * ms)
