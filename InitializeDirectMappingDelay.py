from artiq.experiment import EnvExperiment


class InitializeDirectMappingDelay(EnvExperiment):
    """Create ONLY the direct-mapping datasets that are absent: t_FORT_on_to_MW_mapping_NodeX (2e-6 s) and
    direct_mapping_phase_correction_hz_NodeX (0.0 Hz = OFF). No hardware; existing values are kept."""

    def run(self):
        for node in ("Node1", "Node2"):
            for key, default in (("t_FORT_on_to_MW_mapping_" + node, 2e-6),
                                 ("direct_mapping_phase_correction_hz_" + node, 0.0)):
                try:
                    self.get_dataset(key, archive=False)
                except KeyError:
                    self.set_dataset(key, default, broadcast=True, persist=True, archive=False)
