#pragma once

namespace derivean::simulation::columnStratigraphy {

// Exact mass-conserving split of horizon pore fluid and its three dissolved aqueous solutes [kg/m^2] into retained
// horizon mass and released outgoing flux, guaranteeing retained + released == available per constituent.
struct PoreFluidSolutePartitionResult {
    double retainedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;

    double releasedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::columnStratigraphy
