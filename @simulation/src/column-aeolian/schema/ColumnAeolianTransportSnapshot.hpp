#pragma once

#include "column-aeolian/schema/PlanetaryAeolianRegime.hpp"

#include <vector>

namespace derivean::simulation::columnAeolian {

// Read-only local aeolian saltation, Fecan moisture-inhibited threshold, Andreotti aerodynamic drag length, and
// continuous sand-accumulation / deflation-lag bedform potential snapshot derived strictly from committed state.
struct ColumnAeolianTransportSnapshot {
    PlanetaryAeolianRegime globalRegime{};
    std::vector<float> localFrictionVelocityMetersPerSecond;
    std::vector<float> moistureInhibitedThresholdVelocityMetersPerSecond;
    std::vector<float> localSaltationMassFluxKilogramsPerMeterSecond;
    std::vector<float> aerodynamicDragLengthMeters;
    std::vector<float> sandAccumulationPotential;
    std::vector<float> deflationLagPotential;
};

} // namespace derivean::simulation::columnAeolian
