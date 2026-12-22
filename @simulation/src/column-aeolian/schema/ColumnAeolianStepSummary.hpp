#pragma once

#include <cstdint>

namespace derivean::simulation::columnAeolian {

// Step-level planetary aeolian wind transport & eolian crater abrasion diagnostics emitted by evolveColumnAeolian.
struct ColumnAeolianStepSummary {
    double surfaceAirDensityKilogramsPerCubicMeter = 0.0;
    double optimalGrainDiameterMeters = 0.0;
    double saltationThresholdFrictionVelocityMetersPerSecond = 0.0;
    double characteristicWindFrictionVelocityMetersPerSecond = 0.0;
    double saltationMassFluxKilogramsPerMeterSecond = 0.0;
    double macroTopographicDiffusivitySquareMetersPerSecond = 0.0;
    double craterAbrasionDiffusivitySquareMetersPerSecond = 0.0;
    double transportedCrustMassKilograms = 0.0;
    std::uint32_t transportSubsteps = 0U;
};

} // namespace derivean::simulation::columnAeolian
