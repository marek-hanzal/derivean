#pragma once

namespace derivean::simulation::columnAeolian {

// Authoritative planetary aeolian regime derived strictly from atmospheric density, gravity, and solar forcing.
// Exact vacuum invariance: all quantities equal 0.0 when enableAtmosphere == false or surfacePressurePascals <= 0.
struct PlanetaryAeolianRegime {
    double surfaceAirDensityKilogramsPerCubicMeter = 0.0;
    double optimalGrainDiameterMeters = 0.0;
    double thresholdFrictionVelocityMetersPerSecond = 0.0;
    double impactThresholdFrictionVelocityMetersPerSecond = 0.0;
    double characteristicWindFrictionVelocityMetersPerSecond = 0.0;
    double saltationMassFluxKilogramsPerMeterSecond = 0.0;
    double macroTopographicDiffusivitySquareMetersPerSecond = 0.0;
    double craterAbrasionDiffusivitySquareMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::columnAeolian
