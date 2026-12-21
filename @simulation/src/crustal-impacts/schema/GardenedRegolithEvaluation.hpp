#pragma once

namespace derivean::simulation::crustalImpacts {

// Evaluated fluence-gated impact-gardened regolith contribution at a single point on the unit sphere.
struct GardenedRegolithEvaluation {
    double elevationDeltaMeters = 0.0;
    double boulderCoverage = 0.0;
    double ejectaRayIntensity = 0.0;
    double brecciaDamageBoost = 0.0;
    double roughnessVariation = 0.0;
};

} // namespace derivean::simulation::crustalImpacts
