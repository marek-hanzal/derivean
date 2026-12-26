#pragma once

#include <vector>

namespace derivean::simulation::planetEvolution {

// Ephemeral substep snapshot of solid-bedrock unloaded elevation, Airy crustal buoyancy contribution, and committed
// flexural deflection used across sub-asthenospheric-relaxation intervals so surface skin-temperature fluctuations
// never induce unphysical instantaneous deep-lithosphere Pratt or flexural topography jumps.
struct QuasiStaticBedrockSnapshot {
    std::vector<double> flexuralDeflectionMeters;
    std::vector<double> unloadedBedrockElevationMeters;
    std::vector<double> crustalAiryContributionMeters;
    bool hasNonZeroFlexure = false;
};

} // namespace derivean::simulation::planetEvolution
