#pragma once

#include <vector>

namespace derivean::simulation::planetEvolution {

// Ephemeral substep snapshot of solid-bedrock unloaded unflexed elevation, Airy crustal buoyancy contribution, and
// committed flexural deflection used across finite asthenospheric relaxation intervals so surface skin-temperature
// fluctuations relax smoothly over tau_asthen (~5 kyr) without instantaneous deep-lithosphere Pratt or flexural jumps.
struct QuasiStaticBedrockSnapshot {
    std::vector<double> flexuralDeflectionMeters;
    std::vector<double> unloadedBedrockElevationMeters;
    std::vector<double> crustalAiryContributionMeters;
    bool captured = false;
};

} // namespace derivean::simulation::planetEvolution
