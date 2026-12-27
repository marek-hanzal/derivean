#pragma once

#include <vector>

namespace derivean::simulation::planetEvolution {

// Ephemeral substep snapshot of pre-step unflexed loaded bedrock elevation, Airy crustal buoyancy contribution, and
// committed flexural deflection used across finite asthenospheric relaxation intervals so surface skin-temperature
// and short-step lake/water-load fluctuations relax smoothly over tau_asthen (~5 kyr) without instantaneous
// deep-lithosphere Pratt, water-load Airy, or flexural jumps.
struct QuasiStaticBedrockSnapshot {
    std::vector<double> flexuralDeflectionMeters;
    std::vector<double> unflexedLoadedBedrockElevationMeters;
    std::vector<double> crustalAiryContributionMeters;
    bool captured = false;
};

} // namespace derivean::simulation::planetEvolution
