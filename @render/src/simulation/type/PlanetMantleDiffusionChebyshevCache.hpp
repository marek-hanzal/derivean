#pragma once

#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Cached 1D Chebyshev matrix-exponential polynomial weights for a given (stepDeltaSeconds, diffusivities, grid) tuple.
struct PlanetMantleDiffusionChebyshevCache {
    bool isValid = false;
    double cachedStepDeltaSeconds = 0.0;
    double cachedUpperDiffusivitySquareMetersPerSecond = 0.0;
    double cachedLowerDiffusivitySquareMetersPerSecond = 0.0;
    double cachedBroadDiffusivitySquareMetersPerSecond = 0.0;
    double cachedBroadInhibitionLengthMeters = 0.0;
    double cachedSpectralBoundPerSquareMeter = 0.0;
    double broadRelaxationFactor = 0.0;
    std::uint32_t maximumStageDegree = 0U;
    std::vector<float> upperStageCoefficients;
    std::vector<float> lowerStageCoefficients;
    std::vector<float> broadStageCoefficients;
    std::vector<float> broadFromUpperStageCoefficients;
    std::vector<std::uint32_t> stageActiveChannelMasks;
};

} // namespace derivean::render::simulation
