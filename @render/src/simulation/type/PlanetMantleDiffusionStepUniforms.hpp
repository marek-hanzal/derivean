#pragma once

#include <cstdint>

namespace derivean::render::simulation {

// Uniform parameters for Stage k >= 2 of the GPU Chebyshev matrix-exponential mantle diffusion recurrence.
struct PlanetMantleDiffusionStepUniforms {
    std::uint32_t cellCount = 0U;
    std::uint32_t stageIndex = 0U;
    // bit 0 = upper mantle channel active, bit 1 = lower mantle channel active, bit 2 = broad inhibition channel active.
    std::uint32_t activeChannelMask = 0U;
    std::uint32_t isFinalStage = 0U;
    float upperStageCoefficient = 0.0f;
    float lowerStageCoefficient = 0.0f;
    float broadStageCoefficient = 0.0f;
    float broadFromUpperStageCoefficient = 0.0f;
};

} // namespace derivean::render::simulation
