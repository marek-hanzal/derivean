#pragma once

#include <cstdint>

namespace derivean::render::simulation {

// Uniform parameters for Stage 0/1 initialization of the GPU Chebyshev matrix-exponential mantle diffusion pass.
struct PlanetMantleDiffusionInitializeUniforms {
    std::uint32_t cellCount = 0U;
    // bit 0 = upper mantle channel active, bit 1 = lower mantle channel active, bit 2 = broad inhibition channel active.
    std::uint32_t activeChannelMask = 0U;
    std::uint32_t isFinalStage = 0U;
    float broadRelaxationFactor = 0.0f;
    float upperFirstStageCoefficient = 0.0f;
    float lowerFirstStageCoefficient = 0.0f;
    float broadFirstStageCoefficient = 0.0f;
    float broadFromUpperFirstStageCoefficient = 0.0f;
};

} // namespace derivean::render::simulation
