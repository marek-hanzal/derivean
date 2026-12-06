#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct PlanetEdgeFluxUniforms {
    std::uint32_t edgeCount = 0U;
    float gravityMetersPerSecondSquared = 9.81f;
    float mantleLateralDiffusivitySquareMetersPerSecond = 0.0f;
    float stepDeltaSeconds = 0.016f;
};

} // namespace derivean::render::simulation
