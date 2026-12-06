#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct PlanetEdgeFluxUniforms {
    std::uint32_t edgeCount = 0U;
    float gravityMetersPerSecondSquared = 9.81f;
    float paddingEdgeFlux0 = 0.0f;
    float paddingEdgeFlux1 = 0.0f;
};

} // namespace derivean::render::simulation
