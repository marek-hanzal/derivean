#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct PlanetEdgeFluxUniforms {
    std::uint32_t edgeCount = 0U;
    float gravityMetersPerSecondSquared = 9.81f;
    std::uint32_t reservedPadding0 = 0U;
    std::uint32_t reservedPadding1 = 0U;
};

} // namespace derivean::render::simulation
