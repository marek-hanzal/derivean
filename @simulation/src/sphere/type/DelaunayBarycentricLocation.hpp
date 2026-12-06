#pragma once

#include <array>
#include <cstdint>

namespace derivean::simulation::sphere {

struct DelaunayBarycentricLocation {
    std::uint32_t triangleIndex = 0U;
    std::uint32_t nearestCellIndex = 0U;
    std::array<std::uint32_t, 3> vertexCellIndices{0U, 0U, 0U};
    std::array<double, 3> barycentricWeights{1.0, 0.0, 0.0};
};

} // namespace derivean::simulation::sphere
