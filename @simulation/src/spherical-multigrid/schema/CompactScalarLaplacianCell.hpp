#pragma once

#include <array>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid {

// Cached static scalar Laplacian stencil cell derived purely from immutable VoronoiSphereGrid geometry.
struct CompactScalarLaplacianCell {
    std::array<std::uint32_t, 6U> neighborCellIndices{};
    std::array<double, 6U> geometricEdgeFactors{}; // L_e / d_e [dimensionless]
    double cellAreaSquareMeters = 0.0;
    double geometricDiagonalSum = 0.0;
    std::uint8_t neighborCount = 0U;
};

} // namespace derivean::simulation::sphericalMultigrid
