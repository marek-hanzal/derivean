#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::crustalImpacts {

// Deduplicated Voronoi cell and enclosing Delaunay triangle coverage sampled across a hoisted region's center and
// boundary corners.
struct RegionalImpactCellCoverage {
    std::array<std::uint32_t, 12U> uniqueRegionCells{};
    std::uint32_t uniqueCellCount = 0U;
    std::uint32_t authoritativeCenterCell = std::numeric_limits<std::uint32_t>::max();
    std::array<std::uint32_t, 3U> centerTriangleVertices{};
    std::array<double, 3U> centerTriangleWeights{};
    std::array<std::uint32_t, 8U> boundaryPointCells{};
    std::array<std::array<std::uint32_t, 3U>, 8U> boundaryPointVertices{};
    std::array<std::array<double, 3U>, 8U> boundaryPointWeights{};
    std::size_t samplePointCount = 0U;
    bool allPointsInSingleTriangle = false;
    bool allPointsStrictlyInCenterCell = false;
    bool valid = false;
};

} // namespace derivean::simulation::crustalImpacts
