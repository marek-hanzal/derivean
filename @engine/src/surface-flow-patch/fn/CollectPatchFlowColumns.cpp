#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"

#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void appendUniqueColumnIndex(std::vector<std::uint32_t>& columns, std::uint32_t columnIndex,
                             std::uint32_t totalColumns) {
    if (columnIndex >= totalColumns) {
        return;
    }
    if (std::ranges::find(columns, columnIndex) == columns.end()) {
        columns.push_back(columnIndex);
    }
}

} // namespace

void collectOverlappingPatchColumns(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                    const LocalSurfaceFlowPatch& patch, std::vector<std::uint32_t>& uniqueColumnsOut) {
    uniqueColumnsOut.clear();
    const std::uint32_t totalColumns = grid.totalCellCount;
    if (totalColumns == 0U || !(patch.planetRadiusMeters > 0.0)) {
        return;
    }

    const double halfExtentMeters = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    const double capHalfAngleRadians =
        (halfExtentMeters * std::sqrt(2.0) + patch.cellSpacingMeters) / patch.planetRadiusMeters;
    const double minimumCapCosine = std::cos(std::min(capHalfAngleRadians, 3.141592653589793));

    for (std::uint32_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        const auto& cellDirection = grid.cellDirections[columnIndex];
        const double cosineAngle = cellDirection.coordinateX * patch.centerDirectionUnit.x +
                                   cellDirection.coordinateY * patch.centerDirectionUnit.y +
                                   cellDirection.coordinateZ * patch.centerDirectionUnit.z;
        if (cosineAngle >= minimumCapCosine) {
            appendUniqueColumnIndex(uniqueColumnsOut, columnIndex, totalColumns);
        }
    }

    constexpr std::array<std::pair<double, double>, 5> cornerOffsets{{
        {0.0, 0.0},
        {-1.0, -1.0},
        {1.0, -1.0},
        {-1.0, 1.0},
        {1.0, 1.0},
    }};
    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    for (const auto [eastScale, southScale] : cornerOffsets) {
        const glm::dvec3 direction =
            glm::normalize(patch.centerDirectionUnit +
                           patch.eastAxisUnit * ((eastScale * halfExtentMeters) / patch.planetRadiusMeters) +
                           patch.southAxisUnit * ((southScale * halfExtentMeters) / patch.planetRadiusMeters));
        const core::Vector3Double sphereDirection{direction.x, direction.y, direction.z};
        const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, sphereDirection, hint);
        for (const std::uint32_t vertexColumn : location.vertexCellIndices) {
            appendUniqueColumnIndex(uniqueColumnsOut, vertexColumn, totalColumns);
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
