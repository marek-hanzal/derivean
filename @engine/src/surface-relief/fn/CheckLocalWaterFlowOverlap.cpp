#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer {

bool chartBoundsOverlapWetWaterFlowCells(const LocalSurfaceFlowSnapshot& patch, const SurfaceExplorer& explorer,
                                         double radiusMeters, glm::dvec2 minimumChartMeters,
                                         glm::dvec2 maximumChartMeters) noexcept {
    const std::size_t side = static_cast<std::size_t>(patch.gridSideCells);
    if (patch.fluidKind != SurfaceFlowFluidKind::Water || side < 2U || !(patch.cellSpacingMeters > 0.0) ||
        patch.mobileDepthMeters.size() < side * side || patch.initialWaterMask.size() < side * side ||
        !(radiusMeters > 0.0)) {
        return true;
    }
    const double inverseRadius = 1.0 / radiusMeters;
    const std::array<glm::dvec2, 4U> chartCorners{{
        {minimumChartMeters.x, minimumChartMeters.y},
        {maximumChartMeters.x, minimumChartMeters.y},
        {minimumChartMeters.x, maximumChartMeters.y},
        {maximumChartMeters.x, maximumChartMeters.y},
    }};
    double minimumLocalEast = std::numeric_limits<double>::infinity();
    double maximumLocalEast = -std::numeric_limits<double>::infinity();
    double minimumLocalSouth = std::numeric_limits<double>::infinity();
    double maximumLocalSouth = -std::numeric_limits<double>::infinity();
    for (const glm::dvec2& corner : chartCorners) {
        const glm::dvec3 direction = glm::normalize(explorer.up + (corner.x * inverseRadius) * explorer.east +
                                                    (corner.y * inverseRadius) * explorer.south);
        const double normalDot = glm::dot(direction, patch.centerDirectionUnit);
        if (!(normalDot > 0.2)) {
            return true;
        }
        const double scale = patch.planetRadiusMeters / normalDot;
        const double localEast = glm::dot(direction, patch.eastAxisUnit) * scale;
        const double localSouth = glm::dot(direction, patch.southAxisUnit) * scale;
        minimumLocalEast = std::min(minimumLocalEast, localEast);
        maximumLocalEast = std::max(maximumLocalEast, localEast);
        minimumLocalSouth = std::min(minimumLocalSouth, localSouth);
        maximumLocalSouth = std::max(maximumLocalSouth, localSouth);
    }
    if (maximumLocalEast < -patch.halfExtentMeters || minimumLocalEast > patch.halfExtentMeters ||
        maximumLocalSouth < -patch.halfExtentMeters || minimumLocalSouth > patch.halfExtentMeters) {
        return false;
    }
    const double clampedMinimumEast = std::clamp(minimumLocalEast, -patch.halfExtentMeters, patch.halfExtentMeters);
    const double clampedMaximumEast = std::clamp(maximumLocalEast, -patch.halfExtentMeters, patch.halfExtentMeters);
    const double clampedMinimumSouth = std::clamp(minimumLocalSouth, -patch.halfExtentMeters, patch.halfExtentMeters);
    const double clampedMaximumSouth = std::clamp(maximumLocalSouth, -patch.halfExtentMeters, patch.halfExtentMeters);
    const auto toCellIndex = [&](double localMeters) noexcept -> int {
        return static_cast<int>(std::floor((localMeters + patch.halfExtentMeters) / patch.cellSpacingMeters));
    };
    const int maximumCell = static_cast<int>(side - 1U);
    const int startColumn = std::clamp(toCellIndex(clampedMinimumEast) - 2, 0, maximumCell);
    const int endColumn = std::clamp(toCellIndex(clampedMaximumEast) + 2, 0, maximumCell);
    const int startRow = std::clamp(toCellIndex(clampedMinimumSouth) - 2, 0, maximumCell);
    const int endRow = std::clamp(toCellIndex(clampedMaximumSouth) + 2, 0, maximumCell);
    if ((endRow - startRow + 1) * (endColumn - startColumn + 1) > 4096) {
        return true;
    }
    for (int row = startRow; row <= endRow; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (int column = startColumn; column <= endColumn; ++column) {
            const std::size_t cellIndex = rowOffset + static_cast<std::size_t>(column);
            if (patch.mobileDepthMeters[cellIndex] > 1.0e-3f || patch.initialWaterMask[cellIndex] != 0U) {
                return true;
            }
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceExplorer
