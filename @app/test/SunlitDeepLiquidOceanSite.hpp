#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::application::test {

// Locates a sunlit deep open-ocean column (> 40 m liquid water, <= 2% sea ice, preferring columns whose Voronoi
// neighbors are also deep open water so multi-hundred-meter live-flow flight/teleport legs stay strictly offshore).
[[nodiscard]] inline core::Vector3Double findSunlitDeepLiquidOceanSite(const engine::planetRun::Snapshot& snapshot,
                                                                       glm::dvec3 sunDirectionUnit) {
    const auto& grid = *snapshot.surfaceGrid();
    const auto* columns = snapshot.columns();
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    const auto isDeepOpenWaterColumn = [&](std::uint32_t columnIndex) {
        const auto flowColumn = engine::surfaceFlowPatch::readAuthoritativeFlowColumnData(snapshot, columnIndex);
        if (!(flowColumn.availableLiquidDepthMeters > 40.0) ||
            flowColumn.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
            return false;
        }
        if (columns != nullptr && columnIndex < columns->surfaceIceFraction.size() &&
            columns->surfaceIceFraction[columnIndex] > 0.02) {
            return false;
        }
        return true;
    };
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        if (!isDeepOpenWaterColumn(column)) {
            continue;
        }
        bool allNeighborsDeepWater = true;
        for (const std::uint32_t neighbor : grid.cellNeighborIndices[column]) {
            if (!isDeepOpenWaterColumn(neighbor)) {
                allNeighborsDeepWater = false;
                break;
            }
        }
        const auto& direction = grid.cellDirections[column];
        const double sunDot = direction.coordinateX * sunDirectionUnit.x + direction.coordinateY * sunDirectionUnit.y +
                              direction.coordinateZ * sunDirectionUnit.z;
        const double score = (allNeighborsDeepWater ? 1000.0 : 0.0) + sunDot * 100.0;
        if (sunDot > 0.25 && score > bestScore) {
            bestScore = score;
            bestDirection = direction;
        }
    }
    return bestDirection;
}

} // namespace derivean::application::test
