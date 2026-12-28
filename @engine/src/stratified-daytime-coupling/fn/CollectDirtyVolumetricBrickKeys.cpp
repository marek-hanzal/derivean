#include "stratified-daytime-coupling/fn/StratifiedDirtyRegionTracker.hpp"

#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickKey> collectOverlappingVolumetricBrickKeys(
    const StratifiedDirtyRegionMask& dirtyMask, std::uint32_t brickEdgeMeters, double ghostApronMeters) {
    std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickKey> keys;
    if (!dirtyMask.hasAnyDirtyRegion) {
        return keys;
    }
    const std::uint32_t safeEdge = std::max<std::uint32_t>(brickEdgeMeters, 1U);
    const double edgeDouble = static_cast<double>(safeEdge);
    const double apron = std::max(0.0, ghostApronMeters);
    const double spacing = std::max(dirtyMask.columnSpacingMeters, minimumCoupledCellSpacingMeters);
    const std::size_t columnCount =
        static_cast<std::size_t>(dirtyMask.columnCountEast) * static_cast<std::size_t>(dirtyMask.columnCountNorth);
    const auto floorGrid = [edgeDouble](double coordinateMeters) noexcept -> std::int32_t {
        return static_cast<std::int32_t>(std::floor(coordinateMeters / edgeDouble));
    };

    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (columnIndex >= dirtyMask.dirtyColumnFlags.size() || dirtyMask.dirtyColumnFlags[columnIndex] == 0U) {
            continue;
        }
        const auto eastIndex = static_cast<std::uint32_t>(columnIndex % dirtyMask.columnCountEast);
        const auto northIndex = static_cast<std::uint32_t>(columnIndex / dirtyMask.columnCountEast);
        const double columnMinimumEast = dirtyMask.originEastMeters + static_cast<double>(eastIndex) * spacing - apron;
        const double columnMaximumEast = columnMinimumEast + spacing + 2.0 * apron;
        const double columnMinimumNorth = dirtyMask.originNorthMeters + static_cast<double>(northIndex) * spacing;
        const double columnMaximumNorth = columnMinimumNorth + spacing;
        const double columnMinimumSouth = -columnMaximumNorth - apron;
        const double columnMaximumSouth = -columnMinimumNorth + apron;
        const double columnMinimumElevation = dirtyMask.dirtyColumnMinimumElevationMeters[columnIndex] - apron;
        const double columnMaximumElevation = dirtyMask.dirtyColumnMaximumElevationMeters[columnIndex] + apron;

        const std::int32_t minimumEastBrick = floorGrid(columnMinimumEast);
        const std::int32_t maximumEastBrick = floorGrid(columnMaximumEast);
        const std::int32_t minimumSouthBrick = floorGrid(columnMinimumSouth);
        const std::int32_t maximumSouthBrick = floorGrid(columnMaximumSouth);
        const std::int32_t minimumElevationBrick = floorGrid(columnMinimumElevation);
        const std::int32_t maximumElevationBrick = floorGrid(columnMaximumElevation);
        for (std::int32_t southBrick = minimumSouthBrick; southBrick <= maximumSouthBrick; ++southBrick) {
            for (std::int32_t elevationBrick = minimumElevationBrick; elevationBrick <= maximumElevationBrick;
                 ++elevationBrick) {
                for (std::int32_t eastBrick = minimumEastBrick; eastBrick <= maximumEastBrick; ++eastBrick) {
                    keys.push_back(surfaceVolumetricTerrain::VolumetricTerrainBrickKey{
                        .originEastMeters = eastBrick * static_cast<std::int32_t>(safeEdge),
                        .originElevationMeters = elevationBrick * static_cast<std::int32_t>(safeEdge),
                        .originSouthMeters = southBrick * static_cast<std::int32_t>(safeEdge),
                        .brickEdgeMeters = safeEdge,
                        .coarseEdgesMask = 0U,
                    });
                }
            }
        }
    }
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    return keys;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
