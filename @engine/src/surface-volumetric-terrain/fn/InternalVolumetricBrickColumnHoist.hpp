#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedHoist.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline constexpr std::size_t volumetricHorizontalCornerTotal =
    static_cast<std::size_t>(volumetricBrickSampledCornersPerSide) *
    static_cast<std::size_t>(volumetricBrickSampledCornersPerSide);
inline constexpr std::size_t volumetricTotalSampledCorners =
    volumetricHorizontalCornerTotal * static_cast<std::size_t>(volumetricBrickSampledCornersPerSide);

struct VolumetricBrickHoistedSummary {
    bool anyColumnNeedsMacroField = false;
    bool anyStratifiedTile = false;
    double minimumBrickSurfaceY = std::numeric_limits<double>::infinity();
    double maximumBrickSurfaceY = -std::numeric_limits<double>::infinity();
};

// Prepares all 19x19 horizontal brick columns, vertical projections, stratified tile blends, and column-hoisted
// PreparedGeologicalColumnStack pointers with zero per-brick heap allocations.
[[nodiscard]] inline VolumetricBrickHoistedSummary prepareVolumetricBrickHoistedColumns(
    const VolumetricTerrainColumnGrid& columnGrid,
    std::array<PreparedVolumetricColumn, volumetricHorizontalCornerTotal>& preparedColumnsOut,
    std::array<terrainArchetypes::ArchetypeThreeDimensionalColumnCache, volumetricHorizontalCornerTotal>&
        columnArchetypeCachesOut,
    std::array<HoistedColumnVerticalProjection, volumetricHorizontalCornerTotal>& columnProjectionsOut,
    std::array<HoistedStratifiedColumnBlend, volumetricHorizontalCornerTotal>& hoistedStratifiedColumnsOut,
    std::array<terrainArchetypes::PreparedGeologicalColumnStack, volumetricHorizontalCornerTotal>&
        fallbackGeologicalStacksOut) noexcept {
    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    const bool hasPrebuiltGeologicalStacks =
        columnGrid.hasActiveGeologicalVolumeStack &&
        columnGrid.cornerGeologicalColumnStacks.size() == volumetricHorizontalCornerTotal;

    VolumetricBrickHoistedSummary summary{};
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
            const VolumetricTerrainColumnContext& cornerColumn = columnGrid.cornerColumns[slot];
            const terrainArchetypes::PreparedGeologicalColumnStack* geologicalStackPointer = nullptr;
            if (cornerColumn.hasGeologicalStackRecipe && cornerColumn.geologicalStackRecipeWeight > 1.0e-5f) {
                if (hasPrebuiltGeologicalStacks) {
                    geologicalStackPointer = &columnGrid.cornerGeologicalColumnStacks[slot];
                } else {
                    fallbackGeologicalStacksOut[slot] =
                        terrainArchetypes::prepareGeologicalColumnStack(cornerColumn.archetypeWorldContext);
                    geologicalStackPointer = &fallbackGeologicalStacksOut[slot];
                }
            }
            const PreparedVolumetricColumn prepared = prepareVolumetricColumn(cornerColumn, geologicalStackPointer);
            preparedColumnsOut[slot] = prepared;
            columnArchetypeCachesOut[slot] = {};
            summary.minimumBrickSurfaceY = std::min(
                summary.minimumBrickSurfaceY, prepared.solidBedElevationMeters - prepared.activeUndercutExtentMeters);
            summary.maximumBrickSurfaceY = std::max(
                summary.maximumBrickSurfaceY, prepared.solidBedElevationMeters + prepared.activeOverhangExtentMeters);
            summary.anyStratifiedTile = summary.anyStratifiedTile || prepared.stratifiedContinuumTileCount > 0U;
            hoistedStratifiedColumnsOut[slot] =
                prepared.stratifiedContinuumTileCount > 0U
                    ? buildHoistedStratifiedColumnBlend(prepared.stratifiedContinuumTiles,
                                                        prepared.stratifiedContinuumTileCount,
                                                        prepared.surfaceDirectionUnit)
                    : HoistedStratifiedColumnBlend{};
            if (!hoistedStratifiedColumnsOut[slot].fullyStratified) {
                summary.anyColumnNeedsMacroField = true;
                columnProjectionsOut[slot] =
                    buildHoistedColumnVerticalProjection(prepared, columnGrid.chartEastUnit, columnGrid.chartSouthUnit);
            }
        }
    }
    return summary;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
