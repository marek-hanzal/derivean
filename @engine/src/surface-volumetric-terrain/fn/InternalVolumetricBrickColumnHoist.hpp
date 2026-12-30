#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedHoist.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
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

// Prepares all 19x19 horizontal brick columns, vertical projections, stratified tile blends, and copy-safe
// SharedColumnHorizonProfile-backed PreparedGeologicalColumnStack pointers with zero per-brick heap allocations.
[[nodiscard]] inline VolumetricBrickHoistedSummary prepareVolumetricBrickHoistedColumns(
    const VolumetricTerrainColumnGrid& columnGrid,
    std::array<PreparedVolumetricColumn, volumetricHorizontalCornerTotal>& preparedColumnsOut,
    std::array<terrainArchetypes::ArchetypeThreeDimensionalColumnCache, volumetricHorizontalCornerTotal>&
        columnArchetypeCachesOut,
    std::array<HoistedColumnVerticalProjection, volumetricHorizontalCornerTotal>& columnProjectionsOut,
    std::array<HoistedStratifiedColumnBlend, volumetricHorizontalCornerTotal>& hoistedStratifiedColumnsOut,
    std::array<terrainArchetypes::OwnedGeologicalColumnStack, volumetricHorizontalCornerTotal>&
        fallbackGeologicalStacksOut) noexcept {
    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    const bool hasPrebuiltGeologicalStacks =
        columnGrid.hasActiveGeologicalVolumeStack &&
        columnGrid.cornerGeologicalColumnStacks.size() == volumetricHorizontalCornerTotal;
    const bool hasSharedHorizonProfiles =
        !columnGrid.uniqueHorizonProfiles.empty() &&
        columnGrid.cornerHorizonProfileIndices.size() == volumetricHorizontalCornerTotal;
    const terrainArchetypes::SharedColumnHorizonProfile* profileBegin =
        hasSharedHorizonProfiles ? columnGrid.uniqueHorizonProfiles.data() : nullptr;
    const terrainArchetypes::SharedColumnHorizonProfile* profileEnd =
        hasSharedHorizonProfiles ? (profileBegin + columnGrid.uniqueHorizonProfiles.size()) : nullptr;

    VolumetricBrickHoistedSummary summary{};
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
            const VolumetricTerrainColumnContext& cornerColumn = columnGrid.cornerColumns[slot];
            const terrainArchetypes::PreparedGeologicalColumnStack* geologicalStackPointer = nullptr;
            if (cornerColumn.hasGeologicalStackRecipe && cornerColumn.geologicalStackRecipeWeight > 1.0e-5f) {
                if (hasPrebuiltGeologicalStacks) {
                    const auto& prebuilt = columnGrid.cornerGeologicalColumnStacks[slot];
                    if (hasSharedHorizonProfiles) {
                        const std::uint16_t profileIndex = columnGrid.cornerHorizonProfileIndices[slot];
                        const bool pointerInRange =
                            prebuilt.horizonProfile >= profileBegin && prebuilt.horizonProfile < profileEnd;
                        if (pointerInRange) {
                            geologicalStackPointer = &prebuilt;
                        } else if (profileIndex < columnGrid.uniqueHorizonProfiles.size()) {
                            fallbackGeologicalStacksOut[slot].columnStack = prebuilt;
                            fallbackGeologicalStacksOut[slot].columnStack.horizonProfile =
                                &columnGrid.uniqueHorizonProfiles[profileIndex];
                            geologicalStackPointer = &fallbackGeologicalStacksOut[slot].columnStack;
                        }
                    } else if (prebuilt.horizonProfile != nullptr) {
                        geologicalStackPointer = &prebuilt;
                    }
                }
                if (geologicalStackPointer == nullptr) {
                    fallbackGeologicalStacksOut[slot] =
                        prepareVolumetricGeologicalColumnStack(cornerColumn, columnGrid.stratigraphyState);
                    geologicalStackPointer = &fallbackGeologicalStacksOut[slot].columnStack;
                }
            }
            const PreparedVolumetricColumn prepared = prepareVolumetricColumn(cornerColumn, geologicalStackPointer);
            preparedColumnsOut[slot] = prepared;
            if (geologicalStackPointer == nullptr) {
                columnArchetypeCachesOut[slot] = {};
            }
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

struct VolumetricBrickCornerMetadata {
    std::array<double, volumetricHorizontalCornerTotal> columnBaseRadials{};
    std::array<core::Vector3Double, volumetricHorizontalCornerTotal> columnSpheres{};
    std::array<double, volumetricHorizontalCornerTotal> columnMinimumActiveY{};
    std::array<double, volumetricHorizontalCornerTotal> columnMaximumActiveY{};
    std::array<std::uint8_t, volumetricHorizontalCornerTotal> columnFlags{};
    bool anyColumnHasBasalArch = false;
};

// Populates per-column brick metadata, recipe interning, Y-column sphere projections, and VolumeStack invariants.
inline void prepareVolumetricBrickCornerMetadata(
    const std::array<PreparedVolumetricColumn, volumetricHorizontalCornerTotal>& preparedColumns,
    const std::array<HoistedStratifiedColumnBlend, volumetricHorizontalCornerTotal>& hoistedStratifiedColumns,
    std::array<terrainArchetypes::ArchetypeThreeDimensionalColumnCache, volumetricHorizontalCornerTotal>&
        columnArchetypeCachesInOut,
    const terrainArchetypes::PreparedBolideTileCraterList* preparedBolideCraters, bool geometryOnlyForCollision,
    double brickMinimumCornerY, double brickMaximumCornerY, double extraShellPadMeters,
    VolumetricBrickGeologicalStackCache& activeStackCacheInOut, VolumetricBrickCornerMetadata& metadataOut) {
    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    metadataOut.anyColumnHasBasalArch = false;
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        const bool skipPlaneEighteenZ = geometryOnlyForCollision && (cornerZ == cornerCount - 1U);
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
            const PreparedVolumetricColumn& prepared = preparedColumns[slot];
            const HoistedStratifiedColumnBlend& hoistedStratified = hoistedStratifiedColumns[slot];
            const bool skipPlaneEighteenHorizontal =
                skipPlaneEighteenZ || (geometryOnlyForCollision && cornerX == cornerCount - 1U);
            const bool hasActiveVolumeStack = prepared.geologicalColumnStack != nullptr &&
                                              prepared.geologicalStackRecipe != nullptr &&
                                              prepared.geologicalStackWeight > 1.0e-5;
            const bool hasLandThreeDimensionalDetail = !hasActiveVolumeStack &&
                                                       prepared.hasThreeDimensionalLandArchetype &&
                                                       prepared.archetypeThreeDimensionalDetailAmplitudeMeters > 1.0e-5;
            metadataOut.columnMinimumActiveY[slot] =
                prepared.solidBedElevationMeters - prepared.activeUndercutExtentMeters - extraShellPadMeters;
            metadataOut.columnMaximumActiveY[slot] =
                prepared.solidBedElevationMeters + prepared.activeOverhangExtentMeters + extraShellPadMeters;

            terrainArchetypes::ArchetypeThreeDimensionalColumnCache& archetypeCache = columnArchetypeCachesInOut[slot];
            if (!skipPlaneEighteenHorizontal && hasLandThreeDimensionalDetail && !hoistedStratified.fullyStratified &&
                prepared.archetypeWorldContext != nullptr && prepared.archetypeRegionalWeights != nullptr &&
                brickMaximumCornerY >= metadataOut.columnMinimumActiveY[slot] &&
                brickMinimumCornerY <= metadataOut.columnMaximumActiveY[slot]) {
                archetypeCache = terrainArchetypes::prepareArchetypeThreeDimensionalColumnCache(
                    {prepared.surfaceDirectionUnit.x, prepared.surfaceDirectionUnit.y, prepared.surfaceDirectionUnit.z},
                    prepared.solidBedElevationMeters, *prepared.archetypeWorldContext,
                    *prepared.archetypeRegionalWeights, prepared.archetypeHorizontalFilterWidthMeters, false,
                    preparedBolideCraters);
            }
            const bool activeLandDetail =
                hasLandThreeDimensionalDetail && archetypeCache.hasActiveThreeDimensionalDetail;
            const bool flatBypass = !hasActiveVolumeStack && prepared.sculptingWeight <= 1.0e-6 && !activeLandDetail &&
                                    prepared.stratifiedContinuumTileCount == 0U;
            metadataOut.columnFlags[slot] =
                static_cast<std::uint8_t>((skipPlaneEighteenHorizontal ? 1U : 0U) | (hasActiveVolumeStack ? 2U : 0U) |
                                          (activeLandDetail ? 4U : 0U) | (flatBypass ? 8U : 0U));
            if (hasActiveVolumeStack && !skipPlaneEighteenHorizontal && !hoistedStratified.fullyStratified &&
                brickMaximumCornerY >= metadataOut.columnMinimumActiveY[slot] &&
                brickMinimumCornerY <= metadataOut.columnMaximumActiveY[slot]) {
                const std::uint16_t recipeSlot = activeStackCacheInOut.internRecipeConstants(
                    *prepared.geologicalStackRecipe, prepared.archetypeHorizontalFilterWidthMeters);
                activeStackCacheInOut.columnRecipeIndices[slot] = recipeSlot;
                const auto& recipeConstants = activeStackCacheInOut.uniqueRecipes[recipeSlot].constants;
                metadataOut.anyColumnHasBasalArch = metadataOut.anyColumnHasBasalArch || recipeConstants.hasBasalArch;
                metadataOut.columnBaseRadials[slot] =
                    glm::dot(prepared.planetFixedSurfaceMeters, prepared.surfaceDirectionUnit);
                metadataOut.columnSpheres[slot] = {
                    prepared.surfaceDirectionUnit.x * prepared.geologicalColumnStack->planetRadiusMeters,
                    prepared.surfaceDirectionUnit.y * prepared.geologicalColumnStack->planetRadiusMeters,
                    prepared.surfaceDirectionUnit.z * prepared.geologicalColumnStack->planetRadiusMeters,
                };
                activeStackCacheInOut.columnInvariants[slot] =
                    terrainArchetypes::detail::prepareColumnVolumeStackInvariants(
                        *prepared.geologicalColumnStack, recipeConstants, &metadataOut.columnSpheres[slot]);
                activeStackCacheInOut.columnInvariantsValid[slot] = 1U;
            }
        }
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
