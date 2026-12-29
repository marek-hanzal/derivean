#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeCornerBlend.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Evaluates exact analytical macro land-archetype elevation at every 19x19 corner (plus a 1-ring symmetric halo for
// seamless boundary gradients) on coarser Band A bricks (anchorSpacing >= 4 m) so 64..256 m bricks match Band B's
// 16 m meshlet sampling node-for-node without 64 m bilinear planar faceting or multi-meter Band A/B height steps.
inline void refineCoarseLandArchetypeCornerGrid(const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                                VolumetricTerrainColumnGrid& columnGrid) noexcept {
    if (!columnGrid.valid || columnGrid.anchorSpacingMeters < 4.0) {
        return;
    }
    bool hasAnyLandArchetype = false;
    bool hasAnyBolideArchetype = false;
    std::uint64_t bolidePlanetSeed = 0U;
    for (const VolumetricTerrainColumnContext& anchor : columnGrid.anchorColumns) {
        if (!anchor.isArchetypeFallbackGrey && !anchor.hasWater && isLandArchetypeIdentifier(anchor.primaryArchetype)) {
            hasAnyLandArchetype = true;
            if (anchor.archetypeRegionalWeights.weights[terrainArchetypes::archetypeIdentifierIndex(
                    terrainArchetypes::ArchetypeIdentifier::BolideImpactField)] > 0.0f) {
                hasAnyBolideArchetype = true;
                bolidePlanetSeed = anchor.archetypeWorldContext.planetSeed;
            }
        }
    }
    if (!hasAnyLandArchetype) {
        return;
    }

    const double horizontalCornerOriginOffsetMeters =
        computeVolumetricHorizontalCornerOriginOffsetMeters(columnGrid.voxelSpacingMeters);
    const double filterWidthMeters = std::max(columnGrid.voxelSpacingMeters, 0.25);
    thread_local terrainArchetypes::PreparedBolideTileCraterList cornerBolideCraters{};
    cornerBolideCraters.valid = false;
    if (hasAnyBolideArchetype) {
        const double halfSpanMeters = 0.5 * static_cast<double>(columnGrid.brickEdgeMeters);
        const double centerEast = static_cast<double>(columnGrid.originEastMeters) + halfSpanMeters;
        const double centerSouth = static_cast<double>(columnGrid.originSouthMeters) + halfSpanMeters;
        const glm::dvec3 centerUnit = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
            explorer, {centerEast / radiusMeters, 1.0, centerSouth / radiusMeters}));
        const double boundingRadiusMeters =
            std::hypot(halfSpanMeters + horizontalCornerOriginOffsetMeters + columnGrid.voxelSpacingMeters,
                       halfSpanMeters + horizontalCornerOriginOffsetMeters + columnGrid.voxelSpacingMeters) *
                1.05 +
            2.0;
        terrainArchetypes::prepareBolideTileCraterList({centerUnit.x, centerUnit.y, centerUnit.z}, boundingRadiusMeters,
                                                       radiusMeters, filterWidthMeters, bolidePlanetSeed,
                                                       cornerBolideCraters);
    }
    const auto* activeBolideCraters = cornerBolideCraters.valid ? &cornerBolideCraters : nullptr;

    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    constexpr std::uint32_t haloCount = volumetricBrickSampledCornersPerSide + 2U;
    constexpr std::size_t haloTotal = static_cast<std::size_t>(haloCount) * static_cast<std::size_t>(haloCount);
    std::array<double, haloTotal> haloBedElevationMeters{};
    std::array<std::uint8_t, haloTotal> haloRefinedFlags{};

    for (std::uint32_t haloZ = 0U; haloZ < haloCount; ++haloZ) {
        const double chartSouthMeters =
            static_cast<double>(columnGrid.originSouthMeters) - horizontalCornerOriginOffsetMeters +
            static_cast<double>(static_cast<int>(haloZ) - 1) * columnGrid.voxelSpacingMeters;
        for (std::uint32_t haloX = 0U; haloX < haloCount; ++haloX) {
            const double chartEastMeters =
                static_cast<double>(columnGrid.originEastMeters) - horizontalCornerOriginOffsetMeters +
                static_cast<double>(static_cast<int>(haloX) - 1) * columnGrid.voxelSpacingMeters;
            const std::size_t haloSlot = static_cast<std::size_t>(haloZ) * haloCount + haloX;
            const glm::dvec3 exactDirectionUnit = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                explorer, {chartEastMeters / radiusMeters, 1.0, chartSouthMeters / radiusMeters}));
            terrainArchetypes::RegionalArchetypeWeights blendedWeights{};
            const terrainArchetypes::WorldArchetypeContext blendedContext = interpolateAnchorWorldArchetypeContext(
                columnGrid, {chartEastMeters, chartSouthMeters}, exactDirectionUnit, radiusMeters, blendedWeights);
            const bool isInteriorCorner = haloZ >= 1U && haloZ <= cornerCount && haloX >= 1U && haloX <= cornerCount;
            if (blendedContext.hasWater || blendedWeights.isFallback ||
                !isLandArchetypeIdentifier(blendedWeights.primaryIdentifier)) {
                haloBedElevationMeters[haloSlot] =
                    isInteriorCorner
                        ? columnGrid.cornerColumns[static_cast<std::size_t>(haloZ - 1U) * cornerCount + (haloX - 1U)]
                              .solidBedElevationMeters
                        : blendedContext.solidSeabedElevationMeters;
                continue;
            }
            terrainArchetypes::ArchetypeCachedPointSample cornerCachedPoint{};
            const terrainArchetypes::ArchetypeLandCornerElevationSample sample =
                terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
                    blendedContext.unitDirection, blendedContext, blendedWeights,
                    columnGrid.sculptingLevelOfDetailWeight, filterWidthMeters,
                    isInteriorCorner ? &cornerCachedPoint : nullptr, activeBolideCraters, nullptr, false);
            if (!sample.valid) {
                continue;
            }
            haloBedElevationMeters[haloSlot] = sample.solidBedElevationMeters;
            haloRefinedFlags[haloSlot] = 1U;
            if (isInteriorCorner) {
                VolumetricTerrainColumnContext& corner =
                    columnGrid.cornerColumns[static_cast<std::size_t>(haloZ - 1U) * cornerCount + (haloX - 1U)];
                corner.surfaceDirectionUnit = exactDirectionUnit;
                corner.planetFixedSurfaceMeters = exactDirectionUnit * radiusMeters;
                corner.solidBedElevationMeters = sample.solidBedElevationMeters;
                corner.archetypeWorldContext = blendedContext;
                corner.archetypeRegionalWeights = blendedWeights;
                corner.primaryArchetype = blendedWeights.primaryIdentifier;
                corner.isArchetypeFallbackGrey = false;
                corner.archetypeThreeDimensionalDetailAmplitudeMeters = sample.threeDimensionalDetailAmplitudeMeters;
                const auto resolvedRecipe = terrainArchetypes::resolveArchetypeGeologicalStackRecipe(
                    blendedWeights.primaryIdentifier, blendedContext, blendedWeights);
                corner.hasGeologicalStackRecipe = resolvedRecipe.active;
                corner.geologicalStackRecipeWeight = resolvedRecipe.activeWeight;
                corner.geologicalStackRecipe = resolvedRecipe.recipe;
                corner.geologicalColumnMacroCoupling = terrainArchetypes::detail::extractGeologicalColumnMacroCoupling(
                    cornerCachedPoint, sample.solidBedElevationMeters, blendedContext.elevationMeters);
            }
        }
    }

    const double symmetricSpanMeters = 2.0 * columnGrid.voxelSpacingMeters;
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        const std::uint32_t haloZ = cornerZ + 1U;
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::uint32_t haloX = cornerX + 1U;
            const std::size_t centerHalo = static_cast<std::size_t>(haloZ) * haloCount + haloX;
            if (haloRefinedFlags[centerHalo] == 0U) {
                continue;
            }
            VolumetricTerrainColumnContext& corner =
                columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * cornerCount + cornerX];
            corner.macroGradientEast =
                (haloBedElevationMeters[centerHalo + 1U] - haloBedElevationMeters[centerHalo - 1U]) /
                symmetricSpanMeters;
            corner.macroGradientSouth =
                (haloBedElevationMeters[centerHalo + haloCount] - haloBedElevationMeters[centerHalo - haloCount]) /
                symmetricSpanMeters;
            corner.macroSlopeMagnitude =
                std::max(corner.macroSlopeMagnitude, std::hypot(corner.macroGradientEast, corner.macroGradientSouth));
        }
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
