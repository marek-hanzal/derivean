#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfBrickPoolState.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::sparseSdf::detail {

[[nodiscard]] inline glm::vec3 reconstructObserverChartMeters(const glm::vec4& eyeMetersAndRadius) noexcept {
    const double safeRadius = std::max(static_cast<double>(eyeMetersAndRadius.w), 1.0);
    const double projectedX = static_cast<double>(eyeMetersAndRadius.x);
    const double projectedY = static_cast<double>(eyeMetersAndRadius.y);
    const double projectedZ = static_cast<double>(eyeMetersAndRadius.z);
    const double radialDenominator = std::max(safeRadius + projectedY, 1.0);
    const double scaledX = projectedX / radialDenominator;
    const double scaledZ = projectedZ / radialDenominator;
    const double squaredOffset = scaledX * scaledX + scaledZ * scaledZ;
    const double lengthFactor = std::sqrt(1.0 + squaredOffset);
    const double radialDropFactor = squaredOffset / (lengthFactor * (1.0 + lengthFactor));
    const double eyeElevationMeters =
        (projectedY + safeRadius * radialDropFactor) / std::max(1.0 - radialDropFactor, 1.0e-4);
    return glm::vec3{
        static_cast<float>(scaledX * safeRadius),
        static_cast<float>(eyeElevationMeters),
        static_cast<float>(scaledZ * safeRadius),
    };
}

[[nodiscard]] inline SparseSdfGridUniforms buildSparseSdfGridUniforms(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const glm::vec3& observerChartMeters, const ColumnContextClipmapState& clipmapState,
    const SparseSdfBrickPoolState& brickPoolState, bool bandAActive, std::uint32_t sharpTileCapacityPerKind) noexcept {
    // Build exact world-locked planet anchor (int3 whole meters + float3 fractional meters) for zero noise swimming.
    const glm::dvec3 anchorWorldMeters = explorer.up * planetRadiusMeters;
    const glm::dvec3 anchorWholeDouble = glm::floor(anchorWorldMeters);
    const glm::ivec3 anchorWhole{static_cast<std::int32_t>(anchorWholeDouble.x),
                                 static_cast<std::int32_t>(anchorWholeDouble.y),
                                 static_cast<std::int32_t>(anchorWholeDouble.z)};
    const glm::vec3 anchorFraction{static_cast<float>(anchorWorldMeters.x - anchorWholeDouble.x),
                                   static_cast<float>(anchorWorldMeters.y - anchorWholeDouble.y),
                                   static_cast<float>(anchorWorldMeters.z - anchorWholeDouble.z)};
    const std::uint64_t seed = relief.planetaryCells ? relief.planetaryCells->planetSeed : 0U;

    std::array<glm::vec4, sparseSdfClipmapRingCount> ringOriginsAndSpacing{};
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
        const std::uint32_t wrapX = static_cast<std::uint32_t>(ring.originCellX) & (ring.gridSide - 1U);
        const std::uint32_t wrapZ = static_cast<std::uint32_t>(ring.originCellZ) & (ring.gridSide - 1U);
        const std::uint32_t packedWrap = (wrapX & 0xFFFFU) | ((wrapZ & 0xFFFFU) << 16U);
        const float originEastMeters = ring.hasPreservedOriginChartMeters
                                           ? ring.preservedOriginEastMeters
                                           : (static_cast<float>(ring.originCellX) * ring.cellSpacingMeters);
        const float originSouthMeters = ring.hasPreservedOriginChartMeters
                                            ? ring.preservedOriginSouthMeters
                                            : (static_cast<float>(ring.originCellZ) * ring.cellSpacingMeters);
        ringOriginsAndSpacing[ringIndex] = glm::vec4{
            originEastMeters,
            originSouthMeters,
            ring.cellSpacingMeters,
            std::bit_cast<float>(packedWrap),
        };
    }

    const bool hasAtmosphere = relief.planetaryCells && relief.planetaryCells->processFields.valid
                                   ? relief.planetaryCells->processFields.hasAtmosphere
                                   : (surfaceUniforms.solarIrradianceAndLightingOptions.z > 0.0f);
    const double explicitLapseRate =
        relief.planetaryCells ? relief.planetaryCells->processFields.environmentalLapseRateKelvinPerMeter : 0.0;
    const auto environmentalLapseRateKelvinPerMeter =
        static_cast<float>(engine::surfaceExplorer::resolveSurfaceEnvironmentalLapseRateKelvinPerMeter(
            hasAtmosphere, explicitLapseRate,
            static_cast<double>(surfaceUniforms.solarIrradianceAndLightingOptions.z)));

    // Standing prismatic cooling columns are rendered directly via sharp procedural GPU meshlets (Channel 2) instead
    // of 12.5 cm Band A SDF voxels, so disable redundant Pass 1c columnar SDF raymarch refinement while preserving
    // faceted/megablock Pass 1c refinement on non-columnar outcrops.
    bool hasFacetedRecipes = false;
    if (bandAActive) {
        for (const GpuGeologicalStackRecipe& recipe : clipmapState.gpuRecipes) {
            if (recipe.pass4ColumnarCooling.x <= 0.15f && recipe.pass4FacetedAndMegablocks.z > 0.05f) {
                hasFacetedRecipes = true;
            }
        }
    }
    const std::uint32_t gridFlags = sparseSdfGridFlagClipmapValid | (bandAActive ? sparseSdfGridFlagBandAActive : 0U) |
                                    (hasFacetedRecipes ? sparseSdfGridFlagHasFacetedRecipes : 0U) |
                                    ((clipmapState.minimumValidRingIndex & 0xFU) << 8U);
    float slabMinimumElevationMeters = brickPoolState.activeBricksMinimumElevationMeters - 24.0f;
    float slabMaximumElevationMeters = brickPoolState.activeBricksMaximumElevationMeters + 24.0f;
    if (bandAActive && clipmapState.initialized && !clipmapState.cpuCells.empty()) {
        // Derive Band A vertical sky-slab bounds from the full ColumnContextClipmap Band A footprint as well as
        // resident bricks so deferred upper pillar summits are NEVER clipped by slabMaximumY during progressive baking.
        float clipmapMinimumElevationMeters = 0.0f;
        float clipmapMaximumElevationMeters = 0.0f;
        float clipmapUpwardMarginMeters = 0.0f;
        float clipmapDownwardMarginMeters = 0.0f;
        const float queryHalfExtentMeters = sparseSdfBandAOuterRadiusMeters + 16.0f;
        queryColumnContextElevationEnvelopeMeters(
            clipmapState, observerChartMeters.x - queryHalfExtentMeters, observerChartMeters.x + queryHalfExtentMeters,
            observerChartMeters.z - queryHalfExtentMeters, observerChartMeters.z + queryHalfExtentMeters,
            clipmapMinimumElevationMeters, clipmapMaximumElevationMeters, clipmapUpwardMarginMeters,
            clipmapDownwardMarginMeters);
        slabMinimumElevationMeters =
            std::min(slabMinimumElevationMeters, clipmapMinimumElevationMeters - clipmapDownwardMarginMeters - 36.0f);
        slabMaximumElevationMeters =
            std::max(slabMaximumElevationMeters, clipmapMaximumElevationMeters + clipmapUpwardMarginMeters + 36.0f);
    }
    const auto& ringOrigins = brickPoolState.ringOrigins;
    return SparseSdfGridUniforms{
        .anchorWorldWholeMetersAndSeedLow = {anchorWhole.x, anchorWhole.y, anchorWhole.z,
                                             static_cast<std::int32_t>(seed & 0xFFFFFFFFULL)},
        .anchorWorldFractionAndSeedHigh = {anchorFraction.x, anchorFraction.y, anchorFraction.z,
                                           std::bit_cast<float>(static_cast<std::uint32_t>(seed >> 32U))},
        .chartEastWorldAndRadius = {static_cast<float>(explorer.east.x), static_cast<float>(explorer.east.y),
                                    static_cast<float>(explorer.east.z), static_cast<float>(planetRadiusMeters)},
        .chartUpWorldAndBandACutout = {static_cast<float>(explorer.up.x), static_cast<float>(explorer.up.y),
                                       static_cast<float>(explorer.up.z),
                                       bandAActive ? sparseSdfBandACutoutRadiusMeters : 0.0f},
        .chartSouthWorldAndBandAOuter = {static_cast<float>(explorer.south.x), static_cast<float>(explorer.south.y),
                                         static_cast<float>(explorer.south.z), sparseSdfBandAOuterRadiusMeters},
        .observerChartAndElapsedSeconds = {observerChartMeters.x, observerChartMeters.y, observerChartMeters.z,
                                           surfaceUniforms.solarIrradianceAndLightingOptions.y},
        .clipmapRingOriginsAndSpacing = ringOriginsAndSpacing,
        .clipmapDimensionsAndCounts = {sparseSdfClipmapRingSide, clipmapState.maximumValidRingCount,
                                       sharpTileCapacityPerKind, gridFlags},
        .ringBrickOrigin0AndEdge = {ringOrigins[0U].x, ringOrigins[0U].y, ringOrigins[0U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[0U].brickEdgeMeters)},
        .ringBrickOrigin1AndEdge = {ringOrigins[1U].x, ringOrigins[1U].y, ringOrigins[1U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[1U].brickEdgeMeters)},
        .ringBrickOrigin2AndEdge = {ringOrigins[2U].x, ringOrigins[2U].y, ringOrigins[2U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[2U].brickEdgeMeters)},
        .ringBrickOrigin3AndEdge = {ringOrigins[3U].x, ringOrigins[3U].y, ringOrigins[3U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[3U].brickEdgeMeters)},
        .ringGridDimensions01 = {sparseSdfRingConfigurations[0U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[0U].gridDimensionVertical,
                                 sparseSdfRingConfigurations[1U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[1U].gridDimensionVertical},
        .ringGridDimensions23 = {sparseSdfRingConfigurations[2U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[2U].gridDimensionVertical,
                                 sparseSdfRingConfigurations[3U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[3U].gridDimensionVertical},
        .atlasGridDimensionsAndReserved = {sparseSdfAtlasBricksX, sparseSdfAtlasBricksY, sparseSdfAtlasBricksZ,
                                           sparseSdfIndirectionZSliceStride},
        .activeBrickVerticalBoundsAndLapseRate = {slabMinimumElevationMeters, slabMaximumElevationMeters,
                                                  bandAActive ? 1.0f : 0.0f, environmentalLapseRateKelvinPerMeter},
    };
}

struct CollisionBubbleRefreshRequest {
    glm::vec3 centerChartMeters{0.0f, 0.0f, 0.0f};
    std::uint64_t collisionOverlayRevision = 0U;
    bool requireImmediateSync = false;
};

[[nodiscard]] inline CollisionBubbleRefreshRequest planCollisionBubbleRefreshRequest(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    const glm::vec3& observerChartMeters, double planetRadiusMeters, std::uint64_t sourceMatterRevision,
    std::uint64_t liveOverlayRevision, bool allowProgressiveStreaming, bool identityChanged,
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField* latestField) noexcept {
    const float playerFeetElevationMeters =
        observerChartMeters.y - static_cast<float>(engine::surfaceExplorer::eyeHeightMeters);
    const float verticalLookaheadMeters =
        explorer.flying ? 0.0f
                        : std::clamp(0.35f * static_cast<float>(explorer.radialVelocityMetersPerSecond), -9.0f, 3.0f);
    const glm::dvec2 velocityReferenceMetersPerSecond = explorer.flying
                                                            ? explorer.lastObservedFlightVelocityMetersPerSecond
                                                            : explorer.horizontalVelocityMetersPerSecond;
    const double horizontalSpeedMetersPerSecond =
        std::hypot(velocityReferenceMetersPerSecond.x, velocityReferenceMetersPerSecond.y);
    const double maximumHorizontalLookaheadMeters = explorer.flying ? 3.5 : 2.5;
    const double rawHorizontalLookaheadMeters = 0.15 * horizontalSpeedMetersPerSecond;
    const double horizontalLookaheadScale =
        horizontalSpeedMetersPerSecond > 1.0e-4
            ? (std::min(rawHorizontalLookaheadMeters, maximumHorizontalLookaheadMeters) /
               horizontalSpeedMetersPerSecond)
            : 0.0;
    const glm::vec3 collisionBubbleCenterMeters{
        observerChartMeters.x + static_cast<float>(velocityReferenceMetersPerSecond.x * horizontalLookaheadScale),
        playerFeetElevationMeters + 0.85f + verticalLookaheadMeters,
        observerChartMeters.z + static_cast<float>(velocityReferenceMetersPerSecond.y * horizontalLookaheadScale),
    };
    const glm::dvec3 playerFeetChartMeters{static_cast<double>(observerChartMeters.x),
                                           static_cast<double>(playerFeetElevationMeters),
                                           static_cast<double>(observerChartMeters.z)};
    const bool nearTerrainInFlight =
        explorer.flying && explorer.altitudeMeters <= sparseSdfCollisionBubbleFlightWarmupAltitudeMeters;
    // Pre-warm the exact walking collision overlay revision while flying near terrain so toggling FLY -> WALK matches
    // on Frame 0 with zero revision rejection or 2.5D fallback.
    engine::surfaceExplorer::SurfaceExplorer revisionExplorer = explorer;
    if (nearTerrainInFlight) {
        revisionExplorer.flying = false;
    }
    const std::uint64_t collisionOverlayRevision =
        engine::surfaceExplorer::computeLocalSignedDistanceCollisionOverlayRevision(
            revisionExplorer, relief, planetRadiusMeters, playerFeetChartMeters, liveOverlayRevision);
    const glm::dvec3 playerHeadChartMeters =
        playerFeetChartMeters +
        glm::dvec3{0.0, static_cast<double>(engine::surfaceExplorer::surfacePlayerClearanceMeters), 0.0};
    const bool latestFieldCoversPlayer = latestField != nullptr &&
                                         latestField->matchesContext(explorer.up, explorer.east, planetRadiusMeters,
                                                                     sourceMatterRevision, collisionOverlayRevision) &&
                                         latestField->containsChartPoint(playerFeetChartMeters, 1.5) &&
                                         latestField->containsChartPoint(playerHeadChartMeters, 1.0);
    const bool needsInitialFlightBubble = explorer.flying && (latestField == nullptr || !latestField->isReady()) &&
                                          explorer.altitudeMeters <= sparseSdfBandAOuterRadiusMeters + 120.0;
    return CollisionBubbleRefreshRequest{
        .centerChartMeters = collisionBubbleCenterMeters,
        .collisionOverlayRevision = collisionOverlayRevision,
        .requireImmediateSync = !allowProgressiveStreaming ||
                                (!explorer.flying && (identityChanged || !latestFieldCoversPlayer)) ||
                                needsInitialFlightBubble,
    };
}

} // namespace derivean::render::sparseSdf::detail
