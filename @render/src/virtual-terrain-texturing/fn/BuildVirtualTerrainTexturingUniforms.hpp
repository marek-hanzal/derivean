#pragma once

#include "meso-evolution/schema/MesoTilePoolUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "predictive-streaming/fn/PredictStreamingFocus.hpp"
#include "predictive-streaming/schema/PredictiveStreamingMotion.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::virtualTerrainTexturing {

// Persistent cache-epoch state committed strictly after GPU submission succeeds.
struct VirtualTerrainCacheEpochState {
    bool initialized = false;
    std::uint32_t frameCounter = 0U;
    std::uint64_t proceduralPbrBakeCount = 0U;
    world::SurfaceFrameIdentity activeFrameIdentity{};
    glm::vec2 cachedClimaticMoistureAridity{0.0f, 0.0f};
    glm::vec4 cachedThermalCycleOffsetsKelvin{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 cachedThermalCycleCryosphere{0.0f, 0.0f, 0.0f, 0.0f};
    terrain::meso_evolution::MesoTilePoolUniforms cachedMesoUniforms{};
};

struct VirtualTerrainUniformBuildResult {
    VirtualTerrainTexturingUniforms uniforms{};
    VirtualTerrainCacheEpochState nextEpochState{};
    bool triggeredFullInvalidation = false;
    std::uint32_t consumedInvalidationRegionCount = 0U;
};

[[nodiscard]] inline glm::vec2 projectAnchorMetersToChartEastSouth(const glm::vec3& anchorMeters,
                                                                   float planetRadiusMeters) noexcept {
    const float safeRadius = std::max(planetRadiusMeters, 1.0f);
    const float radialDenominator = std::max(safeRadius + anchorMeters.y, 1.0f);
    const float inverseScale = safeRadius / radialDenominator;
    return glm::vec2{anchorMeters.x * inverseScale, anchorMeters.z * inverseScale};
}

[[nodiscard]] inline float maximumComponentDifference(const glm::vec4& firstValue,
                                                      const glm::vec4& secondValue) noexcept {
    return std::max({std::abs(firstValue.x - secondValue.x), std::abs(firstValue.y - secondValue.y),
                     std::abs(firstValue.z - secondValue.z), std::abs(firstValue.w - secondValue.w)});
}

[[nodiscard]] inline bool mesoTilePoolUniformsEqual(
    const terrain::meso_evolution::MesoTilePoolUniforms& firstValue,
    const terrain::meso_evolution::MesoTilePoolUniforms& secondValue) noexcept {
    return firstValue.splitOriginAndSpans == secondValue.splitOriginAndSpans &&
           firstValue.blendWidthsSpacingAndActive == secondValue.blendWidthsSpacingAndActive &&
           firstValue.quadrantLayerIndices == secondValue.quadrantLayerIndices &&
           firstValue.poolFlagsAndDimensions == secondValue.poolFlagsAndDimensions;
}

[[nodiscard]] inline VirtualTerrainUniformBuildResult buildVirtualTerrainTexturingUniforms(
    const VirtualTerrainCacheEpochState& currentEpoch, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::SurfaceFrameIdentity& currentFrameIdentity,
    const terrain::meso_evolution::MesoTilePoolUniforms& mesoUniforms, std::uint64_t proceduralPbrBakeCount,
    bool allowProgressiveStreaming, bool compressedAtlasEnabled, std::uint32_t pendingCompressedCommitCount,
    bool forceFullInvalidation, std::span<const VirtualTerrainInvalidationRegion> pendingRegions,
    const engine::predictiveStreaming::PredictiveStreamingMotion& streamingMotion = {}) noexcept {
    const glm::vec2 currentMoistureAridity{surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.x,
                                           surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.y};
    const bool frameIdentityChanged =
        !currentEpoch.initialized || !currentEpoch.activeFrameIdentity.matchesSolidSurface(currentFrameIdentity) ||
        currentEpoch.activeFrameIdentity.liveOverlayRevision != currentFrameIdentity.liveOverlayRevision;
    const bool proceduralPbrChanged =
        currentEpoch.initialized && (currentEpoch.proceduralPbrBakeCount != proceduralPbrBakeCount);
    const bool climateOrThermalChanged =
        currentEpoch.initialized && (std::abs(currentMoistureAridity.x - currentEpoch.cachedClimaticMoistureAridity.x) >
                                         virtualTerrainMoistureInvalidationDelta ||
                                     std::abs(currentMoistureAridity.y - currentEpoch.cachedClimaticMoistureAridity.y) >
                                         virtualTerrainMoistureInvalidationDelta ||
                                     maximumComponentDifference(surfaceUniforms.surfaceThermalCycleOffsetsKelvin,
                                                                currentEpoch.cachedThermalCycleOffsetsKelvin) >
                                         virtualTerrainThermalInvalidationDeltaKelvin ||
                                     maximumComponentDifference(surfaceUniforms.surfaceThermalCycleCryosphere,
                                                                currentEpoch.cachedThermalCycleCryosphere) >
                                         virtualTerrainMoistureInvalidationDelta);
    const bool mesoPoolChanged =
        currentEpoch.initialized && !mesoTilePoolUniformsEqual(mesoUniforms, currentEpoch.cachedMesoUniforms);

    const bool fullInvalidate = forceFullInvalidation || frameIdentityChanged || proceduralPbrChanged ||
                                climateOrThermalChanged || mesoPoolChanged;

    VirtualTerrainCacheEpochState nextEpoch = currentEpoch;
    nextEpoch.initialized = true;
    nextEpoch.frameCounter = std::max(currentEpoch.frameCounter + 1U, 1U);
    if (fullInvalidate) {
        nextEpoch.activeFrameIdentity = currentFrameIdentity;
        nextEpoch.proceduralPbrBakeCount = proceduralPbrBakeCount;
        nextEpoch.cachedClimaticMoistureAridity = currentMoistureAridity;
        nextEpoch.cachedThermalCycleOffsetsKelvin = surfaceUniforms.surfaceThermalCycleOffsetsKelvin;
        nextEpoch.cachedThermalCycleCryosphere = surfaceUniforms.surfaceThermalCycleCryosphere;
        nextEpoch.cachedMesoUniforms = mesoUniforms;
    }

    const float planetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    const glm::vec2 observerChartEastSouth =
        projectAnchorMetersToChartEastSouth(glm::vec3(surfaceUniforms.eyeMetersAndRadius), planetRadiusMeters);
    const std::int32_t halfWindowPages = static_cast<std::int32_t>(virtualTerrainPagesPerClipmapSide / 2U);

    VirtualTerrainTexturingUniforms uniforms{};
    uniforms.observerChartAndRangeMeters = {
        observerChartEastSouth.x,
        observerChartEastSouth.y,
        virtualTerrainLevelZeroTexelSizeMeters,
        virtualTerrainFarFadeEndMeters,
    };
    uniforms.atlasMetricsAndActiveFlag = {
        1.0f / static_cast<float>(virtualTerrainPhysicalAtlasWidthTexels),
        1.0f / static_cast<float>(virtualTerrainPhysicalAtlasHeightTexels),
        virtualTerrainFarFadeStartMeters,
        1.0f,
    };

    const glm::dvec2 observerChartDouble{static_cast<double>(observerChartEastSouth.x),
                                         static_cast<double>(observerChartEastSouth.y)};
    const glm::dvec2 horizontalVelocityMetersPerSecond{streamingMotion.velocityMetersPerSecond.x,
                                                       streamingMotion.velocityMetersPerSecond.z};
    const glm::dvec2 horizontalForwardDirection =
        streamingMotion.hasForwardDirection
            ? glm::dvec2{streamingMotion.forwardDirectionUnit.x, streamingMotion.forwardDirectionUnit.z}
            : glm::dvec2{0.0, 0.0};

    for (std::uint32_t level = 0U; level < virtualTerrainClipmapLevelCount; ++level) {
        const float scaleMultiplier = std::ldexp(1.0f, static_cast<int>(level));
        const float texelWorldSizeMeters = virtualTerrainLevelZeroTexelSizeMeters * scaleMultiplier;
        const float pageWorldSizeMeters = virtualTerrainLevelZeroPageSizeMeters * scaleMultiplier;
        const float inversePageWorldSizeMeters = 1.0f / pageWorldSizeMeters;
        const double levelHalfSpanMeters =
            static_cast<double>(halfWindowPages) * static_cast<double>(pageWorldSizeMeters);
        // Shift toroidal clipmap windows up to 3 pages ahead along flight velocity (11 pages ahead, 5 behind) while
        // keeping stationary windows 100% symmetric (0 page shift at rest) for warm steady-frame zero-work reuse.
        engine::predictiveStreaming::PredictiveStreamingParameters levelWindowParameters{};
        levelWindowParameters.baseRadiusMeters = levelHalfSpanMeters;
        levelWindowParameters.safetyBubbleRadiusMeters = 3.0 * static_cast<double>(pageWorldSizeMeters);
        levelWindowParameters.lookaheadSeconds = 1.5;
        levelWindowParameters.maximumLeadOffsetMeters = 3.0 * static_cast<double>(pageWorldSizeMeters);
        levelWindowParameters.stationaryViewBiasFraction = 0.0;
        const engine::predictiveStreaming::PredictiveStreamingFocus levelFocus =
            engine::predictiveStreaming::predictStreamingFocusHorizontal(
                observerChartDouble, horizontalVelocityMetersPerSecond, horizontalForwardDirection,
                levelWindowParameters);
        const auto centerPageEast = static_cast<std::int32_t>(
            std::floor(static_cast<float>(levelFocus.focusCenterMeters.x) * inversePageWorldSizeMeters));
        const auto centerPageSouth = static_cast<std::int32_t>(
            std::floor(static_cast<float>(levelFocus.focusCenterMeters.z) * inversePageWorldSizeMeters));
        uniforms.clipmapMinimumPageAndReserved[level] = {
            centerPageEast - halfWindowPages,
            centerPageSouth - halfWindowPages,
            0,
            0,
        };
        uniforms.clipmapLevelMetrics[level] = {
            pageWorldSizeMeters,
            texelWorldSizeMeters,
            inversePageWorldSizeMeters,
            texelWorldSizeMeters * 2.0f,
        };
    }

    // Pack normalized predictive ellipsoid priority parameters into unused .zw words on levels 0..2 (preserves exact
    // 560-byte std140 layout for AllocateVirtualTerrainPages.comp.slang with zero visibility-buffer shader churn).
    engine::predictiveStreaming::PredictiveStreamingParameters normalizedPriorityParameters{};
    normalizedPriorityParameters.baseRadiusMeters = 1.0;
    normalizedPriorityParameters.safetyBubbleRadiusMeters = 0.25;
    normalizedPriorityParameters.lookaheadSeconds = 1.5;
    normalizedPriorityParameters.maximumLeadOffsetMeters = 0.375;
    normalizedPriorityParameters.stationaryViewBiasFraction = streamingMotion.hasForwardDirection ? 0.15 : 0.0;
    const engine::predictiveStreaming::PredictiveStreamingFocus normalizedPriorityFocus =
        engine::predictiveStreaming::predictStreamingFocusHorizontal(
            {0.0, 0.0}, horizontalVelocityMetersPerSecond, horizontalForwardDirection, normalizedPriorityParameters);
    uniforms.clipmapMinimumPageAndReserved[0U].z =
        std::bit_cast<std::int32_t>(static_cast<float>(normalizedPriorityFocus.travelAxisUnit.x));
    uniforms.clipmapMinimumPageAndReserved[0U].w =
        std::bit_cast<std::int32_t>(static_cast<float>(normalizedPriorityFocus.travelAxisUnit.z));
    uniforms.clipmapMinimumPageAndReserved[1U].z =
        std::bit_cast<std::int32_t>(static_cast<float>(normalizedPriorityFocus.forwardSemiAxisMeters));
    uniforms.clipmapMinimumPageAndReserved[1U].w =
        std::bit_cast<std::int32_t>(static_cast<float>(normalizedPriorityFocus.trailingSemiAxisMeters));
    uniforms.clipmapMinimumPageAndReserved[2U].z =
        std::bit_cast<std::int32_t>(static_cast<float>(normalizedPriorityFocus.lateralSemiAxisMeters));
    uniforms.clipmapMinimumPageAndReserved[2U].w =
        std::bit_cast<std::int32_t>(static_cast<float>(normalizedPriorityFocus.safetyBubbleRadiusMeters));

    std::uint32_t consumedRegions = 0U;
    if (!fullInvalidate) {
        consumedRegions = static_cast<std::uint32_t>(
            std::min<std::size_t>(pendingRegions.size(), virtualTerrainMaximumInvalidationRegions));
        for (std::uint32_t index = 0U; index < consumedRegions; ++index) {
            const VirtualTerrainInvalidationRegion& region = pendingRegions[index];
            const glm::vec2 centerChart =
                projectAnchorMetersToChartEastSouth(region.centerAnchorMeters, planetRadiusMeters);
            uniforms.invalidationChartCircles[index] = {
                centerChart.x,
                centerChart.y,
                std::max(region.radiusMeters, 1.0f),
                0.0f,
            };
        }
    } else {
        consumedRegions = static_cast<std::uint32_t>(pendingRegions.size());
    }

    const std::uint32_t dirtyPageBudget = compressedAtlasEnabled
                                              ? virtualTerrainCompressedBatchPageCapacity
                                              : (allowProgressiveStreaming ? virtualTerrainProgressiveDirtyPageBudget
                                                                           : virtualTerrainMaximumDirtyPagesPerFrame);
    const std::uint32_t controlFlags = (fullInvalidate ? virtualTerrainControlFlagFullReset : 0U) |
                                       (compressedAtlasEnabled ? virtualTerrainControlFlagCompressedAtlas : 0U);
    const std::uint32_t activeCommitCount =
        fullInvalidate ? 0U : std::min(pendingCompressedCommitCount, virtualTerrainMaximumCompressedUploadCommits);
    const std::uint32_t packedRegionAndCommitCounts =
        (fullInvalidate ? 0U : consumedRegions) | (activeCommitCount << 8U);

    uniforms.frameAndBudgetParameters = {
        nextEpoch.frameCounter,
        dirtyPageBudget,
        controlFlags,
        packedRegionAndCommitCounts,
    };

    return VirtualTerrainUniformBuildResult{
        .uniforms = uniforms,
        .nextEpochState = nextEpoch,
        .triggeredFullInvalidation = fullInvalidate,
        .consumedInvalidationRegionCount = consumedRegions,
    };
}

} // namespace derivean::render::virtualTerrainTexturing
