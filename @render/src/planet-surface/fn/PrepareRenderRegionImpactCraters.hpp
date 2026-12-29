#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::render::world {

// Selects the highest mesoscale crater band worth hoisting across a rectangular render region so sparse coarse
// heightfields, outer clipmap rings, and 5-9 point culling probes avoid synthesizing dense fine craters across
// tiles containing fewer than ~1 sample per tile. PrepareRegionalMaterialEnvelope already enforces the exact
// 36-tile hoist box cap in O(1) without synthesizing craters, while evaluateRegionalImpactCraterSetAtDirection
// evaluates [hoistedEndBandIndex, mesoscaleBandCount) per-vertex with bit-for-bit mathematical parity.
[[nodiscard]] inline std::uint32_t chooseOptimalHoistedCraterEndBand(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double /*regionRadiusMeters*/,
    double sampleSpacingMeters, std::size_t sampleCount) noexcept {
    if (!planetary.hasImpactCraters || !planetary.impactSpatialIndex ||
        !planetary.impactSpatialIndex->hasAnyActiveCraters) {
        return 0U;
    }
    if (sampleCount <= 12U) {
        return 0U;
    }
    const auto& spatialIndex = *planetary.impactSpatialIndex;
    const double faceArcLengthMeters = 0.5 * std::numbers::pi * spatialIndex.planetRadiusMeters;
    std::uint32_t optimalEndBand = 0U;
    for (std::uint32_t bandIndex = 0U; bandIndex < simulation::crustalImpacts::mesoscaleBandCount; ++bandIndex) {
        const std::uint32_t gridResolution = spatialIndex.mesoscaleBandGridResolutions[bandIndex];
        if (gridResolution == 0U) {
            optimalEndBand = bandIndex + 1U;
            continue;
        }
        const double approximateTileWidthMeters = faceArcLengthMeters / static_cast<double>(gridResolution);
        if (sampleSpacingMeters > 1.25 * approximateTileWidthMeters) {
            break;
        }
        optimalEndBand = bandIndex + 1U;
    }
    return optimalEndBand;
}

inline void prepareRenderChartRegionImpactCraters(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters, double sampleSpacingMeters, std::size_t sampleCount,
    simulation::crustalImpacts::RegionalImpactCraterSet& regionSetOut, std::uint32_t* hintTriangleIndexInOut = nullptr,
    engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleOut = nullptr) {
    const double planarRadiusMeters = 0.5 * glm::length(maximumChartMeters - minimumChartMeters);
    const std::uint32_t optimalEndBand =
        chooseOptimalHoistedCraterEndBand(planetary, planarRadiusMeters, sampleSpacingMeters, sampleCount);
    engine::surfaceExplorer::prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, minimumChartMeters,
                                                             maximumChartMeters, regionSetOut, hintTriangleIndexInOut,
                                                             singleTriangleOut, optimalEndBand);
}

} // namespace derivean::render::world
