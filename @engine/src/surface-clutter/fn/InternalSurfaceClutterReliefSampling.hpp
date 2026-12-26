#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-clutter/fn/ComputeSurfaceClutterRevision.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceClutter::detail {

struct ActiveClutterOverlayContext {
    surfaceExplorer::SurfaceRelief overlayRelief{};
    bool hasActiveOverlay = false;
};

[[nodiscard]] inline glm::dvec3 chartPointToUnitDirection(const surfaceExplorer::SurfaceExplorer& explorer,
                                                          double radiusMeters, glm::dvec2 chartMeters) noexcept {
    const glm::dvec2 tangentSlope = chartMeters / radiusMeters;
    return glm::normalize(surfaceExplorer::surfaceDirectionToWorld(explorer, {tangentSlope.x, 1.0, tangentSlope.y}));
}

[[nodiscard]] inline ActiveClutterOverlayContext buildActiveClutterOverlayContext(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief& relief, double radiusMeters,
    glm::dvec2 tileOriginChartMeters, double tileSizeMeters) noexcept {
    constexpr double overlayOverlapPaddingMeters = 4.0;
    const glm::dvec2 minimumChartMeters =
        tileOriginChartMeters - glm::dvec2{overlayOverlapPaddingMeters, overlayOverlapPaddingMeters};
    const glm::dvec2 maximumChartMeters =
        tileOriginChartMeters +
        glm::dvec2{tileSizeMeters + overlayOverlapPaddingMeters, tileSizeMeters + overlayOverlapPaddingMeters};

    const bool touchesLiveBolideCraters =
        relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
        surfaceBolides::chartBoundsOverlapLiveBolideCraters(*relief.liveBolideCraters, explorer, radiusMeters,
                                                            minimumChartMeters, maximumChartMeters);
    const bool touchesLiveSeismicEdits =
        relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
        seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*relief.liveSeismicEdits, explorer, radiusMeters,
                                                             minimumChartMeters, maximumChartMeters);
    const bool touchesSolidOrMagmaLocalFlow =
        doesLocalSurfaceFlowAffectClutter(relief.localFlow.get()) &&
        surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                                            minimumChartMeters, maximumChartMeters);

    ActiveClutterOverlayContext context{};
    context.hasActiveOverlay = touchesLiveBolideCraters || touchesLiveSeismicEdits || touchesSolidOrMagmaLocalFlow;
    if (!context.hasActiveOverlay) {
        return context;
    }
    context.overlayRelief.reference = relief.reference;
    context.overlayRelief.planetaryCells = relief.planetaryCells;
    if (touchesSolidOrMagmaLocalFlow) {
        context.overlayRelief.localFlow = relief.localFlow;
    }
    if (touchesLiveBolideCraters) {
        context.overlayRelief.liveBolideCraters = relief.liveBolideCraters;
    }
    if (touchesLiveSeismicEdits) {
        context.overlayRelief.liveSeismicEdits = relief.liveSeismicEdits;
    }
    return context;
}

[[nodiscard]] inline double sampleSolidGroundElevationMeters(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const ActiveClutterOverlayContext& overlayContext, double radiusMeters, glm::dvec2 chartMeters,
    std::uint32_t& triangleHintInOut, const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters,
    const surfaceExplorer::SingleDelaunayTriangleRegion* activeSingleTriangle) noexcept {
    const glm::dvec3 directionUnit = chartPointToUnitDirection(explorer, radiusMeters, chartMeters);
    double sampledElevationMeters = 0.0;
    auto sample = surfaceExplorer::samplePlanetarySurfaceWithHint(
        planetary, directionUnit, triangleHintInOut, &sampledElevationMeters, nullptr, activeRegionalCraters, true,
        activeSingleTriangle, 0.25);
    if (overlayContext.hasActiveOverlay) {
        surfaceExplorer::compositeSurfaceReliefOverlays(overlayContext.overlayRelief, directionUnit, false, true,
                                                        sample, sampledElevationMeters);
    }
    return sample.oceanSurfaceDecomposition.hasWater ? sample.oceanSurfaceDecomposition.solidBedElevationMeters
                                                     : sampledElevationMeters;
}

[[nodiscard]] inline bool doesCandidateClipRockFormation(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 chartPointMeters, const glm::dvec3& directionUnit, double groundElevationMeters,
    double clearanceRadiusMeters,
    const surfaceRockFormations::RockFormationPointLandformContext& pointContext) noexcept {
    if (!pointContext.provinceWeights.hasActiveFormation()) {
        return false;
    }
    const glm::dvec2 strikeAxisChart = surfaceRockFormations::projectStrikeDirectionToChartBasis(
        explorer, radiusMeters, chartPointMeters, directionUnit, pointContext.provinceWeights.strikeEast,
        pointContext.provinceWeights.strikeNorth);
    const auto column = surfaceRockFormations::prepareRockFormationColumn(
        chartPointMeters, groundElevationMeters, pointContext.provinceWeights, strikeAxisChart, planetary.planetSeed);
    const double minimumClearanceMeters = 0.35 + clearanceRadiusMeters;
    const double baseDistance = surfaceRockFormations::evaluatePreparedRockFormationColumnSignedDistanceMeters(
        column, groundElevationMeters + 0.25);
    const double midpointDistance = surfaceRockFormations::evaluatePreparedRockFormationColumnSignedDistanceMeters(
        column, groundElevationMeters + std::max(0.50, clearanceRadiusMeters));
    return std::min(baseDistance, midpointDistance) < minimumClearanceMeters;
}

} // namespace derivean::engine::surfaceClutter::detail
