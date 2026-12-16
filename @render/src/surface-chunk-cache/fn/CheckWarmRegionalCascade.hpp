// Cohesive regional-cascade chunk readiness & LOD classification helper (~262 lines): owns chart-fixed cascade band
// classification, symmetric per-vertex origin-distance downgrade, warm-cache bounds checks, and footprint rebuild
// gating.
#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

[[nodiscard]] inline bool isHighSpeedRegionalCascadeFlight(
    const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    return explorer.flying && std::hypot(explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                         explorer.lastObservedFlightVelocityMetersPerSecond.y) > 150.0;
}

[[nodiscard]] inline bool planetaryUsesRegionalCascade(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary) noexcept {
    return planetary != nullptr && planetary->usesCrustalSurfaceGrid && planetary->interpolateDelaunay &&
           !planetary->isUniformElevation && planetary->regionalCascadeCache != nullptr;
}

// alignTerrainChart re-anchors inside a ~4,096 m square (max diagonal ~3,350 m from origin); 4,200 m safely encloses
// every valid live camera position on the active tangent chart without baking unreachable cascade tiles.
inline constexpr double regionalCascadeReanchorMarginMeters = 4'200.0;

// Classifies a heightfield chunk (including its 1-cell ghost border) into a chart-fixed cascade evaluation mode that
// encloses all live camera positions on the current tangent chart (<= 4.2 km from chart origin).
[[nodiscard]] inline engine::surfaceExplorer::PlanetaryCascadeEvaluationMode classifyHeightfieldCascadeBand(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary, glm::vec4 chunk, double radiusMeters) noexcept {
    using namespace engine::regionalCrustCascade;
    using engine::surfaceExplorer::PlanetaryCascadeEvaluationMode;
    using engine::surfaceExplorer::projectSurfaceChart;
    if (!planetaryUsesRegionalCascade(planetary)) {
        return PlanetaryCascadeEvaluationMode::BaseOnly;
    }

    const double spacingMeters =
        static_cast<double>(chunk.z) / static_cast<double>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const glm::dvec2 minimumMeters{static_cast<double>(chunk.x) - spacingMeters,
                                   static_cast<double>(chunk.y) - spacingMeters};
    const glm::dvec2 maximumMeters{static_cast<double>(chunk.x) + static_cast<double>(chunk.z) + spacingMeters,
                                   static_cast<double>(chunk.y) + static_cast<double>(chunk.z) + spacingMeters};
    const glm::dvec2 closestToOrigin = glm::clamp(glm::dvec2{0.0, 0.0}, minimumMeters, maximumMeters);
    const double minimumDistanceFromOrigin = glm::length(projectSurfaceChart(closestToOrigin, radiusMeters));
    const std::array<glm::dvec2, 4U> corners{{
        minimumMeters,
        {maximumMeters.x, minimumMeters.y},
        {minimumMeters.x, maximumMeters.y},
        maximumMeters,
    }};
    double maximumDistanceFromOrigin = minimumDistanceFromOrigin;
    for (const glm::dvec2 corner : corners) {
        maximumDistanceFromOrigin =
            std::max(maximumDistanceFromOrigin, glm::length(projectSurfaceChart(corner, radiusMeters)));
    }

    if (minimumDistanceFromOrigin > stageAVisualFadeEndRadiusMeters + regionalCascadeReanchorMarginMeters) {
        return PlanetaryCascadeEvaluationMode::BaseOnly;
    }
    if (maximumDistanceFromOrigin >= stageAVisualFullRadiusMeters - regionalCascadeReanchorMarginMeters) {
        return PlanetaryCascadeEvaluationMode::StageAToBase;
    }
    if (chunk.z <= 64.0f &&
        minimumDistanceFromOrigin <= stageCVisualFadeEndRadiusMeters + regionalCascadeReanchorMarginMeters) {
        return PlanetaryCascadeEvaluationMode::StageCToStageB;
    }
    if (minimumDistanceFromOrigin <= stageBVisualFadeEndRadiusMeters + regionalCascadeReanchorMarginMeters &&
        chunk.z < 32'768.0f) {
        return PlanetaryCascadeEvaluationMode::StageBToStageA;
    }
    return PlanetaryCascadeEvaluationMode::StageAOnly;
}

// Symmetric per-vertex origin-distance downgrade matching the live vertex shader's blend cutoff plus one spacing cell
// (preserving exact equal-size border elevation & ghost-border normal symmetry while never sampling unreachable tiles).
[[nodiscard]] inline engine::surfaceExplorer::PlanetaryCascadeEvaluationMode refineCascadeEvaluationModeForVertex(
    engine::surfaceExplorer::PlanetaryCascadeEvaluationMode chunkMode, glm::dvec2 chartPointMeters,
    double spacingMeters, double radiusMeters) noexcept {
    using namespace engine::regionalCrustCascade;
    using engine::surfaceExplorer::PlanetaryCascadeEvaluationMode;
    using engine::surfaceExplorer::projectSurfaceChart;
    if (chunkMode == PlanetaryCascadeEvaluationMode::BaseOnly) {
        return chunkMode;
    }
    const double distanceFromOrigin = glm::length(projectSurfaceChart(chartPointMeters, radiusMeters));
    const double stageCCutoff = stageCVisualFadeEndRadiusMeters + regionalCascadeReanchorMarginMeters + spacingMeters;
    const double stageBCutoff = stageBVisualFadeEndRadiusMeters + regionalCascadeReanchorMarginMeters + spacingMeters;
    const double stageACutoff = stageAVisualFadeEndRadiusMeters + regionalCascadeReanchorMarginMeters + spacingMeters;

    PlanetaryCascadeEvaluationMode resolvedMode = chunkMode;
    if ((resolvedMode == PlanetaryCascadeEvaluationMode::StageCToStageB ||
         resolvedMode == PlanetaryCascadeEvaluationMode::StageCOnly) &&
        distanceFromOrigin > stageCCutoff) {
        resolvedMode = PlanetaryCascadeEvaluationMode::StageBOnly;
    }
    if ((resolvedMode == PlanetaryCascadeEvaluationMode::StageBToStageA ||
         resolvedMode == PlanetaryCascadeEvaluationMode::StageBOnly) &&
        distanceFromOrigin > stageBCutoff) {
        resolvedMode = PlanetaryCascadeEvaluationMode::StageAOnly;
    }
    if ((resolvedMode == PlanetaryCascadeEvaluationMode::StageAToBase ||
         resolvedMode == PlanetaryCascadeEvaluationMode::StageAOnly) &&
        distanceFromOrigin > stageACutoff) {
        resolvedMode = PlanetaryCascadeEvaluationMode::BaseOnly;
    }
    return resolvedMode;
}

[[nodiscard]] inline glm::vec4 heightfieldCascadeBlendParameters(
    engine::surfaceExplorer::PlanetaryCascadeEvaluationMode evaluationMode) noexcept {
    using namespace engine::regionalCrustCascade;
    using engine::surfaceExplorer::PlanetaryCascadeEvaluationMode;
    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageCToStageB) {
        return {static_cast<float>(stageCVisualFullRadiusMeters), static_cast<float>(stageCVisualFadeEndRadiusMeters),
                1.0f, 0.0f};
    }
    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageBToStageA) {
        return {static_cast<float>(stageBVisualFullRadiusMeters), static_cast<float>(stageBVisualFadeEndRadiusMeters),
                1.0f, 0.0f};
    }
    if (evaluationMode == PlanetaryCascadeEvaluationMode::StageAToBase) {
        return {static_cast<float>(stageAVisualFullRadiusMeters), static_cast<float>(stageAVisualFadeEndRadiusMeters),
                1.0f, 0.0f};
    }
    return {0.0f, 0.0f, 0.0f, 0.0f};
}

// Non-blocking check whether Stage A (<= 64 km) and Stage B (<= 5 km) regional cascade tiles required across
// [minimumChartMeters, maximumChartMeters] relative to the live observer are currently resident in the tile cache.
[[nodiscard]] inline bool hasWarmRegionalCascadeForChartBounds(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters) noexcept {
    using namespace engine::regionalCrustCascade;
    using engine::surfaceExplorer::projectSurfaceChart;
    if (!planetaryUsesRegionalCascade(&planetary)) {
        return true;
    }

    const glm::dvec3 observerSurfacePoint = projectSurfaceChart(explorer.chartMeters, radiusMeters);
    const glm::dvec2 centerMeters = 0.5 * (minimumChartMeters + maximumChartMeters);
    const glm::dvec2 closestToObserver = glm::clamp(explorer.chartMeters, minimumChartMeters, maximumChartMeters);
    if (glm::length(projectSurfaceChart(closestToObserver, radiusMeters) - observerSurfacePoint) >=
        stageAVisualFadeEndRadiusMeters) {
        return true;
    }

    const auto sourceView = engine::surfaceExplorer::makeRegionalCrustSourceView(planetary);
    const std::array<glm::dvec2, 10U> samplePoints{{
        centerMeters,
        minimumChartMeters,
        {maximumChartMeters.x, minimumChartMeters.y},
        {minimumChartMeters.x, maximumChartMeters.y},
        maximumChartMeters,
        {centerMeters.x, minimumChartMeters.y},
        {centerMeters.x, maximumChartMeters.y},
        {minimumChartMeters.x, centerMeters.y},
        {maximumChartMeters.x, centerMeters.y},
        closestToObserver,
    }};

    for (const glm::dvec2 chartPoint : samplePoints) {
        const double planetDistanceMeters =
            glm::length(projectSurfaceChart(chartPoint, radiusMeters) - observerSurfacePoint);
        if (planetDistanceMeters >= stageAVisualFadeEndRadiusMeters) {
            continue;
        }
        const glm::dvec3 unit = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const core::Vector3Double direction{unit.x, unit.y, unit.z};
        const auto stageASample = sampleRegionalCascadeStage(*planetary.regionalCascadeCache, sourceView, direction,
                                                             RegionalCrustTileStage::StageAMacro, nullptr, true);
        if (!stageASample.valid) {
            return false;
        }
        if (planetDistanceMeters < stageBVisualFadeEndRadiusMeters) {
            const auto stageBSample = sampleRegionalCascadeStage(*planetary.regionalCascadeCache, sourceView, direction,
                                                                 RegionalCrustTileStage::StageBMicro, nullptr, true);
            if (!stageBSample.valid) {
                return false;
            }
        }
        if (planetDistanceMeters < stageCVisualFadeEndRadiusMeters &&
            explorer.altitudeMeters < stageCActivationMaximumAltitudeMeters) {
            const auto stageCSample = sampleRegionalCascadeStage(*planetary.regionalCascadeCache, sourceView, direction,
                                                                 RegionalCrustTileStage::StageCOutcrop, nullptr, true);
            if (!stageCSample.valid) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] inline bool hasWarmRegionalCascadeForChunk(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::vec4 chunk) noexcept {
    const glm::dvec2 minimumMeters{static_cast<double>(chunk.x), static_cast<double>(chunk.y)};
    const glm::dvec2 maximumMeters = minimumMeters + glm::dvec2{static_cast<double>(chunk.z)};
    return hasWarmRegionalCascadeForChartBounds(planetary, explorer, radiusMeters, minimumMeters, maximumMeters);
}

[[nodiscard]] inline bool hasWarmRegionalCascadeForChunk(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceChunk& chunk) noexcept {
    const glm::dvec2 minimumMeters{static_cast<double>(chunk.westMeters), static_cast<double>(chunk.northMeters)};
    const glm::dvec2 maximumMeters = minimumMeters + glm::dvec2{static_cast<double>(chunk.edgeMeters)};
    return hasWarmRegionalCascadeForChartBounds(planetary, explorer, radiusMeters, minimumMeters, maximumMeters);
}

// Checks whether a cached chunk or culling bound whose exact touched cube-sphere tile keys were recorded at
// entryBakedCascadeVersion must be rebuilt against snapshotCascadeVersion.
[[nodiscard]] inline bool regionalCascadeFootprintRequiresRebuild(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary, bool highSpeedFlight,
    std::uint64_t snapshotCascadeVersion, std::span<const std::uint64_t> touchedCascadeTileKeys,
    std::uint64_t& entryBakedCascadeVersion, std::uint64_t entryBakedCascadePresenceHash,
    bool entryBakedWithNonBlockingFallback) noexcept {
    if (!planetaryUsesRegionalCascade(planetary)) {
        return false;
    }
    if (entryBakedWithNonBlockingFallback && !highSpeedFlight) {
        return true;
    }
    if (!highSpeedFlight && !entryBakedWithNonBlockingFallback && entryBakedCascadeVersion != 0U) {
        return false;
    }
    if (touchedCascadeTileKeys.empty()) {
        return false;
    }
    if (entryBakedCascadeVersion == 0U) {
        return true;
    }
    if (entryBakedCascadeVersion == snapshotCascadeVersion) {
        return false;
    }
    const auto sourceView = engine::surfaceExplorer::makeRegionalCrustSourceView(*planetary);
    bool anyMissingTile = false;
    const std::uint64_t livePresenceHash = engine::surfaceExplorer::computeLiveRegionalCascadePresenceHash(
        *planetary->regionalCascadeCache, sourceView, touchedCascadeTileKeys, anyMissingTile);
    if (livePresenceHash != entryBakedCascadePresenceHash) {
        return true;
    }
    entryBakedCascadeVersion = snapshotCascadeVersion;
    return false;
}

} // namespace derivean::render::world
