#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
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

// Non-blocking check whether all Stage A (<= 64 km) and Stage B (<= 5 km) regional cascade tiles required
// across [minimumChartMeters, maximumChartMeters] are currently resident in the LRU tile cache.
[[nodiscard]] inline bool hasWarmRegionalCascadeForChartBounds(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters) noexcept {
    using namespace engine::regionalCrustCascade;
    if (!planetaryUsesRegionalCascade(&planetary)) {
        return true;
    }

    const glm::dvec2 centerMeters = 0.5 * (minimumChartMeters + maximumChartMeters);
    const glm::dvec2 closestToOrigin = glm::clamp(glm::dvec2{0.0, 0.0}, minimumChartMeters, maximumChartMeters);
    if (std::hypot(closestToOrigin.x, closestToOrigin.y) >= stageAVisualFadeEndRadiusMeters) {
        return true;
    }

    const auto sourceView = engine::surfaceExplorer::makeRegionalCrustSourceView(planetary);
    const std::array<glm::dvec2, 6U> samplePoints{{
        centerMeters,
        minimumChartMeters,
        {maximumChartMeters.x, minimumChartMeters.y},
        {minimumChartMeters.x, maximumChartMeters.y},
        maximumChartMeters,
        closestToOrigin,
    }};

    for (const glm::dvec2 chartPoint : samplePoints) {
        const double anchorDistanceMeters = std::hypot(chartPoint.x, chartPoint.y);
        if (anchorDistanceMeters >= stageAVisualFadeEndRadiusMeters) {
            continue;
        }
        const glm::dvec3 unit = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const core::Vector3Double direction{unit.x, unit.y, unit.z};
        const auto stageASample = sampleRegionalCascadeStage(*planetary.regionalCascadeCache, sourceView, direction,
                                                             RegionalCrustTileStage::StageAMacro, nullptr, true);
        if (!stageASample.valid) {
            return false;
        }
        if (anchorDistanceMeters < stageBVisualFadeEndRadiusMeters) {
            const auto stageBSample = sampleRegionalCascadeStage(*planetary.regionalCascadeCache, sourceView, direction,
                                                                 RegionalCrustTileStage::StageBMicro, nullptr, true);
            if (!stageBSample.valid) {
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

} // namespace derivean::render::world
