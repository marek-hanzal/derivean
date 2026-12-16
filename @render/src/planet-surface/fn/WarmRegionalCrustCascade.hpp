#pragma once

#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

[[nodiscard]] inline bool isHighSpeedCascadeFlight(const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    return explorer.flying && glm::length(explorer.lastObservedFlightVelocityMetersPerSecond) > 150.0;
}

// Pre-warms the active Stage A (65.5 km), Stage B (4.1 km), and Stage C (512 m, below 1.5 km altitude) regional
// continuum cascade tiles in parallel on workQueue before concurrent culling, clipmap, and chunk-baking batches start.
// During supersonic flight (>150 m/s), dispatches forward-trajectory and peripheral tiles asynchronously onto the
// cache's background worker so frame times stay well below 15 ms with zero main-thread stalls.
inline void warmRegionalCrustCascadeForExplorer(const engine::surfaceExplorer::SurfaceRelief* relief,
                                                const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                double radiusMeters, core::WorkQueue* workQueue) {
    using namespace engine::surfaceExplorer;
    using namespace engine::regionalCrustCascade;
    if (relief == nullptr || !relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return;
    }
    const auto& planetary = *relief->planetaryCells;
    if (!planetary.usesCrustalSurfaceGrid || !planetary.interpolateDelaunay || planetary.isUniformElevation ||
        planetary.regionalCascadeCache == nullptr) {
        return;
    }

    const auto toUnitDirection = [&](glm::dvec2 chartMeters) noexcept -> core::Vector3Double {
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartMeters, radiusMeters);
        return {direction.x, direction.y, direction.z};
    };

    const glm::dvec2 center = explorer.chartMeters;
    constexpr std::array<double, 3U> stageAOffsets{-58'000.0, 0.0, 58'000.0};
    constexpr std::array<double, 3U> stageBOffsets{-4'500.0, 0.0, 4'500.0};
    constexpr std::array<double, 3U> stageCOffsets{-480.0, 0.0, 480.0};
    std::vector<core::Vector3Double> stageADirections;
    std::vector<core::Vector3Double> stageBDirections;
    std::vector<core::Vector3Double> stageCDirections;
    stageADirections.reserve(16U);
    stageBDirections.reserve(16U);
    stageCDirections.reserve(16U);

    const bool warmStageA = explorer.altitudeMeters < 120'000.0;
    const bool warmStageB = explorer.altitudeMeters < 18'000.0;
    const bool warmStageC = explorer.altitudeMeters < stageCActivationMaximumAltitudeMeters;
    if (!warmStageA) {
        return;
    }

    const auto sourceView = makeRegionalCrustSourceView(planetary);
    if (isHighSpeedCascadeFlight(explorer)) {
        const double speed = glm::length(explorer.lastObservedFlightVelocityMetersPerSecond);
        const glm::dvec2 forwardUnit = explorer.lastObservedFlightVelocityMetersPerSecond / speed;
        const glm::dvec2 rightUnit{-forwardUnit.y, forwardUnit.x};
        // Prioritize center -> forward -> full 3x3 360-degree Stage A neighborhood (+/-58 km, covering 196x196 km)
        // -> ahead (+80 km) so rapid camera rotation never exposes cold Stage A horizon tiles.
        stageADirections.push_back(toUnitDirection(center));
        stageADirections.push_back(toUnitDirection(center + forwardUnit * 58'000.0));
        for (const double sideMeters : {-58'000.0, 58'000.0}) {
            stageADirections.push_back(toUnitDirection(center + forwardUnit * 58'000.0 + rightUnit * sideMeters));
            stageADirections.push_back(toUnitDirection(center + rightUnit * sideMeters));
        }
        for (const double offsetY : stageAOffsets) {
            for (const double offsetX : stageAOffsets) {
                stageADirections.push_back(toUnitDirection(center + glm::dvec2{offsetX, offsetY}));
            }
        }
        stageADirections.push_back(toUnitDirection(center + forwardUnit * 80'000.0));
        if (warmStageB) {
            for (const double aheadMeters : {0.0, 4'000.0, 8'000.0, 12'000.0, 16'000.0}) {
                stageBDirections.push_back(toUnitDirection(center + forwardUnit * aheadMeters));
            }
            for (const double aheadMeters : {0.0, 4'000.0, 8'000.0}) {
                for (const double sideMeters : {-4'200.0, 4'200.0}) {
                    stageBDirections.push_back(
                        toUnitDirection(center + forwardUnit * aheadMeters + rightUnit * sideMeters));
                }
            }
            for (const double offsetY : stageBOffsets) {
                for (const double offsetX : stageBOffsets) {
                    stageBDirections.push_back(toUnitDirection(center + glm::dvec2{offsetX, offsetY}));
                }
            }
        }
        if (warmStageC) {
            for (const double aheadMeters : {0.0, 480.0, 960.0}) {
                stageCDirections.push_back(toUnitDirection(center + forwardUnit * aheadMeters));
            }
            for (const double offsetY : stageCOffsets) {
                for (const double offsetX : stageCOffsets) {
                    stageCDirections.push_back(toUnitDirection(center + glm::dvec2{offsetX, offsetY}));
                }
            }
        }
        enqueueBackgroundRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, stageADirections,
                                                   stageBDirections, stageCDirections);
        return;
    }

    for (const double offsetY : stageAOffsets) {
        for (const double offsetX : stageAOffsets) {
            stageADirections.push_back(toUnitDirection(center + glm::dvec2{offsetX, offsetY}));
        }
    }
    if (warmStageB) {
        for (const double offsetY : stageBOffsets) {
            for (const double offsetX : stageBOffsets) {
                stageBDirections.push_back(toUnitDirection(center + glm::dvec2{offsetX, offsetY}));
            }
        }
    }
    if (warmStageC) {
        for (const double offsetY : stageCOffsets) {
            for (const double offsetX : stageCOffsets) {
                stageCDirections.push_back(toUnitDirection(center + glm::dvec2{offsetX, offsetY}));
            }
        }
    }
    warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, stageADirections, stageBDirections,
                                  workQueue, stageCDirections);
}

} // namespace derivean::render::world
