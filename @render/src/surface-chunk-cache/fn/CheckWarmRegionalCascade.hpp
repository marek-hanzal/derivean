#pragma once

#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::world {

[[nodiscard]] inline bool isHighSpeedRegionalCascadeFlight(
    const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    return explorer.flying && std::hypot(explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                         explorer.lastObservedFlightVelocityMetersPerSecond.y) > 150.0;
}

[[nodiscard]] inline bool planetaryUsesRegionalCascade(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* /*planetary*/) noexcept {
    return false;
}

[[nodiscard]] inline engine::surfaceExplorer::PlanetaryCascadeEvaluationMode classifyHeightfieldCascadeBand(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* /*planetary*/, glm::vec4 /*chunk*/,
    double /*radiusMeters*/) noexcept {
    return engine::surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly;
}

[[nodiscard]] inline engine::surfaceExplorer::PlanetaryCascadeEvaluationMode refineCascadeEvaluationModeForVertex(
    engine::surfaceExplorer::PlanetaryCascadeEvaluationMode /*chunkMode*/, glm::dvec2 /*chartPointMeters*/,
    double /*spacingMeters*/, double /*radiusMeters*/) noexcept {
    return engine::surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly;
}

[[nodiscard]] inline glm::vec4 heightfieldCascadeBlendParameters(
    engine::surfaceExplorer::PlanetaryCascadeEvaluationMode /*evaluationMode*/) noexcept {
    return {0.0f, 0.0f, 0.0f, 0.0f};
}

[[nodiscard]] inline bool hasWarmRegionalCascadeForChartBounds(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& /*planetary*/,
    const engine::surfaceExplorer::SurfaceExplorer& /*explorer*/, double /*radiusMeters*/,
    glm::dvec2 /*minimumChartMeters*/, glm::dvec2 /*maximumChartMeters*/) noexcept {
    return true;
}

[[nodiscard]] inline bool hasWarmRegionalCascadeForChunk(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& /*planetary*/,
    const engine::surfaceExplorer::SurfaceExplorer& /*explorer*/, double /*radiusMeters*/,
    glm::vec4 /*chunk*/) noexcept {
    return true;
}

[[nodiscard]] inline bool hasWarmRegionalCascadeForChunk(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& /*planetary*/,
    const engine::surfaceExplorer::SurfaceExplorer& /*explorer*/, double /*radiusMeters*/,
    const engine::surfaceExplorer::SurfaceChunk& /*chunk*/) noexcept {
    return true;
}

[[nodiscard]] inline bool regionalCascadeFootprintRequiresRebuild(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* /*planetary*/, bool /*highSpeedFlight*/,
    std::uint64_t /*snapshotCascadeVersion*/, std::span<const std::uint64_t> /*touchedCascadeTileKeys*/,
    std::uint64_t& /*entryBakedCascadeVersion*/, std::uint64_t /*entryBakedCascadePresenceHash*/,
    bool /*entryBakedWithNonBlockingFallback*/) noexcept {
    return false;
}

} // namespace derivean::render::world
