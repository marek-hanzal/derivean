#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <bit>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Unified chart-frame and planetary matter/overlay identity invalidating cached GPU clipmaps, meshlets, Sparse SDF
// bricks, Hi-Z history, and near-field instances cleanly on planet switches, chart reanchors, or authoritative relief
// mutations while remaining stable during ambient water wave animation.
struct SurfaceFrameIdentity {
    bool initialized = false;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;
    std::uint64_t liveLocalFlowRevision = 0U;
    std::uint64_t localFlowModeRevision = 0U;
    std::uint64_t landingGeneration = 0U;
    std::uint64_t chartIdentityHash = 0U;
    glm::dvec3 chartEastAxis{1.0, 0.0, 0.0};
    glm::dvec3 chartUpAxis{0.0, 1.0, 0.0};
    glm::dvec3 chartSouthAxis{0.0, 0.0, 1.0};
    glm::uvec2 surfaceGridOriginCells{0U, 0U};
    double planetRadiusMeters = 0.0;

    [[nodiscard]] bool matchesChartFrame(const SurfaceFrameIdentity& other) const noexcept {
        return initialized == other.initialized && planetSeed == other.planetSeed &&
               sourceRunIdentity == other.sourceRunIdentity && landingGeneration == other.landingGeneration &&
               chartEastAxis == other.chartEastAxis && chartUpAxis == other.chartUpAxis &&
               chartSouthAxis == other.chartSouthAxis && surfaceGridOriginCells == other.surfaceGridOriginCells &&
               planetRadiusMeters == other.planetRadiusMeters;
    }

    [[nodiscard]] bool matchesSolidSurface(const SurfaceFrameIdentity& other) const noexcept {
        return matchesChartFrame(other) && sourceMatterRevision == other.sourceMatterRevision &&
               liveOverlayRevision == other.liveOverlayRevision && chartIdentityHash == other.chartIdentityHash;
    }

    [[nodiscard]] bool operator==(const SurfaceFrameIdentity&) const noexcept = default;
};

[[nodiscard]] inline std::uint64_t computeSurfaceLiveOverlayRevision(
    const engine::surfaceExplorer::SurfaceTerrainCacheRevision& cacheRevision,
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    std::uint64_t hash = mixSurfaceChunkHash(cacheRevision.reliefBaseRevision);
    const auto mixWord = [&](std::uint64_t value) noexcept {
        hash ^= mixSurfaceChunkHash(value + hash);
    };
    mixWord(cacheRevision.sourceCrustalSurfaceRevision);
    mixWord(cacheRevision.liveBolideLedgerRevision);
    mixWord(cacheRevision.liveBolideThermalBucketRevision);
    mixWord(cacheRevision.liveSeismicLedgerRevision);
    mixWord(cacheRevision.liveSeismicThermalBucketRevision);
    mixWord(cacheRevision.stratifiedContinuumRevision);
    const bool useUniformAmbientShaderCooling =
        relief.localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        relief.localFlow->useUniformAmbientShaderCooling;
    mixWord(useUniformAmbientShaderCooling ? 1U : 0U);
    return mixSurfaceChunkHash(hash);
}

// Tracks localFlow attachment, detachment, fluidKind, and ambientOnly independently of liveOverlayRevision so
// mid-flight shoreline/altitude transitions perform scoped dirty-rect updates instead of nuking all 7 clipmap rings,
// Band A SDF bricks, and Band B/C solid meshlets.
[[nodiscard]] inline std::uint64_t computeSurfaceLocalFlowModeRevision(
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    std::uint64_t hash = 0U;
    if (relief.localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) {
        const auto& localFlow = *relief.localFlow;
        const auto mixWord = [&](std::uint64_t value) noexcept {
            hash ^= mixSurfaceChunkHash(value + hash);
        };
        mixWord(1U + static_cast<std::uint64_t>(localFlow.fluidKind));
        mixWord(localFlow.ambientOnly ? 1U : 0U);
        hash = mixSurfaceChunkHash(hash);
    }
    return hash;
}

[[nodiscard]] inline std::uint64_t computeSurfaceChartIdentityHash(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::uint64_t landingGeneration) noexcept {
    std::uint64_t hash = mixSurfaceChunkHash(landingGeneration);
    const auto mixWord = [&](std::uint64_t value) noexcept {
        hash ^= mixSurfaceChunkHash(value + hash);
    };
    mixWord(std::bit_cast<std::uint64_t>(planetRadiusMeters));
    mixWord(std::bit_cast<std::uint64_t>(explorer.up.x));
    mixWord(std::bit_cast<std::uint64_t>(explorer.up.y));
    mixWord(std::bit_cast<std::uint64_t>(explorer.up.z));
    mixWord(std::bit_cast<std::uint64_t>(explorer.east.x));
    mixWord(std::bit_cast<std::uint64_t>(explorer.east.y));
    mixWord(std::bit_cast<std::uint64_t>(explorer.east.z));
    mixWord(std::bit_cast<std::uint64_t>(explorer.south.x));
    mixWord(std::bit_cast<std::uint64_t>(explorer.south.y));
    mixWord(std::bit_cast<std::uint64_t>(explorer.south.z));
    mixWord(relief.baseRevision);
    if (relief.planetaryCells) {
        mixWord(relief.planetaryCells->planetSeed);
    }
    return mixSurfaceChunkHash(hash);
}

[[nodiscard]] inline SurfaceFrameIdentity makeSurfaceFrameIdentity(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::uint64_t landingGeneration) noexcept {
    const auto cacheRevision = engine::surfaceExplorer::buildSurfaceTerrainCacheRevision(relief, 0U);
    std::uint64_t localFlowRevision = 0U;
    if (relief.localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        !relief.localFlow->ambientOnly) {
        localFlowRevision = std::max<std::uint64_t>(relief.localFlow->patchRevision, 1U);
    }
    return SurfaceFrameIdentity{
        .initialized = true,
        .planetSeed = relief.planetaryCells ? relief.planetaryCells->planetSeed : 0U,
        .sourceRunIdentity = cacheRevision.sourceRunIdentity,
        .sourceMatterRevision = cacheRevision.sourceMatterRevision,
        .liveOverlayRevision = computeSurfaceLiveOverlayRevision(cacheRevision, relief),
        .liveLocalFlowRevision = localFlowRevision,
        .localFlowModeRevision = computeSurfaceLocalFlowModeRevision(relief),
        .landingGeneration = landingGeneration,
        .chartIdentityHash = computeSurfaceChartIdentityHash(explorer, relief, planetRadiusMeters, landingGeneration),
        .chartEastAxis = explorer.east,
        .chartUpAxis = explorer.up,
        .chartSouthAxis = explorer.south,
        .surfaceGridOriginCells = explorer.surfaceGridOriginCells,
        .planetRadiusMeters = planetRadiusMeters,
    };
}

} // namespace derivean::render::world
