#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <bit>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::terrainTileManager {

// Unified chart-frame and planetary matter/overlay identity invalidating cached tiles cleanly on planet switches,
// chart reanchors, or authoritative relief mutations while remaining stable during ambient water wave animation.
struct TerrainTileFrameIdentity {
    bool initialized = false;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;
    std::uint64_t landingGeneration = 0U;
    std::uint64_t chartIdentityHash = 0U;
    glm::dvec3 chartEastAxis{1.0, 0.0, 0.0};
    glm::dvec3 chartUpAxis{0.0, 1.0, 0.0};
    glm::dvec3 chartSouthAxis{0.0, 0.0, 1.0};
    glm::uvec2 surfaceGridOriginCells{0U, 0U};
    double planetRadiusMeters = 0.0;

    [[nodiscard]] bool matchesChartFrame(const TerrainTileFrameIdentity& other) const noexcept {
        return initialized == other.initialized && planetSeed == other.planetSeed &&
               sourceRunIdentity == other.sourceRunIdentity && landingGeneration == other.landingGeneration &&
               chartEastAxis == other.chartEastAxis && chartUpAxis == other.chartUpAxis &&
               chartSouthAxis == other.chartSouthAxis && surfaceGridOriginCells == other.surfaceGridOriginCells &&
               planetRadiusMeters == other.planetRadiusMeters;
    }

    [[nodiscard]] bool operator==(const TerrainTileFrameIdentity&) const noexcept = default;
};

[[nodiscard]] inline std::uint64_t computeTerrainTileLiveOverlayRevision(
    const engine::surfaceExplorer::SurfaceTerrainCacheRevision& cacheRevision) noexcept {
    std::uint64_t hash = world::mixSurfaceChunkHash(cacheRevision.reliefBaseRevision);
    const auto mixWord = [&](std::uint64_t value) noexcept {
        hash ^= world::mixSurfaceChunkHash(value + hash);
    };
    mixWord(cacheRevision.sourceCrustalSurfaceRevision);
    mixWord(cacheRevision.liveBolideLedgerRevision);
    mixWord(cacheRevision.liveBolideThermalBucketRevision);
    mixWord(cacheRevision.liveSeismicLedgerRevision);
    mixWord(cacheRevision.liveSeismicThermalBucketRevision);
    mixWord(cacheRevision.localFlowPatchRevision);
    mixWord(cacheRevision.stratifiedContinuumRevision);
    return world::mixSurfaceChunkHash(hash);
}

[[nodiscard]] inline std::uint64_t computeTerrainTileChartIdentityHash(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::uint64_t landingGeneration) noexcept {
    std::uint64_t hash = world::mixSurfaceChunkHash(landingGeneration);
    const auto mixWord = [&](std::uint64_t value) noexcept {
        hash ^= world::mixSurfaceChunkHash(value + hash);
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
    return world::mixSurfaceChunkHash(hash);
}

[[nodiscard]] inline TerrainTileFrameIdentity makeTerrainTileFrameIdentity(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::uint64_t landingGeneration) noexcept {
    const auto cacheRevision = engine::surfaceExplorer::buildSurfaceTerrainCacheRevision(relief, 0U);
    return TerrainTileFrameIdentity{
        .initialized = true,
        .planetSeed = relief.planetaryCells ? relief.planetaryCells->planetSeed : 0U,
        .sourceRunIdentity = cacheRevision.sourceRunIdentity,
        .sourceMatterRevision = cacheRevision.sourceMatterRevision,
        .liveOverlayRevision = computeTerrainTileLiveOverlayRevision(cacheRevision),
        .landingGeneration = landingGeneration,
        .chartIdentityHash =
            computeTerrainTileChartIdentityHash(explorer, relief, planetRadiusMeters, landingGeneration),
        .chartEastAxis = explorer.east,
        .chartUpAxis = explorer.up,
        .chartSouthAxis = explorer.south,
        .surfaceGridOriginCells = explorer.surfaceGridOriginCells,
        .planetRadiusMeters = planetRadiusMeters,
    };
}

} // namespace derivean::render::terrainTileManager
