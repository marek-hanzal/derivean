#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"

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
    const engine::surfaceVolumetricTerrain::VolumetricTerrainCacheRevision& volumetricRevision) noexcept {
    std::uint64_t hash = world::mixSurfaceChunkHash(volumetricRevision.reliefBaseRevision);
    const auto mixWord = [&](std::uint64_t value) noexcept {
        hash ^= world::mixSurfaceChunkHash(value + hash);
    };
    mixWord(volumetricRevision.sourceCrustalSurfaceRevision);
    mixWord(volumetricRevision.liveBolideLedgerRevision);
    mixWord(volumetricRevision.liveBolideThermalBucketRevision);
    mixWord(volumetricRevision.liveSeismicLedgerRevision);
    mixWord(volumetricRevision.liveSeismicThermalBucketRevision);
    mixWord(volumetricRevision.localFlowPatchRevision);
    mixWord(volumetricRevision.localWaterFlowDrawdownSignature);
    mixWord(volumetricRevision.localWaterFlowSeaIceWaveSignature);
    mixWord(volumetricRevision.stratifiedContinuumRevision);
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
    const auto volumetricRevision = engine::surfaceVolumetricTerrain::buildVolumetricTerrainCacheRevision(relief, 0U);
    return TerrainTileFrameIdentity{
        .initialized = true,
        .planetSeed = relief.planetaryCells ? relief.planetaryCells->planetSeed : 0U,
        .sourceRunIdentity = volumetricRevision.sourceRunIdentity,
        .sourceMatterRevision = volumetricRevision.sourceMatterRevision,
        .liveOverlayRevision = computeTerrainTileLiveOverlayRevision(volumetricRevision),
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
