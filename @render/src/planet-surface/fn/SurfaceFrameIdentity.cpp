#include "planet-surface/schema/SurfaceFrameIdentity.hpp"

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <algorithm>
#include <bit>

namespace derivean::render::world {

std::uint64_t computeSurfaceLiveOverlayRevision(
    const engine::surfaceExplorer::SurfaceTerrainCacheRevision& cacheRevision,
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    return engine::surfaceExplorer::computeSurfaceLiveOverlayRevisionHash(cacheRevision, relief);
}

std::uint64_t computeSurfaceLocalFlowModeRevision(const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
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

std::uint64_t computeSurfaceChartIdentityHash(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              const engine::surfaceExplorer::SurfaceRelief& relief,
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

SurfaceFrameIdentity makeSurfaceFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              const engine::surfaceExplorer::SurfaceRelief& relief,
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
