#pragma once

#include "surface-chunk-cache/schema/DynamicFlowAnchorIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

[[nodiscard]] inline std::uint64_t mixSurfaceChunkHash(std::uint64_t value) noexcept {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

struct SurfaceChunkCacheKeyHash {
    [[nodiscard]] std::size_t operator()(const SurfaceChunkCacheKey& key) const noexcept {
        std::uint64_t combined = mixSurfaceChunkHash(static_cast<std::uint32_t>(key.westMeters));
        combined ^= mixSurfaceChunkHash(static_cast<std::uint32_t>(key.northMeters) + combined);
        combined ^= mixSurfaceChunkHash((static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.edgeMeters)) << 8U) |
                                        static_cast<std::uint64_t>(key.encodedEdgeFlags));
        return static_cast<std::size_t>(mixSurfaceChunkHash(combined));
    }
};

struct SurfaceChunkBoundsKeyHash {
    [[nodiscard]] std::size_t operator()(const SurfaceChunkBoundsKey& key) const noexcept {
        std::uint64_t combined = mixSurfaceChunkHash(static_cast<std::uint32_t>(key.westMeters));
        combined ^= mixSurfaceChunkHash(static_cast<std::uint32_t>(key.northMeters) + combined);
        combined ^= mixSurfaceChunkHash(static_cast<std::uint32_t>(key.edgeMeters) + combined);
        return static_cast<std::size_t>(mixSurfaceChunkHash(combined));
    }
};

[[nodiscard]] inline SurfaceChunkCacheKey makeSurfaceChunkCacheKey(glm::vec4 chunk) noexcept {
    return SurfaceChunkCacheKey{
        .westMeters = static_cast<std::int32_t>(std::lround(chunk.x)),
        .northMeters = static_cast<std::int32_t>(std::lround(chunk.y)),
        .edgeMeters = static_cast<std::int32_t>(std::lround(chunk.z)),
        .encodedEdgeFlags = static_cast<std::uint8_t>(static_cast<unsigned>(chunk.w)),
    };
}

[[nodiscard]] inline SurfaceChunkCacheIdentity makeSurfaceChunkCacheIdentity(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    const auto* planetary = (relief != nullptr && relief->planetaryCells) ? relief->planetaryCells.get() : nullptr;
    return SurfaceChunkCacheIdentity{
        .hasRelief = relief != nullptr,
        .baseRevision = relief != nullptr ? relief->baseRevision : 0U,
        .planetSeed = planetary != nullptr ? planetary->planetSeed : 0U,
        .sourceRunIdentity = planetary != nullptr && planetary->sourceRunIdentity != 0U
                                 ? planetary->sourceRunIdentity
                                 : (relief != nullptr ? relief->sourceRunIdentity : 0U),
        .sourceMatterRevision = planetary != nullptr && planetary->sourceMatterRevision != 0U
                                    ? planetary->sourceMatterRevision
                                    : (relief != nullptr ? relief->sourceMatterRevision : 0U),
        .sourceCrustalSurfaceRevision = planetary != nullptr ? planetary->sourceCrustalSurfaceRevision : 0U,
        .explorerUp = explorer.up,
        .explorerEast = explorer.east,
        .radiusMeters = radiusMeters,
    };
}

[[nodiscard]] inline DynamicFlowAnchorIdentity makeDynamicFlowAnchorIdentity(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) noexcept {
    return DynamicFlowAnchorIdentity{
        .centerDirectionUnit = localFlow.centerDirectionUnit,
        .eastAxisUnit = localFlow.eastAxisUnit,
        .southAxisUnit = localFlow.southAxisUnit,
        .planetRadiusMeters = localFlow.planetRadiusMeters,
        .gridSideCells = localFlow.gridSideCells,
        .cellSpacingMeters = localFlow.cellSpacingMeters,
        .halfExtentMeters = localFlow.halfExtentMeters,
        .edgeBlendMarginMeters = localFlow.edgeBlendMarginMeters,
    };
}

} // namespace derivean::render::world
