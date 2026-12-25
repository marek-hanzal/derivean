#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/DynamicFlowAnchorIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

[[nodiscard]] inline std::uint64_t allocateNextSurfaceChunkGeometryRevision() noexcept {
    static std::atomic<std::uint64_t> nextGeometryRevision{1U};
    return nextGeometryRevision.fetch_add(1U, std::memory_order_relaxed);
}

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

// All chunks (4 m..horizon) store the complete 19x19 continuous heightfield grid and stitch purely via chunk.w in the
// vertex shader, so excluding encodedEdgeFlags from the cache key avoids redundant remeshes across LOD ring shifts.
[[nodiscard]] inline SurfaceChunkCacheKey makeSurfaceChunkCacheKey(glm::vec4 chunk) noexcept {
    return SurfaceChunkCacheKey{
        .westMeters = static_cast<std::int32_t>(std::lround(chunk.x)),
        .northMeters = static_cast<std::int32_t>(std::lround(chunk.y)),
        .edgeMeters = static_cast<std::int32_t>(std::lround(chunk.z)),
        .encodedEdgeFlags = 0U,
    };
}

[[nodiscard]] inline std::uint8_t readCachedSurfaceChunkEdgeFlags(const CachedSurfaceChunkGeometry& entry) noexcept {
    if (!entry.omitOpaqueRoofPass) {
        if (entry.roofKind == SurfaceChunkRoofKind::Heightfield && !entry.heightfieldRoofWords.empty()) {
            return static_cast<std::uint8_t>(std::lround(entry.heightfieldRoofWords[0U].w));
        }
        if (entry.roofKind == SurfaceChunkRoofKind::Uniform || entry.roofKind == SurfaceChunkRoofKind::Transition) {
            return static_cast<std::uint8_t>(std::lround(entry.uniformRoofWords[0U].w));
        }
    }
    if (!entry.waterSurfaceWords.empty()) {
        return static_cast<std::uint8_t>(std::lround(entry.waterSurfaceWords[0U].w));
    }
    return 0U;
}

// Updates per-frame edge stitch flags without bumping geometryRevision so persistent GPU arena slots stay resident
// with zero slot orphaning; per-draw edge flags stream cleanly through the compact transient indirection table.
[[nodiscard]] inline bool synchronizeCachedHeightfieldHeaderEdgeFlags(CachedSurfaceChunkGeometry& entry,
                                                                      glm::vec4 chunk) noexcept {
    if (entry.omitOpaqueRoofPass) {
        if (!entry.waterSurfaceWords.empty() && entry.waterSurfaceWords[0U].w != chunk.w) {
            entry.waterSurfaceWords[0U].w = chunk.w;
            return true;
        }
        return false;
    }
    if (entry.roofKind == SurfaceChunkRoofKind::Heightfield && !entry.heightfieldRoofWords.empty()) {
        if (entry.heightfieldRoofWords[0U].w == chunk.w) {
            return false;
        }
        entry.heightfieldRoofWords[0U].w = chunk.w;
        if (!entry.waterSurfaceWords.empty()) {
            entry.waterSurfaceWords[0U].w = chunk.w;
        }
        for (std::size_t gapOffset = 0U; gapOffset < entry.gapWords.size(); gapOffset += surfaceGapDrawWords) {
            entry.gapWords[gapOffset].w = chunk.w;
        }
        if (entry.transitionActive) {
            if (!entry.transitionSourceHeightfieldWords.empty()) {
                entry.transitionSourceHeightfieldWords[0U].w = chunk.w;
            }
            if (!entry.transitionTargetHeightfieldWords.empty()) {
                entry.transitionTargetHeightfieldWords[0U].w = chunk.w;
            }
        }
        return true;
    }
    if (entry.roofKind == SurfaceChunkRoofKind::Uniform || entry.roofKind == SurfaceChunkRoofKind::Transition) {
        const bool joinsFinerRoof = (static_cast<unsigned>(chunk.w) >> 4U) != 0U;
        const SurfaceChunkRoofKind expectedKind =
            joinsFinerRoof ? SurfaceChunkRoofKind::Transition : SurfaceChunkRoofKind::Uniform;
        if (entry.uniformRoofWords[0U].w == chunk.w && entry.roofKind == expectedKind) {
            return false;
        }
        entry.uniformRoofWords[0U].w = chunk.w;
        entry.roofKind = expectedKind;
        return true;
    }
    return false;
}

template <typename GeometryMap>
inline void synchronizeRebuiltStaticChunkHeaders(std::span<const glm::vec4> missingChunks,
                                                 std::span<const SurfaceChunkCacheKey> missingKeys,
                                                 GeometryMap& staticEntries) noexcept {
    for (std::size_t index = 0U; index < missingKeys.size(); ++index) {
        if (auto existing = staticEntries.find(missingKeys[index]); existing != staticEntries.end()) {
            static_cast<void>(synchronizeCachedHeightfieldHeaderEdgeFlags(existing->second, missingChunks[index]));
        }
    }
}

[[nodiscard]] inline SurfaceChunkCacheIdentity makeSurfaceChunkCacheIdentity(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, std::uint64_t landingGeneration = 0U) noexcept {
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
        .landingGeneration = landingGeneration,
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

template <typename GeometryMap>
inline void commitBakedDynamicSurfaceChunks(std::span<const std::size_t> missingIndices,
                                            const std::vector<bool>& missingActiveFluidFlags,
                                            std::span<const SurfaceChunkCacheKey> activeKeys,
                                            std::vector<CachedSurfaceChunkGeometry>& builtChunks,
                                            std::uint64_t frameCounter, std::uint64_t patchRevision,
                                            GeometryMap& dynamicBakedEntries) {
    dynamicBakedEntries.reserve(dynamicBakedEntries.size() + missingIndices.size());
    for (std::size_t missingSlot = 0U; missingSlot < missingIndices.size(); ++missingSlot) {
        const std::size_t activeIndex = missingIndices[missingSlot];
        builtChunks[missingSlot].lastUsedFrame = frameCounter;
        builtChunks[missingSlot].geometryRevision = allocateNextSurfaceChunkGeometryRevision();
        builtChunks[missingSlot].bakedPatchRevision = patchRevision;
        builtChunks[missingSlot].bakedWithActiveMobileFluid = missingActiveFluidFlags[missingSlot];
        dynamicBakedEntries.insert_or_assign(activeKeys[activeIndex], std::move(builtChunks[missingSlot]));
    }
}

} // namespace derivean::render::world
