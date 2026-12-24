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

// Continuous heightfield chunks (>= 8 m) store the complete 19x19 vertex grid and stitch purely via chunk.w in the
// vertex shader, so excluding encodedEdgeFlags from their cache key avoids redundant remeshes across LOD ring shifts.
[[nodiscard]] inline SurfaceChunkCacheKey makeSurfaceChunkCacheKey(glm::vec4 chunk) noexcept {
    const bool isContinuousHeightfield = chunk.z >= continuousHeightfieldMinimumChunkMeters;
    return SurfaceChunkCacheKey{
        .westMeters = static_cast<std::int32_t>(std::lround(chunk.x)),
        .northMeters = static_cast<std::int32_t>(std::lround(chunk.y)),
        .edgeMeters = static_cast<std::int32_t>(std::lround(chunk.z)),
        .encodedEdgeFlags = static_cast<std::uint8_t>(isContinuousHeightfield ? 0U : static_cast<unsigned>(chunk.w)),
    };
}

// Water heightfields at 32 m (bordering 64 m combined-pass water) or bordering authoritative sea-ice chunks emit
// edge-flag-dependent Pass 1 closure skirts and must rebake when coarse edge flags change.
[[nodiscard]] inline bool heightfieldEdgeFlagsRequireClosureSkirtRebake(
    const CachedSurfaceChunkGeometry& entry, glm::vec4 chunk,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary) noexcept {
    if (entry.roofKind != SurfaceChunkRoofKind::Heightfield || entry.heightfieldRoofWords.empty() ||
        entry.waterSurfaceWords.empty() || entry.heightfieldRoofWords[0U].w == chunk.w) {
        return false;
    }
    const bool hasAuthoritativeSeaIce = planetary != nullptr && planetary->hasAuthoritativeSeaIce;
    return chunk.z >= maximumTranslucentWaterChunkMeters || hasAuthoritativeSeaIce;
}

template <typename GeometryMap, typename TransitionKeySet>
inline void evictStaleStaticWaterHeightfieldSkirts(std::span<const glm::vec4> staticChunks,
                                                   const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                                   GeometryMap& staticEntries, TransitionKeySet& activeTransitionKeys,
                                                   std::size_t& totalStaticEstimatedBytes) noexcept {
    if (planetary == nullptr || !planetary->hasAuthoritativeSurfaceWater) {
        return;
    }
    for (const glm::vec4 chunk : staticChunks) {
        if (chunk.z < continuousHeightfieldMinimumChunkMeters || chunk.z > maximumTranslucentWaterChunkMeters) {
            continue;
        }
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        if (auto iterator = staticEntries.find(key);
            iterator != staticEntries.end() &&
            heightfieldEdgeFlagsRequireClosureSkirtRebake(iterator->second, chunk, planetary)) {
            totalStaticEstimatedBytes -= std::min(totalStaticEstimatedBytes, iterator->second.estimatedBytes);
            activeTransitionKeys.erase(key);
            staticEntries.erase(iterator);
        }
    }
}

[[nodiscard]] inline bool synchronizeCachedHeightfieldHeaderEdgeFlags(CachedSurfaceChunkGeometry& entry,
                                                                      glm::vec4 chunk) noexcept {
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
        entry.geometryRevision = allocateNextSurfaceChunkGeometryRevision();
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
        entry.geometryRevision = allocateNextSurfaceChunkGeometryRevision();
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

template <typename BaseMap, typename GeometryMap>
inline void partitionDynamicChunkCandidates(
    std::span<const glm::vec4> dynamicCandidates, const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    std::uint64_t frameCounter, BaseMap& dynamicBases, GeometryMap& dynamicBakedEntries,
    std::vector<glm::vec4>& staticFallbackChunksOut, std::vector<SurfaceChunkCacheKey>& activeKeysOut,
    std::vector<glm::vec4>& activeChunksOut, std::vector<const typename BaseMap::mapped_type*>& activeBasesOut) {
    activeKeysOut.reserve(dynamicCandidates.size());
    activeChunksOut.reserve(dynamicCandidates.size());
    activeBasesOut.reserve(dynamicCandidates.size());
    for (const glm::vec4 chunk : dynamicCandidates) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        auto iterator = dynamicBases.find(key);
        if (iterator == dynamicBases.end()) {
            continue;
        }
        iterator->second.lastUsedFrame = frameCounter;
        iterator->second.chunk.w = chunk.w;
        if (!iterator->second.hasAnyBlendedCell) {
            staticFallbackChunksOut.push_back(chunk);
            continue;
        }
        if (auto bakedIterator = dynamicBakedEntries.find(key);
            bakedIterator != dynamicBakedEntries.end() &&
            heightfieldEdgeFlagsRequireClosureSkirtRebake(bakedIterator->second, chunk, planetary)) {
            dynamicBakedEntries.erase(bakedIterator);
        }
        activeKeysOut.push_back(key);
        activeChunksOut.push_back(chunk);
        activeBasesOut.push_back(&iterator->second);
    }
}

template <typename GeometryMap>
[[nodiscard]] inline bool resolveSynchronizedDynamicEntries(
    std::span<const SurfaceChunkCacheKey> activeKeys, std::span<const glm::vec4> activeChunks,
    GeometryMap& dynamicBakedEntries, std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut) {
    bool anyHeaderUpdated = false;
    resolvedEntriesOut.reserve(activeKeys.size());
    for (std::size_t activeIndex = 0U; activeIndex < activeKeys.size(); ++activeIndex) {
        auto& entry = dynamicBakedEntries.at(activeKeys[activeIndex]);
        anyHeaderUpdated =
            synchronizeCachedHeightfieldHeaderEdgeFlags(entry, activeChunks[activeIndex]) || anyHeaderUpdated;
        resolvedEntriesOut.push_back(&entry);
    }
    return anyHeaderUpdated;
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
