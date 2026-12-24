#pragma once

#include "planet-surface/schema/SurfaceGeometryDrawCounts.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

[[nodiscard]] inline bool readCachedSurfaceEntryChunkHeader(const CachedSurfaceChunkGeometry& entry,
                                                            glm::vec4& chunkOut) noexcept {
    if (!entry.omitOpaqueRoofPass) {
        if (entry.roofKind == SurfaceChunkRoofKind::Heightfield && !entry.heightfieldRoofWords.empty()) {
            chunkOut = entry.heightfieldRoofWords[0U];
            return true;
        }
        if (entry.roofKind == SurfaceChunkRoofKind::Mixed && !entry.mixedRoofWords.empty()) {
            chunkOut = entry.mixedRoofWords[0U];
            return true;
        }
        if (entry.roofKind == SurfaceChunkRoofKind::Uniform || entry.roofKind == SurfaceChunkRoofKind::Transition) {
            chunkOut = entry.uniformRoofWords[0U];
            return true;
        }
    }
    if (!entry.waterSurfaceWords.empty()) {
        chunkOut = entry.waterSurfaceWords[0U];
        return true;
    }
    if (!entry.waterVoxelRoofWords.empty()) {
        chunkOut = entry.waterVoxelRoofWords[0U];
        return true;
    }
    if (entry.waterWallWords.size() >= waterWallDrawWords) {
        const glm::vec4& wallEndpoints = entry.waterWallWords[0U];
        const float spacingMeters = entry.waterWallWords[2U].y;
        if (spacingMeters > 0.0f) {
            const float chunkEdgeMeters =
                spacingMeters * static_cast<float>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
            const float midpointEastMeters = 0.5f * (wallEndpoints.x + wallEndpoints.z);
            const float midpointSouthMeters = 0.5f * (wallEndpoints.y + wallEndpoints.w);
            const bool verticalWall = std::abs(wallEndpoints.x - wallEndpoints.z) < 0.25f * spacingMeters;
            const float interiorEastMeters =
                verticalWall ? (midpointEastMeters - 0.5f * spacingMeters) : midpointEastMeters;
            const float interiorSouthMeters =
                verticalWall ? midpointSouthMeters : (midpointSouthMeters - 0.5f * spacingMeters);
            chunkOut =
                glm::vec4{std::floor(interiorEastMeters / chunkEdgeMeters) * chunkEdgeMeters,
                          std::floor(interiorSouthMeters / chunkEdgeMeters) * chunkEdgeMeters, chunkEdgeMeters, 0.0f};
            return true;
        }
    }
    return false;
}

inline void filterEntriesCoveredByStaticFallback(std::vector<const CachedSurfaceChunkGeometry*>& entriesInOut,
                                                 std::span<const SurfaceChunkCacheKey> fallbackAncestors) noexcept {
    if (fallbackAncestors.empty() || entriesInOut.empty()) {
        return;
    }
    std::erase_if(entriesInOut, [&](const CachedSurfaceChunkGeometry* entry) noexcept {
        glm::vec4 chunk{};
        return entry == nullptr || (readCachedSurfaceEntryChunkHeader(*entry, chunk) &&
                                    surfaceChunkCoveredByFallbackAncestors(chunk, fallbackAncestors));
    });
}

[[nodiscard]] inline bool cachedSurfaceEntryRevisionsMatch(std::span<const CachedSurfaceChunkGeometry* const> entries,
                                                           std::span<const std::uint64_t> previousRevisions) noexcept {
    if (entries.size() != previousRevisions.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < entries.size(); ++index) {
        if (entries[index]->geometryRevision != previousRevisions[index]) {
            return false;
        }
    }
    return true;
}

inline void captureCachedSurfaceEntryRevisions(std::span<const CachedSurfaceChunkGeometry* const> entries,
                                               std::vector<std::uint64_t>& revisionsOut) {
    revisionsOut.resize(entries.size());
    for (std::size_t index = 0U; index < entries.size(); ++index) {
        revisionsOut[index] = entries[index]->geometryRevision;
    }
}

inline void finalizePendingSurfaceUploadState(
    bool wasSubmitted, bool& hasPendingStaticUpload, bool& hasPendingDynamicUpload, bool& hasUploadedStaticBuffer,
    bool& hasUploadedDynamicBuffer, std::uint64_t& lastUploadedStaticEpoch, std::uint64_t& pendingUploadedStaticEpoch,
    std::vector<std::uint64_t>& lastUploadedStaticEntryRevisions,
    std::vector<std::uint64_t>& pendingUploadedStaticEntryRevisions,
    std::vector<std::uint64_t>& lastUploadedDynamicEntryRevisions,
    std::vector<std::uint64_t>& pendingUploadedDynamicEntryRevisions) noexcept {
    if (wasSubmitted) {
        if (hasPendingStaticUpload) {
            lastUploadedStaticEntryRevisions = std::move(pendingUploadedStaticEntryRevisions);
            lastUploadedStaticEpoch = pendingUploadedStaticEpoch;
            hasUploadedStaticBuffer = true;
        }
        if (hasPendingDynamicUpload) {
            lastUploadedDynamicEntryRevisions = std::move(pendingUploadedDynamicEntryRevisions);
            hasUploadedDynamicBuffer = true;
        }
    }
    pendingUploadedStaticEntryRevisions.clear();
    pendingUploadedDynamicEntryRevisions.clear();
    pendingUploadedStaticEpoch = 0U;
    hasPendingStaticUpload = hasPendingDynamicUpload = false;
}

inline void evaluateSurfaceGeometryUploadRequirements(
    std::span<const CachedSurfaceChunkGeometry* const> resolvedStaticEntries,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries, bool staticTransitionsUpdated,
    bool dynamicChanged, std::uint64_t currentStaticEpoch, std::uint64_t lastUploadedStaticEpoch,
    bool hasUploadedStaticBuffer, bool& hasUploadedDynamicBuffer, bool& hasPendingDynamicUpload,
    SurfaceGeometryDrawCounts& dynamicDrawCounts, std::span<const std::uint64_t> lastUploadedStaticEntryRevisions,
    std::vector<std::uint64_t>& lastUploadedDynamicEntryRevisions, bool& staticUploadRequiredOut,
    bool& dynamicUploadRequiredOut) noexcept {
    if (resolvedDynamicEntries.empty()) {
        dynamicDrawCounts = {};
        hasUploadedDynamicBuffer = false;
        hasPendingDynamicUpload = false;
        lastUploadedDynamicEntryRevisions.clear();
        dynamicUploadRequiredOut = false;
    } else {
        const bool dynamicUnchanged =
            hasUploadedDynamicBuffer && !dynamicChanged &&
            cachedSurfaceEntryRevisionsMatch(resolvedDynamicEntries, lastUploadedDynamicEntryRevisions);
        dynamicUploadRequiredOut = !dynamicUnchanged;
    }
    const bool staticUnchanged =
        hasUploadedStaticBuffer && !staticTransitionsUpdated && lastUploadedStaticEpoch == currentStaticEpoch &&
        cachedSurfaceEntryRevisionsMatch(resolvedStaticEntries, lastUploadedStaticEntryRevisions);
    staticUploadRequiredOut = !staticUnchanged;
}

} // namespace derivean::render::world
