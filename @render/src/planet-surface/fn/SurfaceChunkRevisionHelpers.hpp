#pragma once

#include "planet-surface/schema/SurfaceGeometryDrawCounts.hpp"
#include "planet-surface/schema/SurfaceUploadedChunkSignature.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

[[nodiscard]] inline bool readCachedSurfaceEntryChunkHeader(const CachedSurfaceChunkGeometry& entry,
                                                            glm::vec4& chunkOut) noexcept {
    if (!entry.omitOpaqueRoofPass) {
        if (entry.roofKind == SurfaceChunkRoofKind::Heightfield && !entry.heightfieldRoofWords.empty()) {
            chunkOut = entry.heightfieldRoofWords[0U];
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
    return false;
}

inline void collectActiveDynamicCutKeys(
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicStaticOpaqueEntries,
    std::vector<SurfaceChunkCacheKey>& activeKeysOut) {
    activeKeysOut.clear();
    const std::size_t maximumEntryCount = resolvedDynamicEntries.size() + resolvedDynamicStaticOpaqueEntries.size();
    activeKeysOut.reserve(maximumEntryCount);
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> seenKeys;
    seenKeys.reserve(maximumEntryCount);
    const auto appendEntryKeys = [&](std::span<const CachedSurfaceChunkGeometry* const> entries) {
        for (const CachedSurfaceChunkGeometry* entry : entries) {
            glm::vec4 chunk{};
            if (entry != nullptr && readCachedSurfaceEntryChunkHeader(*entry, chunk)) {
                const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
                if (seenKeys.insert(key).second) {
                    activeKeysOut.push_back(key);
                }
            }
        }
    };
    appendEntryKeys(resolvedDynamicEntries);
    appendEntryKeys(resolvedDynamicStaticOpaqueEntries);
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

[[nodiscard]] inline bool isStaticChunkOpaqueRoofSuppressed(
    std::size_t entryIndex, std::span<const std::uint8_t> suppressOpaqueRoofMask) noexcept {
    return entryIndex < suppressOpaqueRoofMask.size() && suppressOpaqueRoofMask[entryIndex] != 0U;
}

template <typename CoveredBoundsSet>
inline void buildStaticOpaqueRoofSuppressionMask(std::span<const CachedSurfaceChunkGeometry* const> entries,
                                                 const CoveredBoundsSet& coveredChunkBounds,
                                                 std::vector<std::uint8_t>& suppressionMaskOut) {
    suppressionMaskOut.assign(entries.size(), 0U);
    if (coveredChunkBounds.empty()) {
        return;
    }
    for (std::size_t entryIndex = 0U; entryIndex < entries.size(); ++entryIndex) {
        glm::vec4 chunkHeader{};
        if (entries[entryIndex] != nullptr && readCachedSurfaceEntryChunkHeader(*entries[entryIndex], chunkHeader)) {
            const SurfaceChunkBoundsKey boundsKey{
                .westMeters = static_cast<std::int32_t>(std::lround(chunkHeader.x)),
                .northMeters = static_cast<std::int32_t>(std::lround(chunkHeader.y)),
                .edgeMeters = static_cast<std::int32_t>(std::lround(chunkHeader.z)),
            };
            if (coveredChunkBounds.contains(boundsKey)) {
                suppressionMaskOut[entryIndex] = 1U;
            }
        }
    }
}

[[nodiscard]] inline bool cachedSurfaceEntrySignaturesMatch(
    std::span<const CachedSurfaceChunkGeometry* const> entries,
    std::span<const SurfaceUploadedChunkSignature> previousSignatures,
    std::span<const std::uint8_t> suppressOpaqueRoofMask = {}) noexcept {
    if (entries.size() != previousSignatures.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < entries.size(); ++index) {
        const SurfaceUploadedChunkSignature current{
            .geometryRevision = entries[index]->geometryRevision,
            .encodedEdgeFlags = readCachedSurfaceChunkEdgeFlags(*entries[index]),
            .opaqueRoofSuppressed = isStaticChunkOpaqueRoofSuppressed(index, suppressOpaqueRoofMask),
        };
        if (!(current == previousSignatures[index])) {
            return false;
        }
    }
    return true;
}

inline void captureCachedSurfaceEntrySignatures(std::span<const CachedSurfaceChunkGeometry* const> entries,
                                                std::vector<SurfaceUploadedChunkSignature>& signaturesOut,
                                                std::span<const std::uint8_t> suppressOpaqueRoofMask = {}) {
    signaturesOut.resize(entries.size());
    for (std::size_t index = 0U; index < entries.size(); ++index) {
        signaturesOut[index] = SurfaceUploadedChunkSignature{
            .geometryRevision = entries[index]->geometryRevision,
            .encodedEdgeFlags = readCachedSurfaceChunkEdgeFlags(*entries[index]),
            .opaqueRoofSuppressed = isStaticChunkOpaqueRoofSuppressed(index, suppressOpaqueRoofMask),
        };
    }
}

inline void finalizePendingSurfaceUploadState(
    bool wasSubmitted, bool& hasPendingStaticUpload, bool& hasPendingDynamicUpload, bool& hasUploadedStaticBuffer,
    bool& hasUploadedDynamicBuffer, std::uint64_t& lastUploadedStaticEpoch, std::uint64_t& pendingUploadedStaticEpoch,
    std::vector<SurfaceUploadedChunkSignature>& lastUploadedStaticEntrySignatures,
    std::vector<SurfaceUploadedChunkSignature>& pendingUploadedStaticEntrySignatures,
    std::vector<SurfaceUploadedChunkSignature>& lastUploadedDynamicEntrySignatures,
    std::vector<SurfaceUploadedChunkSignature>& pendingUploadedDynamicEntrySignatures) noexcept {
    if (wasSubmitted) {
        if (hasPendingStaticUpload) {
            lastUploadedStaticEntrySignatures = std::move(pendingUploadedStaticEntrySignatures);
            lastUploadedStaticEpoch = pendingUploadedStaticEpoch;
            hasUploadedStaticBuffer = true;
        }
        if (hasPendingDynamicUpload) {
            lastUploadedDynamicEntrySignatures = std::move(pendingUploadedDynamicEntrySignatures);
            hasUploadedDynamicBuffer = true;
        }
    }
    pendingUploadedStaticEntrySignatures.clear();
    pendingUploadedDynamicEntrySignatures.clear();
    pendingUploadedStaticEpoch = 0U;
    hasPendingStaticUpload = hasPendingDynamicUpload = false;
}

inline void evaluateSurfaceGeometryUploadRequirements(
    std::span<const CachedSurfaceChunkGeometry* const> resolvedStaticEntries,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries, bool staticTransitionsUpdated,
    bool dynamicChanged, std::uint64_t currentStaticEpoch, std::uint64_t lastUploadedStaticEpoch,
    bool hasUploadedStaticBuffer, bool& hasUploadedDynamicBuffer, bool& hasPendingDynamicUpload,
    SurfaceGeometryDrawCounts& dynamicDrawCounts,
    std::span<const SurfaceUploadedChunkSignature> lastUploadedStaticEntrySignatures,
    std::vector<SurfaceUploadedChunkSignature>& lastUploadedDynamicEntrySignatures, bool& staticUploadRequiredOut,
    bool& dynamicUploadRequiredOut, std::span<const std::uint8_t> staticOpaqueRoofSuppressionMask = {},
    std::span<const std::uint8_t> dynamicOpaqueRoofSuppressionMask = {}) noexcept {
    if (resolvedDynamicEntries.empty()) {
        dynamicDrawCounts = {};
        hasUploadedDynamicBuffer = false;
        hasPendingDynamicUpload = false;
        lastUploadedDynamicEntrySignatures.clear();
        dynamicUploadRequiredOut = false;
    } else {
        const bool dynamicUnchanged =
            hasUploadedDynamicBuffer && !dynamicChanged &&
            cachedSurfaceEntrySignaturesMatch(resolvedDynamicEntries, lastUploadedDynamicEntrySignatures,
                                              dynamicOpaqueRoofSuppressionMask);
        dynamicUploadRequiredOut = !dynamicUnchanged;
    }
    const bool staticUnchanged =
        hasUploadedStaticBuffer && !staticTransitionsUpdated && lastUploadedStaticEpoch == currentStaticEpoch &&
        cachedSurfaceEntrySignaturesMatch(resolvedStaticEntries, lastUploadedStaticEntrySignatures,
                                          staticOpaqueRoofSuppressionMask);
    staticUploadRequiredOut = !staticUnchanged;
}

} // namespace derivean::render::world
