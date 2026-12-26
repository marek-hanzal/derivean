#pragma once

#include "planet-surface/fn/SurfaceGeometryStagingHelpers.hpp"
#include "planet-surface/schema/SurfaceGeometryDrawCounts.hpp"
#include "planet-surface/schema/SurfaceStaticGpuArena.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::world::detail {

// Packs 2 instance records per vec4: (.x = encoded arena word offset, .y = per-draw encodedEdgeFlags) for instance 2k,
// and (.z, .w) for instance 2k + 1. Decouples edge-flag flips from immutable GPU arena slots (zero slot churn).
[[nodiscard]] inline std::uint32_t indirectionTableWordCount(std::uint32_t instanceCount) noexcept {
    return (instanceCount + 1U) / 2U;
}

[[nodiscard]] inline SurfaceGeometryDrawCounts computeArenaDrawCounts(
    std::span<const CachedSurfaceChunkGeometry* const> chunks, std::uint32_t transientBaseWord,
    std::uint32_t& transientWordCountOut, std::span<const std::uint8_t> suppressOpaqueRoofMask = {}) noexcept {
    SurfaceGeometryDrawCounts counts{};
    const SurfaceGeometryWordTotals totals = tallySurfaceGeometryChunkRecords(chunks, counts, suppressOpaqueRoofMask);

    std::uint32_t cursor = transientBaseWord;
    counts.uniformRoofOffsetWords = cursor;
    cursor += counts.uniformChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.transitionRoofOffsetWords = cursor;
    cursor += counts.transitionChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.gapOffsetWords = cursor;
    cursor += totals.gapWordCount;
    counts.interiorWaterSurfaceOffsetWords = surfaceArenaWaterIndirectionBit | cursor;
    counts.waterSurfaceOffsetWords = counts.interiorWaterSurfaceOffsetWords;
    cursor += indirectionTableWordCount(counts.interiorWaterSurfaceChunkCount);
    counts.shorelineWaterSurfaceOffsetWords = surfaceArenaWaterIndirectionBit | cursor;
    cursor += indirectionTableWordCount(counts.shorelineWaterSurfaceChunkCount);
    counts.regularHeightfieldOffsetWords = cursor;
    counts.heightfieldRoofOffsetWords = cursor;
    cursor += indirectionTableWordCount(counts.regularHeightfieldChunkCount);
    counts.transitionHeightfieldOffsetWords = cursor;
    cursor += indirectionTableWordCount(counts.transitionHeightfieldChunkCount);
    transientWordCountOut = cursor - transientBaseWord;
    counts.totalWordCount = cursor;
    counts.usesArenaIndirection = true;
    return counts;
}

template <typename EmitInstanceRecord>
inline void writePackedArenaIndirectionTable(glm::vec4*& writeCursor, std::uint32_t expectedCount,
                                             const EmitInstanceRecord& emitInstanceRecord) noexcept {
    if (expectedCount == 0U) {
        return;
    }
    glm::vec4 currentWord{0.0f};
    std::uint32_t lane = 0U;
    emitInstanceRecord([&](std::uint32_t recordBaseWord, float encodedEdgeFlags) noexcept {
        const auto scalarOffset = static_cast<glm::length_t>(lane * 2U);
        currentWord[scalarOffset] = encodeSurfaceArenaWordOffset(recordBaseWord);
        currentWord[scalarOffset + 1] = encodedEdgeFlags;
        ++lane;
        if (lane == 2U) {
            *writeCursor++ = currentWord;
            currentWord = glm::vec4{0.0f};
            lane = 0U;
        }
    });
    if (lane != 0U) {
        *writeCursor++ = currentWord;
    }
}

inline void writeArenaTransientPayload(glm::vec4* writeCursor,
                                       std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                       const SurfaceStaticGpuArenaState& arenaState,
                                       const SurfaceGeometryDrawCounts& counts,
                                       std::span<const std::uint8_t> suppressOpaqueRoofMask = {}) noexcept {
    copyTransientUniformAndGapRecords(writeCursor, chunks, counts, suppressOpaqueRoofMask);
    const auto findResidentSlot = [&](std::uint64_t geometryRevision) noexcept -> const SurfaceArenaChunkSlot* {
        const auto iterator = arenaState.residentSlots.find(geometryRevision);
        return iterator != arenaState.residentSlots.end() ? &iterator->second : nullptr;
    };
    writePackedArenaIndirectionTable(writeCursor, counts.interiorWaterSurfaceChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->waterSurfaceWords.empty() && !entry->waterSurfaceHasDryShorelineVertex) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->waterSurfaceBaseWord, entry->waterSurfaceWords[0U].w);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.shorelineWaterSurfaceChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->waterSurfaceWords.empty() && entry->waterSurfaceHasDryShorelineVertex) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->waterSurfaceBaseWord, entry->waterSurfaceWords[0U].w);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.regularHeightfieldChunkCount, [&](auto&& emit) noexcept {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunks.size(); ++chunkIndex) {
            const CachedSurfaceChunkGeometry* entry = chunks[chunkIndex];
            if (isRegularIndexedHeightfieldChunk(*entry, chunkIndex, suppressOpaqueRoofMask)) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->roofBaseWord, entry->heightfieldRoofWords[0U].w);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.transitionHeightfieldChunkCount, [&](auto&& emit) noexcept {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunks.size(); ++chunkIndex) {
            const CachedSurfaceChunkGeometry* entry = chunks[chunkIndex];
            if (!isSurfaceChunkOpaqueRoofOmitted(*entry, chunkIndex, suppressOpaqueRoofMask) &&
                entry->roofKind == SurfaceChunkRoofKind::Heightfield &&
                !isRegularIndexedHeightfieldChunk(*entry, chunkIndex, suppressOpaqueRoofMask)) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->roofBaseWord, entry->heightfieldRoofWords[0U].w);
                }
            }
        }
    });
}

} // namespace derivean::render::world::detail
