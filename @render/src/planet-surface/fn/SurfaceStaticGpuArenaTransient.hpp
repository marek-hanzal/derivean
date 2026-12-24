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

[[nodiscard]] inline std::uint32_t indirectionTableWordCount(std::uint32_t instanceCount) noexcept {
    return (instanceCount + 3U) / 4U;
}

[[nodiscard]] inline SurfaceGeometryDrawCounts computeArenaDrawCounts(
    std::span<const CachedSurfaceChunkGeometry* const> chunks, std::uint32_t transientBaseWord,
    std::uint32_t& transientWordCountOut) noexcept {
    SurfaceGeometryDrawCounts counts{};
    const SurfaceGeometryWordTotals totals = tallySurfaceGeometryChunkRecords(chunks, counts);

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
    counts.waterVoxelRoofOffsetWords = surfaceArenaWaterIndirectionBit | cursor;
    cursor += indirectionTableWordCount(counts.waterVoxelRoofChunkCount);
    counts.waterWallOffsetWords = surfaceArenaWaterIndirectionBit | cursor;
    cursor += indirectionTableWordCount(counts.waterWallCount);
    counts.mixedRoofOffsetWords = cursor;
    cursor += indirectionTableWordCount(counts.mixedChunkCount);
    counts.regularHeightfieldOffsetWords = cursor;
    counts.heightfieldRoofOffsetWords = cursor;
    cursor += indirectionTableWordCount(counts.regularHeightfieldChunkCount);
    counts.transitionHeightfieldOffsetWords = cursor;
    cursor += indirectionTableWordCount(counts.transitionHeightfieldChunkCount);
    counts.wallOffsetWords = cursor;
    cursor += indirectionTableWordCount(counts.wallCount);
    transientWordCountOut = cursor - transientBaseWord;
    counts.totalWordCount = cursor;
    counts.usesArenaIndirection = true;
    return counts;
}

template <typename EmitWordOffsets>
inline void writePackedArenaIndirectionTable(glm::vec4*& writeCursor, std::uint32_t expectedCount,
                                             const EmitWordOffsets& emitWordOffsets) noexcept {
    if (expectedCount == 0U) {
        return;
    }
    glm::vec4 currentWord{0.0f};
    std::uint32_t lane = 0U;
    emitWordOffsets([&](std::uint32_t recordBaseWord) noexcept {
        currentWord[static_cast<glm::length_t>(lane)] = encodeSurfaceArenaWordOffset(recordBaseWord);
        ++lane;
        if (lane == 4U) {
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
                                       const SurfaceGeometryDrawCounts& counts) noexcept {
    copyTransientUniformAndGapRecords(writeCursor, chunks, counts);
    const auto findResidentSlot = [&](std::uint64_t geometryRevision) noexcept -> const SurfaceArenaChunkSlot* {
        const auto iterator = arenaState.residentSlots.find(geometryRevision);
        return iterator != arenaState.residentSlots.end() ? &iterator->second : nullptr;
    };
    writePackedArenaIndirectionTable(writeCursor, counts.interiorWaterSurfaceChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->waterSurfaceWords.empty() && !entry->waterSurfaceHasDryShorelineVertex) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->waterSurfaceBaseWord);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.shorelineWaterSurfaceChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->waterSurfaceWords.empty() && entry->waterSurfaceHasDryShorelineVertex) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->waterSurfaceBaseWord);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.waterVoxelRoofChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->waterVoxelRoofWords.empty()) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->waterVoxelRoofBaseWord);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.waterWallCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->waterWallWords.empty()) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    const std::uint32_t chunkWallCount =
                        static_cast<std::uint32_t>(entry->waterWallWords.size() / waterWallDrawWords);
                    for (std::uint32_t wallIndex = 0U; wallIndex < chunkWallCount; ++wallIndex) {
                        emit(slot->waterWallBaseWord + wallIndex * static_cast<std::uint32_t>(waterWallDrawWords));
                    }
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.mixedChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->omitOpaqueRoofPass && entry->roofKind == SurfaceChunkRoofKind::Mixed) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->roofBaseWord);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.regularHeightfieldChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (isRegularIndexedHeightfieldChunk(*entry)) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->roofBaseWord);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.transitionHeightfieldChunkCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->omitOpaqueRoofPass && entry->roofKind == SurfaceChunkRoofKind::Heightfield &&
                !isRegularIndexedHeightfieldChunk(*entry)) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    emit(slot->roofBaseWord);
                }
            }
        }
    });
    writePackedArenaIndirectionTable(writeCursor, counts.wallCount, [&](auto&& emit) noexcept {
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (!entry->wallWords.empty()) {
                if (const auto* slot = findResidentSlot(entry->geometryRevision); slot != nullptr) {
                    const std::uint32_t chunkWallCount =
                        static_cast<std::uint32_t>(entry->wallWords.size() / surfaceWallDrawWords);
                    for (std::uint32_t wallIndex = 0U; wallIndex < chunkWallCount; ++wallIndex) {
                        emit(slot->wallBaseWord + wallIndex * static_cast<std::uint32_t>(surfaceWallDrawWords));
                    }
                }
            }
        }
    });
}

} // namespace derivean::render::world::detail
