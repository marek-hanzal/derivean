#pragma once

#include "planet-surface/schema/SurfaceStaticGpuArena.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::render::world::detail {

inline constexpr std::uint64_t arenaSlotReclamationGraceUploads = 120U;
inline constexpr std::uint64_t emergencyArenaSlotReclamationGraceUploads = 3U;

[[nodiscard]] inline bool computeArenaWallBucket(std::uint32_t wallWordCount, std::uint32_t& bucketIndexOut,
                                                 std::uint32_t& bucketCapacityWordsOut) noexcept {
    if (wallWordCount == 0U) {
        bucketIndexOut = 0U;
        bucketCapacityWordsOut = 0U;
        return true;
    }
    const std::uint32_t roundedWords = std::bit_ceil(std::max<std::uint32_t>(wallWordCount, 4U));
    const std::uint32_t bucketIndex = static_cast<std::uint32_t>(std::countr_zero(roundedWords)) - 2U;
    if (bucketIndex >= surfaceArenaWallBucketCount) {
        return false;
    }
    bucketIndexOut = bucketIndex;
    bucketCapacityWordsOut = roundedWords;
    return true;
}

[[nodiscard]] inline std::uint32_t chunkArenaRoofWordCount(const CachedSurfaceChunkGeometry& entry) noexcept {
    if (entry.roofKind == SurfaceChunkRoofKind::Heightfield) {
        return static_cast<std::uint32_t>(entry.heightfieldRoofWords.size());
    }
    if (entry.roofKind == SurfaceChunkRoofKind::Mixed) {
        return static_cast<std::uint32_t>(entry.mixedRoofWords.size());
    }
    return 0U;
}

[[nodiscard]] inline std::uint32_t chunkArenaPersistentWordCount(const CachedSurfaceChunkGeometry& entry) noexcept {
    return chunkArenaRoofWordCount(entry) + static_cast<std::uint32_t>(entry.wallWords.size()) +
           static_cast<std::uint32_t>(entry.waterSurfaceWords.size()) +
           static_cast<std::uint32_t>(entry.waterVoxelRoofWords.size()) +
           static_cast<std::uint32_t>(entry.waterWallWords.size());
}

[[nodiscard]] inline bool chunkUsesPersistentArenaSlot(const CachedSurfaceChunkGeometry& entry) noexcept {
    return chunkArenaPersistentWordCount(entry) != 0U;
}

inline void resetSurfaceStaticArenaState(SurfaceStaticGpuArenaState& arenaState) noexcept {
    arenaState.residentSlots.clear();
    arenaState.freeHeightfieldSlotWords.clear();
    arenaState.freeMixedSlotWords.clear();
    arenaState.freeWaterSurfaceSlotWords.clear();
    arenaState.freeWaterVoxelRoofSlotWords.clear();
    for (auto& freeBucket : arenaState.freeWallBlockSlotWords) {
        freeBucket.clear();
    }
    arenaState.arenaHighWaterWords = 0U;
}

[[nodiscard]] inline bool reclaimStaleArenaSlots(SurfaceStaticGpuArenaState& arenaState, std::uint64_t currentSequence,
                                                 std::uint64_t graceUploads = arenaSlotReclamationGraceUploads) {
    bool reclaimedAny = false;
    for (auto iterator = arenaState.residentSlots.begin(); iterator != arenaState.residentSlots.end();) {
        const SurfaceArenaChunkSlot& slot = iterator->second;
        if (currentSequence >= slot.lastUsedUploadSequence + graceUploads) {
            if (slot.roofWordCount == static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords)) {
                arenaState.freeHeightfieldSlotWords.push_back(slot.roofBaseWord);
            } else if (slot.roofWordCount == static_cast<std::uint32_t>(mixedSurfaceChunkDrawWords)) {
                arenaState.freeMixedSlotWords.push_back(slot.roofBaseWord);
            }
            if (slot.wallWordCount != 0U && slot.wallBucketIndex < surfaceArenaWallBucketCount) {
                arenaState.freeWallBlockSlotWords[slot.wallBucketIndex].push_back(slot.wallBaseWord);
            }
            if (slot.waterSurfaceWordCount == static_cast<std::uint32_t>(waterSurfaceChunkDrawWords)) {
                arenaState.freeWaterSurfaceSlotWords.push_back(slot.waterSurfaceBaseWord);
            }
            if (slot.waterVoxelRoofWordCount == static_cast<std::uint32_t>(waterVoxelRoofChunkDrawWords)) {
                arenaState.freeWaterVoxelRoofSlotWords.push_back(slot.waterVoxelRoofBaseWord);
            }
            if (slot.waterWallWordCount != 0U && slot.waterWallBucketIndex < surfaceArenaWallBucketCount) {
                arenaState.freeWallBlockSlotWords[slot.waterWallBucketIndex].push_back(slot.waterWallBaseWord);
            }
            iterator = arenaState.residentSlots.erase(iterator);
            reclaimedAny = true;
        } else {
            ++iterator;
        }
    }
    return reclaimedAny;
}

[[nodiscard]] inline std::uint32_t allocateFixedSizeArenaSlot(std::vector<std::uint32_t>& freeSlotWords,
                                                              std::uint32_t& arenaHighWaterWords,
                                                              std::uint32_t wordCount) noexcept {
    if (!freeSlotWords.empty()) {
        const std::uint32_t baseWord = freeSlotWords.back();
        freeSlotWords.pop_back();
        return baseWord;
    }
    const std::uint32_t baseWord = arenaHighWaterWords;
    arenaHighWaterWords += wordCount;
    return baseWord;
}

inline void allocateBucketedWallArenaSlot(SurfaceStaticGpuArenaState& arenaState, std::uint32_t wallWordCount,
                                          std::uint32_t& baseWordOut, std::uint32_t& wordCountOut,
                                          std::uint32_t& bucketIndexOut) noexcept {
    if (wallWordCount == 0U) {
        return;
    }
    std::uint32_t bucketIndex = 0U;
    std::uint32_t bucketCapacityWords = 0U;
    static_cast<void>(computeArenaWallBucket(wallWordCount, bucketIndex, bucketCapacityWords));
    wordCountOut = wallWordCount;
    bucketIndexOut = bucketIndex;
    baseWordOut = allocateFixedSizeArenaSlot(arenaState.freeWallBlockSlotWords[bucketIndex],
                                             arenaState.arenaHighWaterWords, bucketCapacityWords);
}

[[nodiscard]] inline SurfaceArenaChunkSlot allocateArenaSlotForChunk(SurfaceStaticGpuArenaState& arenaState,
                                                                     const CachedSurfaceChunkGeometry& entry,
                                                                     std::uint64_t uploadSequence) {
    SurfaceArenaChunkSlot slot{};
    slot.lastUsedUploadSequence = uploadSequence;
    const std::uint32_t roofWords = chunkArenaRoofWordCount(entry);
    if (roofWords != 0U) {
        slot.roofWordCount = roofWords;
        if (roofWords == static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords)) {
            slot.roofBaseWord = allocateFixedSizeArenaSlot(arenaState.freeHeightfieldSlotWords,
                                                           arenaState.arenaHighWaterWords, roofWords);
        } else if (roofWords == static_cast<std::uint32_t>(mixedSurfaceChunkDrawWords)) {
            slot.roofBaseWord =
                allocateFixedSizeArenaSlot(arenaState.freeMixedSlotWords, arenaState.arenaHighWaterWords, roofWords);
        } else {
            slot.roofBaseWord = arenaState.arenaHighWaterWords;
            arenaState.arenaHighWaterWords += roofWords;
        }
    }
    allocateBucketedWallArenaSlot(arenaState, static_cast<std::uint32_t>(entry.wallWords.size()), slot.wallBaseWord,
                                  slot.wallWordCount, slot.wallBucketIndex);
    const std::uint32_t waterSurfaceWords = static_cast<std::uint32_t>(entry.waterSurfaceWords.size());
    if (waterSurfaceWords != 0U) {
        slot.waterSurfaceWordCount = waterSurfaceWords;
        slot.waterSurfaceBaseWord = allocateFixedSizeArenaSlot(arenaState.freeWaterSurfaceSlotWords,
                                                               arenaState.arenaHighWaterWords, waterSurfaceWords);
    }
    const std::uint32_t waterVoxelRoofWords = static_cast<std::uint32_t>(entry.waterVoxelRoofWords.size());
    if (waterVoxelRoofWords != 0U) {
        slot.waterVoxelRoofWordCount = waterVoxelRoofWords;
        slot.waterVoxelRoofBaseWord = allocateFixedSizeArenaSlot(arenaState.freeWaterVoxelRoofSlotWords,
                                                                 arenaState.arenaHighWaterWords, waterVoxelRoofWords);
    }
    allocateBucketedWallArenaSlot(arenaState, static_cast<std::uint32_t>(entry.waterWallWords.size()),
                                  slot.waterWallBaseWord, slot.waterWallWordCount, slot.waterWallBucketIndex);
    return slot;
}

[[nodiscard]] inline std::uint32_t computeFixedPoolOverflowWords(std::uint32_t missingCount, std::size_t freeSlotCount,
                                                                 std::size_t slotWordCount) noexcept {
    const auto freeCount = static_cast<std::uint32_t>(freeSlotCount);
    return missingCount > freeCount ? (missingCount - freeCount) * static_cast<std::uint32_t>(slotWordCount) : 0U;
}

[[nodiscard]] inline std::uint32_t estimateExtraBumpWordsForMissingChunks(
    const SurfaceStaticGpuArenaState& arenaState, std::span<const CachedSurfaceChunkGeometry* const> chunks,
    std::span<const std::size_t> missingChunkIndices) noexcept {
    std::uint32_t missingHeightfields = 0U;
    std::uint32_t missingMixed = 0U;
    std::uint32_t missingWaterSurfaces = 0U;
    std::uint32_t missingWaterVoxelRoofs = 0U;
    std::array<std::uint32_t, surfaceArenaWallBucketCount> missingWallBuckets{};
    const auto recordWallBucket = [&](std::size_t wordCount) noexcept {
        if (wordCount == 0U) {
            return;
        }
        std::uint32_t bucketIndex = 0U;
        std::uint32_t bucketCapacityWords = 0U;
        static_cast<void>(
            computeArenaWallBucket(static_cast<std::uint32_t>(wordCount), bucketIndex, bucketCapacityWords));
        ++missingWallBuckets[bucketIndex];
    };
    for (const std::size_t chunkIndex : missingChunkIndices) {
        const CachedSurfaceChunkGeometry& entry = *chunks[chunkIndex];
        const std::uint32_t roofWords = chunkArenaRoofWordCount(entry);
        if (roofWords == static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords)) {
            ++missingHeightfields;
        } else if (roofWords == static_cast<std::uint32_t>(mixedSurfaceChunkDrawWords)) {
            ++missingMixed;
        }
        if (!entry.waterSurfaceWords.empty()) {
            ++missingWaterSurfaces;
        }
        if (!entry.waterVoxelRoofWords.empty()) {
            ++missingWaterVoxelRoofs;
        }
        recordWallBucket(entry.wallWords.size());
        recordWallBucket(entry.waterWallWords.size());
    }
    std::uint32_t extraBumpWords =
        computeFixedPoolOverflowWords(missingHeightfields, arenaState.freeHeightfieldSlotWords.size(),
                                      heightfieldSurfaceChunkDrawWords) +
        computeFixedPoolOverflowWords(missingMixed, arenaState.freeMixedSlotWords.size(), mixedSurfaceChunkDrawWords) +
        computeFixedPoolOverflowWords(missingWaterSurfaces, arenaState.freeWaterSurfaceSlotWords.size(),
                                      waterSurfaceChunkDrawWords) +
        computeFixedPoolOverflowWords(missingWaterVoxelRoofs, arenaState.freeWaterVoxelRoofSlotWords.size(),
                                      waterVoxelRoofChunkDrawWords);
    for (std::size_t bucketIndex = 0U; bucketIndex < surfaceArenaWallBucketCount; ++bucketIndex) {
        const auto freeWalls = static_cast<std::uint32_t>(arenaState.freeWallBlockSlotWords[bucketIndex].size());
        if (missingWallBuckets[bucketIndex] > freeWalls) {
            extraBumpWords += (missingWallBuckets[bucketIndex] - freeWalls) * (4U << bucketIndex);
        }
    }
    return extraBumpWords;
}

} // namespace derivean::render::world::detail
