#pragma once

#include "planet-surface/schema/SurfaceStaticGpuArena.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::world::detail {

inline constexpr std::uint64_t arenaSlotReclamationGraceUploads = 120U;
inline constexpr std::uint64_t emergencyArenaSlotReclamationGraceUploads = 3U;

[[nodiscard]] inline std::uint32_t chunkArenaRoofWordCount(const CachedSurfaceChunkGeometry& entry) noexcept {
    if (!entry.omitOpaqueRoofPass && entry.roofKind == SurfaceChunkRoofKind::Heightfield) {
        return static_cast<std::uint32_t>(entry.heightfieldRoofWords.size());
    }
    return 0U;
}

[[nodiscard]] inline std::uint32_t chunkArenaPersistentWordCount(const CachedSurfaceChunkGeometry& entry) noexcept {
    return chunkArenaRoofWordCount(entry) + static_cast<std::uint32_t>(entry.waterSurfaceWords.size());
}

[[nodiscard]] inline bool chunkUsesPersistentArenaSlot(const CachedSurfaceChunkGeometry& entry) noexcept {
    return chunkArenaPersistentWordCount(entry) != 0U;
}

inline void resetSurfaceStaticArenaState(SurfaceStaticGpuArenaState& arenaState) noexcept {
    arenaState.residentSlots.clear();
    arenaState.freeHeightfieldSlotWords.clear();
    arenaState.freeWaterSurfaceSlotWords.clear();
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
            }
            if (slot.waterSurfaceWordCount == static_cast<std::uint32_t>(waterSurfaceChunkDrawWords)) {
                arenaState.freeWaterSurfaceSlotWords.push_back(slot.waterSurfaceBaseWord);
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

[[nodiscard]] inline SurfaceArenaChunkSlot allocateArenaSlotForChunk(SurfaceStaticGpuArenaState& arenaState,
                                                                     const CachedSurfaceChunkGeometry& entry,
                                                                     std::uint64_t uploadSequence) {
    SurfaceArenaChunkSlot slot{};
    slot.lastUsedUploadSequence = uploadSequence;
    const std::uint32_t roofWords = chunkArenaRoofWordCount(entry);
    if (roofWords != 0U) {
        slot.roofWordCount = roofWords;
        slot.roofBaseWord =
            allocateFixedSizeArenaSlot(arenaState.freeHeightfieldSlotWords, arenaState.arenaHighWaterWords, roofWords);
    }
    const std::uint32_t waterSurfaceWords = static_cast<std::uint32_t>(entry.waterSurfaceWords.size());
    if (waterSurfaceWords != 0U) {
        slot.waterSurfaceWordCount = waterSurfaceWords;
        slot.waterSurfaceBaseWord = allocateFixedSizeArenaSlot(arenaState.freeWaterSurfaceSlotWords,
                                                               arenaState.arenaHighWaterWords, waterSurfaceWords);
    }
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
    std::uint32_t missingWaterSurfaces = 0U;
    for (const std::size_t chunkIndex : missingChunkIndices) {
        const CachedSurfaceChunkGeometry& entry = *chunks[chunkIndex];
        if (chunkArenaRoofWordCount(entry) == static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords)) {
            ++missingHeightfields;
        }
        if (!entry.waterSurfaceWords.empty()) {
            ++missingWaterSurfaces;
        }
    }
    return computeFixedPoolOverflowWords(missingHeightfields, arenaState.freeHeightfieldSlotWords.size(),
                                         heightfieldSurfaceChunkDrawWords) +
           computeFixedPoolOverflowWords(missingWaterSurfaces, arenaState.freeWaterSurfaceSlotWords.size(),
                                         waterSurfaceChunkDrawWords);
}

} // namespace derivean::render::world::detail
