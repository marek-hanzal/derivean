#pragma once

#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/fn/BuildGlobeTileQuadtree.hpp"
#include "globe-tiles/fn/GlobeTileAtlasGpuResources.hpp"
#include "globe-tiles/schema/BakedGlobeTileData.hpp"
#include "globe-tiles/schema/GlobeTileKey.hpp"
#include "globe-tiles/schema/SelectedGlobeTile.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <deque>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::render::world {

struct ReplacedGlobeTileAtlasSlot {
    std::uint32_t sliceIndex = 0U;
    GlobeTileAtlasSliceSlot previousSlot{};
    GlobeTileKey insertedKey{};
};

struct GlobeTileAtlasPendingTransaction {
    std::vector<BakedGlobeTileData> uploadedTiles;
    std::vector<ReplacedGlobeTileAtlasSlot> replacedSlots;
    bool quadtreeUploadPending = false;
    bool quadtreeWasDirtyBeforeStage = false;

    void clear() noexcept {
        uploadedTiles.clear();
        replacedSlots.clear();
        quadtreeUploadPending = false;
        quadtreeWasDirtyBeforeStage = false;
    }

    [[nodiscard]] bool hasChanges() const noexcept {
        return !uploadedTiles.empty() || !replacedSlots.empty() || quadtreeUploadPending;
    }
};

[[nodiscard]] inline bool areAllRootGlobeTilesResident(
    const std::array<GlobeTileAtlasSliceSlot, globeTileAtlasSliceCapacity>& sliceSlots) noexcept {
    for (std::uint8_t cubeFaceIndex = 0U; cubeFaceIndex < globeTileCubeFaceCount; ++cubeFaceIndex) {
        if (!sliceSlots[cubeFaceIndex].occupied) {
            return false;
        }
    }
    return true;
}

inline void rollbackGlobeTileAtlasTransaction(
    GlobeTileAtlasPendingTransaction& transaction,
    std::array<GlobeTileAtlasSliceSlot, globeTileAtlasSliceCapacity>& sliceSlots,
    std::unordered_map<GlobeTileKey, std::uint32_t, GlobeTileKeyHash>& residentSliceByKey,
    std::deque<BakedGlobeTileData>& readyToUploadQueue, std::vector<StagedGlobeTileSliceUpload>& stagedTileUploads,
    std::uint32_t& pendingNodeUploadBytes, bool& quadtreeDirty, bool& allRootTilesResident) noexcept {
    if (transaction.hasChanges()) {
        for (auto iterator = transaction.replacedSlots.rbegin(); iterator != transaction.replacedSlots.rend();
             ++iterator) {
            residentSliceByKey.erase(iterator->insertedKey);
            sliceSlots[iterator->sliceIndex] = iterator->previousSlot;
            if (iterator->previousSlot.occupied) {
                residentSliceByKey[iterator->previousSlot.key] = iterator->sliceIndex;
            }
        }
        for (auto iterator = transaction.uploadedTiles.rbegin(); iterator != transaction.uploadedTiles.rend();
             ++iterator) {
            readyToUploadQueue.push_front(std::move(*iterator));
        }
        if (transaction.quadtreeUploadPending || transaction.quadtreeWasDirtyBeforeStage ||
            !transaction.replacedSlots.empty()) {
            quadtreeDirty = true;
        }
        transaction.clear();
    }
    stagedTileUploads.clear();
    pendingNodeUploadBytes = 0U;
    allRootTilesResident = areAllRootGlobeTilesResident(sliceSlots);
}

inline void commitGlobeTileAtlasTransaction(GlobeTileAtlasPendingTransaction& transaction,
                                            bool& hasValidQuadtreeOnGpu) noexcept {
    if (transaction.quadtreeUploadPending) {
        hasValidQuadtreeOnGpu = true;
    }
    transaction.clear();
}

inline void touchSelectedGlobeTileAncestors(
    std::span<const SelectedGlobeTile> selectedTiles,
    const std::unordered_map<GlobeTileKey, std::uint32_t, GlobeTileKeyHash>& residentSliceByKey,
    std::array<GlobeTileAtlasSliceSlot, globeTileAtlasSliceCapacity>& sliceSlots, std::uint64_t frameCounter) noexcept {
    for (const SelectedGlobeTile& selected : selectedTiles) {
        for (GlobeTileKey cursor = selected.key;;) {
            if (const auto found = residentSliceByKey.find(cursor); found != residentSliceByKey.end()) {
                sliceSlots[found->second].lastUsedFrame = frameCounter;
            }
            if (cursor.levelOfDetail == 0U) {
                break;
            }
            cursor = makeParentGlobeTileKey(cursor);
        }
    }
}

[[nodiscard]] inline bool isGlobeTileQueuedForUpload(const std::deque<BakedGlobeTileData>& readyToUploadQueue,
                                                     const GlobeTileKey& key) noexcept {
    return std::any_of(readyToUploadQueue.begin(), readyToUploadQueue.end(),
                       [&](const BakedGlobeTileData& queued) noexcept {
                           return queued.key == key;
                       });
}

inline void enqueueCompletedGlobeTiles(
    std::vector<BakedGlobeTileData> completedTiles,
    const std::unordered_map<GlobeTileKey, std::uint32_t, GlobeTileKeyHash>& residentSliceByKey,
    std::deque<BakedGlobeTileData>& readyToUploadQueue) {
    for (BakedGlobeTileData& tile : completedTiles) {
        if (!residentSliceByKey.contains(tile.key) && !isGlobeTileQueuedForUpload(readyToUploadQueue, tile.key)) {
            if (tile.key.levelOfDetail == 0U) {
                readyToUploadQueue.push_front(std::move(tile));
            } else {
                readyToUploadQueue.push_back(std::move(tile));
            }
        }
    }
}

} // namespace derivean::render::world
