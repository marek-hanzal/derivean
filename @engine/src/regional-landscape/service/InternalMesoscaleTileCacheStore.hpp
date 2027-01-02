// Cohesive single-flight generational LRU tile cache store (294 lines): coordinates shared-lock batch reads, pinned
// slow-path tile solves, epoch-filtered LRU eviction, and active-tile statistics for one TileData tier.
#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/schema/CacheLineAlignedSlot.hpp"
#include "concurrency/service/CacheLineStripedCounter.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalTileBlendSet.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"
#include "regional-landscape/service/InternalSingleFlightTileStoreHelpers.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotMap.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <shared_mutex>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

// Thread-safe single-flight LRU tile store backed by contiguous generational SlotMaps instead of std::list +
// std::shared_ptr control blocks: steady-state multi-threaded batch sampling runs under one shared_lock with zero
// atomic refcount traffic, zero heap node allocations, and pin-safe eviction immune to dangling pointers.
template <typename TileData> class SingleFlightLruTileStore {
  public:
    SingleFlightLruTileStore(std::size_t maximumActiveTiles, TileData uniformZeroPrototype)
        : maximumActiveTiles_(std::max<std::size_t>(maximumActiveTiles, 1U)),
          uniformZeroTile_(std::move(uniformZeroPrototype)) {
        activeTiles_.reserve(maximumActiveTiles_);
        activeHandleByKey_.reserve(maximumActiveTiles_);
        slotTouchEpochs_.reserve(maximumActiveTiles_);
    }

    template <typename SolveCallable, typename CombineCallable>
    [[nodiscard]] auto sampleBatch(const RegionalTileBlendSet& blendSet, SolveCallable&& solveTile,
                                   CombineCallable&& combineTiles) const {
        std::array<const TileData*, maximumRegionalBlendTiles> tilePointers{};
        {
            std::shared_lock<std::shared_mutex> sharedLock(cacheMutex_);
            if (tryResolveBatchFastPathLocked(blendSet, tilePointers)) {
                fastPathCacheHits_.increment(blendSet.count);
                return combineTiles(tilePointers);
            }
        }

        // Slow path: acquire or solve missing tiles outside cacheMutex_ while pinning resolved generational handles.
        struct PinnedBatchGuard {
            const SingleFlightLruTileStore* store = nullptr;
            std::array<ActiveTileHandle, maximumRegionalBlendTiles> pinnedHandles{};
            std::uint32_t pinnedCount = 0U;

            ~PinnedBatchGuard() {
                if (store != nullptr && pinnedCount > 0U) {
                    store->unpinBatchHandles(std::span<const ActiveTileHandle>(pinnedHandles.data(), pinnedCount));
                }
            }
        };

        PinnedBatchGuard pinnedBatch{.store = this};
        std::array<ActiveTileHandle, maximumRegionalBlendTiles> resolvedHandles{};
        for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
            const ActiveTileHandle acquiredHandle =
                acquirePinnedTileHandle(blendSet.entries[entryIndex].tileKey, solveTile);
            resolvedHandles[entryIndex] = acquiredHandle;
            if (acquiredHandle.isValid()) {
                pinnedBatch.pinnedHandles[pinnedBatch.pinnedCount++] = acquiredHandle;
            }
        }

        // sharedLock destroys strictly before pinnedBatch, so unpinBatchHandles safely acquires unique_lock on exit.
        std::shared_lock<std::shared_mutex> sharedLock(cacheMutex_);
        for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
            const ActiveTileHandle handle = resolvedHandles[entryIndex];
            const ActiveTileEntry* entry = handle.isValid() ? activeTiles_.find(handle) : nullptr;
            tilePointers[entryIndex] = entry != nullptr ? &entry->tileData : &uniformZeroTile_;
        }
        return combineTiles(tilePointers);
    }

    [[nodiscard]] RegionalLandscapeCacheStatistics statistics() const noexcept {
        std::shared_lock<std::shared_mutex> sharedLock(cacheMutex_);
        RegionalLandscapeCacheStatistics snapshot = statistics_;
        snapshot.cacheHits += fastPathCacheHits_.loadSum();
        return snapshot;
    }

  private:
    struct ActiveTileTag {};

    using ActiveTileHandle = slotMap::SlotHandle<ActiveTileTag>;
    using InFlightRegistry = SingleFlightSolveRegistry<ActiveTileHandle>;

    struct ActiveTileEntry {
        RegionalLandscapeTileKey tileKey{};
        TileData tileData{};
        std::uint32_t activePinCount = 0U;
    };

    void touchSlotEpochRelaxed(std::uint32_t slotIndex, std::uint64_t currentEpoch) const noexcept {
        std::atomic_ref<std::uint64_t> epochReference(slotTouchEpochs_[slotIndex].value);
        if (epochReference.load(std::memory_order_relaxed) != currentEpoch) {
            epochReference.store(currentEpoch, std::memory_order_relaxed);
        }
    }

    [[nodiscard]] bool tryResolveBatchFastPathLocked(
        const RegionalTileBlendSet& blendSet,
        std::array<const TileData*, maximumRegionalBlendTiles>& tilePointersOut) const noexcept {
        const std::uint64_t currentEpoch = accessEpoch_.load(std::memory_order_relaxed);
        for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
            const RegionalLandscapeTileKey& tileKey = blendSet.entries[entryIndex].tileKey;
            if (const auto activeIterator = activeHandleByKey_.find(tileKey);
                activeIterator != activeHandleByKey_.end()) {
                const ActiveTileEntry* entry = activeTiles_.find(activeIterator->second);
                if (entry == nullptr) {
                    return false;
                }
                touchSlotEpochRelaxed(activeIterator->second.slotIndex, currentEpoch);
                tilePointersOut[entryIndex] = &entry->tileData;
                continue;
            }
            if (uniformZeroKeys_.contains(tileKey)) {
                tilePointersOut[entryIndex] = &uniformZeroTile_;
                continue;
            }
            return false;
        }
        return true;
    }

    void evictUnpinnedActiveTilesLocked() const noexcept {
        while (activeTiles_.size() > maximumActiveTiles_) {
            ActiveTileHandle victimHandle{};
            std::uint64_t oldestTouchEpoch = std::numeric_limits<std::uint64_t>::max();
            activeTiles_.forEachFromLeastRecentlyUsed(
                [&](ActiveTileHandle candidateHandle, const ActiveTileEntry& candidateEntry) noexcept {
                    if (candidateEntry.activePinCount > 0U) {
                        return;
                    }
                    const std::uint64_t candidateEpoch =
                        std::atomic_ref<std::uint64_t>(slotTouchEpochs_[candidateHandle.slotIndex].value)
                            .load(std::memory_order_relaxed);
                    if (!victimHandle.isValid() || candidateEpoch < oldestTouchEpoch) {
                        victimHandle = candidateHandle;
                        oldestTouchEpoch = candidateEpoch;
                    }
                });
            if (!victimHandle.isValid()) {
                break;
            }
            if (const ActiveTileEntry* victimEntry = activeTiles_.find(victimHandle); victimEntry != nullptr) {
                activeHandleByKey_.erase(victimEntry->tileKey);
            }
            static_cast<void>(activeTiles_.erase(victimHandle));
        }
        statistics_.residentActiveTileCount = activeTiles_.size();
    }

    void unpinBatchHandles(std::span<const ActiveTileHandle> handles) const noexcept {
        std::unique_lock<std::shared_mutex> uniqueLock(cacheMutex_);
        for (const ActiveTileHandle handle : handles) {
            if (ActiveTileEntry* entry = activeTiles_.find(handle); entry != nullptr && entry->activePinCount > 0U) {
                --entry->activePinCount;
            }
        }
        if (activeTiles_.size() > maximumActiveTiles_) {
            evictUnpinnedActiveTilesLocked();
        }
    }

    [[nodiscard]] ActiveTileHandle publishSolvedActiveTileLocked(const RegionalLandscapeTileKey& tileKey,
                                                                 TileData&& solvedTile, double solveMilliseconds,
                                                                 std::uint32_t totalPinReferences) const {
        const std::uint64_t nextEpoch = accessEpoch_.fetch_add(1U, std::memory_order_relaxed) + 1U;
        ActiveTileHandle publishedHandle{};
        if (const auto existing = activeHandleByKey_.find(tileKey); existing != activeHandleByKey_.end()) {
            publishedHandle = existing->second;
            if (ActiveTileEntry* existingEntry = activeTiles_.find(publishedHandle); existingEntry != nullptr) {
                existingEntry->tileData = std::move(solvedTile);
                existingEntry->activePinCount += totalPinReferences;
                static_cast<void>(activeTiles_.touchMostRecentlyUsed(publishedHandle));
                touchSlotEpochRelaxed(publishedHandle.slotIndex, nextEpoch);
            }
        } else {
            publishedHandle = activeTiles_.emplaceMostRecentlyUsed(ActiveTileEntry{
                .tileKey = tileKey,
                .tileData = std::move(solvedTile),
                .activePinCount = totalPinReferences,
            });
            try {
                if (slotTouchEpochs_.size() < activeTiles_.slotCount()) {
                    slotTouchEpochs_.resize(activeTiles_.slotCount(),
                                            concurrency::CacheLineAlignedSlot<std::uint64_t>{});
                }
                touchSlotEpochRelaxed(publishedHandle.slotIndex, nextEpoch);
                activeHandleByKey_.emplace(tileKey, publishedHandle);
            } catch (...) {
                static_cast<void>(activeTiles_.erase(publishedHandle));
                throw;
            }
        }
        ++statistics_.activeTilesSolved;
        statistics_.lastActiveTileSolveMilliseconds = solveMilliseconds;
        evictUnpinnedActiveTilesLocked();
        return publishedHandle;
    }

    template <typename SolveCallable>
    [[nodiscard]] ActiveTileHandle acquirePinnedTileHandle(const RegionalLandscapeTileKey& tileKey,
                                                           SolveCallable&& solveTile) const {
        typename InFlightRegistry::InFlightHandle ownedInFlightHandle{};
        {
            std::unique_lock<std::shared_mutex> uniqueLock(cacheMutex_);
            if (const auto activeIterator = activeHandleByKey_.find(tileKey);
                activeIterator != activeHandleByKey_.end()) {
                const ActiveTileHandle handle = activeIterator->second;
                if (ActiveTileEntry* entry = activeTiles_.find(handle); entry != nullptr) {
                    static_cast<void>(activeTiles_.touchMostRecentlyUsed(handle));
                    touchSlotEpochRelaxed(handle.slotIndex, accessEpoch_.load(std::memory_order_relaxed));
                    ++entry->activePinCount;
                    ++statistics_.cacheHits;
                    return handle;
                }
            }
            if (uniformZeroKeys_.touchIfPresent(tileKey)) {
                ++statistics_.cacheHits;
                return ActiveTileHandle{};
            }
            if (const auto waitedHandle = inFlightRegistry_.findInFlight(tileKey); waitedHandle.isValid()) {
                ++statistics_.cacheMisses;
                return inFlightRegistry_.waitForCompletion(uniqueLock, waitedHandle);
            }
            ++statistics_.cacheMisses;
            ownedInFlightHandle = inFlightRegistry_.beginSolve(tileKey);
        }

        // Solve tile strictly outside cacheMutex_ so concurrent workers scale linearly without lock contention.
        TileData solvedTile{};
        double solveMilliseconds = 0.0;
        try {
            const auto solveStart = std::chrono::steady_clock::now();
            solvedTile = solveTile(tileKey);
            const auto solveEnd = std::chrono::steady_clock::now();
            solveMilliseconds = std::chrono::duration<double, std::milli>(solveEnd - solveStart).count();
        } catch (...) {
            std::unique_lock<std::shared_mutex> uniqueLock(cacheMutex_);
            inFlightRegistry_.completeSolve(tileKey, ownedInFlightHandle, ActiveTileHandle{}, std::current_exception());
            throw;
        }

        std::unique_lock<std::shared_mutex> uniqueLock(cacheMutex_);
        const std::uint32_t totalPinReferences = 1U + inFlightRegistry_.waiterCount(ownedInFlightHandle);
        ActiveTileHandle publishedHandle{};
        try {
            if (!solvedTile.uniformZero) {
                publishedHandle = publishSolvedActiveTileLocked(tileKey, std::move(solvedTile), solveMilliseconds,
                                                                totalPinReferences);
            } else {
                ++statistics_.uniformZeroTilesSolved;
                uniformZeroKeys_.insertOrTouch(tileKey);
            }
        } catch (...) {
            inFlightRegistry_.completeSolve(tileKey, ownedInFlightHandle, ActiveTileHandle{}, std::current_exception());
            throw;
        }
        inFlightRegistry_.completeSolve(tileKey, ownedInFlightHandle, publishedHandle, nullptr);
        return publishedHandle;
    }

    std::size_t maximumActiveTiles_ = 1U;
    TileData uniformZeroTile_{};
    alignas(concurrency::cacheLineAlignmentBytes) mutable std::shared_mutex cacheMutex_;
    mutable slotMap::LeastRecentlyUsedSlotMap<ActiveTileEntry, ActiveTileTag> activeTiles_{};
    mutable std::vector<concurrency::CacheLineAlignedSlot<std::uint64_t>> slotTouchEpochs_{};
    mutable std::unordered_map<RegionalLandscapeTileKey, ActiveTileHandle, RegionalLandscapeTileKeyHash>
        activeHandleByKey_{};
    mutable UniformZeroTileKeyCache uniformZeroKeys_{};
    mutable InFlightRegistry inFlightRegistry_{};
    alignas(concurrency::cacheLineAlignmentBytes) mutable std::atomic<std::uint64_t> accessEpoch_{1U};
    alignas(concurrency::cacheLineAlignmentBytes) mutable concurrency::CacheLineStripedCounter<> fastPathCacheHits_{};
    alignas(concurrency::cacheLineAlignmentBytes) mutable RegionalLandscapeCacheStatistics statistics_{};
};

} // namespace derivean::engine::regionalLandscape::detail
