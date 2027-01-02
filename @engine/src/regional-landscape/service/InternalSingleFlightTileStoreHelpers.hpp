#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotMap.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <algorithm>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <shared_mutex>
#include <unordered_map>
#include <utility>

namespace derivean::engine::regionalLandscape::detail {

// Bounded contiguous generational LRU key cache for uniform-zero regional/mesoscale tiles (zero std::list nodes).
class UniformZeroTileKeyCache final {
  public:
    UniformZeroTileKeyCache() {
        keys_.reserve(std::min<std::size_t>(maximumCachedUniformZeroTiles, 256U));
    }

    [[nodiscard]] bool contains(const RegionalLandscapeTileKey& tileKey) const noexcept {
        return handleByKey_.contains(tileKey);
    }

    [[nodiscard]] bool touchIfPresent(const RegionalLandscapeTileKey& tileKey) noexcept {
        const auto iterator = handleByKey_.find(tileKey);
        if (iterator == handleByKey_.end()) {
            return false;
        }
        static_cast<void>(keys_.touchMostRecentlyUsed(iterator->second));
        return true;
    }

    void insertOrTouch(const RegionalLandscapeTileKey& tileKey) {
        if (touchIfPresent(tileKey)) {
            return;
        }
        const KeyHandle insertedHandle = keys_.insertMostRecentlyUsed(tileKey);
        try {
            handleByKey_.emplace(tileKey, insertedHandle);
        } catch (...) {
            static_cast<void>(keys_.erase(insertedHandle));
            throw;
        }
        while (keys_.size() > maximumCachedUniformZeroTiles) {
            const KeyHandle evictedHandle = keys_.leastRecentlyUsedHandle();
            if (!evictedHandle.isValid()) {
                break;
            }
            if (const RegionalLandscapeTileKey* evictedKey = keys_.find(evictedHandle); evictedKey != nullptr) {
                handleByKey_.erase(*evictedKey);
            }
            static_cast<void>(keys_.erase(evictedHandle));
        }
    }

  private:
    struct UniformZeroKeyTag {};

    using KeyHandle = slotMap::SlotHandle<UniformZeroKeyTag>;

    slotMap::LeastRecentlyUsedSlotMap<RegionalLandscapeTileKey, UniformZeroKeyTag> keys_{};
    std::unordered_map<RegionalLandscapeTileKey, KeyHandle, RegionalLandscapeTileKeyHash> handleByKey_{};
};

// Contiguous SlotMap-backed single-flight solve coordinator eliminating per-miss std::shared_ptr<InFlightSolve> heap
// allocations while guaranteeing waiter wakeups and exception propagation.
template <typename ResolvedHandleType> class SingleFlightSolveRegistry final {
  public:
    struct InFlightTag {};

    using InFlightHandle = slotMap::SlotHandle<InFlightTag>;

    [[nodiscard]] InFlightHandle findInFlight(const RegionalLandscapeTileKey& tileKey) const noexcept {
        const auto iterator = handleByKey_.find(tileKey);
        return iterator != handleByKey_.end() ? iterator->second : InFlightHandle{};
    }

    [[nodiscard]] InFlightHandle beginSolve(const RegionalLandscapeTileKey& tileKey) {
        const InFlightHandle handle = entries_.emplace(InFlightEntry{});
        try {
            handleByKey_.emplace(tileKey, handle);
        } catch (...) {
            static_cast<void>(entries_.erase(handle));
            throw;
        }
        return handle;
    }

    [[nodiscard]] std::uint32_t waiterCount(InFlightHandle handle) const noexcept {
        const InFlightEntry* entry = entries_.find(handle);
        return entry != nullptr ? entry->remainingWaiterCount : 0U;
    }

    [[nodiscard]] ResolvedHandleType waitForCompletion(std::unique_lock<std::shared_mutex>& uniqueLock,
                                                       InFlightHandle handle) {
        InFlightEntry* entry = entries_.find(handle);
        if (entry == nullptr) {
            return ResolvedHandleType{};
        }
        ++entry->remainingWaiterCount;
        completedCondition_.wait(uniqueLock, [&]() noexcept {
            const InFlightEntry* current = entries_.find(handle);
            return current == nullptr || current->completed;
        });
        InFlightEntry* completedEntry = entries_.find(handle);
        ResolvedHandleType resolvedHandle{};
        std::exception_ptr failureException{};
        if (completedEntry != nullptr) {
            resolvedHandle = completedEntry->resolvedHandle;
            failureException = completedEntry->failureException;
            if (completedEntry->remainingWaiterCount > 0U) {
                --completedEntry->remainingWaiterCount;
            }
            if (completedEntry->remainingWaiterCount == 0U) {
                static_cast<void>(entries_.erase(handle));
            }
        }
        if (failureException) {
            std::rethrow_exception(failureException);
        }
        return resolvedHandle;
    }

    void completeSolve(const RegionalLandscapeTileKey& tileKey, InFlightHandle handle,
                       ResolvedHandleType resolvedHandle, std::exception_ptr failureException) noexcept {
        handleByKey_.erase(tileKey);
        InFlightEntry* entry = entries_.find(handle);
        if (entry == nullptr) {
            return;
        }
        entry->resolvedHandle = resolvedHandle;
        entry->failureException = std::move(failureException);
        entry->completed = true;
        if (entry->remainingWaiterCount == 0U) {
            static_cast<void>(entries_.erase(handle));
        } else {
            completedCondition_.notify_all();
        }
    }

  private:
    struct InFlightEntry {
        ResolvedHandleType resolvedHandle{};
        std::exception_ptr failureException{};
        std::uint32_t remainingWaiterCount = 0U;
        bool completed = false;
    };

    std::condition_variable_any completedCondition_;
    slotMap::SlotMap<InFlightEntry, InFlightTag> entries_{};
    std::unordered_map<RegionalLandscapeTileKey, InFlightHandle, RegionalLandscapeTileKeyHash> handleByKey_{};
};

} // namespace derivean::engine::regionalLandscape::detail
