// Cohesive single-owner regional cascade LRU tile cache (~276 lines): synchronizes Stage A/B/C tile ownership,
// bounded LRU eviction, revision invalidation, and Stage C -> Stage B -> Stage A parent acquisition.
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"

#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SolveStageAMacroTile.hpp"
#include "regional-crust-cascade/fn/SolveStageBMicroTile.hpp"
#include "regional-crust-cascade/fn/SolveStageCOutcropTile.hpp"

#include <array>
#include <limits>
#include <utility>

namespace derivean::engine::regionalCrustCascade {
namespace {

std::atomic<std::uint64_t> globalRegionalCacheIdentityCounter{1U};

struct ThreadLocalTileSlot {
    std::uint64_t cacheIdentity = 0U;
    std::uint64_t negativeMissVersion = 0U;
    RegionalCrustTileKey key{};
    std::shared_ptr<const RegionalCrustTile> tile;
};

constexpr std::size_t threadLocalSlotCount = 16U;

[[nodiscard]] std::array<ThreadLocalTileSlot, threadLocalSlotCount>& threadLocalTileCache() noexcept {
    thread_local std::array<ThreadLocalTileSlot, threadLocalSlotCount> slots{};
    return slots;
}

[[nodiscard]] RegionalCrustTileKey makeStageKey(const RegionalCrustSourceView& sourceView, RegionalCrustTileStage stage,
                                                std::uint8_t faceIndex, std::uint32_t tileX,
                                                std::uint32_t tileY) noexcept {
    return {sourceView.sourceRunIdentity,
            sourceView.sourceMatterRevision,
            sourceView.sourceCrustalSurfaceRevision,
            faceIndex,
            stage,
            tileX,
            tileY};
}

} // namespace

RegionalCrustCascadeCache::RegionalCrustCascadeCache()
    : cacheIdentity_(globalRegionalCacheIdentityCounter.fetch_add(1U, std::memory_order_relaxed)) {
}

template <typename SolveFunction>
std::shared_ptr<const RegionalCrustTile> RegionalCrustCascadeCache::acquireFromStorage(StageStorage& storage,
                                                                                       const RegionalCrustTileKey& key,
                                                                                       SolveFunction&& solveFunction) {
    if (auto cached = findCachedInStorage(storage, key); cached != nullptr) {
        return cached;
    }

    std::shared_ptr<InFlightSolve> flight;
    bool isOwner = false;
    {
        std::unique_lock writeLock(storage.mutex);
        if (const auto iterator = storage.entries.find(key); iterator != storage.entries.end()) {
            const std::uint64_t tick = storage.accessCounter.fetch_add(1U, std::memory_order_relaxed) + 1U;
            iterator->second.lastUsedTick->store(tick, std::memory_order_relaxed);
            storage.hitCount.fetch_add(1U, std::memory_order_relaxed);
            return iterator->second.tile;
        }
        if (const auto flightIterator = storage.inFlight.find(key); flightIterator != storage.inFlight.end()) {
            flight = flightIterator->second;
        } else {
            flight = std::make_shared<InFlightSolve>();
            storage.inFlight.emplace(key, flight);
            storage.missCount.fetch_add(1U, std::memory_order_relaxed);
            isOwner = true;
        }
    }

    if (!isOwner) {
        std::unique_lock waitLock(flight->mutex);
        flight->condition.wait(waitLock, [&]() noexcept {
            return flight->finished;
        });
        return flight->tile;
    }

    std::shared_ptr<const RegionalCrustTile> solved;
    try {
        solved = solveFunction();
    } catch (...) {
        {
            std::unique_lock writeLock(storage.mutex);
            storage.inFlight.erase(key);
        }
        {
            std::lock_guard flightLock(flight->mutex);
            flight->finished = true;
        }
        flight->condition.notify_all();
        throw;
    }

    {
        std::unique_lock writeLock(storage.mutex);
        if (solved != nullptr) {
            const std::uint64_t tick = storage.accessCounter.fetch_add(1U, std::memory_order_relaxed) + 1U;
            storage.entries.insert_or_assign(
                key, CachedEntry{.tile = solved, .lastUsedTick = std::make_unique<std::atomic<std::uint64_t>>(tick)});
            evictLeastRecentlyUsedLocked(storage);
            cacheVersion_.fetch_add(1U, std::memory_order_release);
        }
        storage.inFlight.erase(key);
    }
    {
        std::lock_guard flightLock(flight->mutex);
        flight->tile = solved;
        flight->finished = true;
    }
    flight->condition.notify_all();
    return solved;
}

std::shared_ptr<const RegionalCrustTile> RegionalCrustCascadeCache::findCachedInStorage(
    StageStorage& storage, const RegionalCrustTileKey& key) {
    std::shared_lock readLock(storage.mutex);
    const auto iterator = storage.entries.find(key);
    if (iterator == storage.entries.end()) {
        return nullptr;
    }
    const std::uint64_t tick = storage.accessCounter.fetch_add(1U, std::memory_order_relaxed) + 1U;
    iterator->second.lastUsedTick->store(tick, std::memory_order_relaxed);
    storage.hitCount.fetch_add(1U, std::memory_order_relaxed);
    return iterator->second.tile;
}

void RegionalCrustCascadeCache::evictLeastRecentlyUsedLocked(StageStorage& storage) {
    while (storage.entries.size() > storage.maximumEntries) {
        auto oldestIterator = storage.entries.end();
        std::uint64_t oldestTick = std::numeric_limits<std::uint64_t>::max();
        for (auto iterator = storage.entries.begin(); iterator != storage.entries.end(); ++iterator) {
            const std::uint64_t tick = iterator->second.lastUsedTick->load(std::memory_order_relaxed);
            if (tick < oldestTick) {
                oldestTick = tick;
                oldestIterator = iterator;
            }
        }
        if (oldestIterator == storage.entries.end()) {
            break;
        }
        storage.entries.erase(oldestIterator);
    }
}

std::shared_ptr<const RegionalCrustTile> RegionalCrustCascadeCache::acquireStageATile(
    const RegionalCrustSourceView& sourceView, std::uint8_t faceIndex, std::uint32_t tileX, std::uint32_t tileY,
    core::WorkQueue* workQueue) {
    const std::uint32_t stageAResolution = computeStageAGridResolution(sourceView.planetRadiusMeters);
    const auto key = makeStageKey(sourceView, RegionalCrustTileStage::StageAMacro, faceIndex, tileX, tileY);
    return acquireFromStorage(stageA_, key, [&]() {
        return std::make_shared<const RegionalCrustTile>(
            solveStageAMacroTile(sourceView, key, stageAResolution, workQueue));
    });
}

std::shared_ptr<const RegionalCrustTile> RegionalCrustCascadeCache::acquireStageBTile(
    const RegionalCrustSourceView& sourceView, std::uint8_t faceIndex, std::uint32_t tileX, std::uint32_t tileY,
    core::WorkQueue* workQueue) {
    const std::uint32_t stageBResolution = computeStageBGridResolution(sourceView.planetRadiusMeters);
    const auto key = makeStageKey(sourceView, RegionalCrustTileStage::StageBMicro, faceIndex, tileX, tileY);
    return acquireFromStorage(stageB_, key, [&]() {
        const auto parentTile = acquireStageATile(sourceView, faceIndex, tileX / stageBSubdivisionsPerStageA,
                                                  tileY / stageBSubdivisionsPerStageA, workQueue);
        if (!parentTile) {
            return std::shared_ptr<const RegionalCrustTile>{};
        }
        return std::make_shared<const RegionalCrustTile>(
            solveStageBMicroTile(sourceView, *parentTile, key, stageBResolution, workQueue));
    });
}

std::shared_ptr<const RegionalCrustTile> RegionalCrustCascadeCache::acquireStageCTile(
    const RegionalCrustSourceView& sourceView, std::uint8_t faceIndex, std::uint32_t tileX, std::uint32_t tileY,
    core::WorkQueue* workQueue) {
    const std::uint32_t stageCResolution = computeStageCGridResolution(sourceView.planetRadiusMeters);
    const auto key = makeStageKey(sourceView, RegionalCrustTileStage::StageCOutcrop, faceIndex, tileX, tileY);
    return acquireFromStorage(stageC_, key, [&]() {
        const auto parentTile = acquireStageBTile(sourceView, faceIndex, tileX / stageCSubdivisionsPerStageB,
                                                  tileY / stageCSubdivisionsPerStageB, workQueue);
        if (!parentTile) {
            return std::shared_ptr<const RegionalCrustTile>{};
        }
        return std::make_shared<const RegionalCrustTile>(
            solveStageCOutcropTile(sourceView, *parentTile, key, stageCResolution, workQueue));
    });
}

const RegionalCrustTile* RegionalCrustCascadeCache::acquireTileBorrowed(const RegionalCrustSourceView& sourceView,
                                                                        RegionalCrustTileStage stage,
                                                                        std::uint8_t faceIndex, std::uint32_t tileX,
                                                                        std::uint32_t tileY,
                                                                        core::WorkQueue* workQueue) {
    const auto key = makeStageKey(sourceView, stage, faceIndex, tileX, tileY);
    const std::uint64_t identity = cacheIdentity_.load(std::memory_order_acquire);
    auto& slot = threadLocalTileCache()[RegionalCrustTileKeyHash{}(key) & (threadLocalSlotCount - 1U)];
    if (slot.cacheIdentity == identity && slot.key == key && slot.tile != nullptr) {
        return slot.tile.get();
    }
    std::shared_ptr<const RegionalCrustTile> acquired;
    if (stage == RegionalCrustTileStage::StageCOutcrop) {
        acquired = acquireStageCTile(sourceView, faceIndex, tileX, tileY, workQueue);
    } else if (stage == RegionalCrustTileStage::StageBMicro) {
        acquired = acquireStageBTile(sourceView, faceIndex, tileX, tileY, workQueue);
    } else {
        acquired = acquireStageATile(sourceView, faceIndex, tileX, tileY, workQueue);
    }
    slot = {identity, 0U, key, std::move(acquired)};
    return slot.tile.get();
}

const RegionalCrustTile* RegionalCrustCascadeCache::tryFindCachedTileBorrowed(const RegionalCrustSourceView& sourceView,
                                                                              RegionalCrustTileStage stage,
                                                                              std::uint8_t faceIndex,
                                                                              std::uint32_t tileX,
                                                                              std::uint32_t tileY) {
    const auto key = makeStageKey(sourceView, stage, faceIndex, tileX, tileY);
    const std::uint64_t identity = cacheIdentity_.load(std::memory_order_acquire);
    const std::uint64_t version = cacheVersion_.load(std::memory_order_acquire);
    auto& slot = threadLocalTileCache()[RegionalCrustTileKeyHash{}(key) & (threadLocalSlotCount - 1U)];
    if (slot.cacheIdentity == identity && slot.key == key) {
        if (slot.tile != nullptr) {
            return slot.tile.get();
        }
        if (slot.negativeMissVersion == version) {
            return nullptr;
        }
    }
    auto cached = findCachedInStorage(storageForStage(stage), key);
    slot = {identity, cached == nullptr ? version : 0U, key, std::move(cached)};
    return slot.tile.get();
}

void RegionalCrustCascadeCache::clear() {
    cacheIdentity_.fetch_add(1U, std::memory_order_acq_rel);
    cacheVersion_.fetch_add(1U, std::memory_order_release);
    for (StageStorage* storage : {&stageA_, &stageB_, &stageC_}) {
        std::unique_lock lock(storage->mutex);
        storage->entries.clear();
        storage->hitCount.store(0U, std::memory_order_relaxed);
        storage->missCount.store(0U, std::memory_order_relaxed);
    }
}

RegionalCrustCascadeCacheStatistics RegionalCrustCascadeCache::readStatistics() const {
    RegionalCrustCascadeCacheStatistics statistics{};
    {
        std::shared_lock lockA(stageA_.mutex);
        statistics.cachedStageATiles = stageA_.entries.size();
    }
    {
        std::shared_lock lockB(stageB_.mutex);
        statistics.cachedStageBTiles = stageB_.entries.size();
    }
    {
        std::shared_lock lockC(stageC_.mutex);
        statistics.cachedStageCTiles = stageC_.entries.size();
    }
    statistics.stageAHits = stageA_.hitCount.load(std::memory_order_relaxed);
    statistics.stageAMisses = stageA_.missCount.load(std::memory_order_relaxed);
    statistics.stageBHits = stageB_.hitCount.load(std::memory_order_relaxed);
    statistics.stageBMisses = stageB_.missCount.load(std::memory_order_relaxed);
    statistics.stageCHits = stageC_.hitCount.load(std::memory_order_relaxed);
    statistics.stageCMisses = stageC_.missCount.load(std::memory_order_relaxed);
    return statistics;
}

} // namespace derivean::engine::regionalCrustCascade
