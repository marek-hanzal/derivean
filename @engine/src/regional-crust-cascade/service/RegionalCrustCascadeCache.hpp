#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <shared_mutex>
#include <span>
#include <thread>
#include <unordered_map>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct RegionalCrustCascadeCacheStatistics {
    std::uint64_t stageAHits = 0U;
    std::uint64_t stageAMisses = 0U;
    std::uint64_t stageBHits = 0U;
    std::uint64_t stageBMisses = 0U;
    std::uint64_t stageCHits = 0U;
    std::uint64_t stageCMisses = 0U;
    std::size_t cachedStageATiles = 0U;
    std::size_t cachedStageBTiles = 0U;
    std::size_t cachedStageCTiles = 0U;
};

// Thread-safe bounded three-stage least-recently-used tile cache:
// Stage A (65.5 km @ 256 m) + Stage B (4.1 km @ 16 m) + Stage C (512 m @ 2.0 m).
// Keyed strictly by world-fixed (sourceRunIdentity, sourceMatterRevision, sourceCrustalSurfaceRevision, face, tileX,
// tileY, stage) for exact camera-route independence and 0.000000 m cross-system unity.
// Provides lock-free thread-local borrowed reads (eliminating cross-core atomic contention during chunk baking) and an
// optional single-thread background pre-warmer for zero-stutter supersonic flight.
class RegionalCrustCascadeCache final {
  public:
    RegionalCrustCascadeCache();
    ~RegionalCrustCascadeCache();
    RegionalCrustCascadeCache(const RegionalCrustCascadeCache&) = delete;
    RegionalCrustCascadeCache& operator=(const RegionalCrustCascadeCache&) = delete;

    [[nodiscard]] std::shared_ptr<const RegionalCrustTile> acquireStageATile(const RegionalCrustSourceView& sourceView,
                                                                             std::uint8_t faceIndex,
                                                                             std::uint32_t tileX, std::uint32_t tileY,
                                                                             core::WorkQueue* workQueue = nullptr);

    [[nodiscard]] std::shared_ptr<const RegionalCrustTile> acquireStageBTile(const RegionalCrustSourceView& sourceView,
                                                                             std::uint8_t faceIndex,
                                                                             std::uint32_t tileX, std::uint32_t tileY,
                                                                             core::WorkQueue* workQueue = nullptr);

    [[nodiscard]] std::shared_ptr<const RegionalCrustTile> acquireStageCTile(const RegionalCrustSourceView& sourceView,
                                                                             std::uint8_t faceIndex,
                                                                             std::uint32_t tileX, std::uint32_t tileY,
                                                                             core::WorkQueue* workQueue = nullptr);

    // Zero-contention thread-local borrowed pointer (valid until the next borrowed acquisition on the same thread).
    [[nodiscard]] const RegionalCrustTile* acquireTileBorrowed(const RegionalCrustSourceView& sourceView,
                                                               RegionalCrustTileStage stage, std::uint8_t faceIndex,
                                                               std::uint32_t tileX, std::uint32_t tileY,
                                                               core::WorkQueue* workQueue = nullptr);

    // Non-blocking cache-only borrowed lookup (returns nullptr on miss without stalling the calling thread).
    [[nodiscard]] const RegionalCrustTile* tryFindCachedTileBorrowed(const RegionalCrustSourceView& sourceView,
                                                                     RegionalCrustTileStage stage,
                                                                     std::uint8_t faceIndex, std::uint32_t tileX,
                                                                     std::uint32_t tileY);

    // Enqueues missing tiles for deterministic background solving on a single low-contention prefetch thread.
    // RAII invariant: PlanetarySurfaceRelief declares regionalCascadeCache AFTER all sourceView buffers so
    // ~PlanetarySurfaceRelief() always destroys RegionalCrustCascadeCache (stopping & joining backgroundWorker_) BEFORE
    // any sourceView buffer is freed. RegionalCrustCascadeCache NEVER retains a strong reference back to its owner.
    void enqueueBackgroundWarm(const RegionalCrustSourceView& sourceView,
                               std::span<const RegionalCrustTileKey> requestedKeys);

    void clear();

    [[nodiscard]] std::uint64_t cacheVersion() const noexcept {
        return cacheVersion_.load(std::memory_order_acquire);
    }

    [[nodiscard]] RegionalCrustCascadeCacheStatistics readStatistics() const;

  private:
    struct CachedEntry {
        std::shared_ptr<const RegionalCrustTile> tile;
        std::unique_ptr<std::atomic<std::uint64_t>> lastUsedTick;
    };

    struct InFlightSolve {
        std::mutex mutex;
        std::condition_variable condition;
        std::shared_ptr<const RegionalCrustTile> tile;
        bool finished = false;
    };

    struct StageStorage {
        mutable std::shared_mutex mutex;
        std::unordered_map<RegionalCrustTileKey, CachedEntry, RegionalCrustTileKeyHash> entries;
        std::unordered_map<RegionalCrustTileKey, std::shared_ptr<InFlightSolve>, RegionalCrustTileKeyHash> inFlight;
        std::size_t maximumEntries = 32U;
        std::atomic<std::uint64_t> accessCounter{0U};
        std::atomic<std::uint64_t> hitCount{0U};
        std::atomic<std::uint64_t> missCount{0U};
    };

    struct BackgroundWarmBatch {
        RegionalCrustSourceView sourceView{};
        std::vector<RegionalCrustTileKey> keys;
    };

    template <typename SolveFunction>
    [[nodiscard]] std::shared_ptr<const RegionalCrustTile> acquireFromStorage(StageStorage& storage,
                                                                              const RegionalCrustTileKey& key,
                                                                              SolveFunction&& solveFunction);

    [[nodiscard]] std::shared_ptr<const RegionalCrustTile> findCachedInStorage(StageStorage& storage,
                                                                               const RegionalCrustTileKey& key);

    [[nodiscard]] StageStorage& storageForStage(RegionalCrustTileStage stage) noexcept {
        if (stage == RegionalCrustTileStage::StageCOutcrop) {
            return stageC_;
        }
        return stage == RegionalCrustTileStage::StageBMicro ? stageB_ : stageA_;
    }

    static void evictLeastRecentlyUsedLocked(StageStorage& storage);
    void runBackgroundWarmLoop();

    std::atomic<std::uint64_t> cacheIdentity_{0U};
    std::atomic<std::uint64_t> cacheVersion_{1U};
    StageStorage stageA_{.maximumEntries = stageALeastRecentlyUsedCapacity};
    StageStorage stageB_{.maximumEntries = stageBLeastRecentlyUsedCapacity};
    StageStorage stageC_{.maximumEntries = stageCLeastRecentlyUsedCapacity};

    std::mutex backgroundMutex_;
    std::condition_variable backgroundCondition_;
    BackgroundWarmBatch pendingBackgroundBatch_{};
    std::vector<RegionalCrustTileKey> activeBatchKeys_;
    std::size_t activeBatchCursor_ = 0U;
    bool hasPendingBackgroundBatch_ = false;
    bool stopBackgroundWorker_ = false;
    std::thread backgroundWorker_;
};

} // namespace derivean::engine::regionalCrustCascade
