#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"

#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <utility>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

RegionalCrustCascadeCache::~RegionalCrustCascadeCache() {
    {
        std::lock_guard lock(backgroundMutex_);
        stopBackgroundWorker_ = true;
        pendingBackgroundBatch_ = {};
        activeBatchKeys_.clear();
        activeBatchCursor_ = 0U;
        hasPendingBackgroundBatch_ = false;
    }
    backgroundCondition_.notify_all();
    if (backgroundWorker_.joinable() && backgroundWorker_.get_id() != std::this_thread::get_id()) {
        backgroundWorker_.join();
    }
}

void RegionalCrustCascadeCache::enqueueBackgroundWarm(std::shared_ptr<const void> ownerKeepAlive,
                                                      const RegionalCrustSourceView& sourceView,
                                                      std::span<const RegionalCrustTileKey> requestedKeys) {
    // Validate owner presence on caller thread only — NEVER retain ownerKeepAlive inside pendingBackgroundBatch_ or on
    // backgroundWorker_, which would form an owning cycle back to PlanetarySurfaceRelief and risk self-joining on
    // worker exit. PlanetarySurfaceRelief destroys regionalCascadeCache before any sourceView buffer is freed.
    if (!ownerKeepAlive || requestedKeys.empty()) {
        return;
    }
    std::vector<RegionalCrustTileKey> missingKeys;
    missingKeys.reserve(requestedKeys.size());
    for (const auto& key : requestedKeys) {
        StageStorage& storage = key.stage == RegionalCrustTileStage::StageBMicro ? stageB_ : stageA_;
        std::shared_lock readLock(storage.mutex);
        if (!storage.entries.contains(key) && !storage.inFlight.contains(key)) {
            missingKeys.push_back(key);
        }
    }
    if (missingKeys.empty()) {
        return;
    }
    {
        std::lock_guard lock(backgroundMutex_);
        if (stopBackgroundWorker_) {
            return;
        }
        if (hasPendingBackgroundBatch_ && pendingBackgroundBatch_.keys == missingKeys) {
            return;
        }
        if (!hasPendingBackgroundBatch_ && activeBatchCursor_ < activeBatchKeys_.size()) {
            // Do not interrupt the active background batch when the top-priority missing key is already the current or
            // immediately next active key and every missing key is scheduled in priority order (prevents per-frame warm
            // calls from starving tiles #2..N while still preempting promptly when a higher-priority key jumps ahead).
            const bool topPriorityMatches = activeBatchKeys_[activeBatchCursor_] == missingKeys.front() ||
                                            (activeBatchCursor_ + 1U < activeBatchKeys_.size() &&
                                             activeBatchKeys_[activeBatchCursor_ + 1U] == missingKeys.front());
            std::size_t scanIndex = activeBatchCursor_;
            bool allCoveredInOrder = topPriorityMatches;
            for (const auto& missingKey : missingKeys) {
                if (!allCoveredInOrder) {
                    break;
                }
                bool found = false;
                while (scanIndex < activeBatchKeys_.size()) {
                    if (activeBatchKeys_[scanIndex++] == missingKey) {
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    allCoveredInOrder = false;
                }
            }
            if (allCoveredInOrder) {
                return;
            }
        }
        if (!backgroundWorker_.joinable()) {
            backgroundWorker_ = std::thread([this]() {
                runBackgroundWarmLoop();
            });
        }
        pendingBackgroundBatch_ = {sourceView, std::move(missingKeys)};
        hasPendingBackgroundBatch_ = true;
    }
    backgroundCondition_.notify_one();
}

void RegionalCrustCascadeCache::runBackgroundWarmLoop() {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    while (true) {
        BackgroundWarmBatch batch{};
        {
            std::unique_lock lock(backgroundMutex_);
            activeBatchKeys_.clear();
            activeBatchCursor_ = 0U;
            backgroundCondition_.wait(lock, [&]() noexcept {
                return stopBackgroundWorker_ || hasPendingBackgroundBatch_;
            });
            if (stopBackgroundWorker_) {
                return;
            }
            batch = std::move(pendingBackgroundBatch_);
            activeBatchKeys_ = batch.keys;
            activeBatchCursor_ = 0U;
            hasPendingBackgroundBatch_ = false;
        }
        for (std::size_t keyIndex = 0U; keyIndex < batch.keys.size(); ++keyIndex) {
            {
                std::lock_guard lock(backgroundMutex_);
                if (stopBackgroundWorker_ || hasPendingBackgroundBatch_) {
                    break;
                }
                activeBatchCursor_ = keyIndex;
            }
            const auto& key = batch.keys[keyIndex];
            if (key.stage == RegionalCrustTileStage::StageBMicro) {
                static_cast<void>(acquireStageBTile(batch.sourceView, key.faceIndex, key.tileX, key.tileY, nullptr));
            } else {
                static_cast<void>(acquireStageATile(batch.sourceView, key.faceIndex, key.tileX, key.tileY, nullptr));
            }
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
