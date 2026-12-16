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
        hasPendingBackgroundBatch_ = false;
    }
    backgroundCondition_.notify_all();
    if (backgroundWorker_.joinable()) {
        backgroundWorker_.join();
    }
}

void RegionalCrustCascadeCache::enqueueBackgroundWarm(std::shared_ptr<const void> ownerKeepAlive,
                                                      const RegionalCrustSourceView& sourceView,
                                                      std::span<const RegionalCrustTileKey> requestedKeys) {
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
        if (!backgroundWorker_.joinable()) {
            backgroundWorker_ = std::thread([this]() {
                runBackgroundWarmLoop();
            });
        }
        pendingBackgroundBatch_ = {std::move(ownerKeepAlive), sourceView, std::move(missingKeys)};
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
            backgroundCondition_.wait(lock, [&]() noexcept {
                return stopBackgroundWorker_ || hasPendingBackgroundBatch_;
            });
            if (stopBackgroundWorker_) {
                return;
            }
            batch = std::move(pendingBackgroundBatch_);
            hasPendingBackgroundBatch_ = false;
        }
        for (const auto& key : batch.keys) {
            {
                std::lock_guard lock(backgroundMutex_);
                if (stopBackgroundWorker_ || hasPendingBackgroundBatch_) {
                    break;
                }
            }
            if (key.stage == RegionalCrustTileStage::StageBMicro) {
                static_cast<void>(acquireStageBTile(batch.sourceView, key.faceIndex, key.tileX, key.tileY, nullptr));
            } else {
                static_cast<void>(acquireStageATile(batch.sourceView, key.faceIndex, key.tileX, key.tileY, nullptr));
            }
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
