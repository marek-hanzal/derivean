#include "globe-tiles/service/GlobeTileBakeWorker.hpp"

#include "globe-tiles/fn/BakeGlobeTile.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <algorithm>
#include <utility>

namespace derivean::render::world {

GlobeTileBakeWorker::GlobeTileBakeWorker() : coordinatorThread_(&GlobeTileBakeWorker::runCoordinatorLoop, this) {
}

GlobeTileBakeWorker::~GlobeTileBakeWorker() {
    {
        const std::lock_guard lock(mutex_);
        stopRequested_ = true;
        pendingQueue_.clear();
        completedTiles_.clear();
        activeRelief_.reset();
        activeJobStopSource_.request_stop();
    }
    coordinatorThread_.request_stop();
    wakeCondition_.notify_all();
    idleCondition_.notify_all();
}

std::uint64_t GlobeTileBakeWorker::resetForRelief(
    std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> authoritativeRelief,
    std::uint64_t sourceRevision, double meanSurfaceRadiusMeters) {
    std::uint64_t nextGeneration = 0U;
    {
        const std::lock_guard lock(mutex_);
        ++activeGeneration_;
        nextGeneration = activeGeneration_;
        activeJobStopSource_.request_stop();
        activeRelief_ = std::move(authoritativeRelief);
        activeSourceRevision_ = sourceRevision;
        activeMeanSurfaceRadiusMeters_ = meanSurfaceRadiusMeters;
        pendingQueue_.clear();
        completedTiles_.clear();
    }
    wakeCondition_.notify_one();
    return nextGeneration;
}

void GlobeTileBakeWorker::replacePendingQueue(std::uint64_t expectedGeneration,
                                              std::span<const GlobeTileKey> orderedMissingKeys) {
    bool shouldWake = false;
    {
        const std::lock_guard lock(mutex_);
        if (stopRequested_ || expectedGeneration != activeGeneration_ || !activeRelief_) {
            return;
        }
        pendingQueue_.clear();
        for (const GlobeTileKey& key : orderedMissingKeys) {
            if (inFlightTileKey_.has_value() && inFlightGeneration_ == activeGeneration_ && *inFlightTileKey_ == key) {
                continue;
            }
            const bool alreadyCompleted = std::any_of(completedTiles_.begin(), completedTiles_.end(),
                                                      [&](const BakedGlobeTileData& completed) noexcept {
                                                          return completed.key == key;
                                                      });
            if (!alreadyCompleted) {
                pendingQueue_.push_back(key);
            }
        }
        shouldWake = !pendingQueue_.empty();
        if (!shouldWake && !inFlightTileKey_.has_value()) {
            idleCondition_.notify_all();
        }
    }
    if (shouldWake) {
        wakeCondition_.notify_one();
    }
}

std::vector<BakedGlobeTileData> GlobeTileBakeWorker::drainCompleted(std::uint64_t expectedGeneration) {
    std::vector<BakedGlobeTileData> drained;
    const std::lock_guard lock(mutex_);
    if (expectedGeneration != activeGeneration_ || completedTiles_.empty()) {
        return drained;
    }
    drained.swap(completedTiles_);
    return drained;
}

bool GlobeTileBakeWorker::hasPendingWork() const noexcept {
    const std::lock_guard lock(mutex_);
    return !pendingQueue_.empty() || inFlightTileKey_.has_value() || !completedTiles_.empty();
}

void GlobeTileBakeWorker::waitForIdle() noexcept {
    std::unique_lock lock(mutex_);
    idleCondition_.wait(lock, [&]() noexcept {
        return stopRequested_ || (pendingQueue_.empty() && !inFlightTileKey_.has_value());
    });
}

void GlobeTileBakeWorker::runCoordinatorLoop() {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    for (;;) {
        GlobeTileKey nextTileKey{};
        std::uint64_t jobGeneration = 0U;
        std::uint64_t jobSourceRevision = 0U;
        double jobRadiusMeters = 6.371e6;
        std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> jobRelief;
        std::stop_token jobStopToken{};
        {
            std::unique_lock lock(mutex_);
            wakeCondition_.wait(lock, [&]() noexcept {
                return stopRequested_ || (!pendingQueue_.empty() && activeRelief_ != nullptr);
            });
            if (stopRequested_) {
                return;
            }
            nextTileKey = pendingQueue_.front();
            pendingQueue_.pop_front();
            inFlightTileKey_ = nextTileKey;
            inFlightGeneration_ = activeGeneration_;
            jobGeneration = activeGeneration_;
            jobSourceRevision = activeSourceRevision_;
            jobRadiusMeters = activeMeanSurfaceRadiusMeters_;
            jobRelief = activeRelief_;
            activeJobStopSource_ = std::stop_source{};
            jobStopToken = activeJobStopSource_.get_token();
        }

        BakedGlobeTileData bakedTile{};
        {
            const auto utilityWorkQueueLease = engine::workerPool::tryAcquireSharedUtilityWorkQueueLease();
            bakedTile = bakeGlobeTile(*jobRelief, nextTileKey, jobSourceRevision, jobRadiusMeters,
                                      utilityWorkQueueLease.workQueue(), jobStopToken);
        }

        {
            const std::lock_guard lock(mutex_);
            inFlightTileKey_.reset();
            inFlightGeneration_ = 0U;
            if (!stopRequested_ && !jobStopToken.stop_requested() && jobGeneration == activeGeneration_) {
                completedTiles_.push_back(std::move(bakedTile));
            }
            if (pendingQueue_.empty()) {
                idleCondition_.notify_all();
            }
        }
    }
}

} // namespace derivean::render::world
