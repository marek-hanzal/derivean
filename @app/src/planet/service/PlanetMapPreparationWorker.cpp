#include "planet/service/PlanetMapPreparationWorker.hpp"

#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <algorithm>
#include <utility>

namespace derivean::application {
namespace {

[[nodiscard]] std::size_t computePreparationWorkerThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 2U, 2U, 4U);
}

} // namespace

PlanetMapPreparationWorker::PlanetMapPreparationWorker()
    : preparationWorkQueue_(std::make_unique<core::WorkQueue>(computePreparationWorkerThreadCount())),
      workerThread_([this]() {
          runWorkerLoop();
      }) {
}

PlanetMapPreparationWorker::~PlanetMapPreparationWorker() {
    {
        const std::lock_guard lock(mutex_);
        stopRequested_ = true;
        pendingRequest_.reset();
    }
    wakeCondition_.notify_all();
    completedCondition_.notify_all();
    if (workerThread_.joinable()) {
        workerThread_.join();
    }
}

void PlanetMapPreparationWorker::requestLatest(std::uint64_t runIdentity, std::uint64_t revision,
                                               std::uint64_t planetSeed,
                                               std::shared_ptr<const engine::planetRun::Snapshot> snapshot) {
    if (!snapshot) {
        return;
    }
    {
        const std::lock_guard lock(mutex_);
        if (stopRequested_) {
            return;
        }
        if (completedResult_.has_value() && completedResult_->generation == generation_ &&
            completedResult_->runIdentity == runIdentity && completedResult_->revision == revision) {
            return;
        }
        if (busy_ && activeRunIdentity_ == runIdentity && activeRevision_ == revision &&
            (!pendingRequest_.has_value() ||
             (pendingRequest_->runIdentity == runIdentity && pendingRequest_->revision == revision))) {
            return;
        }
        if (pendingRequest_.has_value() && pendingRequest_->generation == generation_ &&
            pendingRequest_->runIdentity == runIdentity && pendingRequest_->revision == revision) {
            return;
        }
        pendingRequest_ = PreparationRequest{
            .generation = generation_,
            .runIdentity = runIdentity,
            .revision = revision,
            .planetSeed = planetSeed,
            .snapshot = std::move(snapshot),
        };
    }
    wakeCondition_.notify_one();
}

bool PlanetMapPreparationWorker::pollCompleted(
    std::uint64_t runIdentity, std::uint64_t& revisionOut,
    std::shared_ptr<const render::world::PlanetSurfaceMap>& surfaceMapOut,
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut) {
    const std::lock_guard lock(mutex_);
    if (!completedResult_.has_value() || completedResult_->generation != generation_ ||
        completedResult_->runIdentity != runIdentity) {
        return false;
    }
    revisionOut = completedResult_->revision;
    surfaceMapOut = completedResult_->surfaceMap;
    catalogOut = completedResult_->pointOfInterestCatalog;
    return true;
}

bool PlanetMapPreparationWorker::hasCompletedNewerThan(std::uint64_t runIdentity, std::uint64_t cachedRevision,
                                                       bool hasCachedMap) const noexcept {
    const std::lock_guard lock(mutex_);
    if (!completedResult_.has_value() || completedResult_->generation != generation_ ||
        completedResult_->runIdentity != runIdentity) {
        return false;
    }
    return !hasCachedMap || completedResult_->revision > cachedRevision;
}

bool PlanetMapPreparationWorker::isWorkInFlight() const noexcept {
    const std::lock_guard lock(mutex_);
    return busy_ || pendingRequest_.has_value();
}

void PlanetMapPreparationWorker::waitForExact(
    std::uint64_t runIdentity, std::uint64_t revision, std::uint64_t planetSeed,
    std::shared_ptr<const engine::planetRun::Snapshot> snapshot,
    std::shared_ptr<const render::world::PlanetSurfaceMap>& surfaceMapOut,
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut) {
    if (!snapshot) {
        return;
    }
    requestLatest(runIdentity, revision, planetSeed, std::move(snapshot));
    std::unique_lock lock(mutex_);
    const std::uint64_t expectedGeneration = generation_;
    completedCondition_.wait(lock, [&]() noexcept {
        if (stopRequested_ || generation_ != expectedGeneration) {
            return true;
        }
        return completedResult_.has_value() && completedResult_->generation == expectedGeneration &&
               completedResult_->runIdentity == runIdentity && completedResult_->revision == revision;
    });
    if (completedResult_.has_value() && completedResult_->generation == expectedGeneration &&
        completedResult_->runIdentity == runIdentity && completedResult_->revision == revision) {
        surfaceMapOut = completedResult_->surfaceMap;
        catalogOut = completedResult_->pointOfInterestCatalog;
    }
}

void PlanetMapPreparationWorker::cancelAndReset() {
    {
        const std::lock_guard lock(mutex_);
        ++generation_;
        pendingRequest_.reset();
        completedResult_.reset();
    }
    completedCondition_.notify_all();
}

void PlanetMapPreparationWorker::runWorkerLoop() {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    for (;;) {
        PreparationRequest request{};
        {
            std::unique_lock lock(mutex_);
            wakeCondition_.wait(lock, [&]() noexcept {
                return stopRequested_ || pendingRequest_.has_value();
            });
            if (stopRequested_) {
                return;
            }
            request = std::move(*pendingRequest_);
            pendingRequest_.reset();
            busy_ = true;
            activeRunIdentity_ = request.runIdentity;
            activeRevision_ = request.revision;
        }

        std::shared_ptr<const render::world::PlanetSurfaceMap> builtSurfaceMap;
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> builtCatalog;
        if (request.snapshot) {
            builtSurfaceMap = render::world::buildPlanetSurfaceMap(*request.snapshot, preparationWorkQueue_.get());
            builtCatalog = std::make_shared<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>(
                engine::planetPointOfInterest::extractPlanetPointsOfInterest(*request.snapshot, request.planetSeed));
        }

        {
            const std::lock_guard lock(mutex_);
            busy_ = false;
            if (!stopRequested_ && request.generation == generation_) {
                completedResult_ = CompletedPreparation{
                    .generation = request.generation,
                    .runIdentity = request.runIdentity,
                    .revision = request.revision,
                    .surfaceMap = std::move(builtSurfaceMap),
                    .pointOfInterestCatalog = std::move(builtCatalog),
                };
            }
        }
        completedCondition_.notify_all();
    }
}

} // namespace derivean::application
