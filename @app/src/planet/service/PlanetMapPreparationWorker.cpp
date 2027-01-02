#include "planet/service/PlanetMapPreparationWorker.hpp"

#include "planet/fn/PlanetMapPreparationPredicates.hpp"

#include <utility>

namespace derivean::application {

PlanetMapPreparationWorker::PlanetMapPreparationWorker() {
    retiredObjects_.reserve(16U);
    workerThread_ = std::jthread([this]() {
        runWorkerLoop();
    });
}

PlanetMapPreparationWorker::~PlanetMapPreparationWorker() {
    {
        const std::lock_guard lock(mutex_);
        stopRequested_ = true;
    }
    wakeCondition_.notify_all();
    completedCondition_.notify_all();
    if (workerThread_.joinable()) {
        workerThread_.join();
    }
}

void PlanetMapPreparationWorker::requestLatest(std::uint64_t runIdentity, std::uint64_t revision,
                                               std::uint64_t planetSeed,
                                               std::shared_ptr<const engine::planetRun::Snapshot> snapshot,
                                               const render::world::PlanetSurfaceMapBuildOptions& buildOptions) {
    static_cast<void>(enqueueRequest(runIdentity, revision, planetSeed, std::move(snapshot), buildOptions, false));
}

std::uint64_t PlanetMapPreparationWorker::enqueueRequest(
    std::uint64_t runIdentity, std::uint64_t revision, std::uint64_t planetSeed,
    std::shared_ptr<const engine::planetRun::Snapshot> snapshot,
    const render::world::PlanetSurfaceMapBuildOptions& buildOptions, bool immediate) {
    if (!snapshot) {
        return 0U;
    }
    std::uint64_t enqueuedGeneration = 0U;
    {
        const std::lock_guard lock(mutex_);
        enqueuedGeneration = generation_;
        if (stopRequested_) {
            return enqueuedGeneration;
        }
        if (completedResult_.has_value() && completedResult_->generation == generation_ &&
            completedResult_->runIdentity == runIdentity && completedResult_->revision == revision &&
            completedSatisfiesBuildOptions(completedResult_->surfaceMap.get(), buildOptions)) {
            return enqueuedGeneration;
        }
        if (busy_ && activeGeneration_ == generation_ && activeRunIdentity_ == runIdentity &&
            activeRevision_ == revision && requestSatisfiesBuildOptions(activeBuildOptions_, buildOptions) &&
            (!pendingRequest_.has_value() ||
             (pendingRequest_->generation == generation_ && pendingRequest_->runIdentity == runIdentity &&
              pendingRequest_->revision == revision &&
              requestSatisfiesBuildOptions(pendingRequest_->buildOptions, buildOptions)))) {
            return enqueuedGeneration;
        }
        if (pendingRequest_.has_value() && pendingRequest_->generation == generation_ &&
            pendingRequest_->runIdentity == runIdentity && pendingRequest_->revision == revision &&
            requestSatisfiesBuildOptions(pendingRequest_->buildOptions, buildOptions)) {
            if (immediate && !pendingRequest_->immediate) {
                pendingRequest_->immediate = true;
                wakeCondition_.notify_one();
            }
            return enqueuedGeneration;
        }
        if (pendingRequest_.has_value() && pendingRequest_->snapshot) {
            retiredObjects_.push_back(std::move(pendingRequest_->snapshot));
        }
        pendingRequest_ = PreparationRequest{
            .generation = generation_,
            .runIdentity = runIdentity,
            .revision = revision,
            .planetSeed = planetSeed,
            .snapshot = std::move(snapshot),
            .buildOptions = buildOptions,
            .immediate = immediate,
        };
    }
    wakeCondition_.notify_one();
    return enqueuedGeneration;
}

bool PlanetMapPreparationWorker::pollCompleted(
    std::uint64_t runIdentity, std::uint64_t& revisionOut, std::uint64_t& publicationSerialOut,
    std::shared_ptr<const render::world::PlanetSurfaceMap>& surfaceMapOut,
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut,
    std::uint64_t& pointOfInterestRevisionOut,
    std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog>* archetypeCatalogOut,
    std::uint64_t* archetypeCatalogRevisionOut) {
    const std::lock_guard lock(mutex_);
    if (!completedResult_.has_value() || completedResult_->generation != generation_ ||
        completedResult_->runIdentity != runIdentity) {
        return false;
    }
    revisionOut = completedResult_->revision;
    publicationSerialOut = completedResult_->publicationSerial;
    surfaceMapOut = completedResult_->surfaceMap;
    catalogOut = completedResult_->pointOfInterestCatalog;
    pointOfInterestRevisionOut = completedResult_->pointOfInterestRevision;
    if (archetypeCatalogOut != nullptr) {
        *archetypeCatalogOut = completedResult_->archetypeCatalog;
    }
    if (archetypeCatalogRevisionOut != nullptr) {
        *archetypeCatalogRevisionOut = completedResult_->archetypeCatalogRevision;
    }
    return true;
}

bool PlanetMapPreparationWorker::hasCompletedNewerThan(std::uint64_t runIdentity, std::uint64_t cachedRevision,
                                                       std::uint64_t cachedPublicationSerial,
                                                       bool hasCachedMap) const noexcept {
    const std::lock_guard lock(mutex_);
    if (!completedResult_.has_value() || completedResult_->generation != generation_ ||
        completedResult_->runIdentity != runIdentity) {
        return false;
    }
    return !hasCachedMap || completedResult_->revision > cachedRevision ||
           completedResult_->publicationSerial > cachedPublicationSerial;
}

bool PlanetMapPreparationWorker::isWorkInFlight() const noexcept {
    const std::lock_guard lock(mutex_);
    return busy_ || pendingRequest_.has_value();
}

void PlanetMapPreparationWorker::waitForExact(
    std::uint64_t runIdentity, std::uint64_t revision, std::uint64_t planetSeed,
    std::shared_ptr<const engine::planetRun::Snapshot> snapshot,
    std::shared_ptr<const render::world::PlanetSurfaceMap>& surfaceMapOut,
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut,
    std::uint64_t* publicationSerialOut, const render::world::PlanetSurfaceMapBuildOptions& buildOptions,
    std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog>* archetypeCatalogOut) {
    if (!snapshot) {
        return;
    }
    const std::uint64_t expectedGeneration =
        enqueueRequest(runIdentity, revision, planetSeed, std::move(snapshot), buildOptions, true);
    std::unique_lock lock(mutex_);
    completedCondition_.wait(lock, [&]() noexcept {
        if (stopRequested_ || generation_ != expectedGeneration) {
            return true;
        }
        return completedResult_.has_value() && completedResult_->generation == expectedGeneration &&
               completedResult_->runIdentity == runIdentity && completedResult_->revision == revision &&
               completedSatisfiesBuildOptions(completedResult_->surfaceMap.get(), buildOptions);
    });
    if (completedResult_.has_value() && completedResult_->generation == expectedGeneration &&
        completedResult_->runIdentity == runIdentity && completedResult_->revision == revision &&
        completedSatisfiesBuildOptions(completedResult_->surfaceMap.get(), buildOptions)) {
        surfaceMapOut = completedResult_->surfaceMap;
        catalogOut = completedResult_->pointOfInterestCatalog;
        if (archetypeCatalogOut != nullptr) {
            *archetypeCatalogOut = completedResult_->archetypeCatalog;
        }
        if (publicationSerialOut != nullptr) {
            *publicationSerialOut = completedResult_->publicationSerial;
        }
    }
}

void PlanetMapPreparationWorker::cancelAndReset() {
    {
        const std::lock_guard lock(mutex_);
        ++generation_;
        if (pendingRequest_.has_value() && pendingRequest_->snapshot) {
            retiredObjects_.push_back(std::move(pendingRequest_->snapshot));
        }
        pendingRequest_.reset();
        if (completedResult_.has_value()) {
            if (completedResult_->surfaceMap) {
                retiredObjects_.push_back(std::move(completedResult_->surfaceMap));
            }
            if (completedResult_->pointOfInterestCatalog) {
                retiredObjects_.push_back(std::move(completedResult_->pointOfInterestCatalog));
            }
            if (completedResult_->archetypeCatalog) {
                retiredObjects_.push_back(std::move(completedResult_->archetypeCatalog));
            }
        }
        completedResult_.reset();
    }
    wakeCondition_.notify_all();
    completedCondition_.notify_all();
}

void PlanetMapPreparationWorker::cancelPendingLiveRequest() noexcept {
    bool wakeForRetirement = false;
    try {
        const std::lock_guard lock(mutex_);
        if (pendingRequest_.has_value() && !pendingRequest_->immediate &&
            !pendingRequest_->buildOptions.buildAllDiagnosticLayers) {
            if (pendingRequest_->snapshot) {
                retiredObjects_.push_back(std::move(pendingRequest_->snapshot));
                wakeForRetirement = true;
            }
            pendingRequest_.reset();
        }
    } catch (...) {
        return;
    }
    if (wakeForRetirement) {
        wakeCondition_.notify_one();
    }
}

void PlanetMapPreparationWorker::retireObject(std::shared_ptr<const void> object) noexcept {
    if (!object) {
        return;
    }
    bool queued = false;
    try {
        const std::lock_guard lock(mutex_);
        if (!stopRequested_) {
            retiredObjects_.push_back(std::move(object));
            queued = true;
        }
    } catch (...) {
        return;
    }
    if (queued) {
        wakeCondition_.notify_one();
    }
}

} // namespace derivean::application
