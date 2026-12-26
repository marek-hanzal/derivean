#include "planet/service/PlanetMapPreparationWorker.hpp"

#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include <algorithm>
#include <utility>

namespace derivean::application {
namespace {

[[nodiscard]] std::size_t computePreparationWorkerThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 4U, 1U, 2U);
}

[[nodiscard]] bool completedSatisfiesBuildOptions(
    const render::world::PlanetSurfaceMap* surfaceMap,
    const render::world::PlanetSurfaceMapBuildOptions& required) noexcept {
    if (surfaceMap == nullptr) {
        return false;
    }
    const bool requireFullRelief = render::world::buildOptionsRequireFullProcessRelief(required);
    if (requireFullRelief && !surfaceMap->hasFullProcessRelief) {
        return false;
    }
    if (required.buildAllDiagnosticLayers) {
        return surfaceMap->allDiagnosticLayersBuilt;
    }
    return render::world::isPlanetSurfaceMapViewReady(*surfaceMap, required.activeOverlayMode,
                                                      required.activeVectorOverlayMode, requireFullRelief);
}

[[nodiscard]] bool requestSatisfiesBuildOptions(const render::world::PlanetSurfaceMapBuildOptions& candidate,
                                                const render::world::PlanetSurfaceMapBuildOptions& required) noexcept {
    if (render::world::buildOptionsRequireFullProcessRelief(required) &&
        !render::world::buildOptionsRequireFullProcessRelief(candidate)) {
        return false;
    }
    if (candidate.buildAllDiagnosticLayers) {
        return true;
    }
    if (required.buildAllDiagnosticLayers) {
        return false;
    }
    return candidate.activeOverlayMode == required.activeOverlayMode &&
           candidate.activeVectorOverlayMode == required.activeVectorOverlayMode;
}

} // namespace

PlanetMapPreparationWorker::PlanetMapPreparationWorker()
    : preparationWorkQueue_(std::make_unique<core::WorkQueue>(computePreparationWorkerThreadCount(),
                                                              core::threading::ThreadQualityOfService::Utility)),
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
    std::uint64_t& pointOfInterestRevisionOut) {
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
    std::uint64_t* publicationSerialOut, const render::world::PlanetSurfaceMapBuildOptions& buildOptions) {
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
        if (publicationSerialOut != nullptr) {
            *publicationSerialOut = completedResult_->publicationSerial;
        }
    }
}

void PlanetMapPreparationWorker::cancelAndReset() {
    {
        const std::lock_guard lock(mutex_);
        ++generation_;
        pendingRequest_.reset();
        completedResult_.reset();
    }
    wakeCondition_.notify_all();
    completedCondition_.notify_all();
}

} // namespace derivean::application
