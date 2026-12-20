// Cohesive background planet map & POI preparation worker (~315 lines): manages PerformanceCore-QoS Phase-A
// active-layer map generation, cancellable Phase-B idle full-layer + Stage-C POI refinement, and monotonic publication
// notifications.
#include "planet/service/PlanetMapPreparationWorker.hpp"

#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <algorithm>
#include <chrono>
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
    if (required.buildAllDiagnosticLayers) {
        return surfaceMap->allDiagnosticLayersBuilt;
    }
    return render::world::isPlanetSurfaceMapViewReady(*surfaceMap, required.activeOverlayMode,
                                                      required.activeVectorOverlayMode);
}

[[nodiscard]] bool requestSatisfiesBuildOptions(const render::world::PlanetSurfaceMapBuildOptions& candidate,
                                                const render::world::PlanetSurfaceMapBuildOptions& required) noexcept {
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
    : preparationWorkQueue_(std::make_unique<core::WorkQueue>(
          computePreparationWorkerThreadCount(), core::threading::ThreadQualityOfService::PerformanceCore)),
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
    if (!snapshot) {
        return;
    }
    {
        const std::lock_guard lock(mutex_);
        if (stopRequested_) {
            return;
        }
        if (completedResult_.has_value() && completedResult_->generation == generation_ &&
            completedResult_->runIdentity == runIdentity && completedResult_->revision == revision &&
            completedSatisfiesBuildOptions(completedResult_->surfaceMap.get(), buildOptions)) {
            return;
        }
        if (busy_ && activeRunIdentity_ == runIdentity && activeRevision_ == revision &&
            requestSatisfiesBuildOptions(activeBuildOptions_, buildOptions) &&
            (!pendingRequest_.has_value() ||
             (pendingRequest_->runIdentity == runIdentity && pendingRequest_->revision == revision &&
              requestSatisfiesBuildOptions(pendingRequest_->buildOptions, buildOptions)))) {
            return;
        }
        if (pendingRequest_.has_value() && pendingRequest_->generation == generation_ &&
            pendingRequest_->runIdentity == runIdentity && pendingRequest_->revision == revision &&
            requestSatisfiesBuildOptions(pendingRequest_->buildOptions, buildOptions)) {
            return;
        }
        pendingRequest_ = PreparationRequest{
            .generation = generation_,
            .runIdentity = runIdentity,
            .revision = revision,
            .planetSeed = planetSeed,
            .snapshot = std::move(snapshot),
            .buildOptions = buildOptions,
        };
    }
    wakeCondition_.notify_one();
}

bool PlanetMapPreparationWorker::pollCompleted(
    std::uint64_t runIdentity, std::uint64_t& revisionOut, std::uint64_t& publicationSerialOut,
    std::shared_ptr<const render::world::PlanetSurfaceMap>& surfaceMapOut,
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>& catalogOut) {
    const std::lock_guard lock(mutex_);
    if (!completedResult_.has_value() || completedResult_->generation != generation_ ||
        completedResult_->runIdentity != runIdentity) {
        return false;
    }
    revisionOut = completedResult_->revision;
    publicationSerialOut = completedResult_->publicationSerial;
    surfaceMapOut = completedResult_->surfaceMap;
    catalogOut = completedResult_->pointOfInterestCatalog;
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
    return busy_ || refining_ || pendingRequest_.has_value();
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
    requestLatest(runIdentity, revision, planetSeed, std::move(snapshot), buildOptions);
    std::unique_lock lock(mutex_);
    const std::uint64_t expectedGeneration = generation_;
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

void PlanetMapPreparationWorker::runWorkerLoop() {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::PerformanceCore);
    std::optional<PreparationRequest> pendingRefinementRequest;
    for (;;) {
        PreparationRequest request{};
        bool runRefinementPass = false;
        {
            std::unique_lock lock(mutex_);
            if (pendingRefinementRequest.has_value() &&
                (pendingRefinementRequest->generation != generation_ || pendingRequest_.has_value())) {
                pendingRefinementRequest.reset();
            }
            if (pendingRefinementRequest.has_value()) {
                // Defer background full-layer + POI refinement briefly after playback settles so live map updates stay
                // fluid on every Deep-Time step without waiting for POI label extraction.
                constexpr auto refinementIdleDelay = std::chrono::milliseconds(400);
                wakeCondition_.wait_for(lock, refinementIdleDelay, [&]() noexcept {
                    return stopRequested_ || pendingRequest_.has_value() ||
                           pendingRefinementRequest->generation != generation_;
                });
            } else {
                wakeCondition_.wait(lock, [&]() noexcept {
                    return stopRequested_ || pendingRequest_.has_value();
                });
            }
            if (stopRequested_) {
                return;
            }
            if (pendingRequest_.has_value()) {
                pendingRefinementRequest.reset();
                request = std::move(*pendingRequest_);
                pendingRequest_.reset();
                busy_ = true;
                activeRunIdentity_ = request.runIdentity;
                activeRevision_ = request.revision;
                activeBuildOptions_ = request.buildOptions;
            } else if (pendingRefinementRequest.has_value()) {
                if (pendingRefinementRequest->generation != generation_) {
                    pendingRefinementRequest.reset();
                    continue;
                }
                request = std::move(*pendingRefinementRequest);
                pendingRefinementRequest.reset();
                refining_ = true;
                runRefinementPass = true;
            } else {
                continue;
            }
        }

        if (runRefinementPass) {
            if (request.snapshot) {
                const auto shouldCancelRefinement = [&]() noexcept {
                    const std::lock_guard lock(mutex_);
                    return stopRequested_ || pendingRequest_.has_value() || request.generation != generation_;
                };
                std::shared_ptr<const render::world::PlanetSurfaceMap> upgradedSurfaceMap;
                if (!request.buildOptions.buildAllDiagnosticLayers && !shouldCancelRefinement()) {
                    upgradedSurfaceMap = render::world::buildPlanetSurfaceMap(
                        *request.snapshot, preparationWorkQueue_.get(),
                        render::world::PlanetSurfaceMapBuildOptions{.buildAllDiagnosticLayers = true},
                        shouldCancelRefinement);
                }
                std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> refinedCatalog;
                if (!shouldCancelRefinement()) {
                    refinedCatalog =
                        std::make_shared<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>(
                            engine::planetPointOfInterest::extractPlanetPointsOfInterest(
                                *request.snapshot, request.planetSeed, true, preparationWorkQueue_.get(),
                                shouldCancelRefinement));
                }
                const std::lock_guard lock(mutex_);
                refining_ = false;
                if (!stopRequested_ && !pendingRequest_.has_value() && request.generation == generation_ &&
                    completedResult_.has_value() && completedResult_->generation == request.generation &&
                    completedResult_->runIdentity == request.runIdentity &&
                    completedResult_->revision == request.revision) {
                    if (upgradedSurfaceMap) {
                        completedResult_->surfaceMap = std::move(upgradedSurfaceMap);
                    }
                    if (refinedCatalog) {
                        completedResult_->pointOfInterestCatalog = std::move(refinedCatalog);
                    }
                    completedResult_->publicationSerial = nextPublicationSerial_++;
                }
            } else {
                const std::lock_guard lock(mutex_);
                refining_ = false;
            }
            completedCondition_.notify_all();
            continue;
        }

        std::shared_ptr<const render::world::PlanetSurfaceMap> builtSurfaceMap;
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> builtCatalog;
        const bool buildPointsOfInterestNow = request.buildOptions.buildAllDiagnosticLayers;
        if (request.snapshot) {
            builtSurfaceMap = render::world::buildPlanetSurfaceMap(*request.snapshot, preparationWorkQueue_.get(),
                                                                   request.buildOptions);
            if (buildPointsOfInterestNow) {
                builtCatalog = std::make_shared<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>(
                    engine::planetPointOfInterest::extractPlanetPointsOfInterest(*request.snapshot, request.planetSeed,
                                                                                 false, preparationWorkQueue_.get()));
            }
        }

        {
            const std::lock_guard lock(mutex_);
            busy_ = false;
            if (!stopRequested_ && request.generation == generation_) {
                if (!buildPointsOfInterestNow && completedResult_.has_value() &&
                    completedResult_->generation == request.generation &&
                    completedResult_->runIdentity == request.runIdentity) {
                    builtCatalog = completedResult_->pointOfInterestCatalog;
                }
                completedResult_ = CompletedPreparation{
                    .generation = request.generation,
                    .runIdentity = request.runIdentity,
                    .revision = request.revision,
                    .publicationSerial = nextPublicationSerial_++,
                    .surfaceMap = std::move(builtSurfaceMap),
                    .pointOfInterestCatalog = std::move(builtCatalog),
                };
                if (!pendingRequest_.has_value() && request.snapshot &&
                    !request.buildOptions.buildAllDiagnosticLayers) {
                    pendingRefinementRequest = std::move(request);
                }
            }
        }
        completedCondition_.notify_all();
    }
}

} // namespace derivean::application
