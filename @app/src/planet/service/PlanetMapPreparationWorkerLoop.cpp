#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet/service/PlanetMapPreparationWorker.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <chrono>
#include <memory>
#include <utility>

namespace derivean::application {
namespace {

struct PrimaryPreparationJobResult {
    std::shared_ptr<const render::world::PlanetSurfaceMap> surfaceMap;
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> pointOfInterestCatalog;
};

[[nodiscard]] PrimaryPreparationJobResult executePrimaryPreparationJob(
    const engine::planetRun::Snapshot& snapshot, std::uint64_t planetSeed,
    const render::world::PlanetSurfaceMapBuildOptions& buildOptions, core::WorkQueue* workQueue) {
    PrimaryPreparationJobResult result{};
    result.surfaceMap = render::world::buildPlanetSurfaceMap(snapshot, workQueue, buildOptions);
    if (buildOptions.buildAllDiagnosticLayers) {
        result.pointOfInterestCatalog =
            std::make_shared<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>(
                engine::planetPointOfInterest::extractPlanetPointsOfInterest(snapshot, planetSeed, false, workQueue));
    }
    return result;
}

template <typename CancelPredicate>
[[nodiscard]] PrimaryPreparationJobResult executeRefinementPreparationJob(
    const engine::planetRun::Snapshot& snapshot, std::uint64_t planetSeed,
    const render::world::PlanetSurfaceMapBuildOptions& buildOptions, core::WorkQueue* workQueue,
    const CancelPredicate& shouldCancel) {
    PrimaryPreparationJobResult result{};
    if (!buildOptions.buildAllDiagnosticLayers && !shouldCancel()) {
        result.surfaceMap = render::world::buildPlanetSurfaceMap(
            snapshot, workQueue, render::world::PlanetSurfaceMapBuildOptions{.buildAllDiagnosticLayers = true},
            shouldCancel);
    }
    if (!shouldCancel()) {
        result.pointOfInterestCatalog =
            std::make_shared<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>(
                engine::planetPointOfInterest::extractPlanetPointsOfInterest(snapshot, planetSeed, true, workQueue,
                                                                             shouldCancel));
    }
    return result;
}

} // namespace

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
                auto refined =
                    executeRefinementPreparationJob(*request.snapshot, request.planetSeed, request.buildOptions,
                                                    preparationWorkQueue_.get(), shouldCancelRefinement);
                const std::lock_guard lock(mutex_);
                refining_ = false;
                if (!stopRequested_ && !pendingRequest_.has_value() && request.generation == generation_ &&
                    completedResult_.has_value() && completedResult_->generation == request.generation &&
                    completedResult_->runIdentity == request.runIdentity &&
                    completedResult_->revision == request.revision) {
                    if (refined.surfaceMap) {
                        completedResult_->surfaceMap = std::move(refined.surfaceMap);
                    }
                    if (refined.pointOfInterestCatalog) {
                        completedResult_->pointOfInterestCatalog = std::move(refined.pointOfInterestCatalog);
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

        PrimaryPreparationJobResult primary{};
        const bool buildPointsOfInterestNow = request.buildOptions.buildAllDiagnosticLayers;
        if (request.snapshot) {
            primary = executePrimaryPreparationJob(*request.snapshot, request.planetSeed, request.buildOptions,
                                                   preparationWorkQueue_.get());
        }

        {
            const std::lock_guard lock(mutex_);
            busy_ = false;
            if (!stopRequested_ && request.generation == generation_) {
                if (!buildPointsOfInterestNow && completedResult_.has_value() &&
                    completedResult_->generation == request.generation &&
                    completedResult_->runIdentity == request.runIdentity) {
                    primary.pointOfInterestCatalog = completedResult_->pointOfInterestCatalog;
                }
                completedResult_ = CompletedPreparation{
                    .generation = request.generation,
                    .runIdentity = request.runIdentity,
                    .revision = request.revision,
                    .publicationSerial = nextPublicationSerial_++,
                    .surfaceMap = std::move(primary.surfaceMap),
                    .pointOfInterestCatalog = std::move(primary.pointOfInterestCatalog),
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
