#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet/service/PlanetMapPreparationWorker.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <chrono>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::application {
namespace {

struct PrimaryPreparationJobResult {
    std::shared_ptr<const render::world::PlanetSurfaceMap> surfaceMap;
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> pointOfInterestCatalog;
    std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog> archetypeCatalog;
};

[[nodiscard]] PrimaryPreparationJobResult executePrimaryPreparationJob(
    const engine::planetRun::Snapshot& snapshot, std::uint64_t planetSeed,
    const render::world::PlanetSurfaceMapBuildOptions& buildOptions, core::WorkQueue* workQueue) {
    PrimaryPreparationJobResult result{};
    result.surfaceMap = render::world::buildPlanetSurfaceMap(snapshot, workQueue, buildOptions);
    if (buildOptions.buildAllDiagnosticLayers || !buildOptions.fastOrbitalLivePlayback) {
        result.pointOfInterestCatalog =
            std::make_shared<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>(
                engine::planetPointOfInterest::extractPlanetPointsOfInterest(snapshot, planetSeed, true, workQueue));
        if (const auto* columns = snapshot.columns(); columns != nullptr) {
            result.archetypeCatalog = std::make_shared<const engine::terrainArchetypes::PlanetArchetypeCatalog>(
                engine::terrainArchetypes::buildPlanetArchetypeCatalog(*columns, {}, {}, workQueue));
        }
    }
    return result;
}

} // namespace

void PlanetMapPreparationWorker::runWorkerLoop() {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    constexpr auto livePlaybackMinimumInterval = std::chrono::milliseconds(500);
    std::chrono::steady_clock::time_point lastLiveMapCompletionTime{};
    bool hasLastLiveMapCompletion = false;
    std::uint64_t lastLiveMapGeneration = 0U;
    std::uint64_t lastLiveMapRunIdentity = 0U;
    bool lastLiveFastOrbitalPlayback = false;
    engine::camera::OrbitalDiagnosticOverlayMode lastLiveOverlayMode =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    engine::camera::VectorOverlayMode lastLiveVectorOverlayMode = engine::camera::VectorOverlayMode::None;

    const auto resolveLiveThrottleDeadline = [&]() noexcept -> std::optional<std::chrono::steady_clock::time_point> {
        if (!pendingRequest_.has_value() || !hasLastLiveMapCompletion) {
            return std::nullopt;
        }
        const PreparationRequest& candidate = *pendingRequest_;
        if (candidate.immediate || candidate.buildOptions.buildAllDiagnosticLayers ||
            !candidate.buildOptions.fastOrbitalLivePlayback || candidate.generation != lastLiveMapGeneration ||
            candidate.runIdentity != lastLiveMapRunIdentity ||
            candidate.buildOptions.fastOrbitalLivePlayback != lastLiveFastOrbitalPlayback ||
            candidate.buildOptions.activeOverlayMode != lastLiveOverlayMode ||
            candidate.buildOptions.activeVectorOverlayMode != lastLiveVectorOverlayMode) {
            return std::nullopt;
        }
        const auto earliestNextTime = lastLiveMapCompletionTime + livePlaybackMinimumInterval;
        if (std::chrono::steady_clock::now() >= earliestNextTime) {
            return std::nullopt;
        }
        return earliestNextTime;
    };

    std::vector<std::shared_ptr<const void>> retiredBatch;
    retiredBatch.reserve(16U);
    for (;;) {
        PreparationRequest request{};
        {
            std::unique_lock lock(mutex_);
            if (stopRequested_) {
                retiredBatch.swap(retiredObjects_);
                auto remainingPending = std::move(pendingRequest_);
                auto remainingCompleted = std::move(completedResult_);
                pendingRequest_.reset();
                completedResult_.reset();
                lock.unlock();
                retiredBatch.clear();
                remainingPending.reset();
                remainingCompleted.reset();
                return;
            }
            if (!retiredObjects_.empty()) {
                retiredBatch.swap(retiredObjects_);
                lock.unlock();
                retiredBatch.clear();
                continue;
            }
            if (pendingRequest_.has_value()) {
                if (const auto throttleDeadline = resolveLiveThrottleDeadline(); throttleDeadline.has_value()) {
                    // Coalesce live Deep-Time preview rebuilds at <= 2 Hz while waking immediately on pause,
                    // overlay or relief-mode upgrades, waitForExact, run reset, object retirement, or shutdown.
                    wakeCondition_.wait_until(lock, *throttleDeadline, [&]() noexcept {
                        return stopRequested_ || !retiredObjects_.empty() || !pendingRequest_.has_value() ||
                               !resolveLiveThrottleDeadline().has_value();
                    });
                    continue;
                }
            } else {
                wakeCondition_.wait(lock, [&]() noexcept {
                    return stopRequested_ || !retiredObjects_.empty() || pendingRequest_.has_value();
                });
                continue;
            }
            request = std::move(*pendingRequest_);
            pendingRequest_.reset();
            busy_ = true;
            activeGeneration_ = request.generation;
            activeRunIdentity_ = request.runIdentity;
            activeRevision_ = request.revision;
            activeBuildOptions_ = request.buildOptions;
        }

        PrimaryPreparationJobResult primary{};
        const bool buildPointsOfInterestNow =
            request.buildOptions.buildAllDiagnosticLayers || !request.buildOptions.fastOrbitalLivePlayback;
        // Run live-stepping orbital maps strictly on this single Utility worker thread so PlanetRun keeps all P-cores;
        // paused full-relief builds lease the shared Utility WorkQueue without spawning a competing thread pool.
        if (request.snapshot) {
            DERIVEAN_PROFILE_SCOPE("PlanetMapPreparation");
            engine::workerPool::SharedUtilityWorkQueueLease utilityWorkQueueLease{};
            if (buildPointsOfInterestNow) {
                utilityWorkQueueLease = engine::workerPool::tryAcquireSharedUtilityWorkQueueLease();
            }
            primary = executePrimaryPreparationJob(*request.snapshot, request.planetSeed, request.buildOptions,
                                                   utilityWorkQueueLease.workQueue());
        }

        if (request.buildOptions.fastOrbitalLivePlayback && !request.buildOptions.buildAllDiagnosticLayers &&
            !request.immediate) {
            lastLiveMapCompletionTime = std::chrono::steady_clock::now();
            hasLastLiveMapCompletion = true;
            lastLiveMapGeneration = request.generation;
            lastLiveMapRunIdentity = request.runIdentity;
            lastLiveFastOrbitalPlayback = request.buildOptions.fastOrbitalLivePlayback;
            lastLiveOverlayMode = request.buildOptions.activeOverlayMode;
            lastLiveVectorOverlayMode = request.buildOptions.activeVectorOverlayMode;
        } else {
            hasLastLiveMapCompletion = false;
        }

        std::optional<CompletedPreparation> supersededCompleted;
        {
            const std::lock_guard lock(mutex_);
            busy_ = false;
            if (!stopRequested_ && request.generation == generation_) {
                std::uint64_t pointOfInterestRevision =
                    (buildPointsOfInterestNow && primary.pointOfInterestCatalog) ? request.revision : 0U;
                std::uint64_t archetypeCatalogRevision =
                    (buildPointsOfInterestNow && primary.archetypeCatalog) ? request.revision : 0U;
                if (!buildPointsOfInterestNow && completedResult_.has_value() &&
                    completedResult_->generation == request.generation &&
                    completedResult_->runIdentity == request.runIdentity) {
                    primary.pointOfInterestCatalog = completedResult_->pointOfInterestCatalog;
                    pointOfInterestRevision = completedResult_->pointOfInterestRevision;
                    primary.archetypeCatalog = completedResult_->archetypeCatalog;
                    archetypeCatalogRevision = completedResult_->archetypeCatalogRevision;
                }
                supersededCompleted = std::move(completedResult_);
                completedResult_ = CompletedPreparation{
                    .generation = request.generation,
                    .runIdentity = request.runIdentity,
                    .revision = request.revision,
                    .pointOfInterestRevision = pointOfInterestRevision,
                    .archetypeCatalogRevision = archetypeCatalogRevision,
                    .publicationSerial = nextPublicationSerial_++,
                    .surfaceMap = std::move(primary.surfaceMap),
                    .pointOfInterestCatalog = std::move(primary.pointOfInterestCatalog),
                    .archetypeCatalog = std::move(primary.archetypeCatalog),
                };
            }
        }
        supersededCompleted.reset();
        completedCondition_.notify_all();
    }
}

} // namespace derivean::application
