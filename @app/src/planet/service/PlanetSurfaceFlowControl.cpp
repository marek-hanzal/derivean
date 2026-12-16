#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "planet/service/PlanetControl.hpp"

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>
#include <thread>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;
using namespace engine::surfaceFlowPatch;

[[nodiscard]] core::WorkQueue* ensureSurfaceFlowWorkQueue(std::unique_ptr<core::WorkQueue>& workQueue) {
    if (!workQueue) {
        workQueue = std::make_unique<core::WorkQueue>(
            std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2U, 1U, 6U));
    }
    return workQueue.get();
}

[[nodiscard]] bool matchesFlowStoreSnapshot(const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot,
                                            const PersistentSurfaceFlowStore& store) {
    return snapshot && snapshot->runIdentity == store.sourceRunIdentity && snapshot->sample &&
           snapshot->sample->matter && snapshot->sample->matter->fields &&
           snapshot->sample->matter->fields->revision == store.sourceMatterRevision;
}

void attachActiveFlowState(PlanetSurfaceFrame& surface, PersistentSurfaceFlowStore& store,
                           const LocalSurfaceFlowPatch* activePatch) {
    const bool hasActiveMobileFlow = activePatch != nullptr && activePatch->hasActiveMobileFlow;
    if (hasActiveMobileFlow && activePatch->quiescentAmbientReference.valid) {
        store.lastAmbientOceanReference = activePatch->quiescentAmbientReference;
    }
    surface.hasActiveSurfaceFlow = hasActiveMobileFlow;
    std::shared_ptr<const LocalSurfaceFlowSnapshot> snapshotToAttach =
        hasActiveMobileFlow
            ? activePatch->snapshot
            : publishAmbientOnlySurfaceFlowSnapshot(store.lastAmbientOceanReference, store.sessionElapsedSeconds,
                                                    store.completedCanonicalSubsteps);
    surface.relief = attachLocalSurfaceFlowSnapshot(surface.relief, std::move(snapshotToAttach));
    if (activePatch != nullptr) {
        surface.localElapsedSeconds = store.sessionElapsedSeconds;
    }
}

} // namespace

bool PlanetControl::surfaceFlowCatchUpPending() const noexcept {
    return surfaceFlowCatchUpWorker_ != nullptr && surfaceFlowCatchUpWorker_->hasPendingWork();
}

void PlanetControl::cancelAsynchronousSurfaceFlowCatchUp() noexcept {
    if (surfaceFlowCatchUpWorker_) {
        surfaceFlowCatchUpWorker_->cancel();
    }
}

bool PlanetControl::pollAsynchronousSurfaceFlowCatchUp() {
    auto completed = surfaceFlowCatchUpWorker_ ? surfaceFlowCatchUpWorker_->takeCompletedCatchUp() : std::nullopt;
    if (!completed || !surface_.active || !surface_.relief || !surfaceFlowStore_ ||
        surfaceFlowStore_->sourceRunIdentity != completed->tileKey.sourceRunIdentity ||
        surfaceFlowStore_->sourceMatterRevision != completed->tileKey.sourceMatterRevision) {
        return false;
    }
    if (preparedSurfaceFlowDomainExceedsSyncTopUpBudget(completed->domain, completed->tileKey,
                                                        surfaceFlowStore_->sessionElapsedSeconds)) {
        if (const auto status = read(); matchesFlowStoreSnapshot(status.snapshot, *surfaceFlowStore_)) {
            auto bundle = archivePreparedSurfaceFlowDomainIntoStore(*surfaceFlowStore_, completed->domain);
            surfaceFlowCatchUpWorker_->requestCatchUp(status.snapshot, completed->tileKey, std::move(bundle),
                                                      surfaceFlowStore_->sessionElapsedSeconds);
        }
        return false;
    }
    auto committed = commitPreparedPersistentSurfaceFlowDomain(*surfaceFlowStore_, std::move(completed->domain),
                                                               ensureSurfaceFlowWorkQueue(surfaceFlowWorkQueue_));
    if (!committed) {
        return false;
    }
    attachActiveFlowState(surface_, *surfaceFlowStore_, *committed);
    if (const auto status = read(); status.snapshot) {
        refreshSurfaceGroundReadings(surface_, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    surface_.surfaceRevision = ++surfaceRevision_;
    prepared_.reset();
    return true;
}

void PlanetControl::refreshLocalSurfaceFlowPatch(const engine::planetRun::Snapshot& snapshot, bool forceReinitialize) {
    if (!surface_.active || !surface_.relief) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 currentDirection = surfaceGroundDirection(surface_.explorer, radiusMeters);
    const std::uint64_t matterRevision = snapshot.sample->matter->fields->revision;
    if (!surfaceFlowStore_) {
        surfaceFlowStore_ = std::make_unique<PersistentSurfaceFlowStore>();
    }
    const bool sessionReset =
        synchronizePersistentSurfaceFlowStoreSession(*surfaceFlowStore_, snapshot.runIdentity, matterRevision);
    if (sessionReset) {
        cancelAsynchronousSurfaceFlowCatchUp();
        surface_.localElapsedSeconds = 0.0;
    }
    if (surfaceFlowCatchUpWorker_) {
        surfaceFlowCatchUpWorker_->updateLatestSessionElapsedSeconds(surfaceFlowStore_->sessionElapsedSeconds);
    }
    static_cast<void>(pollAsynchronousSurfaceFlowCatchUp());
    const bool recentHorizontalMotion =
        hasSurfaceHorizontalMotionTimestamp_ &&
        std::chrono::duration<double>(std::chrono::steady_clock::now() - lastSurfaceHorizontalMotionTimestamp_)
                .count() <= horizontalMotionDecaySeconds;
    const bool shouldDetachFlow = shouldDetachLocalSurfaceFlow(
        activePersistentSurfaceFlowTile(*surfaceFlowStore_) != nullptr, surface_.explorer.flying,
        surface_.explorer.altitudeMeters, lastSurfaceHorizontalSpeedMetersPerSecond_, recentHorizontalMotion);
    if (!forceReinitialize && shouldDetachFlow) {
        cancelAsynchronousSurfaceFlowCatchUp();
        surfaceFlowStore_->activeTileKey.reset();
        attachActiveFlowState(surface_, *surfaceFlowStore_, nullptr);
        return;
    }
    if (!forceReinitialize && !sessionReset &&
        !shouldSwitchPersistentSurfaceFlowTile(*surfaceFlowStore_, currentDirection, radiusMeters, false)) {
        if (const auto* activePatch = activePersistentSurfaceFlowTile(*surfaceFlowStore_)) {
            attachActiveFlowState(surface_, *surfaceFlowStore_, activePatch);
        }
        return;
    }
    const auto targetKey =
        quantizeWorldSurfaceFlowTileKey(snapshot.runIdentity, matterRevision, currentDirection, radiusMeters);
    const double effectiveSessionSeconds = std::max(0.0, surface_.localElapsedSeconds);
    const auto hotIterator = surfaceFlowStore_->tiles.find(targetKey);
    const bool hotCachedAndUpToDate =
        hotIterator != surfaceFlowStore_->tiles.end() &&
        (!hotIterator->second.patch.hasActiveMobileFlow ||
         std::abs(effectiveSessionSeconds - hotIterator->second.patch.localElapsedSeconds) <=
             synchronousCatchUpThresholdSeconds);
    if (hotCachedAndUpToDate || effectiveSessionSeconds <= synchronousCatchUpThresholdSeconds) {
        cancelAsynchronousSurfaceFlowCatchUp();
        auto selected = selectOrAcquirePersistentSurfaceFlowTile(*surfaceFlowStore_, snapshot, currentDirection,
                                                                 effectiveSessionSeconds, forceReinitialize,
                                                                 ensureSurfaceFlowWorkQueue(surfaceFlowWorkQueue_));
        attachActiveFlowState(surface_, *surfaceFlowStore_, selected ? *selected : nullptr);
        return;
    }
    const auto status = read();
    if (!status.snapshot || status.snapshot->runIdentity != snapshot.runIdentity) {
        return;
    }
    if (forceReinitialize) {
        surfaceFlowStore_->activeTileKey.reset();
        attachActiveFlowState(surface_, *surfaceFlowStore_, nullptr);
    }
    surfaceFlowStore_->sessionElapsedSeconds = effectiveSessionSeconds;
    auto archivedBundle = extractArchivedSurfaceFlowDomainBundle(*surfaceFlowStore_, targetKey, radiusMeters);
    std::optional<ArchivedSurfaceFlowDomainBundle> optionalBundle =
        archivedBundle.archivedTiles.empty()
            ? std::nullopt
            : std::optional<ArchivedSurfaceFlowDomainBundle>{std::move(archivedBundle)};
    if (!surfaceFlowCatchUpWorker_) {
        surfaceFlowCatchUpWorker_ = std::make_unique<SurfaceFlowTileCatchUpWorker>();
    }
    surfaceFlowCatchUpWorker_->requestCatchUp(status.snapshot, targetKey, std::move(optionalBundle),
                                              effectiveSessionSeconds);
}

PlanetControl::Result PlanetControl::stepSurfaceLiveTime(double deltaSeconds) {
    if (!surface_.active || surface_.mapOverlayOpen) {
        return std::unexpected("Not in active 3D surface mode.");
    }
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return std::unexpected("Live surface step duration must be finite and positive.");
    }
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto& snapshot = *status.snapshot;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    synchronizeSurfaceWithSnapshot(snapshot);
    const auto startClock = simulation::time::advanceSimulationClock(
        snapshot.sample->time.elapsedSeconds.toSimulationClock(), surface_.localElapsedSeconds);

    lastSurfaceFlowMilliseconds_ = 0.0;
    lastSurfaceCollisionMilliseconds_ = 0.0;
    const bool motionSteppedAlready = std::exchange(surfaceMotionSteppedSinceLiveStep_, false);
    bool needsStationaryAdvance = false;
    if (!surfaceFlowStore_) {
        surface_.localElapsedSeconds += deltaSeconds;
    } else {
        const auto flowStart = std::chrono::steady_clock::now();
        auto stepped = stepActivePersistentSurfaceFlowTile(*surfaceFlowStore_, startClock, deltaSeconds,
                                                           ensureSurfaceFlowWorkQueue(surfaceFlowWorkQueue_));
        lastSurfaceFlowMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flowStart).count();
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        surface_.localElapsedSeconds = surfaceFlowStore_->sessionElapsedSeconds;
        if (surfaceFlowCatchUpWorker_) {
            surfaceFlowCatchUpWorker_->updateLatestSessionElapsedSeconds(surfaceFlowStore_->sessionElapsedSeconds);
        }
        if (const auto* activePatch = activePersistentSurfaceFlowTile(*surfaceFlowStore_);
            activePatch != nullptr && activePatch->hasActiveMobileFlow) {
            const auto previousRelief = surface_.relief;
            attachActiveFlowState(surface_, *surfaceFlowStore_, activePatch);
            if (!surface_.explorer.flying && previousRelief && surface_.relief) {
                reconcileSurfaceSupport(surface_.explorer, radiusMeters, *previousRelief, *surface_.relief);
                needsStationaryAdvance = true;
            }
        } else {
            attachActiveFlowState(surface_, *surfaceFlowStore_, nullptr);
        }
    }
    if (!motionSteppedAlready && !surface_.explorer.flying &&
        (needsStationaryAdvance || hasActiveSurfaceExplorerTransition(surface_.explorer))) {
        if (!surfaceCollision_) {
            surfaceCollision_ = std::make_unique<SurfacePlayerCollision>();
        }
        const auto collisionStart = std::chrono::steady_clock::now();
        advanceSurfaceExplorer(*surfaceCollision_, surface_.explorer, SurfaceMotion{}, radiusMeters,
                               surface_.localGravityMetersPerSecondSquared, maximumSurfaceAltitudeMeters,
                               std::min(deltaSeconds, 0.05), surface_.relief.get());
        lastSurfaceCollisionMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - collisionStart).count();
    }
    refreshSurfaceGroundReadings(surface_, radiusMeters);
    surface_.surfaceRevision = ++surfaceRevision_;
    prepared_.reset();
    return {};
}

} // namespace derivean::application
