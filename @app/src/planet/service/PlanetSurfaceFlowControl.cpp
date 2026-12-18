// Cohesive PlanetControl local surface-flow controller (364 lines): manages synchronous/asynchronous tile
// acquisition, proactive walk-handoff prefetch, non-cancelling domain promotion, and live surface stepping.
#include "planet/fn/DetectNearbyMoltenPlanetarySurface.hpp"
#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "planet/service/PlanetControl.hpp"

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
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
                           const LocalSurfaceFlowPatch* activePatch, double planetRadiusMeters) {
    const bool hasActiveLiveFlow = activePatch != nullptr &&
                                   (activePatch->hasActiveMobileFlow || activePatch->hasActiveNeighborhoodFlow) &&
                                   activePatch->snapshot != nullptr && !activePatch->snapshot->ambientOnly;
    if (activePatch != nullptr && activePatch->hasActiveMobileFlow && activePatch->quiescentAmbientReference.valid) {
        store.lastAmbientOceanReference = activePatch->quiescentAmbientReference;
    }
    surface.hasActiveSurfaceFlow = hasActiveLiveFlow;
    std::shared_ptr<const LocalSurfaceFlowSnapshot> snapshotToAttach{};
    if (hasActiveLiveFlow) {
        snapshotToAttach = activePatch->snapshot;
    } else if (store.lastAmbientOceanReference.valid &&
               hasNearbyMoltenPlanetarySurface(
                   surface.relief.get(), surface.explorer, planetRadiusMeters,
                   store.lastAmbientOceanReference.referenceCell.solidusTemperatureKelvin)) {
        snapshotToAttach = publishAmbientOnlySurfaceFlowSnapshot(
            store.lastAmbientOceanReference, store.sessionElapsedSeconds, store.completedCanonicalSubsteps);
    }
    surface.relief = attachLocalSurfaceFlowSnapshot(surface.relief, std::move(snapshotToAttach));
    if (activePatch != nullptr) {
        surface.localElapsedSeconds = store.sessionElapsedSeconds;
    }
}

[[nodiscard]] glm::dvec3 computeMovementTangentDirectionUnit(const SurfaceExplorer& explorer,
                                                             glm::dvec3 currentDirectionUnit,
                                                             bool recentHorizontalMotion,
                                                             double& observedSpeedMetersPerSecondOut) noexcept {
    observedSpeedMetersPerSecondOut = 0.0;
    if (!recentHorizontalMotion) {
        return {0.0, 0.0, 0.0};
    }
    const glm::dvec2 chartVelocity = explorer.flying ? explorer.lastObservedFlightVelocityMetersPerSecond
                                                     : explorer.horizontalVelocityMetersPerSecond;
    const double speed = glm::length(chartVelocity);
    if (!std::isfinite(speed) || !(speed > 0.25)) {
        return {0.0, 0.0, 0.0};
    }
    observedSpeedMetersPerSecondOut = speed;
    const glm::dvec3 tangentVelocity = explorer.east * chartVelocity.x + explorer.south * chartVelocity.y;
    const glm::dvec3 projected =
        tangentVelocity - glm::dot(tangentVelocity, currentDirectionUnit) * currentDirectionUnit;
    const double projectedLength = glm::length(projected);
    return (std::isfinite(projectedLength) && projectedLength > 1.0e-6) ? (projected / projectedLength)
                                                                        : glm::dvec3{0.0, 0.0, 0.0};
}

[[nodiscard]] std::optional<ArchivedSurfaceFlowDomainBundle> extractOptionalArchivedBundle(
    const PersistentSurfaceFlowStore& store, const WorldSurfaceFlowTileKey& targetKey, double radiusMeters) {
    auto bundle = extractArchivedSurfaceFlowDomainBundle(store, targetKey, radiusMeters);
    return bundle.archivedTiles.empty() ? std::nullopt
                                        : std::optional<ArchivedSurfaceFlowDomainBundle>{std::move(bundle)};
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
            if (auto bundle = archivePreparedSurfaceFlowDomainIntoStore(*surfaceFlowStore_, completed->domain);
                bundle) {
                surfaceFlowCatchUpWorker_->requestCatchUp(status.snapshot, completed->tileKey, std::move(*bundle),
                                                          surfaceFlowStore_->sessionElapsedSeconds, false);
            }
        }
        return false;
    }
    const auto status = read();
    auto committed = commitPreparedPersistentSurfaceFlowDomain(*surfaceFlowStore_, std::move(completed->domain),
                                                               ensureSurfaceFlowWorkQueue(surfaceFlowWorkQueue_),
                                                               status.snapshot.get());
    if (!committed) {
        return false;
    }
    const double radiusMeters = status.snapshot ? status.snapshot->reference.meanSurfaceRadiusMeters : 0.0;
    attachActiveFlowState(surface_, *surfaceFlowStore_, *committed, radiusMeters);
    if (status.snapshot) {
        refreshSurfaceGroundReadings(surface_, radiusMeters);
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
    const glm::dvec2 observedChartVelocity = surface_.explorer.flying
                                                 ? surface_.explorer.lastObservedFlightVelocityMetersPerSecond
                                                 : surface_.explorer.horizontalVelocityMetersPerSecond;
    const double instantaneousHorizontalSpeedMetersPerSecond =
        std::isfinite(observedChartVelocity.x) && std::isfinite(observedChartVelocity.y)
            ? glm::length(observedChartVelocity)
            : 0.0;
    const double effectiveDetachHorizontalSpeedMetersPerSecond =
        recentHorizontalMotion
            ? std::min(lastSurfaceHorizontalSpeedMetersPerSecond_, instantaneousHorizontalSpeedMetersPerSecond)
            : 0.0;
    const bool shouldDetachFlow = shouldDetachLocalSurfaceFlow(
        activePersistentSurfaceFlowTile(*surfaceFlowStore_) != nullptr, surface_.explorer.flying,
        surface_.explorer.altitudeMeters, effectiveDetachHorizontalSpeedMetersPerSecond, recentHorizontalMotion);
    if (!forceReinitialize && shouldDetachFlow) {
        cancelAsynchronousSurfaceFlowCatchUp();
        surfaceFlowStore_->activeTileKey.reset();
        attachActiveFlowState(surface_, *surfaceFlowStore_, nullptr, radiusMeters);
        return;
    }

    const bool needsTileSwitch =
        forceReinitialize || sessionReset ||
        shouldSwitchPersistentSurfaceFlowTile(*surfaceFlowStore_, currentDirection, radiusMeters, false);
    if (needsTileSwitch) {
        const auto targetKey =
            quantizeWorldSurfaceFlowTileKey(snapshot.runIdentity, matterRevision, currentDirection, radiusMeters);
        const auto targetDomainKey = canonicalDomainIdentityKey(targetKey, radiusMeters);
        const double effectiveSessionSeconds = std::max(0.0, surface_.localElapsedSeconds);
        const bool hotCachedAndUpToDate =
            isTileHotAndUpToDateInStore(*surfaceFlowStore_, targetKey, effectiveSessionSeconds);
        if (hotCachedAndUpToDate || effectiveSessionSeconds <= synchronousCatchUpThresholdSeconds) {
            if (forceReinitialize || sessionReset) {
                cancelAsynchronousSurfaceFlowCatchUp();
            } else if (surfaceFlowCatchUpWorker_) {
                surfaceFlowCatchUpWorker_->cancelIfDomainMatches(targetDomainKey);
            }
            auto selected = selectOrAcquirePersistentSurfaceFlowTile(*surfaceFlowStore_, snapshot, currentDirection,
                                                                     effectiveSessionSeconds, forceReinitialize,
                                                                     ensureSurfaceFlowWorkQueue(surfaceFlowWorkQueue_));
            attachActiveFlowState(surface_, *surfaceFlowStore_, selected ? *selected : nullptr, radiusMeters);
        } else {
            surfaceFlowStore_->sessionElapsedSeconds = effectiveSessionSeconds;
            bool promotedReadyPrefetch = false;
            if (surfaceFlowCatchUpWorker_) {
                if (auto readyDomain =
                        surfaceFlowCatchUpWorker_->takeCompletedCatchUpForDomain(targetDomainKey, targetKey);
                    readyDomain) {
                    if (!preparedSurfaceFlowDomainExceedsSyncTopUpBudget(readyDomain->domain, targetKey,
                                                                         effectiveSessionSeconds)) {
                        if (auto committed = commitPreparedPersistentSurfaceFlowDomain(
                                *surfaceFlowStore_, std::move(readyDomain->domain),
                                ensureSurfaceFlowWorkQueue(surfaceFlowWorkQueue_), &snapshot);
                            committed) {
                            attachActiveFlowState(surface_, *surfaceFlowStore_, *committed, radiusMeters);
                            refreshSurfaceGroundReadings(surface_, radiusMeters);
                            surface_.surfaceRevision = ++surfaceRevision_;
                            prepared_.reset();
                            promotedReadyPrefetch = true;
                        }
                    } else if (const auto status = read();
                               matchesFlowStoreSnapshot(status.snapshot, *surfaceFlowStore_)) {
                        if (auto bundle =
                                archivePreparedSurfaceFlowDomainIntoStore(*surfaceFlowStore_, readyDomain->domain);
                            bundle) {
                            surfaceFlowCatchUpWorker_->requestCatchUp(status.snapshot, targetKey, std::move(*bundle),
                                                                      effectiveSessionSeconds, false);
                            promotedReadyPrefetch = true;
                        }
                    }
                }
            }
            if (!promotedReadyPrefetch) {
                const auto status = read();
                if (!status.snapshot || status.snapshot->runIdentity != snapshot.runIdentity) {
                    return;
                }
                if (forceReinitialize) {
                    surfaceFlowStore_->activeTileKey.reset();
                    attachActiveFlowState(surface_, *surfaceFlowStore_, nullptr, radiusMeters);
                }
                auto optionalBundle = extractOptionalArchivedBundle(*surfaceFlowStore_, targetKey, radiusMeters);
                if (!surfaceFlowCatchUpWorker_) {
                    surfaceFlowCatchUpWorker_ = std::make_unique<SurfaceFlowTileCatchUpWorker>();
                }
                surfaceFlowCatchUpWorker_->requestCatchUp(status.snapshot, targetKey, std::move(optionalBundle),
                                                          effectiveSessionSeconds, false);
                return;
            }
        }
    } else if (const auto* activePatch = activePersistentSurfaceFlowTile(*surfaceFlowStore_)) {
        attachActiveFlowState(surface_, *surfaceFlowStore_, activePatch, radiusMeters);
    }

    if (forceReinitialize) {
        return;
    }
    double chartSpeedMetersPerSecond = 0.0;
    const glm::dvec3 movementTangentUnit = computeMovementTangentDirectionUnit(
        surface_.explorer, currentDirection, recentHorizontalMotion, chartSpeedMetersPerSecond);
    const double effectiveSpeedMetersPerSecond =
        recentHorizontalMotion ? std::max(lastSurfaceHorizontalSpeedMetersPerSecond_, chartSpeedMetersPerSecond) : 0.0;
    const auto prefetchDecision = evaluateProactiveSurfaceFlowPrefetch(
        *surfaceFlowStore_, currentDirection, movementTangentUnit, effectiveSpeedMetersPerSecond, radiusMeters);
    if (prefetchDecision.shouldRequestPrefetch) {
        if (const auto status = read(); matchesFlowStoreSnapshot(status.snapshot, *surfaceFlowStore_)) {
            auto optionalBundle =
                extractOptionalArchivedBundle(*surfaceFlowStore_, prefetchDecision.targetTileKey, radiusMeters);
            if (!surfaceFlowCatchUpWorker_) {
                surfaceFlowCatchUpWorker_ = std::make_unique<SurfaceFlowTileCatchUpWorker>();
            }
            surfaceFlowCatchUpWorker_->requestCatchUp(status.snapshot, prefetchDecision.targetTileKey,
                                                      std::move(optionalBundle),
                                                      surfaceFlowStore_->sessionElapsedSeconds, true);
        }
    }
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
            activePatch != nullptr && (activePatch->hasActiveMobileFlow || activePatch->hasActiveNeighborhoodFlow)) {
            const auto previousRelief = surface_.relief;
            attachActiveFlowState(surface_, *surfaceFlowStore_, activePatch, radiusMeters);
            if (!surface_.explorer.flying && previousRelief && surface_.relief) {
                reconcileSurfaceSupport(surface_.explorer, radiusMeters, *previousRelief, *surface_.relief);
                needsStationaryAdvance = true;
            }
        } else {
            attachActiveFlowState(surface_, *surfaceFlowStore_, nullptr, radiusMeters);
        }
    }
    bool bolideCraterExcavated = false;
    if (auto bolideStepped = advanceLiveBolideStateForStep(snapshot, deltaSeconds, bolideCraterExcavated);
        !bolideStepped) {
        return bolideStepped;
    }
    bool seismicTerrainChanged = false;
    if (auto seismicStepped = advanceLiveSeismicStateForStep(snapshot, deltaSeconds, seismicTerrainChanged);
        !seismicStepped) {
        return seismicStepped;
    }
    if (bolideCraterExcavated || seismicTerrainChanged) {
        needsStationaryAdvance = true;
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
