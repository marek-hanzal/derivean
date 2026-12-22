#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <memory>
#include <optional>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;
using namespace engine::surfaceFlowPatch;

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

void PlanetControl::refreshLocalSurfaceFlowPatch(const engine::planetRun::Snapshot& snapshot, bool forceReinitialize) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active || !surface.relief) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 currentDirection = surfaceGroundDirection(surface.explorer, radiusMeters);
    const std::uint64_t matterRevision = snapshot.revision();
    if (!surfaceFlow_.store) {
        surfaceFlow_.store = std::make_unique<PersistentSurfaceFlowStore>();
    }
    const bool sessionReset =
        synchronizePersistentSurfaceFlowStoreSession(*surfaceFlow_.store, snapshot.runIdentity, matterRevision);
    if (sessionReset) {
        cancelAsynchronousSurfaceFlowCatchUp();
        surface.localElapsedSeconds = 0.0;
    }
    if (surfaceFlow_.catchUpWorker) {
        surfaceFlow_.catchUpWorker->updateLatestSessionElapsedSeconds(surfaceFlow_.store->sessionElapsedSeconds);
    }
    static_cast<void>(pollAsynchronousSurfaceFlowCatchUp());
    const bool recentHorizontalMotion =
        surfaceSession_.hasHorizontalMotionTimestamp &&
        std::chrono::duration<double>(std::chrono::steady_clock::now() - surfaceSession_.lastHorizontalMotionTimestamp)
                .count() <= horizontalMotionDecaySeconds;
    const glm::dvec2 observedChartVelocity = surface.explorer.flying
                                                 ? surface.explorer.lastObservedFlightVelocityMetersPerSecond
                                                 : surface.explorer.horizontalVelocityMetersPerSecond;
    const double instantaneousHorizontalSpeedMetersPerSecond =
        std::isfinite(observedChartVelocity.x) && std::isfinite(observedChartVelocity.y)
            ? glm::length(observedChartVelocity)
            : 0.0;
    const double effectiveDetachHorizontalSpeedMetersPerSecond =
        recentHorizontalMotion
            ? std::min(surfaceSession_.lastHorizontalSpeedMetersPerSecond, instantaneousHorizontalSpeedMetersPerSecond)
            : 0.0;
    const bool shouldDetachFlow = shouldDetachLocalSurfaceFlow(
        activePersistentSurfaceFlowTile(*surfaceFlow_.store) != nullptr, surface.explorer.flying,
        surface.explorer.altitudeMeters, effectiveDetachHorizontalSpeedMetersPerSecond, recentHorizontalMotion);
    if (!forceReinitialize && shouldDetachFlow) {
        cancelAsynchronousSurfaceFlowCatchUp();
        surfaceFlow_.store->activeTileKey.reset();
        attachActiveFlowState(surface, *surfaceFlow_.store, nullptr, radiusMeters);
        return;
    }

    const bool needsTileSwitch =
        forceReinitialize || sessionReset ||
        shouldSwitchPersistentSurfaceFlowTile(*surfaceFlow_.store, currentDirection, radiusMeters, false);
    if (needsTileSwitch) {
        const auto targetKey =
            quantizeWorldSurfaceFlowTileKey(snapshot.runIdentity, matterRevision, currentDirection, radiusMeters);
        const auto targetDomainKey = canonicalDomainIdentityKey(targetKey, radiusMeters);
        const double effectiveSessionSeconds = std::max(0.0, surface.localElapsedSeconds);
        const bool hotCachedAndUpToDate =
            isTileHotAndUpToDateInStore(*surfaceFlow_.store, targetKey, effectiveSessionSeconds);
        if (hotCachedAndUpToDate || effectiveSessionSeconds <= synchronousCatchUpThresholdSeconds) {
            if (forceReinitialize || sessionReset) {
                cancelAsynchronousSurfaceFlowCatchUp();
            } else if (surfaceFlow_.catchUpWorker) {
                surfaceFlow_.catchUpWorker->cancelIfDomainMatches(targetDomainKey);
            }
            auto selected = selectOrAcquirePersistentSurfaceFlowTile(
                *surfaceFlow_.store, snapshot, currentDirection, effectiveSessionSeconds, forceReinitialize,
                ensureSurfaceFlowWorkQueue(surfaceFlow_.workQueue));
            attachActiveFlowState(surface, *surfaceFlow_.store, selected ? *selected : nullptr, radiusMeters);
        } else {
            surfaceFlow_.store->sessionElapsedSeconds = effectiveSessionSeconds;
            bool promotedReadyPrefetch = false;
            if (surfaceFlow_.catchUpWorker) {
                if (auto readyDomain =
                        surfaceFlow_.catchUpWorker->takeCompletedCatchUpForDomain(targetDomainKey, targetKey);
                    readyDomain) {
                    if (!preparedSurfaceFlowDomainExceedsSyncTopUpBudget(readyDomain->domain, targetKey,
                                                                         effectiveSessionSeconds)) {
                        if (auto committed = commitPreparedPersistentSurfaceFlowDomain(
                                *surfaceFlow_.store, std::move(readyDomain->domain),
                                ensureSurfaceFlowWorkQueue(surfaceFlow_.workQueue), &snapshot);
                            committed) {
                            attachActiveFlowState(surface, *surfaceFlow_.store, *committed, radiusMeters);
                            refreshSurfaceGroundReadings(surface, radiusMeters);
                            surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
                            presentation_.prepared.reset();
                            promotedReadyPrefetch = true;
                        }
                    } else if (const auto status = read();
                               matchesFlowStoreSnapshot(status.snapshot, *surfaceFlow_.store)) {
                        if (auto bundle =
                                archivePreparedSurfaceFlowDomainIntoStore(*surfaceFlow_.store, readyDomain->domain);
                            bundle) {
                            surfaceFlow_.catchUpWorker->requestCatchUp(status.snapshot, targetKey, std::move(*bundle),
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
                    surfaceFlow_.store->activeTileKey.reset();
                    attachActiveFlowState(surface, *surfaceFlow_.store, nullptr, radiusMeters);
                }
                auto optionalBundle = extractOptionalArchivedBundle(*surfaceFlow_.store, targetKey, radiusMeters);
                if (!surfaceFlow_.catchUpWorker) {
                    surfaceFlow_.catchUpWorker = std::make_unique<SurfaceFlowTileCatchUpWorker>();
                }
                surfaceFlow_.catchUpWorker->requestCatchUp(status.snapshot, targetKey, std::move(optionalBundle),
                                                           effectiveSessionSeconds, false);
                return;
            }
        }
    } else if (const auto* activePatch = activePersistentSurfaceFlowTile(*surfaceFlow_.store)) {
        attachActiveFlowState(surface, *surfaceFlow_.store, activePatch, radiusMeters);
    }

    if (forceReinitialize) {
        return;
    }
    double chartSpeedMetersPerSecond = 0.0;
    const glm::dvec3 movementTangentUnit = computeMovementTangentDirectionUnit(
        surface.explorer, currentDirection, recentHorizontalMotion, chartSpeedMetersPerSecond);
    const double effectiveSpeedMetersPerSecond =
        recentHorizontalMotion ? std::max(surfaceSession_.lastHorizontalSpeedMetersPerSecond, chartSpeedMetersPerSecond)
                               : 0.0;
    const auto prefetchDecision = evaluateProactiveSurfaceFlowPrefetch(
        *surfaceFlow_.store, currentDirection, movementTangentUnit, effectiveSpeedMetersPerSecond, radiusMeters);
    if (prefetchDecision.shouldRequestPrefetch) {
        if (const auto status = read(); matchesFlowStoreSnapshot(status.snapshot, *surfaceFlow_.store)) {
            auto optionalBundle =
                extractOptionalArchivedBundle(*surfaceFlow_.store, prefetchDecision.targetTileKey, radiusMeters);
            if (!surfaceFlow_.catchUpWorker) {
                surfaceFlow_.catchUpWorker = std::make_unique<SurfaceFlowTileCatchUpWorker>();
            }
            surfaceFlow_.catchUpWorker->requestCatchUp(status.snapshot, prefetchDecision.targetTileKey,
                                                       std::move(optionalBundle),
                                                       surfaceFlow_.store->sessionElapsedSeconds, true);
        }
    }
}

} // namespace derivean::application
