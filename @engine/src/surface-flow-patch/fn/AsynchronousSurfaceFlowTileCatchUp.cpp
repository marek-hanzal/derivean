#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"

#include "surface-flow-patch/fn/AdvancePrivateSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <span>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::expected<const LocalSurfaceFlowPatch*, std::string> acquireAndAdvancePrivateAdjacentWetDomains(
    PersistentSurfaceFlowStore& privateStore, const planetRun::Snapshot& planetSnapshot,
    std::span<const WetNeighborDomainTarget> wetDomainTargets, const simulation::time::SimulationClock& baseClock,
    double radiusMeters, double synchronizedTargetSeconds, std::stop_token cancellation, core::WorkQueue* workQueue) {
    const LocalSurfaceFlowPatch* referenceSteppedWetTile = nullptr;
    bool unusedInserted = false;
    for (const auto& target : wetDomainTargets) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        const auto adjacentKeys = resolveCanonicalDomainTileKeys(target.representativeTileKey, radiusMeters);
        auto adjacentEntries = acquireOrRestoreSurfaceFlowDomainEntries(
            privateStore, planetSnapshot, adjacentKeys, WorldSurfaceFlowTileKey{}, baseClock, radiusMeters, workQueue,
            unusedInserted, cancellation);
        if (!adjacentEntries) {
            return std::unexpected(std::move(adjacentEntries.error()));
        }
        std::vector<LocalSurfaceFlowPatch*> activeAdjacentTiles;
        activeAdjacentTiles.reserve(adjacentEntries->size());
        for (LocalSurfaceFlowPatch* memberPatch : *adjacentEntries) {
            if (memberPatch->hasActiveMobileFlow) {
                activeAdjacentTiles.push_back(memberPatch);
            }
        }
        if (!activeAdjacentTiles.empty()) {
            if (auto advanced = advancePrivateDomainTilesToTarget(
                    privateStore, activeAdjacentTiles, synchronizedTargetSeconds, cancellation, workQueue, nullptr);
                !advanced) {
                return std::unexpected(std::move(advanced.error()));
            }
            if (referenceSteppedWetTile == nullptr) {
                referenceSteppedWetTile = activeAdjacentTiles.front();
            }
        }
    }
    return referenceSteppedWetTile;
}

} // namespace

std::expected<PreparedSurfaceFlowDomain, std::string> buildAndCatchUpSurfaceFlowDomainPrivately(
    const planetRun::Snapshot& planetSnapshot, const WorldSurfaceFlowTileKey& tileKey,
    std::optional<ArchivedSurfaceFlowDomainBundle> archivedDomain, double targetSessionElapsedSeconds,
    std::stop_token cancellation, core::WorkQueue* workQueue,
    const std::atomic<double>* latestTargetSessionElapsedSeconds) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
    if (!planetSnapshot.sample || !planetSnapshot.columns() || !planetSnapshot.surfaceGrid()) {
        return std::unexpected("Cannot prepare local surface-flow domain without a valid planet snapshot");
    }

    const double radiusMeters = planetSnapshot.reference.meanSurfaceRadiusMeters;
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const double safeTargetSeconds =
        std::max(0.0, std::isfinite(targetSessionElapsedSeconds) ? targetSessionElapsedSeconds : 0.0);
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(safeTargetSeconds);

    PersistentSurfaceFlowStore privateStore{};
    privateStore.sourceRunIdentity = tileKey.sourceRunIdentity;
    privateStore.sourceMatterRevision = tileKey.sourceMatterRevision;
    if (archivedDomain) {
        privateStore.enableAstronomicalForcing = archivedDomain->enableAstronomicalForcing;
        privateStore.initializeWithAmbientOceanWaves = archivedDomain->initializeWithAmbientOceanWaves;
        privateStore.archivedTiles = std::move(archivedDomain->archivedTiles);
        privateStore.seamEdgeDischargesSquareMetersPerSecond =
            std::move(archivedDomain->seamEdgeDischargesSquareMetersPerSecond);
        privateStore.seamFluxHistories = std::move(archivedDomain->seamFluxHistories);
        privateStore.deferredOuterSeamKeys = std::move(archivedDomain->seamObligations.deferredOuterSeamKeys);
        privateStore.seamFirstMandatorySubsteps = std::move(archivedDomain->seamObligations.seamFirstMandatorySubsteps);
        privateStore.seamPendingReceiverMasks = std::move(archivedDomain->seamObligations.seamPendingReceiverMasks);
        privateStore.seamLastPhysicallyAppliedSubsteps =
            std::move(archivedDomain->seamObligations.seamLastPhysicallyAppliedSubsteps);
        privateStore.tileLastKnownCompletedSubsteps =
            std::move(archivedDomain->seamObligations.tileLastKnownCompletedSubsteps);
    }

    bool unusedInserted = false;
    auto primaryTile =
        acquireOrRestoreSurfaceFlowTileEntry(privateStore, planetSnapshot, tileKey, baseClock, radiusMeters, workQueue,
                                             unusedInserted, true, nullptr, cancellation);
    if (!primaryTile) {
        return std::unexpected(std::move(primaryTile.error()));
    }
    if (!(*primaryTile)->hasActiveMobileFlow) {
        const auto wetNeighborDomains = detectWetMooreNeighborDomainsForDryPatch(
            privateStore, **primaryTile, planetSnapshot, radiusMeters, cancellation);
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        double frozenTargetSeconds = safeTargetSeconds;
        if (latestTargetSessionElapsedSeconds != nullptr) {
            const double liveSeconds = latestTargetSessionElapsedSeconds->load(std::memory_order_acquire);
            if (std::isfinite(liveSeconds) && liveSeconds > frozenTargetSeconds) {
                frozenTargetSeconds = std::min(liveSeconds, safeTargetSeconds + maximumWorkerLiveChaseSeconds);
            }
        }
        auto referenceWetTile =
            acquireAndAdvancePrivateAdjacentWetDomains(privateStore, planetSnapshot, wetNeighborDomains, baseClock,
                                                       radiusMeters, frozenTargetSeconds, cancellation, workQueue);
        if (!referenceWetTile) {
            return std::unexpected(std::move(referenceWetTile.error()));
        }
        auto& primaryPatch = privateStore.tiles.at(tileKey).patch;
        if (*referenceWetTile != nullptr) {
            primaryPatch.hasActiveNeighborhoodFlow = true;
            primaryPatch.completedCanonicalSubsteps = (*referenceWetTile)->completedCanonicalSubsteps;
            primaryPatch.localElapsedSeconds = (*referenceWetTile)->localElapsedSeconds;
            primaryPatch.lastSimulationClock = (*referenceWetTile)->lastSimulationClock;
            if (primaryPatch.neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
                std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
                static_cast<void>(populateNeighborhoodBaseOverlay(primaryPatch, planetSnapshot, columnCache, nullptr,
                                                                  workQueue, cancellation));
                if (cancellation.stop_requested()) {
                    return std::unexpected("Surface-flow domain catch-up cancelled");
                }
            }
        } else {
            primaryPatch.hasActiveNeighborhoodFlow = false;
            primaryPatch.completedCanonicalSubsteps = targetSubsteps;
            primaryPatch.localElapsedSeconds = safeTargetSeconds;
            primaryPatch.lastSimulationClock = simulation::time::advanceSimulationClock(baseClock, safeTargetSeconds);
        }
        return packagePreparedDomainFromPrivateStore(privateStore, tileKey);
    }

    const auto domainKeys = resolveCanonicalDomainTileKeys(tileKey, radiusMeters);
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
    auto domainEntries =
        acquireOrRestoreSurfaceFlowDomainEntries(privateStore, planetSnapshot, domainKeys, tileKey, baseClock,
                                                 radiusMeters, workQueue, unusedInserted, cancellation);
    if (!domainEntries) {
        return std::unexpected(std::move(domainEntries.error()));
    }
    std::vector<LocalSurfaceFlowPatch*> activeDomainTiles;
    activeDomainTiles.reserve(domainEntries->size());
    for (LocalSurfaceFlowPatch* memberPatch : *domainEntries) {
        if (memberPatch->hasActiveMobileFlow) {
            activeDomainTiles.push_back(memberPatch);
        } else {
            memberPatch->completedCanonicalSubsteps = targetSubsteps;
            memberPatch->localElapsedSeconds = safeTargetSeconds;
            memberPatch->lastSimulationClock = simulation::time::advanceSimulationClock(baseClock, safeTargetSeconds);
        }
    }

    if (!activeDomainTiles.empty()) {
        std::vector<LocalSurfaceFlowPatch*> reachableOverlayTargets;
        reachableOverlayTargets.reserve(activeDomainTiles.size());
        for (LocalSurfaceFlowPatch* memberPatch : activeDomainTiles) {
            const bool alignedWithPrimaryCorridor =
                memberPatch->tileKey.cubeFaceIndex == tileKey.cubeFaceIndex &&
                (memberPatch->tileKey.tileHorizontalIndex == tileKey.tileHorizontalIndex ||
                 memberPatch->tileKey.tileVerticalIndex == tileKey.tileVerticalIndex);
            if (alignedWithPrimaryCorridor && memberPatch->usesCubeFaceLattice &&
                memberPatch->neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
                reachableOverlayTargets.push_back(memberPatch);
            }
        }
        if (!reachableOverlayTargets.empty()) {
            const auto sharedElevationSampler =
                surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(planetSnapshot);
            std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
            for (LocalSurfaceFlowPatch* targetPatch : reachableOverlayTargets) {
                if (cancellation.stop_requested()) {
                    return std::unexpected("Surface-flow domain catch-up cancelled");
                }
                static_cast<void>(populateNeighborhoodBaseOverlay(*targetPatch, planetSnapshot, columnCache,
                                                                  &sharedElevationSampler, workQueue, cancellation));
                if (cancellation.stop_requested()) {
                    return std::unexpected("Surface-flow domain catch-up cancelled");
                }
            }
        }
    }

    if (auto advanced = advancePrivateDomainTilesToTarget(privateStore, activeDomainTiles, safeTargetSeconds,
                                                          cancellation, workQueue, latestTargetSessionElapsedSeconds);
        !advanced) {
        return std::unexpected(std::move(advanced.error()));
    }

    auto& preparedPrimaryPatch = privateStore.tiles.at(tileKey).patch;
    preparedPrimaryPatch.hasActiveNeighborhoodFlow = true;
    if (isLocalizedFluidPatchRegion(preparedPrimaryPatch, domainKeys, activeDomainTiles.size())) {
        const WorldSurfaceFlowTileKey primaryDomainKey = canonicalDomainIdentityKey(tileKey, radiusMeters);
        const auto adjacentWetDomains =
            collectWetNeighborDomainKeysFromBaseOverlay(preparedPrimaryPatch, primaryDomainKey);
        auto adjacentResult = acquireAndAdvancePrivateAdjacentWetDomains(
            privateStore, planetSnapshot, adjacentWetDomains, baseClock, radiusMeters,
            activeDomainTiles.front()->localElapsedSeconds, cancellation, workQueue);
        if (!adjacentResult) {
            return std::unexpected(std::move(adjacentResult.error()));
        }
    }
    return packagePreparedDomainFromPrivateStore(privateStore, tileKey);
}

} // namespace derivean::engine::surfaceFlowPatch
