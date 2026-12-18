// Cohesive asynchronous background surface-flow tile catch-up worker (~321 lines): owns the dedicated background
// thread, coalesced target queue, private tile/domain catch-up execution, and atomic ready-domain handoff.
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <span>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::uint64_t cancellableCatchUpBatchSubsteps = 4U;
constexpr double maximumWorkerLiveChaseSeconds = 15.0;

[[nodiscard]] std::expected<void, std::string> advancePrivateDomainTilesToTarget(
    PersistentSurfaceFlowStore& privateStore, std::span<LocalSurfaceFlowPatch* const> activeDomainTiles,
    double safeTargetSeconds, std::stop_token cancellation, core::WorkQueue* workQueue,
    const std::atomic<double>* latestTargetSessionElapsedSeconds) {
    if (activeDomainTiles.empty()) {
        return {};
    }
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(safeTargetSeconds);
    const std::uint64_t maximumChaseSubsteps =
        targetSubsteps + computeCanonicalSurfaceFlowSubstepCount(maximumWorkerLiveChaseSeconds);
    const auto resolveDynamicTargetSubsteps = [&]() noexcept {
        double latestSeconds = safeTargetSeconds;
        if (latestTargetSessionElapsedSeconds != nullptr) {
            const double liveSeconds = latestTargetSessionElapsedSeconds->load(std::memory_order_acquire);
            if (std::isfinite(liveSeconds) && liveSeconds > latestSeconds) {
                latestSeconds = liveSeconds;
            }
        }
        return std::min(computeCanonicalSurfaceFlowSubstepCount(latestSeconds), maximumChaseSubsteps);
    };

    while (true) {
        const std::uint64_t dynamicTargetSubsteps = resolveDynamicTargetSubsteps();
        const std::uint64_t currentSubsteps = activeDomainTiles.front()->completedCanonicalSubsteps;
        if (currentSubsteps >= dynamicTargetSubsteps) {
            break;
        }
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        const std::uint64_t batchSubsteps =
            std::min(dynamicTargetSubsteps - currentSubsteps, cancellableCatchUpBatchSubsteps);
        const double batchSeconds = static_cast<double>(batchSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        auto stepped = stepCoupledSurfaceFlowTiles(
            privateStore, activeDomainTiles, activeDomainTiles.front()->lastSimulationClock, batchSeconds, workQueue);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        if (!(activeDomainTiles.front()->completedCanonicalSubsteps > currentSubsteps)) {
            break;
        }
    }

    const std::uint64_t finalSubsteps = activeDomainTiles.front()->completedCanonicalSubsteps;
    const double finalElapsedSeconds = activeDomainTiles.front()->localElapsedSeconds;
    const auto finalClock = activeDomainTiles.front()->lastSimulationClock;
    for (auto& [memberKey, entry] : privateStore.tiles) {
        static_cast<void>(memberKey);
        if (!entry.patch.hasActiveMobileFlow) {
            entry.patch.completedCanonicalSubsteps = finalSubsteps;
            entry.patch.localElapsedSeconds = finalElapsedSeconds;
            entry.patch.lastSimulationClock = finalClock;
        }
    }
    return {};
}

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
        auto adjacentEntries = acquireOrRestoreSurfaceFlowDomainEntries(privateStore, planetSnapshot, adjacentKeys,
                                                                        WorldSurfaceFlowTileKey{}, baseClock,
                                                                        radiusMeters, workQueue, unusedInserted);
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

[[nodiscard]] PreparedSurfaceFlowDomain packagePreparedDomainFromPrivateStore(
    PersistentSurfaceFlowStore& privateStore, const WorldSurfaceFlowTileKey& activeTileKey) {
    PreparedSurfaceFlowDomain prepared{};
    prepared.activeTileKey = activeTileKey;
    prepared.tiles.reserve(privateStore.tiles.size());
    for (auto& [memberKey, entry] : privateStore.tiles) {
        static_cast<void>(memberKey);
        prepared.tiles.push_back(std::move(entry.patch));
    }
    prepared.seamEdgeDischargesSquareMetersPerSecond = std::move(privateStore.seamEdgeDischargesSquareMetersPerSecond);
    prepared.seamFluxHistories = std::move(privateStore.seamFluxHistories);
    prepared.seamObligations.deferredOuterSeamKeys = std::move(privateStore.deferredOuterSeamKeys);
    prepared.seamObligations.seamFirstMandatorySubsteps = std::move(privateStore.seamFirstMandatorySubsteps);
    prepared.seamObligations.seamPendingReceiverMasks = std::move(privateStore.seamPendingReceiverMasks);
    prepared.seamObligations.seamLastPhysicallyAppliedSubsteps =
        std::move(privateStore.seamLastPhysicallyAppliedSubsteps);
    prepared.seamObligations.tileLastKnownCompletedSubsteps = std::move(privateStore.tileLastKnownCompletedSubsteps);
    return prepared;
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
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->grid) {
        return std::unexpected("Cannot prepare local surface-flow domain without a valid planet snapshot");
    }

    const double radiusMeters = planetSnapshot.sample->matter->reference.meanSurfaceRadiusMeters;
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const double safeTargetSeconds =
        std::max(0.0, std::isfinite(targetSessionElapsedSeconds) ? targetSessionElapsedSeconds : 0.0);
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(safeTargetSeconds);

    PersistentSurfaceFlowStore privateStore{};
    privateStore.sourceRunIdentity = tileKey.sourceRunIdentity;
    privateStore.sourceMatterRevision = tileKey.sourceMatterRevision;
    if (archivedDomain) {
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
    auto primaryTile = acquireOrRestoreSurfaceFlowTileEntry(privateStore, planetSnapshot, tileKey, baseClock,
                                                            radiusMeters, workQueue, unusedInserted);
    if (!primaryTile) {
        return std::unexpected(std::move(primaryTile.error()));
    }
    if (!(*primaryTile)->hasActiveMobileFlow) {
        const auto wetNeighborDomains =
            detectWetMooreNeighborDomainsForDryPatch(privateStore, **primaryTile, planetSnapshot, radiusMeters);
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
                static_cast<void>(populateNeighborhoodBaseOverlay(primaryPatch, planetSnapshot, columnCache));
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
    auto domainEntries = acquireOrRestoreSurfaceFlowDomainEntries(privateStore, planetSnapshot, domainKeys, tileKey,
                                                                  baseClock, radiusMeters, workQueue, unusedInserted);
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

std::expected<void, std::string> advancePreparedSurfaceFlowDomainPrivately(
    PreparedSurfaceFlowDomain& preparedDomain, double targetSessionElapsedSeconds, std::stop_token cancellation,
    core::WorkQueue* workQueue, const std::atomic<double>* latestTargetSessionElapsedSeconds,
    PersistentSurfaceFlowStore* reusableScratchStore) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
    if (preparedDomain.tiles.empty()) {
        return {};
    }
    const double safeTargetSeconds =
        std::max(0.0, std::isfinite(targetSessionElapsedSeconds) ? targetSessionElapsedSeconds : 0.0);

    PersistentSurfaceFlowStore localPrivateStore{};
    PersistentSurfaceFlowStore& privateStore =
        reusableScratchStore != nullptr ? *reusableScratchStore : localPrivateStore;
    privateStore.sourceRunIdentity = preparedDomain.activeTileKey.sourceRunIdentity;
    privateStore.sourceMatterRevision = preparedDomain.activeTileKey.sourceMatterRevision;
    privateStore.coupledStateBufferResident = false;
    privateStore.tiles.clear();
    privateStore.archivedTiles.clear();
    privateStore.seamConsumerCursors.clear();
    privateStore.seamEdgeDischargesSquareMetersPerSecond =
        std::move(preparedDomain.seamEdgeDischargesSquareMetersPerSecond);
    privateStore.seamFluxHistories = std::move(preparedDomain.seamFluxHistories);
    privateStore.deferredOuterSeamKeys = std::move(preparedDomain.seamObligations.deferredOuterSeamKeys);
    privateStore.seamFirstMandatorySubsteps = std::move(preparedDomain.seamObligations.seamFirstMandatorySubsteps);
    privateStore.seamPendingReceiverMasks = std::move(preparedDomain.seamObligations.seamPendingReceiverMasks);
    privateStore.seamLastPhysicallyAppliedSubsteps =
        std::move(preparedDomain.seamObligations.seamLastPhysicallyAppliedSubsteps);
    privateStore.tileLastKnownCompletedSubsteps =
        std::move(preparedDomain.seamObligations.tileLastKnownCompletedSubsteps);

    std::map<WorldSurfaceFlowTileKey, std::vector<LocalSurfaceFlowPatch*>> domainGroups;
    for (auto& tile : preparedDomain.tiles) {
        const WorldSurfaceFlowTileKey memberKey = tile.tileKey;
        auto [iterator, inserted] = privateStore.tiles.insert_or_assign(memberKey, PersistentSurfaceFlowTileEntry{});
        static_cast<void>(inserted);
        iterator->second.patch = std::move(tile);
        auto& storedPatch = iterator->second.patch;
        if (storedPatch.hasActiveMobileFlow && storedPatch.planetRadiusMeters > 0.0) {
            domainGroups[canonicalDomainIdentityKey(memberKey, storedPatch.planetRadiusMeters)].push_back(&storedPatch);
        }
    }
    preparedDomain.tiles.clear();

    std::expected<void, std::string> advanceOutcome{};
    double lockedGroupTargetSeconds = safeTargetSeconds;
    bool firstGroup = true;
    for (auto& [domainIdentityKey, groupTiles] : domainGroups) {
        static_cast<void>(domainIdentityKey);
        std::ranges::sort(groupTiles,
                          [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
                              return first->tileKey < second->tileKey;
                          });
        advanceOutcome =
            advancePrivateDomainTilesToTarget(privateStore, groupTiles, lockedGroupTargetSeconds, cancellation,
                                              workQueue, firstGroup ? latestTargetSessionElapsedSeconds : nullptr);
        if (!advanceOutcome) {
            break;
        }
        if (firstGroup && !groupTiles.empty()) {
            lockedGroupTargetSeconds = groupTiles.front()->localElapsedSeconds;
            firstGroup = false;
        }
    }

    preparedDomain.tiles.reserve(privateStore.tiles.size());
    for (auto& [memberKey, entry] : privateStore.tiles) {
        static_cast<void>(memberKey);
        preparedDomain.tiles.push_back(std::move(entry.patch));
    }
    preparedDomain.seamEdgeDischargesSquareMetersPerSecond =
        std::move(privateStore.seamEdgeDischargesSquareMetersPerSecond);
    preparedDomain.seamFluxHistories = std::move(privateStore.seamFluxHistories);
    preparedDomain.seamObligations.deferredOuterSeamKeys = std::move(privateStore.deferredOuterSeamKeys);
    preparedDomain.seamObligations.seamFirstMandatorySubsteps = std::move(privateStore.seamFirstMandatorySubsteps);
    preparedDomain.seamObligations.seamPendingReceiverMasks = std::move(privateStore.seamPendingReceiverMasks);
    preparedDomain.seamObligations.seamLastPhysicallyAppliedSubsteps =
        std::move(privateStore.seamLastPhysicallyAppliedSubsteps);
    preparedDomain.seamObligations.tileLastKnownCompletedSubsteps =
        std::move(privateStore.tileLastKnownCompletedSubsteps);
    return advanceOutcome;
}

} // namespace derivean::engine::surfaceFlowPatch
