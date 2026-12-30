#include "surface-flow-patch/fn/AdvancePrivateSurfaceFlowDomain.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::uint64_t cancellableCatchUpBatchSubsteps = 4U;

} // namespace

std::expected<void, std::string> advancePrivateDomainTilesToTarget(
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
        auto stepped =
            stepCoupledSurfaceFlowTiles(privateStore, activeDomainTiles, activeDomainTiles.front()->lastSimulationClock,
                                        batchSeconds, workQueue, false, cancellation);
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

PreparedSurfaceFlowDomain packagePreparedDomainFromPrivateStore(PersistentSurfaceFlowStore& privateStore,
                                                                const WorldSurfaceFlowTileKey& activeTileKey) {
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

    preparedDomain = packagePreparedDomainFromPrivateStore(privateStore, preparedDomain.activeTileKey);
    return advanceOutcome;
}

} // namespace derivean::engine::surfaceFlowPatch
