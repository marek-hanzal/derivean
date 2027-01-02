// Cohesive localized neighborhood surface-flow domain coordinator (259 lines): acquires/catches up canonical 3x3
// domains, attaches wet Moore neighbors onto dry tiles, and steps synchronized wet domains with exact tidal alignment.
#include "surface-flow-patch/fn/LocalizedNeighborhoodSurfaceFlowDomains.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::expected<void, std::string> catchUpCoupledDomainToSessionTime(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> activeDomainTiles,
    std::uint64_t targetSubsteps, core::WorkQueue* workQueue) {
    if (activeDomainTiles.empty()) {
        return {};
    }
    const double configuredBatch = (std::isfinite(store.maximumCatchUpSeconds) && store.maximumCatchUpSeconds > 1.0e-9)
                                       ? store.maximumCatchUpSeconds
                                       : defaultLocalFlowMaximumCatchUpSeconds;
    const auto batchBudgetSubsteps =
        static_cast<std::uint64_t>(std::max(1.0, std::floor(configuredBatch / defaultLocalFlowMaximumSubstepSeconds)));
    while (activeDomainTiles.front()->completedCanonicalSubsteps < targetSubsteps) {
        const std::uint64_t currentSubsteps = activeDomainTiles.front()->completedCanonicalSubsteps;
        const std::uint64_t batchSubsteps = std::min(targetSubsteps - currentSubsteps, batchBudgetSubsteps);
        const double batchSeconds = static_cast<double>(batchSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        auto stepped = stepCoupledSurfaceFlowTiles(
            store, activeDomainTiles, activeDomainTiles.front()->lastSimulationClock, batchSeconds, workQueue);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        if (!(activeDomainTiles.front()->completedCanonicalSubsteps > currentSubsteps)) {
            break;
        }
    }
    return {};
}

} // namespace

std::expected<std::vector<LocalSurfaceFlowPatch*>, std::string> acquireAndCatchUpCanonicalSurfaceFlowDomain(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    const WorldSurfaceFlowTileKey& representativeTileKey, const WorldSurfaceFlowTileKey& overlayOwnerTileKey,
    const simulation::time::SimulationClock& baseClock, double radiusMeters, std::uint64_t targetSubsteps,
    double effectiveSessionSeconds, std::uint64_t accessStamp, core::WorkQueue* workQueue, bool& newlyInsertedInOut) {
    const auto domainKeys = resolveCanonicalDomainTileKeys(representativeTileKey, radiusMeters);
    auto domainEntries = acquireOrRestoreSurfaceFlowDomainEntries(
        store, planetSnapshot, domainKeys, overlayOwnerTileKey, baseClock, radiusMeters, workQueue, newlyInsertedInOut);
    if (!domainEntries) {
        return std::unexpected(std::move(domainEntries.error()));
    }
    std::vector<LocalSurfaceFlowPatch*> activeDomainTiles;
    activeDomainTiles.reserve(domainEntries->size());
    for (LocalSurfaceFlowPatch* memberPatch : *domainEntries) {
        store.tiles.at(memberPatch->tileKey).lastAccessSequence = accessStamp;
        if (memberPatch->hasActiveMobileFlow) {
            activeDomainTiles.push_back(memberPatch);
        } else {
            memberPatch->completedCanonicalSubsteps = targetSubsteps;
            memberPatch->localElapsedSeconds = effectiveSessionSeconds;
            memberPatch->lastSimulationClock =
                simulation::time::advanceSimulationClock(baseClock, effectiveSessionSeconds);
        }
    }
    if (auto caughtUp = catchUpCoupledDomainToSessionTime(store, activeDomainTiles, targetSubsteps, workQueue);
        !caughtUp) {
        return std::unexpected(std::move(caughtUp.error()));
    }
    return activeDomainTiles;
}

std::expected<LocalSurfaceFlowPatch*, std::string> selectDryTileNeighborhoodSurfaceFlow(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    const WorldSurfaceFlowTileKey& selectedKey, const simulation::time::SimulationClock& baseClock, double radiusMeters,
    std::uint64_t targetSubsteps, double effectiveSessionSeconds, std::uint64_t accessStamp, bool newlyInserted,
    core::WorkQueue* workQueue) {
    auto& selectedDryPatch = store.tiles.at(selectedKey).patch;
    const auto wetNeighborDomains =
        detectWetMooreNeighborDomainsForDryPatch(store, selectedDryPatch, planetSnapshot, radiusMeters);
    const LocalSurfaceFlowPatch* firstSynchronizedWetNeighbor = nullptr;
    bool insertedActiveNeighbor = false;
    for (const auto& target : wetNeighborDomains) {
        bool neighborNewlyInserted = false;
        auto neighborActiveTiles = acquireAndCatchUpCanonicalSurfaceFlowDomain(
            store, planetSnapshot, target.representativeTileKey, WorldSurfaceFlowTileKey{}, baseClock, radiusMeters,
            targetSubsteps, effectiveSessionSeconds, accessStamp, workQueue, neighborNewlyInserted);
        if (!neighborActiveTiles) {
            return std::unexpected(std::move(neighborActiveTiles.error()));
        }
        insertedActiveNeighbor = insertedActiveNeighbor || neighborNewlyInserted;
        if (firstSynchronizedWetNeighbor == nullptr && !neighborActiveTiles->empty()) {
            firstSynchronizedWetNeighbor = neighborActiveTiles->front();
        }
    }

    auto& dryActivePatch = store.tiles.at(selectedKey).patch;
    if (firstSynchronizedWetNeighbor != nullptr) {
        dryActivePatch.hasActiveNeighborhoodFlow = true;
        dryActivePatch.completedCanonicalSubsteps = firstSynchronizedWetNeighbor->completedCanonicalSubsteps;
        dryActivePatch.localElapsedSeconds = firstSynchronizedWetNeighbor->localElapsedSeconds;
        dryActivePatch.lastSimulationClock = firstSynchronizedWetNeighbor->lastSimulationClock;
        if (dryActivePatch.neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
            std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
            static_cast<void>(
                populateNeighborhoodBaseOverlay(dryActivePatch, planetSnapshot, columnCache, nullptr, workQueue));
        }
        static_cast<void>(publishPersistentSurfaceFlowNeighborhoodSnapshot(store, dryActivePatch,
                                                                           ++store.nextPatchRevision, workQueue));
        if (insertedActiveNeighbor) {
            store.coupledStateBufferResident = false;
            evictAndArchiveOldestTilesAboveLimit(store, true, std::max<std::size_t>(1U, store.maximumCachedActiveTiles),
                                                 firstSynchronizedWetNeighbor->tileKey, radiusMeters);
        }
    } else {
        dryActivePatch.hasActiveNeighborhoodFlow = false;
        dryActivePatch.completedCanonicalSubsteps = targetSubsteps;
        dryActivePatch.localElapsedSeconds = effectiveSessionSeconds;
        dryActivePatch.lastSimulationClock =
            simulation::time::advanceSimulationClock(baseClock, effectiveSessionSeconds);
        dryActivePatch.snapshot.reset();
    }
    if (newlyInserted) {
        evictAndArchiveOldestTilesAboveLimit(store, false, std::max<std::size_t>(1U, store.maximumCachedInactiveTiles),
                                             selectedKey, radiusMeters);
    }
    return &store.tiles.at(selectedKey).patch;
}

simulation::time::SimulationClock resolveSynchronizedSubstepAstronomicalClock(
    const simulation::time::SimulationClock& tileLastClock,
    const simulation::time::SimulationClock& canonicalBoundaryAstronomicalClock, double canonicalDeltaSeconds,
    double nominalAstronomicalClockScale, double& effectiveAstronomicalClockScaleOut) noexcept {
    effectiveAstronomicalClockScaleOut = nominalAstronomicalClockScale;
    if (!(canonicalDeltaSeconds > 0.0)) {
        return tileLastClock;
    }
    const double spanSeconds =
        simulation::time::computeSimulationClockDifferenceSeconds(canonicalBoundaryAstronomicalClock, tileLastClock);
    if (nominalAstronomicalClockScale == 1.0 && std::isfinite(spanSeconds) &&
        std::abs(spanSeconds - canonicalDeltaSeconds) <= 1.0e-9) {
        return tileLastClock;
    }
    const double maximumContinuousSpanSeconds =
        std::max(canonicalDeltaSeconds * nominalAstronomicalClockScale, canonicalDeltaSeconds * 600.0) + 1.0;
    if (std::isfinite(spanSeconds) && spanSeconds > 0.0 && spanSeconds <= maximumContinuousSpanSeconds) {
        effectiveAstronomicalClockScaleOut = spanSeconds / canonicalDeltaSeconds;
        return tileLastClock;
    }
    return simulation::time::advanceSimulationClock(canonicalBoundaryAstronomicalClock,
                                                    -canonicalDeltaSeconds * nominalAstronomicalClockScale);
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepLocalizedNeighborhoodWetSurfaceFlowDomains(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch,
    const FixedSynchronizedWetDomainGroupList& wetDomainGroups, std::uint64_t targetSubsteps,
    core::WorkQueue* workQueue, const simulation::time::SimulationClock* astronomicalBoundaryClockOverride,
    double astronomicalClockScale) {
    const std::uint64_t currentSubsteps = wetDomainGroups.groups[0U].tiles[0U]->completedCanonicalSubsteps;
    if (targetSubsteps <= currentSubsteps) {
        return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                              activePatch.meanAvailableLiquidDepthMeters};
    }
    const std::uint64_t ticksToRun = targetSubsteps - currentSubsteps;
    const double canonicalDeltaSeconds = static_cast<double>(ticksToRun) * defaultLocalFlowMaximumSubstepSeconds;
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto domainLedgers = frameArena::makeArenaVector<simulation::surfaceFlow::SurfaceFlowLedger>(
        scratchArena, wetDomainGroups.groupCount);
    std::uint32_t totalIterations = 0U;
    const std::uint64_t accessStamp = ++store.nextAccessSequence;
    for (const FixedSynchronizedWetDomainGroup& domainGroup : wetDomainGroups.span()) {
        double effectiveClockScale = astronomicalClockScale;
        const simulation::time::SimulationClock domainStartClock =
            astronomicalBoundaryClockOverride != nullptr
                ? resolveSynchronizedSubstepAstronomicalClock(domainGroup.tiles[0U]->lastSimulationClock,
                                                              *astronomicalBoundaryClockOverride, canonicalDeltaSeconds,
                                                              astronomicalClockScale, effectiveClockScale)
                : domainGroup.tiles[0U]->lastSimulationClock;
        auto stepped = stepCoupledSurfaceFlowTiles(store, domainGroup.span(), domainStartClock, canonicalDeltaSeconds,
                                                   workQueue, false, {}, effectiveClockScale);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        totalIterations += stepped->linearSolverIterations;
        domainLedgers.push_back(*stepped);
        for (LocalSurfaceFlowPatch* tile : domainGroup.span()) {
            if (const auto iterator = store.tiles.find(tile->tileKey); iterator != store.tiles.end()) {
                iterator->second.lastAccessSequence = accessStamp;
            }
        }
    }
    const LocalSurfaceFlowPatch* referenceSteppedTile = wetDomainGroups.groups[0U].tiles[0U];
    if (!activePatch.hasActiveMobileFlow) {
        activePatch.completedCanonicalSubsteps = referenceSteppedTile->completedCanonicalSubsteps;
        activePatch.localElapsedSeconds = referenceSteppedTile->localElapsedSeconds;
        activePatch.lastSimulationClock = referenceSteppedTile->lastSimulationClock;
    }
    if (const auto activeIterator = store.tiles.find(activePatch.tileKey); activeIterator != store.tiles.end()) {
        activeIterator->second.lastAccessSequence = accessStamp;
    }
    store.completedCanonicalSubsteps = referenceSteppedTile->completedCanonicalSubsteps;
    static_cast<void>(
        publishPersistentSurfaceFlowNeighborhoodSnapshot(store, activePatch, ++store.nextPatchRevision, workQueue));
    if (domainLedgers.size() == 1U) {
        return domainLedgers.front();
    }
    auto combinedLedger = aggregateSpatialTileLedgers(domainLedgers, totalIterations);
    combinedLedger.substepCount = domainLedgers.front().substepCount;
    return combinedLedger;
}

std::expected<const LocalSurfaceFlowPatch*, std::string> advanceActiveTilesGroupedByCanonicalDomain(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> activeTiles, double fallbackRadiusMeters,
    std::uint64_t targetSubsteps, core::WorkQueue* workQueue) {
    std::map<WorldSurfaceFlowTileKey, std::vector<LocalSurfaceFlowPatch*>> domainGroups;
    for (LocalSurfaceFlowPatch* activeTile : activeTiles) {
        const double tileRadiusMeters =
            activeTile->planetRadiusMeters > 0.0 ? activeTile->planetRadiusMeters : fallbackRadiusMeters;
        domainGroups[canonicalDomainIdentityKey(activeTile->tileKey, tileRadiusMeters)].push_back(activeTile);
    }
    const LocalSurfaceFlowPatch* referenceSteppedTile = nullptr;
    for (auto& [domainIdentityKey, groupTiles] : domainGroups) {
        static_cast<void>(domainIdentityKey);
        std::ranges::sort(groupTiles,
                          [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
                              return first->tileKey < second->tileKey;
                          });
        if (targetSubsteps > groupTiles.front()->completedCanonicalSubsteps) {
            const std::uint64_t residualSubsteps = targetSubsteps - groupTiles.front()->completedCanonicalSubsteps;
            const double residualSeconds =
                static_cast<double>(residualSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
            auto stepped = stepCoupledSurfaceFlowTiles(store, groupTiles, groupTiles.front()->lastSimulationClock,
                                                       residualSeconds, workQueue);
            if (!stepped) {
                return std::unexpected(std::move(stepped.error()));
            }
        }
        if (referenceSteppedTile == nullptr) {
            referenceSteppedTile = groupTiles.front();
        }
    }
    return referenceSteppedTile;
}

} // namespace derivean::engine::surfaceFlowPatch
