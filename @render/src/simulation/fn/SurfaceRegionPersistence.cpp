// Cohesive LRU cache with warm in-place slot reuse, frame-budgeted async departing-region capture, orbital macro-epoch invalidation, epoch-deduplicated vertex snapshot compaction, complete resident replay memory accounting, bounded event ledger compaction, and transactional GPU-initialized landing transitions (1767 lines).
#include "simulation/fn/SurfaceRegionPersistence.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "player/fn/ComputePlayerMapPose.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceLocalModificationPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>

namespace derivean::render::simulation {

namespace {

constexpr std::size_t kMaximumCachedSurfaceRegions = 4U;

double computeGreatCircleDistanceMeters(
    const derivean::simulation::math::Vector3Double& firstDirection,
    const derivean::simulation::math::Vector3Double& secondDirection,
    double planetRadiusMeters
) noexcept {
    const double cosineAngle = std::clamp(
        derivean::simulation::math::computeDotProduct(firstDirection, secondDirection),
        -1.0,
        1.0
    );
    return std::acos(cosineAngle) * planetRadiusMeters;
}

void upsertVisitedRegionHistory(
    SurfaceRegionPersistenceState& persistence,
    const VisitedSurfaceRegionHistory& history,
    double planetRadiusMeters
) {
    for (VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                history.currentAnchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            existing = history;
            return;
        }
    }
    persistence.visitedRegionHistories.push_back(history);
}

const VisitedSurfaceRegionHistory* findVisitedRegionHistory(
    const SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& anchor,
    double planetRadiusMeters
) noexcept {
    for (const VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                anchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            return &existing;
        }
    }
    return nullptr;
}

void releasePendingAsyncCaptureFence(
    SDL_GPUDevice* gpuDevice,
    PendingAsyncSurfaceCacheCapture& capture
) noexcept {
    if (gpuDevice != nullptr && capture.downloadFence != nullptr) {
        // Always wait on the fence before release so SDL3 D3D12 purges submittedCommandBuffers
        // cleanly before returning the fence to availableFences (#107, #111).
        SDL_WaitForGPUFences(gpuDevice, true, &capture.downloadFence, 1U);
        SDL_ReleaseGPUFence(gpuDevice, capture.downloadFence);
    }
    capture.downloadFence = nullptr;
    capture.isDownloadSignaled = false;
}

void applyHarvestedDepartureLedgerToHistories(
    SurfaceRegionPersistenceState& persistence,
    const PendingAsyncSurfaceCacheCapture& capture
) noexcept {
    if (computeGreatCircleDistanceMeters(
            persistence.activeRegionHistory.currentAnchor.anchorDirection,
            capture.departingAnchor.anchorDirection,
            capture.planetRadiusMeters
        ) < 1.0) {
        persistence.activeRegionHistory.hasDepartureBoundaryLedger = true;
        persistence.activeRegionHistory.departureLedgerEventIndex = capture.savedCompletedStepCount;
        persistence.activeRegionHistory.departureLedgerShiftCount = capture.departingShiftCount;
        persistence.activeRegionHistory.departureBoundaryLedger = capture.harvestedBoundaryLedger;
    }
    for (VisitedSurfaceRegionHistory& existingHistory : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existingHistory.currentAnchor.anchorDirection,
                capture.departingAnchor.anchorDirection,
                capture.planetRadiusMeters
            ) < 1.0) {
            existingHistory.hasDepartureBoundaryLedger = true;
            existingHistory.departureLedgerEventIndex = capture.savedCompletedStepCount;
            existingHistory.departureLedgerShiftCount = capture.departingShiftCount;
            existingHistory.departureBoundaryLedger = capture.harvestedBoundaryLedger;
            break;
        }
    }
}

void abortPendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept {
    auto& capture = persistence.pendingAsyncCacheCapture;
    if (!capture.isActive) {
        return;
    }
    releasePendingAsyncCaptureFence(resources.gpuDevice, capture);
    if (capture.targetCacheSlotIndex < persistence.surfaceRegionCache.size()) {
        CachedSurfaceRegion& targetSlot = persistence.surfaceRegionCache[capture.targetCacheSlotIndex];
        if (capture.copiedCellCount == 0U) {
            if (capture.isAppendedSlot &&
                capture.targetCacheSlotIndex + 1U == persistence.surfaceRegionCache.size()) {
                persistence.surfaceRegionCache.pop_back();
            } else {
                targetSlot.isAsyncCaptureInProgress = false;
            }
        } else {
            // Partial overwrite already modified targetSlot.surfaceCellStates: keep the warm region allocation
            // for future reuse, but permanently invalidate its snapshot metadata so findCached never returns a
            // half-overwritten hybrid region (#111 P2).
            targetSlot.hasValidSnapshot = false;
            targetSlot.isAsyncCaptureInProgress = false;
            targetSlot.lastUsedSequenceNumber = 0ULL;
        }
    }
    capture = PendingAsyncSurfaceCacheCapture{};
}

bool beginAsyncDepartingRegionCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& departingAnchor,
    const engine::voxel::SurfaceAnchor& protectedTargetAnchor,
    std::uint64_t executedStepCount
) {
    advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);

    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    persistence.activeRegionHistory.currentAnchor = departingAnchor;
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    SDL_GPUFence* downloadFence = submitAsyncActiveSurfaceAndLedgerDownload(resources);
    if (downloadFence == nullptr) {
        return false;
    }

    // Reuse (1) the departing region's existing valid slot, (2) any previously invalidated warm slot,
    // or (3) the oldest evictable valid slot IN PLACE so cache evictions never VirtualAlloc/VirtualFree
    // full-region vectors on the transition frame (#111).
    std::size_t targetSlotIndex = persistence.surfaceRegionCache.size();
    bool isAppendedSlot = false;
    for (std::size_t slotIndex = 0U; slotIndex < persistence.surfaceRegionCache.size(); ++slotIndex) {
        const CachedSurfaceRegion& entry = persistence.surfaceRegionCache[slotIndex];
        if (entry.hasValidSnapshot &&
            !entry.isAsyncCaptureInProgress &&
            computeGreatCircleDistanceMeters(
                entry.surfaceAnchor.anchorDirection,
                departingAnchor.anchorDirection,
                planetRadius
            ) < 1.0) {
            targetSlotIndex = slotIndex;
            break;
        }
    }

    if (targetSlotIndex == persistence.surfaceRegionCache.size()) {
        for (std::size_t slotIndex = 0U; slotIndex < persistence.surfaceRegionCache.size(); ++slotIndex) {
            const CachedSurfaceRegion& entry = persistence.surfaceRegionCache[slotIndex];
            if (!entry.hasValidSnapshot && !entry.isAsyncCaptureInProgress) {
                targetSlotIndex = slotIndex;
                break;
            }
        }
    }

    if (targetSlotIndex == persistence.surfaceRegionCache.size()) {
        if (persistence.surfaceRegionCache.size() < kMaximumCachedSurfaceRegions) {
            persistence.surfaceRegionCache.emplace_back();
            persistence.surfaceRegionCache.back().hasValidSnapshot = false;
            targetSlotIndex = persistence.surfaceRegionCache.size() - 1U;
            isAppendedSlot = true;
        } else {
            std::size_t oldestEvictableIndex = persistence.surfaceRegionCache.size();
            for (std::size_t slotIndex = 0U; slotIndex < persistence.surfaceRegionCache.size(); ++slotIndex) {
                const CachedSurfaceRegion& entry = persistence.surfaceRegionCache[slotIndex];
                const bool isProtectedTarget =
                    entry.hasValidSnapshot &&
                    !entry.isAsyncCaptureInProgress &&
                    computeGreatCircleDistanceMeters(
                        entry.surfaceAnchor.anchorDirection,
                        protectedTargetAnchor.anchorDirection,
                        planetRadius
                    ) < 1.0;
                if (isProtectedTarget) {
                    continue;
                }
                if (oldestEvictableIndex == persistence.surfaceRegionCache.size() ||
                    entry.lastUsedSequenceNumber <
                        persistence.surfaceRegionCache[oldestEvictableIndex].lastUsedSequenceNumber) {
                    oldestEvictableIndex = slotIndex;
                }
            }
            if (oldestEvictableIndex < persistence.surfaceRegionCache.size()) {
                targetSlotIndex = oldestEvictableIndex;
            } else {
                persistence.surfaceRegionCache.emplace_back();
                persistence.surfaceRegionCache.back().hasValidSnapshot = false;
                targetSlotIndex = persistence.surfaceRegionCache.size() - 1U;
                isAppendedSlot = true;
            }
        }
    }

    const auto departureClock = engine::world::readWorldSimulationClock(worldState);
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> departingSiteMaterializationStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> departingSiteMaterializedModificationCounts;
    departingSiteMaterializationStates.reserve(persistence.persistentModifiedSites.size());
    departingSiteMaterializedModificationCounts.reserve(persistence.persistentModifiedSites.size());
    for (const auto& site : persistence.persistentModifiedSites) {
        departingSiteMaterializationStates.push_back(site.domainMaterializationState);
        departingSiteMaterializedModificationCounts.push_back(site.materializedModificationCountPerDomain);
    }
    persistence.surfaceRegionCache[targetSlotIndex].isAsyncCaptureInProgress = true;
    persistence.pendingAsyncCacheCapture = PendingAsyncSurfaceCacheCapture{
        true,
        false,
        false,
        isAppendedSlot,
        false,
        downloadFence,
        targetSlotIndex,
        0U,
        planetRadius,
        departingAnchor,
        executedStepCount,
        derivean::simulation::time::toTotalSeconds(departureClock),
        ++persistence.cacheAccessSequenceCounter,
        persistence.activeRegionHistory.appliedShifts.size(),
        persistence.nextLocalModificationIdentifier,
        std::move(departingSiteMaterializationStates),
        std::move(departingSiteMaterializedModificationCounts),
        resources.domainShiftRemainderEastMeters,
        resources.domainShiftRemainderNorthMeters,
        {},
        {},
        departureClock,
    };
    return true;
}

bool compactActiveRegionShiftHistoryIfFullyEvicted(
    SurfaceRegionPersistenceState& persistence,
    const GpuSimulationResources* resources = nullptr
) noexcept {
    // Exact same-epoch full-domain eviction compaction (#107): whenever a contiguous tail of shifts
    // at the latest eventIndex (including after prior live simulation steps before pausing) shifts
    // every cell of D3 -> D2 -> D1 -> D0 completely off the grid with zero interleaved simulation
    // events, rebasing the region origin onto that evicted suffix preserves bit-identical replay
    // while keeping long-distance Fly shift history O(1) bounded in memory.
    auto& history = persistence.activeRegionHistory;
    auto& shifts = history.appliedShifts;
    if (persistence.pendingFrameSubmissionSnapshot.isValid || persistence.replayState.isActive || shifts.size() < 64U) {
        return false;
    }

    const std::uint64_t tailEventIndex = shifts.back().eventIndex;
    if (tailEventIndex < history.creationEventIndex) {
        return false;
    }

    std::size_t tailStart = shifts.size() - 1U;
    while (tailStart > 0U && shifts[tailStart - 1U].eventIndex == tailEventIndex) {
        --tailStart;
    }

    const bool advancesCreationEvent = (tailEventIndex > history.creationEventIndex);
    bool needsResidentInteriorCheckpoint = false;
    if (advancesCreationEvent) {
        const auto committedEventCount = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
        if (tailEventIndex == 0ULL ||
            tailEventIndex <= persistence.committedSimulationEvents.retainedStartEventIndex ||
            tailEventIndex > committedEventCount) {
            return false;
        }
        // A host replacement supplies its own replay seed. A same-host tail can use the
        // resident GPU column while it still belongs to this event and the staging slot is free.
        needsResidentInteriorCheckpoint = std::none_of(
            shifts.begin() + static_cast<std::ptrdiff_t>(tailStart), shifts.end(),
            [](const RecordedSurfaceShift& shift) { return shift.updatesInteriorColumn; }
        );
        if (needsResidentInteriorCheckpoint && (resources == nullptr || tailEventIndex != committedEventCount ||
                persistence.pendingAsyncCacheCapture.isActive)) {
            return false;
        }
    }

    const std::size_t minStartIndex = advancesCreationEvent ? tailStart : std::max<std::size_t>(1U, tailStart);
    if (shifts.size() < minStartIndex + engine::gpu::gpuSurfaceDomainCount) {
        return false;
    }

    auto suffixEvictsAllInitialDomains = [&](std::size_t startIndex) noexcept -> bool {
        std::array<double, engine::gpu::gpuSurfaceDomainCount> remE = (startIndex == 0U)
            ? history.creationDomainShiftRemainderEastMeters
            : shifts[startIndex - 1U].postShiftRemainderEastMeters;
        std::array<double, engine::gpu::gpuSurfaceDomainCount> remN = (startIndex == 0U)
            ? history.creationDomainShiftRemainderNorthMeters
            : shifts[startIndex - 1U].postShiftRemainderNorthMeters;
        std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMinE{0, 0, 0, 0};
        std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMaxE{511, 511, 511, 511};
        std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMinN{0, 0, 0, 0};
        std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMaxN{511, 511, 511, 511};
        std::array<bool, engine::gpu::gpuSurfaceDomainCount> domainClean{false, false, false, false};

        for (std::size_t j = startIndex; j < shifts.size(); ++j) {
            const double dE = shifts[j].deltaEastMeters;
            const double dN = shifts[j].deltaNorthMeters;
            std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> colE{};
            std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> colN{};
            for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                remE[d] += dE;
                remN[d] += dN;
                const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
                colE[d] = static_cast<std::int32_t>(std::llround(remE[d] / spacing));
                colN[d] = static_cast<std::int32_t>(std::llround(remN[d] / spacing));
                remE[d] -= static_cast<double>(colE[d]) * spacing;
                remN[d] -= static_cast<double>(colN[d]) * spacing;
            }
            // Iterate fine-to-coarse so each domain checks whether its parent was ALREADY clean
            // before shift `j` (SurfaceContinuumShift reads all 4 domains from pre-shift input).
            for (std::size_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                const bool parentCleanBeforeShift =
                    (d + 1U == engine::gpu::gpuSurfaceDomainCount) || domainClean[d + 1U];
                if (!parentCleanBeforeShift || domainClean[d]) {
                    continue;
                }
                aliveMinE[d] = std::max<std::int32_t>(0, aliveMinE[d] - colE[d]);
                aliveMaxE[d] = std::min<std::int32_t>(511, aliveMaxE[d] - colE[d]);
                aliveMinN[d] = std::max<std::int32_t>(0, aliveMinN[d] - colN[d]);
                aliveMaxN[d] = std::min<std::int32_t>(511, aliveMaxN[d] - colN[d]);
                if (aliveMinE[d] > aliveMaxE[d] || aliveMinN[d] > aliveMaxN[d]) {
                    domainClean[d] = true;
                }
            }
            if (domainClean[0] && domainClean[1] && domainClean[2] && domainClean[3]) {
                return true;
            }
        }
        return domainClean[0] && domainClean[1] && domainClean[2] && domainClean[3];
    };

    if (!suffixEvictsAllInitialDomains(minStartIndex)) {
        return false;
    }

    std::size_t lo = minStartIndex;
    std::size_t hi = shifts.size() - engine::gpu::gpuSurfaceDomainCount;
    while (lo < hi) {
        const std::size_t mid = lo + (hi - lo + 1U) / 2U;
        if (suffixEvictsAllInitialDomains(mid)) {
            lo = mid;
        } else {
            hi = mid - 1U;
        }
    }

    if (advancesCreationEvent) {
        CommittedSimulationEvent lastPrecedingEvent{};
        if (!readCommittedSimulationEventAt(
                persistence.committedSimulationEvents,
                tailEventIndex - 1ULL,
                lastPrecedingEvent
            )) {
            return false;
        }
        if (needsResidentInteriorCheckpoint && !downloadBufferBlocking(
                resources->gpuDevice,
                activeSurfaceAnchorInteriorBuffer(*resources),
                resources->surfaceAnchorInteriorDownloadBuffer,
                &history.creationInteriorColumn,
                static_cast<std::uint32_t>(sizeof(history.creationInteriorColumn))
            )) {
            return false;
        }
        const auto precedingEventStartClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
            lastPrecedingEvent.startElapsedClock, lastPrecedingEvent.startElapsedSeconds
        );
        history.creationEventIndex = tailEventIndex;
        history.creationElapsedClock = derivean::simulation::time::advanceSimulationClock(
            precedingEventStartClock, lastPrecedingEvent.deltaSeconds
        );
        history.creationElapsedTimeSeconds =
            derivean::simulation::time::toTotalSeconds(history.creationElapsedClock);
    }

    if (lo > 0U) {
        const RecordedSurfaceShift& rebaseShift = shifts[lo - 1U];
        history.creationAnchor = rebaseShift.targetAnchor;
        history.creationAnchorSpecificEnthalpyEquivalentKelvin =
            rebaseShift.planetFallbackSpecificEnthalpyEquivalentKelvin;
        history.creationThermalColumnDepthMeters = rebaseShift.planetThermalColumnDepthMeters;
        history.creationPrimaryMaterial = rebaseShift.primaryFluidMaterial;
        history.creationPlanetSnapshotEpoch = rebaseShift.planetSnapshotEpoch;
        history.hasCreationSpatialPatch = rebaseShift.hasSpatialPatch;
        history.creationDomainShiftRemainderEastMeters = rebaseShift.postShiftRemainderEastMeters;
        history.creationDomainShiftRemainderNorthMeters = rebaseShift.postShiftRemainderNorthMeters;

        const std::size_t interiorSearchFloor = advancesCreationEvent ? tailStart : 0U;
        bool updatedInterior = false;
        for (std::size_t k = lo; k > interiorSearchFloor; --k) {
            if (shifts[k - 1U].updatesInteriorColumn) {
                history.creationInteriorColumn = shifts[k - 1U].targetInteriorColumn;
                updatedInterior = true;
                break;
            }
        }
        if (!updatedInterior && advancesCreationEvent) {
            for (std::size_t k = lo; k < shifts.size(); ++k) {
                if (shifts[k].updatesInteriorColumn) {
                    history.creationInteriorColumn = shifts[k].targetInteriorColumn;
                    break;
                }
            }
        }

        shifts.erase(shifts.begin(), shifts.begin() + static_cast<std::ptrdiff_t>(lo));
        if (shifts.capacity() > std::max<std::size_t>(64U, shifts.size() * 2U)) {
            shifts.shrink_to_fit();
        }
        if (!history.appliedModifications.empty()) {
            // Prune evicted pre-compaction modifications (already persisted permanently on S^2 in
            // persistence.persistentModifiedSites) and re-index surviving suffix modifications (#107, #113).
            std::vector<engine::voxel::SurfaceLocalModification> retainedModifications;
            retainedModifications.reserve(history.appliedModifications.size());
            for (auto modification : history.appliedModifications) {
                if (modification.appliedShiftCount >= lo) {
                    modification.appliedShiftCount -= lo;
                    retainedModifications.push_back(modification);
                }
            }
            history.appliedModifications = std::move(retainedModifications);
        }
    } else if (advancesCreationEvent) {
        for (std::size_t k = 0U; k < shifts.size(); ++k) {
            if (shifts[k].updatesInteriorColumn) {
                history.creationInteriorColumn = shifts[k].targetInteriorColumn;
                break;
            }
        }
    }
    return true;
}

} // namespace

SurfaceAnchorInteriorColumn sampleAuthoritativeHostInteriorColumn(
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept {
    // Sample the same continuous barycentric planetary field used for surface temperature/enthalpy
    // so crossing an SCVT Voronoi boundary never creates a discontinuous geothermal cliff (#93).
    const auto continuousSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        anchor.anchorDirection
    );
    const double columnDepthMeters = std::max(continuousSample.fluidDepthMeters, 0.0);
    // Pack the conserved readback quantity directly to preserve the sampled column energy.
    const double depthEnthalpy = columnDepthMeters > 0.0 ? continuousSample.columnEnthalpyEquivalentKelvinMeters : 0.0;
    const float depthEnthalpyHigh = static_cast<float>(depthEnthalpy);
    const float depthEnthalpyLow = static_cast<float>(depthEnthalpy - static_cast<double>(depthEnthalpyHigh));
    const float mantleDeltaHigh = static_cast<float>(continuousSample.mantleTemperatureDeltaKelvin);
    const float mantleDeltaLow =
        static_cast<float>(continuousSample.mantleTemperatureDeltaKelvin - static_cast<double>(mantleDeltaHigh));

    const auto primaryMaterial = worldState.currentPlanetState.primaryFluidMaterial;
    const auto equilibrium = derivean::simulation::material::equilibratePhaseFromEnthalpy(
        continuousSample.specificEnthalpyEquivalentKelvin,
        primaryMaterial
    );
    const float thermoSlot =
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(primaryMaterial));
    const float currentSlot =
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(equilibrium.effectiveMaterialIdentifier));

    return SurfaceAnchorInteriorColumn{
        depthEnthalpyHigh,
        depthEnthalpyLow,
        static_cast<float>(columnDepthMeters),
        thermoSlot,
        mantleDeltaHigh,
        mantleDeltaLow,
        static_cast<float>(continuousSample.crustThicknessMeters),
        currentSlot,
    };
}

std::uint64_t resolveCurrentPlanetSnapshotEpoch(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState
) noexcept {
    const auto synchronizedPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.lastSynchronizedPlanetClock, worldState.lastSyncedPlanetTimeSeconds
    );
    if (persistence.activePlanetSnapshotEpoch == 0ULL ||
        !persistence.hasCapturedPlanetSynchronizedClock ||
        worldState.currentPlanetState.completedStepCount != persistence.lastCapturedPlanetCompletedStepCount ||
        std::abs(derivean::simulation::time::computeSimulationClockDifferenceSeconds(
            synchronizedPlanetClock, persistence.lastCapturedPlanetSynchronizedClock
        )) > 1.0e-12) {
        persistence.activePlanetSnapshotEpoch += 1ULL;
        persistence.lastCapturedPlanetCompletedStepCount = worldState.currentPlanetState.completedStepCount;
        persistence.lastCapturedPlanetSynchronizedClock = synchronizedPlanetClock;
        persistence.lastCapturedPlanetSyncedTimeSeconds =
            derivean::simulation::time::toTotalSeconds(synchronizedPlanetClock);
        persistence.hasCapturedPlanetSynchronizedClock = true;
    }
    return persistence.activePlanetSnapshotEpoch;
}

std::size_t computePlanetStateHeapBytes(const derivean::simulation::planet::PlanetState& planetState) noexcept {
    const std::size_t doubleVectorCapacityCount =
        planetState.fluidDepthMeters.capacity() +
        planetState.bedrockElevationMeters.capacity() +
        planetState.momentumComponentX.capacity() +
        planetState.momentumComponentY.capacity() +
        planetState.momentumComponentZ.capacity() +
        planetState.depthTemperatureProduct.capacity() +
        planetState.temperatureKelvin.capacity() +
        planetState.solidFraction.capacity() +
        planetState.depthRateMetersPerSecond.capacity() +
        planetState.temperatureRateKelvinPerSecond.capacity() +
        planetState.outgoingLongwaveFluxWattsPerSquareMeter.capacity() +
        planetState.cumulativeRadiatedDepthTemperature.capacity() +
        planetState.incomingShortwaveFluxWattsPerSquareMeter.capacity() +
        planetState.cumulativeAbsorbedSolarDepthTemperature.capacity() +
        planetState.mantleTemperatureDeltaKelvin.capacity() +
        planetState.lowerMantleTemperatureDeltaKelvin.capacity() +
        planetState.broadUpperMantleDeltaKelvin.capacity() +
        planetState.crustThicknessMeters.capacity() +
        planetState.basalGeothermalFluxWattsPerSquareMeter.capacity() +
        planetState.cumulativeRadiogenicMantleDeltaKelvin.capacity() +
        planetState.cumulativeGeothermalDepthTemperature.capacity() +
        planetState.chemicalCrustThicknessMeters.capacity() +
        planetState.chemicalCrustMassKilogramsPerSquareMeter.capacity() +
        planetState.mantleSourceMassDeltaKilogramsPerSquareMeter.capacity() +
        planetState.mantleFelsicMassDeltaKilogramsPerSquareMeter.capacity() +
        planetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter.capacity() +
        planetState.upperMantleReplenishedFertileFraction.capacity() +
        planetState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.capacity() +
        planetState.crustFelsicFraction.capacity() +
        planetState.crustAgeSeconds.capacity() +
        planetState.lithosphereThicknessMeters.capacity() +
        planetState.crustBulkDensityKilogramsPerCubicMeter.capacity() +
        planetState.asthenosphereLog10ViscosityPascalSeconds.capacity() +
        planetState.dynamicTopographyMeters.capacity() +
        planetState.isostaticElevationMeters.capacity();
    return doubleVectorCapacityCount * sizeof(double) +
           planetState.cellMaterialIdentifiers.capacity() *
               sizeof(derivean::simulation::material::MaterialIdentifier);
}

std::size_t computePlanetCellSnapshotMapBytes(
    const std::unordered_map<std::uint64_t, engine::gpu::CompactPlanetCellSnapshot>& snapshotMap
) noexcept {
    constexpr std::size_t kApproximateNodeBytes =
        sizeof(std::pair<const std::uint64_t, engine::gpu::CompactPlanetCellSnapshot>) + 2U * sizeof(void*);
    return snapshotMap.size() * kApproximateNodeBytes + snapshotMap.bucket_count() * sizeof(void*);
}

std::size_t computeMaterializationVectorBytes(
    const std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>>& domainStates,
    const std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>>& modificationCounts
) noexcept {
    return domainStates.capacity() * sizeof(std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>) +
           modificationCounts.capacity() * sizeof(std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>);
}

ResidentReplayMemoryAccounting computeResidentReplayMemoryAccounting(
    const SurfaceRegionPersistenceState& persistence
) noexcept {
    ResidentReplayMemoryAccounting accounting{};
    accounting.committedEventLedgerBytes =
        computeCommittedSimulationEventLedgerBytes(persistence.committedSimulationEvents);
    accounting.committedEventLogicalCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    accounting.committedEventRunCount = persistence.committedSimulationEvents.eventRuns.size();

    accounting.shiftHistoryBytes =
        persistence.activeRegionHistory.appliedShifts.capacity() * sizeof(RecordedSurfaceShift) +
        persistence.replayState.replayShifts.capacity() * sizeof(RecordedSurfaceShift);
    accounting.modificationHistoryBytes =
        persistence.activeRegionHistory.appliedModifications.capacity() *
            sizeof(engine::voxel::SurfaceLocalModification) +
        persistence.replayState.replayModifications.capacity() *
            sizeof(engine::voxel::SurfaceLocalModification);
    accounting.visitedRegionHistoryRecordBytes =
        persistence.visitedRegionHistories.capacity() * sizeof(VisitedSurfaceRegionHistory);
    for (const VisitedSurfaceRegionHistory& history : persistence.visitedRegionHistories) {
        accounting.shiftHistoryBytes += history.appliedShifts.capacity() * sizeof(RecordedSurfaceShift);
        accounting.modificationHistoryBytes +=
            history.appliedModifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification);
    }

    accounting.planetCellSnapshotBytes = computePlanetCellSnapshotMapBytes(persistence.recordedPlanetCellSnapshots);

    accounting.persistentModifiedSiteMetadataBytes =
        persistence.persistentModifiedSites.capacity() * sizeof(PersistentModifiedSurfaceSite);
    for (const PersistentModifiedSurfaceSite& site : persistence.persistentModifiedSites) {
        accounting.persistentModifiedSiteMetadataBytes +=
            site.modifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification) +
            computeCommittedSimulationEventLedgerBytes(site.archivedPreWarpEvents) +
            computeCommittedSimulationEventLedgerBytes(site.pendingOrbitalWarpEvents);
        accounting.persistentModifiedSiteHotSnapshotBytes +=
            site.evolvedSurfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }

    accounting.surfaceRegionCacheMetadataBytes =
        persistence.surfaceRegionCache.capacity() * sizeof(CachedSurfaceRegion) +
        computeMaterializationVectorBytes(
            persistence.pendingAsyncCacheCapture.departingSiteMaterializationStates,
            persistence.pendingAsyncCacheCapture.departingSiteMaterializedModificationCounts
        );
    for (const CachedSurfaceRegion& cachedRegion : persistence.surfaceRegionCache) {
        accounting.surfaceRegionCacheMetadataBytes += computeMaterializationVectorBytes(
            cachedRegion.savedSiteMaterializationStates,
            cachedRegion.savedSiteMaterializedModificationCounts
        );
        accounting.surfaceRegionCacheSnapshotBytes +=
            cachedRegion.surfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }

    accounting.rollbackAndBackupBytes =
        computeMaterializationVectorBytes(
            persistence.replayState.pendingSubmissionSnapshot.persistentSiteMaterializationStates,
            persistence.replayState.pendingSubmissionSnapshot.persistentSiteMaterializedModificationCounts
        ) +
        computeMaterializationVectorBytes(
            persistence.pendingFrameSubmissionSnapshot.persistentSiteMaterializationStates,
            persistence.pendingFrameSubmissionSnapshot.persistentSiteMaterializedModificationCounts
        ) +
        persistence.pendingFrameSubmissionSnapshot.persistentSitePendingOrbitalWarpEventCounts.capacity() *
            sizeof(std::uint64_t);

    const PlanetResetPersistenceBackup& resetBackup = persistence.pendingPlanetResetPersistenceBackup;
    accounting.rollbackAndBackupBytes +=
        computePlanetStateHeapBytes(resetBackup.savedCurrentPlanetState) +
        computeCommittedSimulationEventLedgerBytes(resetBackup.committedSimulationEvents) +
        computePlanetCellSnapshotMapBytes(resetBackup.recordedPlanetCellSnapshots) +
        resetBackup.visitedRegionHistories.capacity() * sizeof(VisitedSurfaceRegionHistory) +
        resetBackup.activeRegionHistory.appliedShifts.capacity() * sizeof(RecordedSurfaceShift) +
        resetBackup.activeRegionHistory.appliedModifications.capacity() *
            sizeof(engine::voxel::SurfaceLocalModification) +
        resetBackup.persistentModifiedSites.capacity() * sizeof(PersistentModifiedSurfaceSite) +
        resetBackup.surfaceRegionCache.capacity() * sizeof(CachedSurfaceRegion);
    for (const VisitedSurfaceRegionHistory& backupHistory : resetBackup.visitedRegionHistories) {
        accounting.rollbackAndBackupBytes +=
            backupHistory.appliedShifts.capacity() * sizeof(RecordedSurfaceShift) +
            backupHistory.appliedModifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification);
    }
    for (const PersistentModifiedSurfaceSite& backupSite : resetBackup.persistentModifiedSites) {
        accounting.rollbackAndBackupBytes +=
            backupSite.modifications.capacity() * sizeof(engine::voxel::SurfaceLocalModification) +
            computeCommittedSimulationEventLedgerBytes(backupSite.archivedPreWarpEvents) +
            computeCommittedSimulationEventLedgerBytes(backupSite.pendingOrbitalWarpEvents);
        accounting.persistentModifiedSiteHotSnapshotBytes +=
            backupSite.evolvedSurfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }
    for (const CachedSurfaceRegion& backupCache : resetBackup.surfaceRegionCache) {
        accounting.rollbackAndBackupBytes += computeMaterializationVectorBytes(
            backupCache.savedSiteMaterializationStates,
            backupCache.savedSiteMaterializedModificationCounts
        );
        accounting.surfaceRegionCacheSnapshotBytes +=
            backupCache.surfaceCellStates.capacity() * sizeof(engine::gpu::GpuSurfaceCellState);
    }

    accounting.totalReplayMetadataBytes =
        accounting.committedEventLedgerBytes +
        accounting.shiftHistoryBytes +
        accounting.modificationHistoryBytes +
        accounting.visitedRegionHistoryRecordBytes +
        accounting.planetCellSnapshotBytes +
        accounting.persistentModifiedSiteMetadataBytes +
        accounting.surfaceRegionCacheMetadataBytes +
        accounting.rollbackAndBackupBytes;
    accounting.totalResidentReplayBytes =
        accounting.totalReplayMetadataBytes +
        accounting.surfaceRegionCacheSnapshotBytes +
        accounting.persistentModifiedSiteHotSnapshotBytes;
    return accounting;
}

std::size_t computeRetainedShiftHistoryBytes(const SurfaceRegionPersistenceState& persistence) noexcept {
    return computeResidentReplayMemoryAccounting(persistence).totalReplayMetadataBytes;
}

void compactCommittedSimulationEventLedger(SurfaceRegionPersistenceState& persistence) noexcept {
    // A cancelled frame can truncate appended events, so the existing runs must survive intact until submission.
    if (persistence.pendingFrameSubmissionSnapshot.isValid) {
        return;
    }
    const std::uint64_t totalEventCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    std::uint64_t minimumRetainedEventIndex = totalEventCount;

    if (persistence.replayState.isActive) {
        minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, persistence.replayState.replayEventCursor);
        minimumRetainedEventIndex =
            std::min(minimumRetainedEventIndex, persistence.replayState.replayStartEventIndex);
        if (persistence.replayState.pendingSubmissionSnapshot.isValid) {
            minimumRetainedEventIndex = std::min(
                minimumRetainedEventIndex,
                persistence.replayState.pendingSubmissionSnapshot.replayEventCursor
            );
        }
    }
    if (persistence.pendingAsyncCacheCapture.isActive) {
        minimumRetainedEventIndex =
            std::min(minimumRetainedEventIndex, persistence.pendingAsyncCacheCapture.savedCompletedStepCount);
    }
    for (const CachedSurfaceRegion& cachedRegion : persistence.surfaceRegionCache) {
        if (cachedRegion.hasValidSnapshot) {
            minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, cachedRegion.savedCompletedStepCount);
        }
    }
    minimumRetainedEventIndex =
        std::min(minimumRetainedEventIndex, persistence.activeRegionHistory.creationEventIndex);
    for (const VisitedSurfaceRegionHistory& visitedHistory : persistence.visitedRegionHistories) {
        minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, visitedHistory.creationEventIndex);
    }
    for (const PersistentModifiedSurfaceSite& persistentSite : persistence.persistentModifiedSites) {
        minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, persistentSite.creationEventIndex);
    }

    pruneCommittedSimulationEventLedgerPrefix(persistence.committedSimulationEvents, minimumRetainedEventIndex);
    enforceCommittedSimulationEventLedgerRunBound(persistence.committedSimulationEvents, totalEventCount);
}

void commitPendingFrameSubmission(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept {
    const auto& pendingFrame = persistence.pendingFrameSubmissionSnapshot;
    const bool appendedLiveShift = pendingFrame.isValid &&
        persistence.activeRegionHistory.appliedShifts.size() > pendingFrame.activeRegionAppliedShiftCount;
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        persistence.pendingPlanetResetPersistenceBackup = PlanetResetPersistenceBackup{};
    }
    // Rebase before pruning events. The new origin can depend on the clock of the last event before the shift.
    if (appendedLiveShift) {
        persistence.activeRegionHistory.hasDepartureBoundaryLedger = false;
        compactActiveRegionShiftHistoryIfFullyEvicted(persistence, &resources);
    }
    compactCommittedSimulationEventLedger(persistence);
}

void advancePendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    bool waitForCompletion
) {
    auto& capture = persistence.pendingAsyncCacheCapture;
    if (!capture.isActive) {
        return;
    }
    // Enforce a single 8 MiB harvest slice per desktop frame even when both pollCompletedReadbacks(false)
    // and preparePendingSurfaceTransition() execute in the same frame (#111 P3).
    if (!waitForCompletion && capture.harvestedSliceThisFrame) {
        return;
    }
    if (resources.gpuDevice == nullptr ||
        resources.surfaceDownloadBuffer == nullptr ||
        resources.ledgerDownloadBuffer == nullptr ||
        resources.surfaceAnchorInteriorDownloadBuffer == nullptr ||
        capture.targetCacheSlotIndex >= persistence.surfaceRegionCache.size()) {
        abortPendingAsyncSurfaceCacheCapture(resources, persistence);
        return;
    }

    if (!capture.isDownloadSignaled) {
        if (capture.downloadFence == nullptr) {
            capture.isDownloadSignaled = true;
        } else if (waitForCompletion) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &capture.downloadFence, 1U);
            capture.isDownloadSignaled = true;
        } else if (SDL_QueryGPUFence(resources.gpuDevice, capture.downloadFence)) {
            capture.isDownloadSignaled = true;
        } else {
            return;
        }
    }

    if (!capture.hasHarvestedLedgerAndInterior) {
        constexpr std::uint32_t ledgerBytes =
            engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
        constexpr std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));

        void* mappedLedger = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.ledgerDownloadBuffer, false);
        if (mappedLedger == nullptr) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
            return;
        }
        std::memcpy(capture.harvestedBoundaryLedger.data(), mappedLedger, ledgerBytes);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.ledgerDownloadBuffer);

        void* mappedInterior =
            SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorDownloadBuffer, false);
        if (mappedInterior == nullptr) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
            return;
        }
        std::memcpy(&capture.harvestedInteriorColumn, mappedInterior, anchorInteriorBytes);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorDownloadBuffer);

        applyHarvestedDepartureLedgerToHistories(persistence, capture);
        capture.hasHarvestedLedgerAndInterior = true;
    }

    constexpr std::size_t totalCellCount = static_cast<std::size_t>(engine::gpu::gpuSurfaceTotalCellCount);
    CachedSurfaceRegion& targetSlot = persistence.surfaceRegionCache[capture.targetCacheSlotIndex];
    if (capture.copiedCellCount < totalCellCount) {
        const std::size_t remainingCells = totalCellCount - capture.copiedCellCount;
        const std::size_t sliceCellCount = waitForCompletion
            ? remainingCells
            : std::min(remainingCells, PendingAsyncSurfaceCacheCapture::kCellsPerHarvestSlice);

        const std::size_t targetEndCellCount = capture.copiedCellCount + sliceCellCount;
        void* mappedSurface = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer, false);
        if (mappedSurface == nullptr) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
            return;
        }
        // Invalidate any prior snapshot in targetSlot BEFORE mutating its first cell so a subsequent slice
        // failure can never expose a partially overwritten old region (#111 P2).
        targetSlot.hasValidSnapshot = false;
        targetSlot.lastUsedSequenceNumber = 0ULL;
        const auto* sourceCells =
            static_cast<const engine::gpu::GpuSurfaceCellState*>(mappedSurface) + capture.copiedCellCount;
        if (targetSlot.surfaceCellStates.size() == capture.copiedCellCount) {
            // Cold slot: copy directly into reserved capacity without redundant zero-initialization (#111 Pass 2).
            if (targetSlot.surfaceCellStates.capacity() < totalCellCount) {
                targetSlot.surfaceCellStates.reserve(totalCellCount);
            }
            targetSlot.surfaceCellStates.insert(
                targetSlot.surfaceCellStates.end(),
                sourceCells,
                sourceCells + sliceCellCount
            );
        } else {
            // Warm reused slot: overwrite existing region storage in place (zero VirtualAlloc/VirtualFree).
            if (targetSlot.surfaceCellStates.size() < targetEndCellCount) {
                targetSlot.surfaceCellStates.resize(targetEndCellCount);
            }
            std::memcpy(
                targetSlot.surfaceCellStates.data() + capture.copiedCellCount,
                sourceCells,
                sliceCellCount * sizeof(engine::gpu::GpuSurfaceCellState)
            );
        }
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer);
        capture.copiedCellCount = targetEndCellCount;
        if (!waitForCompletion) {
            capture.harvestedSliceThisFrame = true;
        }
    }

    if (capture.copiedCellCount >= totalCellCount) {
        targetSlot.surfaceAnchor = capture.departingAnchor;
        targetSlot.savedCompletedStepCount = capture.savedCompletedStepCount;
        targetSlot.savedShiftCount = capture.departingShiftCount;
        targetSlot.savedMaximumModificationIdentifier = capture.departingMaximumModificationIdentifier;
        targetSlot.savedElapsedTimeSeconds = capture.savedElapsedTimeSeconds;
        targetSlot.savedElapsedClock = capture.savedElapsedClock;
        targetSlot.lastUsedSequenceNumber = capture.cacheAccessSequenceNumber;
        targetSlot.domainShiftRemainderEastMeters = capture.domainShiftRemainderEastMeters;
        targetSlot.domainShiftRemainderNorthMeters = capture.domainShiftRemainderNorthMeters;
        targetSlot.boundaryLedger = capture.harvestedBoundaryLedger;
        targetSlot.interiorColumn = capture.harvestedInteriorColumn;
        targetSlot.savedSiteMaterializationStates = std::move(capture.departingSiteMaterializationStates);
        targetSlot.savedSiteMaterializedModificationCounts =
            std::move(capture.departingSiteMaterializedModificationCounts);
        targetSlot.hasValidSnapshot = true;
        targetSlot.isAsyncCaptureInProgress = false;

        releasePendingAsyncCaptureFence(resources.gpuDevice, capture);
        capture = PendingAsyncSurfaceCacheCapture{};
    }
}

void discardPendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept {
    abortPendingAsyncSurfaceCacheCapture(resources, persistence);
}

void resetSurfaceRegionPersistence(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    bool clearCommittedTimeline,
    const GpuSimulationResources* resources
) {
    if (resources != nullptr) {
        discardPendingAsyncSurfaceCacheCapture(*resources, persistence);
    } else {
        persistence.pendingAsyncCacheCapture = PendingAsyncSurfaceCacheCapture{};
    }
    if (clearCommittedTimeline) {
        clearCommittedSimulationEventLedger(persistence.committedSimulationEvents, true);
        persistence.persistentModifiedSites.clear();
        persistence.persistentModifiedSites.shrink_to_fit();
        persistence.nextLocalModificationIdentifier = 0ULL;
    }
    persistence.cachedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.surfaceRegionCache.clear();
    persistence.visitedRegionHistories.clear();
    persistence.visitedRegionHistories.shrink_to_fit();
    persistence.replayState = PendingSurfaceReplayState{};
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
    persistence.recordedPlanetCellSnapshots = {};
    persistence.activePlanetSnapshotEpoch = 0ULL;
    persistence.lastCapturedPlanetCompletedStepCount = 0ULL;
    persistence.hasCapturedPlanetSynchronizedClock = false;
    persistence.lastCapturedPlanetSynchronizedClock = derivean::simulation::time::SimulationClock{};
    persistence.lastCapturedPlanetSyncedTimeSeconds = -1.0;

    const std::uint64_t snapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch initialSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            worldState.surfaceAnchor,
            snapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    const SurfaceAnchorInteriorColumn initialInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
    const auto creationClock = engine::world::readWorldSimulationClock(worldState);
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        worldState.surfaceAnchor,
        worldState.surfaceAnchor,
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents),
        derivean::simulation::time::toTotalSeconds(creationClock),
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        initialInteriorColumn,
        snapshotEpoch,
        initialSpatialPatch.hasSpatialSamples,
        {},
        {},
        {},
    };
    persistence.activeRegionHistory.creationElapsedClock = creationClock;
    persistence.visitedRegionHistories.push_back(persistence.activeRegionHistory);
}

void recordActiveRegionShift(
    SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& updatedAnchor,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double planetFallbackSpecificEnthalpyEquivalentKelvin,
    double planetThermalColumnDepthMeters,
    const SurfaceAnchorInteriorColumn& targetInteriorColumn,
    bool updatesInteriorColumn,
    std::uint64_t planetSnapshotEpoch,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    bool hasSpatialPatch,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderEastMeters,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderNorthMeters
) {
    persistence.activeRegionHistory.currentAnchor = updatedAnchor;
    persistence.activeRegionHistory.appliedShifts.push_back(RecordedSurfaceShift{
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents),
        shiftDeltaEastMeters,
        shiftDeltaNorthMeters,
        planetFallbackState,
        planetFallbackSpecificEnthalpyEquivalentKelvin,
        planetThermalColumnDepthMeters,
        updatedAnchor,
        targetInteriorColumn,
        planetSnapshotEpoch,
        primaryFluidMaterial,
        postShiftRemainderEastMeters,
        postShiftRemainderNorthMeters,
        updatesInteriorColumn,
        hasSpatialPatch,
    });

    // Keep the checkpoint and confirmed shift prefix until the open frame commits.
    if (persistence.pendingFrameSubmissionSnapshot.isValid) {
        return;
    }
    persistence.activeRegionHistory.hasDepartureBoundaryLedger = false;
    if (compactActiveRegionShiftHistoryIfFullyEvicted(persistence)) {
        compactCommittedSimulationEventLedger(persistence);
    }
}

void preparePendingSurfaceTransition(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr) {
        return;
    }

    // 1. If orbit-only macro time-warp advanced the planetary epoch, immediately invalidate pre-warp
    //    surface RAM caches and origin histories, while keeping activeSurfaceBufferMacroEpoch distinct
    //    until the GPU active surface buffer is actually rebuilt from the evolved planet (#87).
    if (worldState.orbitalMacroEpoch != persistence.cachedOrbitalMacroEpoch) {
        discardPendingAsyncSurfaceCacheCapture(resources, persistence);
        archiveCommittedEventsAndOrbitalWarpForPersistentSites(persistence);
        persistence.surfaceRegionCache.clear();
        persistence.visitedRegionHistories.clear();
        persistence.visitedRegionHistories.shrink_to_fit();
        if (persistence.replayState.isActive) {
            // The public transition retains the latest requested anchor, including any queued redirect.
            worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
            worldState.pendingSurfaceTransition.isReplayInProgress = false;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.0;
        }
        persistence.replayState = PendingSurfaceReplayState{};
        clearCommittedSimulationEventLedger(persistence.committedSimulationEvents, true);
        persistence.recordedPlanetCellSnapshots = {};
        persistence.activePlanetSnapshotEpoch = 0ULL;
        persistence.lastCapturedPlanetCompletedStepCount = 0ULL;
        persistence.hasCapturedPlanetSynchronizedClock = false;
        persistence.lastCapturedPlanetSynchronizedClock = derivean::simulation::time::SimulationClock{};
        persistence.lastCapturedPlanetSyncedTimeSeconds = -1.0;
        persistence.cachedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    }

    const bool activeSurfaceStale = (worldState.orbitalMacroEpoch != persistence.activeSurfaceBufferMacroEpoch);
    if (activeSurfaceStale &&
        !worldState.pendingSurfaceTransition.pendingRegionSwitch &&
        worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        worldState.pendingSurfaceTransition.previousAnchor = worldState.surfaceAnchor;
        worldState.pendingSurfaceTransition.targetAnchor = worldState.surfaceAnchor;
        worldState.pendingSurfaceTransition.isNearbyFootprintShift = false;
        worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = 0.0;
        worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = 0.0;
        worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
    }

    if ((worldState.pendingSurfaceTransition.pendingRegionSwitch || persistence.replayState.awaitingArrivalProbe) &&
        std::all_of(resources.probeFences.begin(), resources.probeFences.end(),
            [](const SDL_GPUFence* fence) { return fence != nullptr; })) {
        // An arrival stops recording frame probes, so a saturated ring needs a polling path even during replay.
        harvestCompletedProbeSlots(resources, worldState, false);
    }

    if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        // Harvest one 8 MiB slice of any background departing-region capture per frame (~0.2-0.8 ms)
        // before finalizing any pending arrival probe (#111).
        advancePendingAsyncSurfaceCacheCapture(resources, persistence, false);
        completePendingArrivalProbeIfReady(resources, persistence, worldState);
        return;
    }

    // A replay can move the simulation anchor before the authoritative arrival probe permits surface play.
    if (!worldState.pendingSurfaceTransition.departingPlayerMapPose) {
        worldState.pendingSurfaceTransition.departingPlayerMapPose = engine::player::computePlayerMapPose(worldState);
    }
    const auto transition = worldState.pendingSurfaceTransition;
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    const bool wasReplayActive = persistence.replayState.isActive;
    const bool hasUnsyncedLiveSurfaceShift =
        std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
        std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6;
    if (!activeSurfaceStale && !wasReplayActive &&
        computeGreatCircleDistanceMeters(
            worldState.surfaceAnchor.anchorDirection, transition.targetAnchor.anchorDirection, planetRadius
        ) < 1.0) {
        // The next frame can finish a pending shift or reset. Keep the landing queued until its
        // origin probe succeeds against the committed surface, which needs no cache or replay.
        if (hasUnsyncedLiveSurfaceShift || worldState.requiresGpuSurfaceReset ||
            !publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
            return;
        }
        worldState.pendingCrosshairTeleport = false;
        worldState.pendingSurfaceTransition = engine::world::SurfaceLandingTransition{};
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        return;
    }

    worldState.pendingSurfaceTransition.pendingRegionSwitch = false;
    const std::uint64_t executedStepCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);

    // Only stall to finish an earlier background departure capture if this transition will reuse
    // surfaceDownloadBuffer (!wasReplayActive && !activeSurfaceStale) or targets the exact region
    // currently being harvested. Mid-replay redirects to other targets keep harvesting 8 MiB/frame (#111 Pass 2).
    const bool targetsPendingCapturedRegion =
        persistence.pendingAsyncCacheCapture.isActive &&
        computeGreatCircleDistanceMeters(
            persistence.pendingAsyncCacheCapture.departingAnchor.anchorDirection,
            transition.targetAnchor.anchorDirection,
            planetRadius
        ) < 1.0;
    const bool willStartNewDepartureCapture = !wasReplayActive && !activeSurfaceStale;
    advancePendingAsyncSurfaceCacheCapture(
        resources,
        persistence,
        willStartNewDepartureCapture || targetsPendingCapturedRegion
    );

    auto findCached = [&](const engine::voxel::SurfaceAnchor& anchor) {
        return std::find_if(
            persistence.surfaceRegionCache.begin(),
            persistence.surfaceRegionCache.end(),
            [&](const CachedSurfaceRegion& entry) {
                return entry.hasValidSnapshot &&
                       !entry.isAsyncCaptureInProgress &&
                       computeGreatCircleDistanceMeters(
                           entry.surfaceAnchor.anchorDirection,
                           anchor.anchorDirection,
                           planetRadius
                       ) < 1.0;
            }
        );
    };

    if (auto protectedTarget = findCached(transition.targetAnchor);
        protectedTarget != persistence.surfaceRegionCache.end()) {
        protectedTarget->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
    }

    const bool savedHasDepartureBoundaryLedger = persistence.activeRegionHistory.hasDepartureBoundaryLedger;
    const std::uint64_t savedDepartureLedgerEventIndex = persistence.activeRegionHistory.departureLedgerEventIndex;
    const std::size_t savedDepartureLedgerShiftCount = persistence.activeRegionHistory.departureLedgerShiftCount;
    const auto savedDepartureBoundaryLedger = persistence.activeRegionHistory.departureBoundaryLedger;
    auto restoreDepartingDepartureLedgerState = [&]() noexcept {
        if (willStartNewDepartureCapture) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
        }
        persistence.activeRegionHistory.hasDepartureBoundaryLedger = savedHasDepartureBoundaryLedger;
        persistence.activeRegionHistory.departureLedgerEventIndex = savedDepartureLedgerEventIndex;
        persistence.activeRegionHistory.departureLedgerShiftCount = savedDepartureLedgerShiftCount;
        persistence.activeRegionHistory.departureBoundaryLedger = savedDepartureBoundaryLedger;
    };

    const engine::voxel::SurfaceAnchor& committedDepartingAnchor =
        !wasReplayActive && !activeSurfaceStale && hasUnsyncedLiveSurfaceShift
            ? persistence.activeRegionHistory.currentAnchor
            : transition.previousAnchor;
    const bool isSelfAnchorTransition =
        computeGreatCircleDistanceMeters(
            committedDepartingAnchor.anchorDirection,
            transition.targetAnchor.anchorDirection,
            planetRadius
        ) < 1.0;
    if (willStartNewDepartureCapture) {
        if (beginAsyncDepartingRegionCacheCapture(
                resources,
                persistence,
                worldState,
                committedDepartingAnchor,
                transition.targetAnchor,
                executedStepCount
            ) && isSelfAnchorTransition) {
            advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
        }
    }

    // Path A: Hot RAM cache hit. Commit GPU upload before mutating surface anchor, remainders, or replay (#111).
    if (auto cachedTarget = findCached(transition.targetAnchor);
        cachedTarget != persistence.surfaceRegionCache.end()) {
        if (!uploadActiveSurfaceAndLedger(
                resources,
                cachedTarget->surfaceCellStates,
                cachedTarget->boundaryLedger,
                cachedTarget->interiorColumn,
                false
            )) {
            std::fprintf(
                stderr,
                "[render] Path A surface cache upload failed; preserving departing surface and pending transition.\n"
            );
            restoreDepartingDepartureLedgerState();
            worldState.pendingSurfaceTransition = transition;
            return;
        }
        persistence.replayState = PendingSurfaceReplayState{};
        cachedTarget->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
        worldState.surfaceAnchor = cachedTarget->surfaceAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
        resources.domainShiftRemainderEastMeters = cachedTarget->domainShiftRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = cachedTarget->domainShiftRemainderNorthMeters;

        if (const VisitedSurfaceRegionHistory* targetHistory =
                findVisitedRegionHistory(persistence, transition.targetAnchor, planetRadius)) {
            persistence.activeRegionHistory = *targetHistory;
        } else {
            persistence.activeRegionHistory.currentAnchor = cachedTarget->surfaceAnchor;
        }
        // Restore exact materialization state baked into this cache snapshot so already-present sites
        // skip redundant compositing (preserving bit-exact Path A & boundary ledger) while external sites
        // created after capture remain Absent and composite cleanly (#113).
        for (std::size_t siteIndex = 0U; siteIndex < persistence.persistentModifiedSites.size(); ++siteIndex) {
            auto& site = persistence.persistentModifiedSites[siteIndex];
            if (siteIndex < cachedTarget->savedSiteMaterializationStates.size() &&
                site.latestModificationIdentifier <= cachedTarget->savedMaximumModificationIdentifier) {
                site.domainMaterializationState = cachedTarget->savedSiteMaterializationStates[siteIndex];
                if (siteIndex < cachedTarget->savedSiteMaterializedModificationCounts.size()) {
                    site.materializedModificationCountPerDomain =
                        cachedTarget->savedSiteMaterializedModificationCounts[siteIndex];
                } else {
                    site.materializedModificationCountPerDomain.fill(site.modifications.size());
                }
            } else {
                site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
                site.materializedModificationCountPerDomain.fill(0U);
            }
        }
        std::vector<engine::voxel::SurfaceLocalModification> postCacheModifications;
        for (const auto& modification : persistence.activeRegionHistory.appliedModifications) {
            if (modification.modificationIdentifier > cachedTarget->savedMaximumModificationIdentifier) {
                postCacheModifications.push_back(modification);
            }
        }
        queueOrCompleteSurfaceReplay(
            resources,
            persistence,
            worldState,
            cachedTarget->surfaceAnchor,
            cachedTarget->savedCompletedStepCount,
            executedStepCount,
            {},
            false,
            std::move(postCacheModifications),
            cachedTarget->savedShiftCount
        );
        if (!persistence.replayState.isActive) {
            advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
        }
        return;
    }

    // Path B: Evicted visited region deterministic reconstruction on GPU from compact origin + shift history (#112, #111).
    if (const VisitedSurfaceRegionHistory* evictedHistory =
            findVisitedRegionHistory(persistence, transition.targetAnchor, planetRadius)) {
        engine::gpu::SurfacePlanetSpatialPatch creationSpatialPatch{};
        if (evictedHistory->hasCreationSpatialPatch) {
            creationSpatialPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
                worldState.planetGrid,
                worldState.planetConfiguration,
                evictedHistory->creationAnchor,
                evictedHistory->creationPlanetSnapshotEpoch,
                persistence.recordedPlanetCellSnapshots
            );
        }
        if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
                resources,
                worldState.planetConfiguration,
                evictedHistory->creationAnchorSpecificEnthalpyEquivalentKelvin,
                evictedHistory->creationPrimaryMaterial,
                evictedHistory->creationAnchor,
                evictedHistory->creationElapsedTimeSeconds,
                evictedHistory->creationThermalColumnDepthMeters,
                creationSpatialPatch.hasSpatialSamples ? &creationSpatialPatch : nullptr,
                evictedHistory->creationInteriorColumn,
                false
            )) {
            std::fprintf(
                stderr,
                "[render] Path B GPU surface domain initialization failed; preserving departing surface and pending transition.\n"
            );
            restoreDepartingDepartureLedgerState();
            worldState.pendingSurfaceTransition = transition;
            return;
        }

        persistence.replayState = PendingSurfaceReplayState{};
        persistence.activeRegionHistory = *evictedHistory;
        worldState.surfaceAnchor = evictedHistory->currentAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
        resources.domainShiftRemainderEastMeters = evictedHistory->creationDomainShiftRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = evictedHistory->creationDomainShiftRemainderNorthMeters;

        // Path B rebuilds fresh from creationAnchor; mark all persistent sites Absent so modifications
        // applied in-line during replay mark themselves materialized (preserving bit-exact Path B) while
        // re-entering sites after > D3 detours composite cleanly at their exact replay shift (#113).
        for (auto& site : persistence.persistentModifiedSites) {
            site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
            site.materializedModificationCountPerDomain.fill(0U);
        }
        queueOrCompleteSurfaceReplay(
            resources,
            persistence,
            worldState,
            evictedHistory->creationAnchor,
            evictedHistory->creationEventIndex,
            executedStepCount,
            evictedHistory->appliedShifts,
            true,
            evictedHistory->appliedModifications,
            0U
        );
        if (!persistence.replayState.isActive) {
            advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
        }
        return;
    }

    // Path C: Nearby unvisited landing (< 12 km): coordinate-preserving live GPU shift from departing buffers.
    double nearbyShiftDeltaEastMeters = transition.nearbyDeltaEastMeters;
    double nearbyShiftDeltaNorthMeters = transition.nearbyDeltaNorthMeters;
    bool canExecuteNearbyShiftPathC = transition.isNearbyFootprintShift && !activeSurfaceStale;
    if (canExecuteNearbyShiftPathC && hasUnsyncedLiveSurfaceShift) {
        const double departingCosineAngle = std::clamp(
            derivean::simulation::math::computeDotProduct(
                committedDepartingAnchor.anchorDirection,
                transition.targetAnchor.anchorDirection
            ),
            -1.0,
            1.0
        );
        const double departingGreatCircleMeters = std::acos(departingCosineAngle) * planetRadius;
        const auto tangentDisplacement = derivean::simulation::math::subtractVectors(
            transition.targetAnchor.anchorDirection,
            derivean::simulation::math::scaleVector(committedDepartingAnchor.anchorDirection, departingCosineAngle)
        );
        const double tangentLength = derivean::simulation::math::computeVectorLength(tangentDisplacement);
        nearbyShiftDeltaEastMeters = 0.0;
        nearbyShiftDeltaNorthMeters = 0.0;
        if (tangentLength > 1.0e-12) {
            const auto unitGeodesicTangent =
                derivean::simulation::math::scaleVector(tangentDisplacement, 1.0 / tangentLength);
            nearbyShiftDeltaEastMeters =
                derivean::simulation::math::computeDotProduct(unitGeodesicTangent, committedDepartingAnchor.eastAxis) *
                departingGreatCircleMeters;
            nearbyShiftDeltaNorthMeters =
                derivean::simulation::math::computeDotProduct(unitGeodesicTangent, committedDepartingAnchor.northAxis) *
                departingGreatCircleMeters;
        }
        constexpr double liveShiftRadiusMeters = 12000.0;
        canExecuteNearbyShiftPathC =
            departingGreatCircleMeters < liveShiftRadiusMeters &&
            std::abs(nearbyShiftDeltaEastMeters) < liveShiftRadiusMeters &&
            std::abs(nearbyShiftDeltaNorthMeters) < liveShiftRadiusMeters;
    }
    if (canExecuteNearbyShiftPathC) {
        const bool needsBlockingPlanetSync = !hasCurrentPlanetSnapshot(resources, worldState);
        if (needsBlockingPlanetSync && !syncCurrentPlanetStateBlocking(resources, worldState)) {
            std::fprintf(stderr, "[render] Nearby landing is waiting for a usable planetary snapshot.\n");
            restoreDepartingDepartureLedgerState();
            worldState.pendingSurfaceTransition = transition;
            return;
        }
        const std::uint64_t nearbySnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
        const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            transition.targetAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch nearbySpatialPatch =
            engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.currentPlanetState,
                transition.targetAnchor,
                nearbySnapshotEpoch,
                persistence.recordedPlanetCellSnapshots
            );
        const glm::vec4 fallbackState{
            0.0f,
            static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
            static_cast<float>(
                derivean::simulation::material::computeGpuMaterialTableIndex(worldState.currentPlanetState.primaryFluidMaterial)
            ),
            static_cast<float>(anchorSample.bedrockElevationMeters),
        };
        // A queued redirect follows the previous scheduled anchor even while GPU replay is still catching up.
        const bool changesHostingPlanetCell = transition.targetAnchor.hostingPlanetCellIndex !=
            committedDepartingAnchor.hostingPlanetCellIndex;
        const SurfaceAnchorInteriorColumn targetInteriorColumn = changesHostingPlanetCell
            ? sampleAuthoritativeHostInteriorColumn(worldState, transition.targetAnchor)
            : SurfaceAnchorInteriorColumn{};

        auto expectedPostRemaindersEast = wasReplayActive
            ? (persistence.activeRegionHistory.appliedShifts.empty()
                   ? persistence.activeRegionHistory.creationDomainShiftRemainderEastMeters
                   : persistence.activeRegionHistory.appliedShifts.back().postShiftRemainderEastMeters)
            : resources.domainShiftRemainderEastMeters;
        auto expectedPostRemaindersNorth = wasReplayActive
            ? (persistence.activeRegionHistory.appliedShifts.empty()
                   ? persistence.activeRegionHistory.creationDomainShiftRemainderNorthMeters
                   : persistence.activeRegionHistory.appliedShifts.back().postShiftRemainderNorthMeters)
            : resources.domainShiftRemainderNorthMeters;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            expectedPostRemaindersEast[domainIndex] += nearbyShiftDeltaEastMeters;
            expectedPostRemaindersNorth[domainIndex] += nearbyShiftDeltaNorthMeters;
            expectedPostRemaindersEast[domainIndex] -=
                std::round(expectedPostRemaindersEast[domainIndex] / spacingMeters) * spacingMeters;
            expectedPostRemaindersNorth[domainIndex] -=
                std::round(expectedPostRemaindersNorth[domainIndex] / spacingMeters) * spacingMeters;
        }
        const RecordedSurfaceShift nearbyShift{
            executedStepCount,
            nearbyShiftDeltaEastMeters,
            nearbyShiftDeltaNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            transition.targetAnchor,
            targetInteriorColumn,
            nearbySnapshotEpoch,
            worldState.currentPlanetState.primaryFluidMaterial,
            expectedPostRemaindersEast,
            expectedPostRemaindersNorth,
            changesHostingPlanetCell,
            nearbySpatialPatch.hasSpatialSamples,
        };

        // If the departing site is still catching up via an active replay (#72, #81), keep that replay running
        // with its historical replayAnchor and schedule this nearby shift at the target epoch.
        if (wasReplayActive) {
            persistence.activeRegionHistory.currentAnchor = transition.targetAnchor;
            persistence.activeRegionHistory.appliedShifts.push_back(nearbyShift);
            upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);
            persistence.replayState.replayShifts.push_back(nearbyShift);
            if (needsBlockingPlanetSync) {
                persistence.replayState.deferReplayWorkThisFrame = true;
            }
            worldState.surfaceAnchor = transition.targetAnchor;
            worldState.surfaceAnchorGeneration += 1ULL;
            worldState.pendingCrosshairTeleport = false;
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
            return;
        }

        const std::uint32_t savedActiveSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
        const std::uint32_t savedActiveBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
        const std::uint32_t savedActiveAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
        const std::uint32_t savedProtectedSurfaceBufferIndex = resources.protectedPreRecordSurfaceBufferIndex;
        const std::uint32_t savedProtectedBoundaryLedgerBufferIndex =
            resources.protectedPreRecordDomainBoundaryLedgerBufferIndex;
        const std::uint32_t savedProtectedAnchorInteriorBufferIndex =
            resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex;
        const auto savedRemainderEastMeters = resources.domainShiftRemainderEastMeters;
        const auto savedRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
        std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> savedSiteMaterializationStates;
        std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> savedSiteMaterializedModificationCounts;
        savedSiteMaterializationStates.reserve(persistence.persistentModifiedSites.size());
        savedSiteMaterializedModificationCounts.reserve(persistence.persistentModifiedSites.size());
        for (const auto& site : persistence.persistentModifiedSites) {
            savedSiteMaterializationStates.push_back(site.domainMaterializationState);
            savedSiteMaterializedModificationCounts.push_back(site.materializedModificationCountPerDomain);
        }
        auto restorePathCProtectedBufferSlots = [&]() noexcept {
            resources.protectedPreRecordSurfaceBufferIndex = savedProtectedSurfaceBufferIndex;
            resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = savedProtectedBoundaryLedgerBufferIndex;
            resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = savedProtectedAnchorInteriorBufferIndex;
        };
        auto rollbackPathC = [&]() noexcept {
            restorePathCProtectedBufferSlots();
            resources.activeSurfaceBufferIndex = savedActiveSurfaceBufferIndex;
            resources.activeDomainBoundaryLedgerBufferIndex = savedActiveBoundaryLedgerBufferIndex;
            resources.activeSurfaceAnchorInteriorBufferIndex = savedActiveAnchorInteriorBufferIndex;
            resources.domainShiftRemainderEastMeters = savedRemainderEastMeters;
            resources.domainShiftRemainderNorthMeters = savedRemainderNorthMeters;
            const std::size_t restoreCount = std::min(
                savedSiteMaterializationStates.size(),
                persistence.persistentModifiedSites.size()
            );
            for (std::size_t siteIndex = 0U; siteIndex < restoreCount; ++siteIndex) {
                persistence.persistentModifiedSites[siteIndex].domainMaterializationState =
                    savedSiteMaterializationStates[siteIndex];
                persistence.persistentModifiedSites[siteIndex].materializedModificationCountPerDomain =
                    savedSiteMaterializedModificationCounts[siteIndex];
            }
            restoreDepartingDepartureLedgerState();
            worldState.pendingSurfaceTransition = transition;
        };

        if (!preparePersistentModifiedSitesForAnchor(resources, persistence, worldState, transition.targetAnchor)) {
            rollbackPathC();
            return;
        }
        const engine::gpu::GpuCrustReliefParams nearbyCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, transition.targetAnchor);
        const double fallbackFloorTemperatureKelvin =
            worldState.planetConfiguration.enableRadiativeCoolingToSpace
                ? std::min(
                      worldState.planetConfiguration.minimumTemperatureKelvin,
                      worldState.planetConfiguration.spaceBackgroundTemperatureKelvin
                  )
                : worldState.planetConfiguration.minimumTemperatureKelvin;
        SDL_GPUCommandBuffer* shiftCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (shiftCommandBuffer == nullptr) {
            std::fprintf(
                stderr,
                "[render] Path C failed to acquire GPU command buffer; deferring nearby landing transition.\n"
            );
            rollbackPathC();
            return;
        }
        resources.protectedPreRecordSurfaceBufferIndex = savedActiveSurfaceBufferIndex;
        resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = savedActiveBoundaryLedgerBufferIndex;
        resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = savedActiveAnchorInteriorBufferIndex;
        // The surface shift and any host replacement commit as one preflight-validated GPU transaction.
        if (!dispatchSurfaceShift(
                shiftCommandBuffer,
                resources,
                nearbyShiftDeltaEastMeters,
                nearbyShiftDeltaNorthMeters,
                fallbackState,
                anchorSample.specificEnthalpyEquivalentKelvin,
                anchorSample.fluidDepthMeters,
                &nearbySpatialPatch,
                &nearbyCrustRelief,
                nearbyShift.updatesInteriorColumn ? &nearbyShift.targetInteriorColumn : nullptr,
                fallbackFloorTemperatureKelvin
            )) {
            std::fprintf(
                stderr,
                "[render] Path C GPU interior upload or shift dispatch failed; rolling back active buffer and pending transition.\n"
            );
            SDL_CancelGPUCommandBuffer(shiftCommandBuffer);
            rollbackPathC();
            return;
        }
        if (!compositePersistentModifiedSitesOnCommandBuffer(
                shiftCommandBuffer, resources, persistence, worldState, transition.targetAnchor, false
            )) {
            std::fprintf(
                stderr,
                "[render] Path C persistent site composite failed; rolling back active buffer and pending transition.\n"
            );
            SDL_CancelGPUCommandBuffer(shiftCommandBuffer);
            if (resources.failedSurfaceWriteCommandBuffer == shiftCommandBuffer) {
                resources.failedSurfaceWriteCommandBuffer = nullptr;
            }
            rollbackPathC();
            return;
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
        if (fence == nullptr) {
            std::fprintf(
                stderr,
                "[render] Path C GPU shift submission failed; rolling back active buffer and pending transition.\n"
            );
            rollbackPathC();
            return;
        }
        SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        restorePathCProtectedBufferSlots();

        worldState.surfaceAnchor = transition.targetAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
        persistence.activeRegionHistory.currentAnchor = transition.targetAnchor;
        persistence.activeRegionHistory.hasDepartureBoundaryLedger = false;
        persistence.activeRegionHistory.appliedShifts.push_back(nearbyShift);
        const bool isArrivalProbeReady = publishAuthoritativeGpuOriginFootProbe(resources, worldState, true);
        if (isArrivalProbeReady) {
            // Complete the departure capture before compaction can read the resident interior into shared staging.
            advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
        }
        if (compactActiveRegionShiftHistoryIfFullyEvicted(persistence, &resources)) {
            compactCommittedSimulationEventLedger(persistence);
        }
        upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

        if (isArrivalProbeReady) {
            worldState.pendingSurfaceTransition.isReplayInProgress = false;
            worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
            engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        } else {
            persistence.replayState = PendingSurfaceReplayState{};
            persistence.replayState.isActive = true;
            persistence.replayState.awaitingArrivalProbe = true;
            persistence.replayState.replayEventCursor = executedStepCount;
            persistence.replayState.replayStartEventIndex = executedStepCount;
            persistence.replayState.replayAnchor = transition.targetAnchor;
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        }
        return;
    }

    // Path D: Brand-new distant unvisited region initialized directly on GPU from live synced planet state (#112, #111).
    if (!hasCurrentPlanetSnapshot(resources, worldState) && !syncCurrentPlanetStateBlocking(resources, worldState)) {
        std::fprintf(stderr, "[render] New landing is waiting for a usable planetary snapshot.\n");
        restoreDepartingDepartureLedgerState();
        worldState.pendingSurfaceTransition = transition;
        return;
    }
    const std::uint64_t newRegionSnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        transition.targetAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch newSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            transition.targetAnchor,
            newRegionSnapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    const SurfaceAnchorInteriorColumn newInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, transition.targetAnchor);
    if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
            resources,
            worldState.planetConfiguration,
            anchorSample.specificEnthalpyEquivalentKelvin,
            worldState.currentPlanetState.primaryFluidMaterial,
            transition.targetAnchor,
            worldState.elapsedSimulationSeconds,
            anchorSample.fluidDepthMeters,
            newSpatialPatch.hasSpatialSamples ? &newSpatialPatch : nullptr,
            newInteriorColumn,
            true
        )) {
        std::fprintf(
            stderr,
            "[render] Path D GPU surface domain initialization failed; preserving departing surface and pending transition.\n"
        );
        restoreDepartingDepartureLedgerState();
        worldState.pendingSurfaceTransition = transition;
        return;
    }

    persistence.replayState = PendingSurfaceReplayState{};
    worldState.surfaceAnchor = transition.targetAnchor;
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    resources.domainShiftRemainderEastMeters.fill(0.0);
    resources.domainShiftRemainderNorthMeters.fill(0.0);
    const auto newRegionCreationClock = engine::world::readWorldSimulationClock(worldState);
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        transition.targetAnchor,
        transition.targetAnchor,
        executedStepCount,
        derivean::simulation::time::toTotalSeconds(newRegionCreationClock),
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        newInteriorColumn,
        newRegionSnapshotEpoch,
        newSpatialPatch.hasSpatialSamples,
        {},
        {},
        {},
    };
    persistence.activeRegionHistory.creationElapsedClock = newRegionCreationClock;
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    bool pathDSiteCompositeSucceeded = true;
    if (!persistence.persistentModifiedSites.empty()) {
        for (auto& site : persistence.persistentModifiedSites) {
            site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
            site.materializedModificationCountPerDomain.fill(0U);
        }
        if (doesAnchorNeedPersistentSiteCompositing(persistence, worldState, transition.targetAnchor)) {
            pathDSiteCompositeSucceeded = false;
            if (preparePersistentModifiedSitesForAnchor(resources, persistence, worldState, transition.targetAnchor)) {
                if (SDL_GPUCommandBuffer* compositeCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice)) {
                    if (compositePersistentModifiedSitesOnCommandBuffer(
                            compositeCommandBuffer, resources, persistence, worldState, transition.targetAnchor, false
                        )) {
                        if (SDL_GPUFence* compositeFence =
                                SDL_SubmitGPUCommandBufferAndAcquireFence(compositeCommandBuffer)) {
                            SDL_WaitForGPUFences(resources.gpuDevice, true, &compositeFence, 1U);
                            SDL_ReleaseGPUFence(resources.gpuDevice, compositeFence);
                            pathDSiteCompositeSucceeded = true;
                        } else {
                            for (auto& site : persistence.persistentModifiedSites) {
                                site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
                                site.materializedModificationCountPerDomain.fill(0U);
                            }
                        }
                    } else {
                        SDL_CancelGPUCommandBuffer(compositeCommandBuffer);
                        for (auto& site : persistence.persistentModifiedSites) {
                            site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
                            site.materializedModificationCountPerDomain.fill(0U);
                        }
                    }
                }
            }
        }
    }
    if (pathDSiteCompositeSucceeded && publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
    } else {
        persistence.replayState.isActive = true;
        persistence.replayState.awaitingArrivalProbe = true;
        persistence.replayState.replayEventCursor = executedStepCount;
        persistence.replayState.replayStartEventIndex = executedStepCount;
        persistence.replayState.replayAnchor = transition.targetAnchor;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
}

} // namespace derivean::render::simulation
