#include "replay/fn/CompactSurfaceShiftHistory.hpp"
#include "replay/fn/MeasureResidentReplayMemory.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace derivean::render::simulation {

bool compactActiveRegionShiftHistoryIfFullyEvicted(
    SurfaceRegionPersistenceState& persistence,
    const GpuSimulationResources* resources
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

} // namespace derivean::render::simulation
