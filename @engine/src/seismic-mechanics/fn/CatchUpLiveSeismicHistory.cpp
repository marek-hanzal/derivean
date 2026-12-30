#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/InternalLiveSeismicHelpers.hpp"

#include "ballistic-voxels/fn/AdvanceBallisticVoxelFlight.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/ScanNewmarkCliffScarp.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::seismicMechanics {
namespace detail {

void advanceRockfallBouldersAndPlumes(LiveSeismicSystem& system,
                                      const liveSurfaceTime::ExactLiveSurfaceTimestamp& evaluationTimestamp,
                                      const surfaceExplorer::SurfaceRelief* relief,
                                      std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                      LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext) {
    if (batchContext.failed) {
        return;
    }
    for (auto& boulder : system.rockfallBoulders) {
        const ballisticVoxels::BallisticVoxelFlightPhase flightPhase =
            ballisticVoxels::advanceBallisticVoxelFlightAndCooling(boulder, evaluationTimestamp);
        if (flightPhase == ballisticVoxels::BallisticVoxelFlightPhase::PendingLaunch) {
            boulder.ageSeconds = 0.0;
            continue;
        }
        if (flightPhase == ballisticVoxels::BallisticVoxelFlightPhase::Landed) {
            const bool landedIntoLiquid = relief != nullptr
                                              ? isWorldPositionMobileLiquid(relief, boulder.targetWorldPositionMeters)
                                              : boulder.pendingLiquidAbsorption;
            if (landedIntoLiquid) {
                outcome.landedIntoLiquidRockfallBoulders.push_back(buildLandedLiquidRockfallBoulderPacket(boulder));
            } else {
                auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
                auto committedBoulder = commitLandedRockfallBoulderIntoLedgerWithBatch(
                    ledger, boulder, system.planetRadiusMeters, &outcome.pendingHistoryEvents, system.sourceRunIdentity,
                    ++batchContext.eventSequence);
                if (!committedBoulder) {
                    batchContext.failed = true;
                    batchContext.errorMessage = std::move(committedBoulder.error());
                    return;
                }
                if (committedBoulder->emittedHistoryEvent) {
                    outcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
                        .targetKind = LiveSeismicHistoryBindingTargetKind::DepositedTalusPatch,
                        .batchEntryIndex = committedBoulder->historyBatchIndex,
                        .causeBatchEntryIndex = boulder.pendingLocalCauseBatchIndex,
                        .targetIndex = committedBoulder->patchIndex,
                    });
                }
                outcome.seismicLedgerChanged = true;
            }
            boulder.settled = true;
        }
    }
    std::erase_if(system.rockfallBoulders, [](const auto& boulder) noexcept {
        return boulder.settled;
    });
    for (auto& plume : system.activePlumes) {
        plume.instance.elapsedAgeSeconds = static_cast<float>(std::max(
            0.0, liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(evaluationTimestamp, plume.spawnTimestamp)));
    }
    std::erase_if(system.activePlumes, [](const ActiveVolumetricPlumeTrack& track) noexcept {
        return track.instance.elapsedAgeSeconds >= track.instance.totalLifetimeSeconds;
    });
}

} // namespace detail

LiveSeismicStepOutcome catchUpLiveSeismicHistoryAtRegion(
    LiveSeismicSystem& system, const liveSurfaceTime::ExactLiveSurfaceTimestamp& historyStartTimestamp,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& targetTimestamp, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief& relief, const glm::dvec3& regionDirectionUnit,
    double atmosphericPressureScale, simulation::history::CausalHistoryLedger* historyLedger) {
    LiveSeismicStepOutcome outcome{};
    if (!system.initialized || !(historyStartTimestamp < targetTimestamp)) {
        return outcome;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;

    const double regionLength = glm::length(regionDirectionUnit);
    const glm::dvec3 normalizedRegion = (std::isfinite(regionLength) && regionLength > 1.0e-9)
                                            ? (regionDirectionUnit / regionLength)
                                            : glm::dvec3{0.0, 1.0, 0.0};

    if (!system.hasCaughtUpRegion || system.caughtUpRegionsRunIdentity != system.sourceRunIdentity) {
        system.caughtUpRegionRecords.clear();
        system.caughtUpRegionsRunIdentity = system.sourceRunIdentity;
    }

    constexpr double exactSameRegionToleranceMeters = 100.0;
    SeismicRegionCatchUpRecord* matchedRegionRecord = nullptr;
    for (auto& record : system.caughtUpRegionRecords) {
        const double distanceMeters =
            system.planetRadiusMeters *
            std::acos(std::clamp(glm::dot(normalizedRegion, record.regionDirectionUnit), -1.0, 1.0));
        if (distanceMeters <= exactSameRegionToleranceMeters) {
            matchedRegionRecord = &record;
            break;
        }
    }

    liveSurfaceTime::ExactLiveSurfaceTimestamp effectiveStart = historyStartTimestamp;
    if (matchedRegionRecord != nullptr && matchedRegionRecord->lastProcessedTimestamp > effectiveStart &&
        matchedRegionRecord->lastProcessedTimestamp <= targetTimestamp) {
        effectiveStart = matchedRegionRecord->lastProcessedTimestamp;
    }

    detail::SeismicStepRollbackSnapshot rollbackSnapshot = detail::captureSeismicStepRollbackSnapshot(system);
    detail::SeismicHistoryBatchContext batchContext{};

    constexpr double permanentScarBatchDurationSeconds = 3'600.0;
    constexpr double transientSeismicWaveHorizonSeconds = 300.0;
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    liveSurfaceTime::ExactLiveSurfaceTimestamp batchStart = effectiveStart;
    while (batchStart < targetTimestamp && !batchContext.failed) {
        const liveSurfaceTime::ExactLiveSurfaceTimestamp nextBatch =
            liveSurfaceTime::advanceLiveSurfaceTimestamp(batchStart, permanentScarBatchDurationSeconds);
        const liveSurfaceTime::ExactLiveSurfaceTimestamp batchEnd =
            nextBatch < targetTimestamp ? nextBatch : targetTimestamp;
        const auto historicalEvents = generateTectonicSeismicEventsInInterval(
            system.planetSeed, batchStart, batchEnd, snapshot, &relief, normalizedRegion, system.planetRadiusMeters);

        for (SeismicWaveEvent wave : historicalEvents) {
            if (batchContext.failed) {
                break;
            }
            if (detail::hasProcessedTectonicSeismicEvent(system, wave.eventIdentifier)) {
                continue;
            }
            detail::recordProcessedTectonicSeismicEvent(system, wave.eventIdentifier, rollbackSnapshot, batchContext);
            if (batchContext.failed) {
                break;
            }
            const std::size_t waveBatchIndex =
                detail::ensureEarthquakeHistoryEventQueued(system, wave, outcome, batchContext);
            system.latestStrongestMagnitude = std::max(system.latestStrongestMagnitude, wave.momentMagnitude);

            const liveSurfaceTime::ExactLiveSurfaceTimestamp expiryTimestamp =
                liveSurfaceTime::advanceLiveSurfaceTimestamp(wave.originTimestamp,
                                                             wave.maximumPropagationLifetimeSeconds);
            const liveSurfaceTime::ExactLiveSurfaceTimestamp evaluationEnd =
                targetTimestamp < expiryTimestamp ? targetTimestamp : expiryTimestamp;
            liveSurfaceTime::ExactLiveSurfaceTimestamp sliceStart = wave.originTimestamp;
            while (sliceStart < evaluationEnd && !batchContext.failed) {
                const liveSurfaceTime::ExactLiveSurfaceTimestamp nextSlice{sliceStart.wholeSeconds + 1, 0.0};
                const liveSurfaceTime::ExactLiveSurfaceTimestamp sliceEnd =
                    nextSlice < evaluationEnd ? nextSlice : evaluationEnd;
                detail::evaluateCausalNearFieldFailuresForWave(system, wave, sliceStart, sliceEnd, snapshot, relief,
                                                               atmosphericPressureScale, mutableLedger, outcome,
                                                               batchContext);
                sliceStart = sliceEnd;
            }
            if (batchContext.failed) {
                break;
            }
            const double waveAgeAtTargetSeconds =
                liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(targetTimestamp, wave.originTimestamp);
            if (targetTimestamp < expiryTimestamp && waveAgeAtTargetSeconds <= transientSeismicWaveHorizonSeconds) {
                registerSeismicWaveEvent(system, wave);
                const std::size_t newlyActivatedIndex = outcome.newlyActivatedWaves.size();
                outcome.newlyActivatedWaves.push_back(wave);
                detail::bindNewlyActivatedWaveToBatch(outcome, newlyActivatedIndex, waveBatchIndex);
            }
        }

        detail::advanceRockfallBouldersAndPlumes(system, batchEnd, &relief, mutableLedger, outcome, batchContext);
        batchStart = batchEnd;
    }

    detail::advanceRockfallBouldersAndPlumes(system, targetTimestamp, &relief, mutableLedger, outcome, batchContext);

    if (system.currentTimestamp < targetTimestamp) {
        system.currentTimestamp = targetTimestamp;
    }
    const bool hasLedgerUpdate = mutableLedger != nullptr;
    if (mutableLedger) {
        if (outcome.seismicLedgerChanged) {
            ++mutableLedger->ledgerRevision;
        }
        mutableLedger->currentTimestamp = system.currentTimestamp;
    }

    if (!detail::finalizeDirectHistoryLedgerCommit(system, outcome, rollbackSnapshot, batchContext,
                                                   effectiveHistoryLedger, mutableLedger, hasLedgerUpdate,
                                                   hasLedgerUpdate)) {
        return outcome;
    }

    if (matchedRegionRecord != nullptr) {
        if (matchedRegionRecord->lastProcessedTimestamp < targetTimestamp) {
            matchedRegionRecord->lastProcessedTimestamp = targetTimestamp;
        }
    } else {
        const bool appended = system.caughtUpRegionRecords
                                  .append(SeismicRegionCatchUpRecord{
                                      .regionDirectionUnit = normalizedRegion,
                                      .lastProcessedTimestamp = targetTimestamp,
                                  })
                                  .has_value();
        static_cast<void>(appended);
    }
    system.lastCatchUpRegionDirectionUnit = normalizedRegion;
    system.hasCaughtUpRegion = true;
    return outcome;
}

} // namespace derivean::engine::seismicMechanics
