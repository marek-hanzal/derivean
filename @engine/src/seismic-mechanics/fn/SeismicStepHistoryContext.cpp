#include "seismic-mechanics/fn/InternalLiveSeismicHelpers.hpp"

#include "history/service/CausalHistoryLedger.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <utility>

namespace derivean::engine::seismicMechanics::detail {

SeismicStepRollbackSnapshot captureSeismicStepRollbackSnapshot(LiveSeismicSystem& system) {
    SeismicStepRollbackSnapshot snapshot{
        .currentTimestamp = system.currentTimestamp,
        .activeWaves = system.activeWaves,
        .rockfallBoulders = system.rockfallBoulders,
        .activePlumes = system.activePlumes,
        .subsurfaceMeltDonors = system.subsurfaceMeltDonors,
        .latestObserverGroundMotion = system.latestObserverGroundMotion,
        .latestStrongestMagnitude = system.latestStrongestMagnitude,
        .visualRevision = system.visualRevision,
        .lastCatchUpRegionDirectionUnit = system.lastCatchUpRegionDirectionUnit,
        .hasCaughtUpRegion = system.hasCaughtUpRegion,
        .openedProcessedCandidate = !system.processedTectonicEventIdentifiers.hasActiveCandidate(),
    };
    if (snapshot.openedProcessedCandidate) {
        system.processedTectonicEventIdentifiers.beginCandidate();
    }
    return snapshot;
}

void restoreSeismicStepRollbackSnapshot(LiveSeismicSystem& system, const SeismicStepRollbackSnapshot& snapshot) {
    system.currentTimestamp = snapshot.currentTimestamp;
    system.activeWaves = snapshot.activeWaves;
    system.rockfallBoulders = snapshot.rockfallBoulders;
    system.activePlumes = snapshot.activePlumes;
    system.subsurfaceMeltDonors = snapshot.subsurfaceMeltDonors;
    system.latestObserverGroundMotion = snapshot.latestObserverGroundMotion;
    system.latestStrongestMagnitude = snapshot.latestStrongestMagnitude;
    system.visualRevision = snapshot.visualRevision;
    system.lastCatchUpRegionDirectionUnit = snapshot.lastCatchUpRegionDirectionUnit;
    system.hasCaughtUpRegion = snapshot.hasCaughtUpRegion;
    for (const std::uint64_t identifier : snapshot.newlyProcessedTectonicIdentifiers) {
        system.processedTectonicEventIdentifierIndex.erase(identifier);
    }
    if (snapshot.openedProcessedCandidate) {
        system.processedTectonicEventIdentifiers.rollbackCandidate();
    }
}

void commitSeismicStepProcessedCandidate(LiveSeismicSystem& system, const SeismicStepRollbackSnapshot& snapshot) {
    if (snapshot.openedProcessedCandidate) {
        system.processedTectonicEventIdentifiers.commitCandidate();
    }
}

LiveSeismicStepOutcome makeFailedSeismicStepOutcome(std::string errorMessage) {
    LiveSeismicStepOutcome failed{};
    failed.mandatoryWriteFailed = true;
    failed.historyCommitError = std::move(errorMessage);
    return failed;
}

LiveSeismicLedger& ensureMutableSeismicLedger(LiveSeismicSystem& system,
                                              std::shared_ptr<LiveSeismicLedger>& mutableLedger) {
    if (!mutableLedger) {
        mutableLedger = system.seismicLedger ? std::make_shared<LiveSeismicLedger>(*system.seismicLedger)
                                             : std::make_shared<LiveSeismicLedger>();
    }
    return *mutableLedger;
}

bool ledgerContainsFissureIdentifier(const LiveSeismicSystem& system,
                                     const std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                     std::uint64_t eventIdentifier) noexcept {
    const LiveSeismicLedger* ledger = mutableLedger ? mutableLedger.get() : system.seismicLedger.get();
    if (ledger == nullptr) {
        return false;
    }
    return std::ranges::any_of(ledger->fissures,
                               [eventIdentifier](const PersistentSeismicFissureEdit& fissure) noexcept {
                                   return fissure.eventIdentifier == eventIdentifier;
                               });
}

bool ledgerContainsRockfallCarveIdentifier(const LiveSeismicSystem& system,
                                           const std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                           std::uint64_t eventIdentifier) noexcept {
    const LiveSeismicLedger* ledger = mutableLedger ? mutableLedger.get() : system.seismicLedger.get();
    if (ledger == nullptr) {
        return false;
    }
    return std::ranges::any_of(ledger->rockfallCarves,
                               [eventIdentifier](const PersistentRockfallCarveEdit& carve) noexcept {
                                   return carve.eventIdentifier == eventIdentifier;
                               });
}

bool hasProcessedTectonicSeismicEvent(const LiveSeismicSystem& system, std::uint64_t eventIdentifier) noexcept {
    return system.processedTectonicEventIdentifierIndex.contains(eventIdentifier);
}

void recordProcessedTectonicSeismicEvent(LiveSeismicSystem& system, std::uint64_t eventIdentifier,
                                         SeismicStepRollbackSnapshot& rollbackSnapshot,
                                         SeismicHistoryBatchContext& batchContext) {
    if (!system.processedTectonicEventIdentifierIndex.insert(eventIdentifier).second) {
        return;
    }
    rollbackSnapshot.newlyProcessedTectonicIdentifiers.push_back(eventIdentifier);
    if (auto appended = system.processedTectonicEventIdentifiers.append(eventIdentifier); !appended) {
        batchContext.failed = true;
        batchContext.errorMessage = std::move(appended.error());
    }
}

std::size_t ensureEarthquakeHistoryEventQueued(const LiveSeismicSystem& system, const SeismicWaveEvent& wave,
                                               LiveSeismicStepOutcome& outcome,
                                               SeismicHistoryBatchContext& batchContext) {
    if (wave.historyEventIdentifier != simulation::history::invalidHistoryEventIdentifier) {
        return simulation::history::noLocalCauseEventIndex;
    }
    if (const auto existing = batchContext.waveBatchIndexByEventIdentifier.find(wave.eventIdentifier);
        existing != batchContext.waveBatchIndexByEventIdentifier.end()) {
        return existing->second;
    }
    simulation::history::CarrierReference ruptureCarrier = surfaceFlowPatch::makeSurfaceTileCarrierReference(
        wave.epicenterDirectionUnit, system.planetRadiusMeters, wave.sourceSurfaceCellIndex);
    ruptureCarrier.carrierKind = simulation::history::CarrierKind::FaultSegment;
    const std::size_t batchIndex = outcome.pendingHistoryEvents.entries.size();
    outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
        .record =
            simulation::history::HistoryEventRecord{
                .causeEventIdentifier = wave.causeHistoryEventIdentifier,
                .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
                .eventKind = simulation::history::HistoryEventKind::EarthquakeRupture,
                .position =
                    simulation::history::HistoryPosition{
                        .runIdentifier = system.sourceRunIdentity,
                        .exactTimeSeconds = wave.originTimestamp.toExactSeconds(),
                        .clockModeIdentifier = 1U,
                        .phaseIdentifier = 1U,
                        .substepIndex = ++batchContext.eventSequence,
                    },
                .carrier = ruptureCarrier,
                .primaryQuantity = wave.momentMagnitude,
                .secondaryQuantity = wave.seismicMomentNewtonMeters,
            },
        .localCauseIndex = simulation::history::noLocalCauseEventIndex,
        .stableLocalKey = wave.eventIdentifier,
        .mandatory = true,
    });
    outcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
        .targetKind = LiveSeismicHistoryBindingTargetKind::ActiveWave,
        .batchEntryIndex = batchIndex,
        .waveEventIdentifier = wave.eventIdentifier,
    });
    batchContext.waveBatchIndexByEventIdentifier.emplace(wave.eventIdentifier, batchIndex);
    return batchIndex;
}

void bindNewlyActivatedWaveToBatch(LiveSeismicStepOutcome& outcome, std::size_t newlyActivatedWaveIndex,
                                   std::size_t waveBatchIndex) {
    if (waveBatchIndex == simulation::history::noLocalCauseEventIndex) {
        return;
    }
    outcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
        .targetKind = LiveSeismicHistoryBindingTargetKind::NewlyActivatedWave,
        .batchEntryIndex = waveBatchIndex,
        .targetIndex = newlyActivatedWaveIndex,
    });
}

bool finalizeDirectHistoryLedgerCommit(LiveSeismicSystem& system, LiveSeismicStepOutcome& outcome,
                                       const SeismicStepRollbackSnapshot& rollbackSnapshot,
                                       SeismicHistoryBatchContext& batchContext,
                                       simulation::history::CausalHistoryLedger* effectiveHistoryLedger,
                                       std::shared_ptr<LiveSeismicLedger>& mutableLedger, bool publishLedger,
                                       bool incrementVisualRevision) {
    if (batchContext.failed) {
        restoreSeismicStepRollbackSnapshot(system, rollbackSnapshot);
        outcome = makeFailedSeismicStepOutcome(std::move(batchContext.errorMessage));
        return false;
    }
    if (effectiveHistoryLedger != nullptr && !outcome.pendingHistoryEvents.empty()) {
        auto committed =
            effectiveHistoryLedger->recordEventBatch(outcome.pendingHistoryEvents, system.sourceRunIdentity);
        if (!committed) {
            restoreSeismicStepRollbackSnapshot(system, rollbackSnapshot);
            outcome = makeFailedSeismicStepOutcome(std::move(committed.error()));
            return false;
        }
        outcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
        if (publishLedger && mutableLedger) {
            system.seismicLedger = std::move(mutableLedger);
        }
        bindCommittedLiveSeismicHistoryIdentifiers(system, outcome, *committed);
        outcome.pendingHistoryEvents.clear();
        outcome.pendingHistoryBindings.clear();
    } else if (publishLedger && mutableLedger) {
        system.seismicLedger = std::move(mutableLedger);
    }
    commitSeismicStepProcessedCandidate(system, rollbackSnapshot);
    if (incrementVisualRevision) {
        ++system.visualRevision;
    }
    return true;
}

} // namespace derivean::engine::seismicMechanics::detail
