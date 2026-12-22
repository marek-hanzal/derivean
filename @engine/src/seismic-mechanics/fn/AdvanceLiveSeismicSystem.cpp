// Cohesive live seismic system stepper (1,203 lines): advances world-fixed seismic waves, batched full-history
// regional permanent-scar catch-up, strictly causal near-field fissures & Newmark rockfalls, donor melt, plumes,
// and atomic Day-Time causal event batching with sub-second precision and concrete SurfaceTile spatial keys.
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"

#include "history/service/CausalHistoryLedger.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"
#include "seismic-mechanics/fn/ScanNewmarkCliffScarp.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::engine::seismicMechanics {
namespace {

struct SeismicHistoryBatchContext {
    std::unordered_map<std::uint64_t, std::size_t> waveBatchIndexByEventIdentifier;
    std::uint32_t eventSequence = 0U;
    bool failed = false;
    std::string errorMessage{};
};

struct SeismicStepRollbackSnapshot {
    surfaceBolides::ExactBolideTimestamp currentTimestamp{};
    std::vector<SeismicWaveEvent> activeWaves;
    std::vector<surfaceBolides::ActiveBallisticEjectaVoxel> rockfallBoulders;
    std::vector<ActiveVolumetricPlumeTrack> activePlumes;
    std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir> subsurfaceMeltDonors;
    SeismicGroundMotionSample latestObserverGroundMotion{};
    double latestStrongestMagnitude = 0.0;
    std::uint64_t visualRevision = 0U;
    glm::dvec3 lastCatchUpRegionDirectionUnit{0.0, 1.0, 0.0};
    bool hasCaughtUpRegion = false;
    std::vector<std::uint64_t> newlyProcessedTectonicIdentifiers;
    bool openedProcessedCandidate = false;
};

[[nodiscard]] SeismicStepRollbackSnapshot captureSeismicStepRollbackSnapshot(LiveSeismicSystem& system) {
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

[[nodiscard]] LiveSeismicStepOutcome makeFailedSeismicStepOutcome(std::string errorMessage) {
    LiveSeismicStepOutcome failed{};
    failed.mandatoryWriteFailed = true;
    failed.historyCommitError = std::move(errorMessage);
    return failed;
}

[[nodiscard]] std::int64_t computeFissureThermalBucket(const surfaceBolides::ExactBolideTimestamp& timestamp) noexcept {
    return static_cast<std::int64_t>(
        std::floor(timestamp.approximateTotalSeconds() / fissureThermalCoolingBucketSeconds));
}

[[nodiscard]] LiveSeismicLedger& ensureMutableSeismicLedger(LiveSeismicSystem& system,
                                                            std::shared_ptr<LiveSeismicLedger>& mutableLedger) {
    if (!mutableLedger) {
        mutableLedger = system.seismicLedger ? std::make_shared<LiveSeismicLedger>(*system.seismicLedger)
                                             : std::make_shared<LiveSeismicLedger>();
    }
    return *mutableLedger;
}

[[nodiscard]] bool ledgerContainsFissureIdentifier(const LiveSeismicSystem& system,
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

[[nodiscard]] bool ledgerContainsRockfallCarveIdentifier(const LiveSeismicSystem& system,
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

[[nodiscard]] bool hasProcessedTectonicSeismicEvent(const LiveSeismicSystem& system,
                                                    std::uint64_t eventIdentifier) noexcept {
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

[[nodiscard]] std::size_t ensureEarthquakeHistoryEventQueued(const LiveSeismicSystem& system,
                                                             const SeismicWaveEvent& wave,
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

void commitNearFieldBrittleFissureForWave(
    LiveSeismicSystem& system, SeismicWaveEvent& wave, const surfaceBolides::ExactBolideTimestamp& ruptureTimestamp,
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief& relief,
    const glm::dvec3& targetDirectionUnit, const LocalCrustalElasticProperties& elasticProperties,
    double atmosphericPressureScale, std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome,
    SeismicHistoryBatchContext& batchContext) {
    // Zero-shear-modulus liquid magma or ocean cannot sustain brittle ground fracture.
    if (batchContext.failed || !(elasticProperties.shearModulusPascals > 0.0) ||
        ledgerContainsFissureIdentifier(system, mutableLedger, wave.eventIdentifier)) {
        return;
    }
    const std::size_t waveBatchIndex = ensureEarthquakeHistoryEventQueued(system, wave, outcome, batchContext);
    const AuthoritativeMeltAvailabilitySample melt =
        sampleAuthoritativeShallowMeltAvailability(snapshot, &relief, targetDirectionUnit);
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, targetDirectionUnit, hint);
    const double groundElevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(surfaceSample.column);
    const glm::dvec3 groundWorld = targetDirectionUnit * (system.planetRadiusMeters + groundElevationMeters);
    const double fissureFloorAreaSquareMeters = computeBrittleFissureFloorAreaSquareMeters(wave.momentMagnitude);
    const ConservedFissureMeltTransaction meltTransaction =
        withdrawSubsurfaceMeltFromDonorLedger(system.subsurfaceMeltDonors, melt, fissureFloorAreaSquareMeters);
    PersistentSeismicFissureEdit fissure = buildBrittleSeismicFissureEdit(
        wave.eventIdentifier, ruptureTimestamp, targetDirectionUnit, wave.strikeAxisUnit, system.planetRadiusMeters,
        wave.momentMagnitude, elasticProperties, melt, &meltTransaction);
    fissure.causeEventIdentifier = wave.historyEventIdentifier;
    auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
    const auto appendedFissureIndex = ledger.fissures.append(fissure);
    if (!appendedFissureIndex) {
        batchContext.failed = true;
        batchContext.errorMessage = appendedFissureIndex.error();
        return;
    }

    const simulation::history::CarrierReference fissureCarrier = surfaceFlowPatch::makeSurfaceTileCarrierReference(
        targetDirectionUnit, system.planetRadiusMeters, wave.sourceSurfaceCellIndex);
    const simulation::time::ExactSeconds exactRuptureSeconds = ruptureTimestamp.toExactSeconds();
    const std::size_t fissureBatchIndex = outcome.pendingHistoryEvents.entries.size();
    outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
        .record =
            simulation::history::HistoryEventRecord{
                .causeEventIdentifier = waveBatchIndex == simulation::history::noLocalCauseEventIndex
                                            ? wave.historyEventIdentifier
                                            : simulation::history::invalidHistoryEventIdentifier,
                .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
                .eventKind = simulation::history::HistoryEventKind::FissureFormation,
                .position =
                    simulation::history::HistoryPosition{
                        .runIdentifier = system.sourceRunIdentity,
                        .exactTimeSeconds = exactRuptureSeconds,
                        .clockModeIdentifier = 1U,
                        .phaseIdentifier = 2U,
                        .substepIndex = ++batchContext.eventSequence,
                    },
                .carrier = fissureCarrier,
                .primaryQuantity = fissure.halfLengthMeters,
                .secondaryQuantity = meltTransaction.withdrawnVolumeCubicMeters,
                .payloadChannelIndex = static_cast<std::uint64_t>(*appendedFissureIndex),
            },
        .localCauseIndex = waveBatchIndex,
        .stableLocalKey = wave.eventIdentifier ^ 0xF155ULL,
        .mandatory = true,
    });
    outcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
        .targetKind = LiveSeismicHistoryBindingTargetKind::FissureEdit,
        .batchEntryIndex = fissureBatchIndex,
        .causeBatchEntryIndex = waveBatchIndex,
        .targetIndex = *appendedFissureIndex,
    });
    if (fissure.hasEmergentMelt && meltTransaction.authorized) {
        outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
            .record =
                simulation::history::HistoryEventRecord{
                    .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
                    .eventKind = simulation::history::HistoryEventKind::SurfaceFlowSplash,
                    .position =
                        simulation::history::HistoryPosition{
                            .runIdentifier = system.sourceRunIdentity,
                            .exactTimeSeconds = exactRuptureSeconds,
                            .clockModeIdentifier = 1U,
                            .phaseIdentifier = 3U,
                            .substepIndex = ++batchContext.eventSequence,
                        },
                    .carrier = fissureCarrier,
                    .primaryQuantity = meltTransaction.withdrawnVolumeCubicMeters,
                    .secondaryQuantity = meltTransaction.meltTemperatureKelvin,
                    .payloadChannelIndex = static_cast<std::uint64_t>(*appendedFissureIndex),
                },
            .localCauseIndex = fissureBatchIndex,
            .stableLocalKey = wave.eventIdentifier ^ 0x591A54ULL,
            .mandatory = true,
        });
    }

    const VolumetricPlumeInstance fissurePlume = buildFissureVolumetricPlumeInstance(
        fissure, groundWorld, system.surfaceGravityMetersPerSecondSquared, atmosphericPressureScale);
    if (fissurePlume.totalLifetimeSeconds > 0.0f && fissurePlume.dustDensityScale > 0.0f) {
        registerVolumetricPlumeTrack(system, wave.eventIdentifier ^ 0xF155ULL, ruptureTimestamp, fissurePlume);
    }
    const std::size_t openedFissureIndex = outcome.newlyOpenedFissures.size();
    outcome.newlyOpenedFissures.push_back(OpenedSeismicFissureRecord{
        .fissure = fissure,
        .meltAvailability = melt,
        .meltTransaction = meltTransaction,
    });
    outcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
        .targetKind = LiveSeismicHistoryBindingTargetKind::NewlyOpenedFissure,
        .batchEntryIndex = fissureBatchIndex,
        .causeBatchEntryIndex = waveBatchIndex,
        .targetIndex = openedFissureIndex,
    });
    outcome.seismicLedgerChanged = true;
}

void commitNearFieldRockfallForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                    const surfaceBolides::ExactBolideTimestamp& triggerTimestamp,
                                    const surfaceExplorer::SurfaceRelief* relief, CoseismicRockfallSpawnResult rockfall,
                                    std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome,
                                    SeismicHistoryBatchContext& batchContext) {
    if (batchContext.failed ||
        ledgerContainsRockfallCarveIdentifier(system, mutableLedger, rockfall.carveEdit.eventIdentifier)) {
        return;
    }
    const std::size_t waveBatchIndex = ensureEarthquakeHistoryEventQueued(system, wave, outcome, batchContext);
    auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
    rockfall.carveEdit.causeEventIdentifier = wave.historyEventIdentifier;
    const glm::dvec3 carveCenterDirection{
        rockfall.carveEdit.boundingCenterDirection.coordinateX,
        rockfall.carveEdit.boundingCenterDirection.coordinateY,
        rockfall.carveEdit.boundingCenterDirection.coordinateZ,
    };
    const double totalCarvedVolumeCubicMeters = rockfall.carveEdit.totalCarvedVolumeCubicMeters;
    const double maximumRemovedHeightMeters = static_cast<double>(rockfall.carveEdit.maximumRemovedHeightMeters);
    const std::uint64_t carveEventIdentifier = rockfall.carveEdit.eventIdentifier;
    const auto appendedCarveIndex = ledger.rockfallCarves.append(std::move(rockfall.carveEdit));
    if (!appendedCarveIndex) {
        batchContext.failed = true;
        batchContext.errorMessage = appendedCarveIndex.error();
        return;
    }

    const std::size_t rockfallBatchIndex = outcome.pendingHistoryEvents.entries.size();
    outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
        .record =
            simulation::history::HistoryEventRecord{
                .causeEventIdentifier = waveBatchIndex == simulation::history::noLocalCauseEventIndex
                                            ? wave.historyEventIdentifier
                                            : simulation::history::invalidHistoryEventIdentifier,
                .domainKind = simulation::history::HistoryDomainKind::SeismicMechanics,
                .eventKind = simulation::history::HistoryEventKind::RockfallTrigger,
                .position =
                    simulation::history::HistoryPosition{
                        .runIdentifier = system.sourceRunIdentity,
                        .exactTimeSeconds = triggerTimestamp.toExactSeconds(),
                        .clockModeIdentifier = 1U,
                        .phaseIdentifier = 2U,
                        .substepIndex = ++batchContext.eventSequence,
                    },
                .carrier = surfaceFlowPatch::makeSurfaceTileCarrierReference(
                    carveCenterDirection, system.planetRadiusMeters, wave.sourceSurfaceCellIndex),
                .primaryQuantity = totalCarvedVolumeCubicMeters,
                .secondaryQuantity = maximumRemovedHeightMeters,
                .payloadChannelIndex = static_cast<std::uint64_t>(*appendedCarveIndex),
            },
        .localCauseIndex = waveBatchIndex,
        .stableLocalKey = carveEventIdentifier,
        .mandatory = true,
    });
    outcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
        .targetKind = LiveSeismicHistoryBindingTargetKind::RockfallCarve,
        .batchEntryIndex = rockfallBatchIndex,
        .causeBatchEntryIndex = waveBatchIndex,
        .targetIndex = *appendedCarveIndex,
    });

    for (auto& boulder : rockfall.detachedBoulders) {
        boulder.causeHistoryEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
        boulder.pendingLocalCauseBatchIndex = rockfallBatchIndex;
        if (system.rockfallBoulders.size() >= maximumActiveRockfallBoulders) {
            const auto evictedBoulder = system.rockfallBoulders.front();
            system.rockfallBoulders.erase(system.rockfallBoulders.begin());
            if (!evictedBoulder.settled) {
                const bool evictedIntoLiquid =
                    relief != nullptr ? isWorldPositionMobileLiquid(relief, evictedBoulder.targetWorldPositionMeters)
                                      : evictedBoulder.pendingLiquidAbsorption;
                if (evictedIntoLiquid) {
                    outcome.landedIntoLiquidRockfallBoulders.push_back(
                        buildLandedLiquidRockfallBoulderPacket(evictedBoulder));
                } else {
                    auto committedBoulder = commitLandedRockfallBoulderIntoLedgerWithBatch(
                        ledger, evictedBoulder, system.planetRadiusMeters, &outcome.pendingHistoryEvents,
                        system.sourceRunIdentity, ++batchContext.eventSequence);
                    if (!committedBoulder) {
                        batchContext.failed = true;
                        batchContext.errorMessage = std::move(committedBoulder.error());
                        return;
                    }
                    if (committedBoulder->emittedHistoryEvent) {
                        outcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
                            .targetKind = LiveSeismicHistoryBindingTargetKind::DepositedTalusPatch,
                            .batchEntryIndex = committedBoulder->historyBatchIndex,
                            .causeBatchEntryIndex = evictedBoulder.pendingLocalCauseBatchIndex,
                            .targetIndex = committedBoulder->patchIndex,
                        });
                    }
                }
            }
        }
        system.rockfallBoulders.push_back(std::move(boulder));
    }
    if (rockfall.dustPlume.totalLifetimeSeconds > 0.0f && rockfall.dustPlume.dustDensityScale > 0.0f) {
        registerVolumetricPlumeTrack(system, wave.eventIdentifier ^ 0x40C6D057ULL, triggerTimestamp,
                                     rockfall.dustPlume);
    }
    outcome.seismicLedgerChanged = true;
}

void evaluateCausalNearFieldFailuresForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                            const surfaceBolides::ExactBolideTimestamp& previousTimestamp,
                                            const surfaceBolides::ExactBolideTimestamp& targetTimestamp,
                                            const planetRun::Snapshot* snapshot,
                                            const surfaceExplorer::SurfaceRelief& relief,
                                            double atmosphericPressureScale,
                                            std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                            LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext) {
    if (batchContext.failed || !(wave.seismicMomentNewtonMeters > 0.0)) {
        return;
    }
    const bool needFissureCheck = wave.sourceKind == SeismicEventSourceKind::TectonicFaultRupture &&
                                  !wave.triggeredNearFieldFissure &&
                                  !ledgerContainsFissureIdentifier(system, mutableLedger, wave.eventIdentifier);
    const bool needRockfallCheck =
        !wave.triggeredNearFieldRockfall &&
        !ledgerContainsRockfallCarveIdentifier(system, mutableLedger, wave.eventIdentifier ^ 0x40C6ULL);
    if (!needFissureCheck && !needRockfallCheck) {
        return;
    }

    const double epicenterLength = glm::length(wave.epicenterDirectionUnit);
    if (!(epicenterLength > 1.0e-9)) {
        return;
    }
    const SeismicWaveArrivalTimesSeconds epicenterArrivals = computeSeismicWaveArrivalTimesSeconds(wave, 0.0);
    const surfaceBolides::ExactBolideTimestamp primaryArrivalTimestamp =
        surfaceBolides::advanceBolideTimestamp(wave.originTimestamp, epicenterArrivals.primaryWaveSeconds);
    const surfaceBolides::ExactBolideTimestamp expiryTimestamp =
        surfaceBolides::advanceBolideTimestamp(wave.originTimestamp, wave.maximumPropagationLifetimeSeconds);
    const surfaceBolides::ExactBolideTimestamp windowStart =
        previousTimestamp > primaryArrivalTimestamp ? previousTimestamp : primaryArrivalTimestamp;
    const surfaceBolides::ExactBolideTimestamp windowEnd =
        targetTimestamp < expiryTimestamp ? targetTimestamp : expiryTimestamp;
    if (windowEnd < windowStart) {
        return;
    }

    const glm::dvec3 epicenterUnit = wave.epicenterDirectionUnit / epicenterLength;
    const glm::dvec3 projectedStrike =
        wave.strikeAxisUnit - glm::dot(wave.strikeAxisUnit, epicenterUnit) * epicenterUnit;
    const glm::dvec3 referenceAxis =
        std::abs(epicenterUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 chartEastUnit = glm::length(projectedStrike) > 1.0e-6
                                         ? glm::normalize(projectedStrike)
                                         : glm::normalize(glm::cross(referenceAxis, epicenterUnit));
    const glm::dvec3 chartSouthUnit = glm::cross(chartEastUnit, epicenterUnit);

    const LocalCrustalElasticProperties elastic = sampleLocalCrustalElasticProperties(snapshot, &relief, epicenterUnit);
    const double effectiveFailureThreshold =
        fissureBrittleFailureStressDropPascals * (1.0 - 0.55 * elastic.plasticDamage);

    const double windowSpanSeconds =
        std::max(0.0, surfaceBolides::bolideTimestampDifferenceSeconds(windowEnd, windowStart));
    constexpr double maximumCausalSampleStepSeconds = 0.025;
    constexpr int maximumCausalSamplesPerStep = 128;
    const int sampleCount =
        windowSpanSeconds > 0.0
            ? std::clamp(static_cast<int>(std::ceil(windowSpanSeconds / maximumCausalSampleStepSeconds)), 1,
                         maximumCausalSamplesPerStep)
            : 1;

    struct CausalAccelerationCandidate {
        surfaceBolides::ExactBolideTimestamp sampleTimestamp{};
        double peakGroundAccelerationMetersPerSecondSquared = 0.0;
    };

    std::vector<CausalAccelerationCandidate> rockfallCandidates;
    double highestCandidateAcceleration = wave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared;

    for (int sampleIndex = 1; sampleIndex <= sampleCount; ++sampleIndex) {
        const surfaceBolides::ExactBolideTimestamp sampleTimestamp =
            (sampleIndex == sampleCount) ? windowEnd
                                         : surfaceBolides::advanceBolideTimestamp(
                                               windowStart, (windowSpanSeconds * static_cast<double>(sampleIndex)) /
                                                                static_cast<double>(sampleCount));
        const SeismicGroundMotionSample sample = evaluateSingleSeismicWaveMotion(
            wave, sampleTimestamp, epicenterUnit, chartEastUnit, epicenterUnit, chartSouthUnit);
        if (needFissureCheck && !wave.triggeredNearFieldFissure &&
            (sample.peakGroundAccelerationMetersPerSecondSquared >=
                 fissureMinimumPeakGroundAccelerationMetersPerSecondSquared ||
             sample.dynamicShearStressPascals >= effectiveFailureThreshold)) {
            commitNearFieldBrittleFissureForWave(system, wave, sampleTimestamp, snapshot, relief, epicenterUnit,
                                                 elastic, atmosphericPressureScale, mutableLedger, outcome,
                                                 batchContext);
            if (batchContext.failed) {
                return;
            }
            wave.triggeredNearFieldFissure = true;
        }
        if (needRockfallCheck) {
            const double candidateThreshold = std::max(0.25, highestCandidateAcceleration + 1.0e-3);
            if (sample.peakGroundAccelerationMetersPerSecondSquared > candidateThreshold) {
                highestCandidateAcceleration = sample.peakGroundAccelerationMetersPerSecondSquared;
                rockfallCandidates.push_back(CausalAccelerationCandidate{
                    .sampleTimestamp = sampleTimestamp,
                    .peakGroundAccelerationMetersPerSecondSquared = sample.peakGroundAccelerationMetersPerSecondSquared,
                });
            }
        }
        if ((!needFissureCheck || wave.triggeredNearFieldFissure) && !needRockfallCheck) {
            break;
        }
    }

    if (batchContext.failed || !needRockfallCheck || rockfallCandidates.empty()) {
        return;
    }
    const auto probeRockfallAtCandidate = [&](const CausalAccelerationCandidate& candidate) {
        return triggerCoseismicNewmarkRockfall(
            wave.eventIdentifier ^ 0x40C6ULL, system.planetSeed, candidate.sampleTimestamp, epicenterUnit,
            candidate.peakGroundAccelerationMetersPerSecondSquared, system.planetRadiusMeters,
            system.surfaceGravityMetersPerSecondSquared, atmosphericPressureScale, elastic, relief);
    };
    CoseismicRockfallSpawnResult latestRockfall = probeRockfallAtCandidate(rockfallCandidates.back());
    if (!latestRockfall.triggered) {
        wave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared =
            rockfallCandidates.back().peakGroundAccelerationMetersPerSecondSquared;
        return;
    }
    std::size_t lowerIndex = 0U;
    std::size_t upperIndex = rockfallCandidates.size() - 1U;
    CoseismicRockfallSpawnResult earliestRockfall = std::move(latestRockfall);
    while (lowerIndex < upperIndex) {
        const std::size_t middleIndex = lowerIndex + (upperIndex - lowerIndex) / 2U;
        CoseismicRockfallSpawnResult probeResult = probeRockfallAtCandidate(rockfallCandidates[middleIndex]);
        if (probeResult.triggered) {
            earliestRockfall = std::move(probeResult);
            upperIndex = middleIndex;
        } else {
            lowerIndex = middleIndex + 1U;
        }
    }
    const auto& winningCandidate = rockfallCandidates[upperIndex];
    wave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared =
        winningCandidate.peakGroundAccelerationMetersPerSecondSquared;
    commitNearFieldRockfallForWave(system, wave, winningCandidate.sampleTimestamp, &relief, std::move(earliestRockfall),
                                   mutableLedger, outcome, batchContext);
    if (!batchContext.failed) {
        wave.triggeredNearFieldRockfall = true;
    }
}

void advanceRockfallBouldersAndPlumes(LiveSeismicSystem& system,
                                      const surfaceBolides::ExactBolideTimestamp& evaluationTimestamp,
                                      const surfaceExplorer::SurfaceRelief* relief,
                                      std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                      LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext) {
    if (batchContext.failed) {
        return;
    }
    for (auto& boulder : system.rockfallBoulders) {
        boulder.ageSeconds = std::max(
            0.0, surfaceBolides::bolideTimestampDifferenceSeconds(evaluationTimestamp, boulder.launchTimestamp));
        const double flightTime = std::min(boulder.ageSeconds, boulder.flightDurationSeconds);
        boulder.worldPositionMeters =
            boulder.launchWorldPositionMeters + boulder.launchVelocityWorldMetersPerSecond * flightTime +
            0.5 * boulder.gravityAccelerationWorldMetersPerSecondSquared * (flightTime * flightTime);
        boulder.worldVelocityMetersPerSecond = boulder.launchVelocityWorldMetersPerSecond +
                                               boulder.gravityAccelerationWorldMetersPerSecondSquared * flightTime;
        if (boulder.ageSeconds >= boulder.flightDurationSeconds) {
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
        plume.instance.elapsedAgeSeconds = static_cast<float>(
            std::max(0.0, surfaceBolides::bolideTimestampDifferenceSeconds(evaluationTimestamp, plume.spawnTimestamp)));
    }
    std::erase_if(system.activePlumes, [](const ActiveVolumetricPlumeTrack& track) noexcept {
        return track.instance.elapsedAgeSeconds >= track.instance.totalLifetimeSeconds;
    });
}

[[nodiscard]] bool finalizeDirectHistoryLedgerCommit(LiveSeismicSystem& system, LiveSeismicStepOutcome& outcome,
                                                     const SeismicStepRollbackSnapshot& rollbackSnapshot,
                                                     SeismicHistoryBatchContext& batchContext,
                                                     simulation::history::CausalHistoryLedger* effectiveHistoryLedger,
                                                     std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                                     bool publishLedger, bool incrementVisualRevision) {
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

} // namespace

LandedLiquidRockfallBoulderPacket buildLandedLiquidRockfallBoulderPacket(
    const surfaceBolides::ActiveBallisticEjectaVoxel& boulder) noexcept {
    const double targetLength = glm::length(boulder.targetWorldPositionMeters);
    const glm::dvec3 landingDirectionUnit =
        (std::isfinite(targetLength) && targetLength > 1.0e-6)
            ? (boulder.targetWorldPositionMeters / targetLength)
            : (glm::length(boulder.chartUpUnit) > 1.0e-6 ? glm::normalize(boulder.chartUpUnit)
                                                         : glm::dvec3{0.0, 1.0, 0.0});
    const double landingFlightSeconds = std::max(boulder.flightDurationSeconds, 0.0);
    const glm::dvec3 landingVelocityWorldMetersPerSecond =
        boulder.launchVelocityWorldMetersPerSecond +
        boulder.gravityAccelerationWorldMetersPerSecondSquared * landingFlightSeconds;
    const double volumeCubicMeters = surfaceBolides::readBallisticEjectaPhysicalVolumeCubicMeters(boulder);
    const double densityKilogramsPerCubicMeter =
        std::max(static_cast<double>(boulder.densityKilogramsPerCubicMeter), 500.0);
    surfaceBolides::ActiveBallisticEjectaVoxel fallbackBoulder = boulder;
    fallbackBoulder.pendingLiquidAbsorption = false;
    fallbackBoulder.settled = false;
    return LandedLiquidRockfallBoulderPacket{
        .liquidAbsorptionPacket =
            surfaceBolides::LandedLiquidEjectaPacket{
                .ejectaVoxelIndex = 0U,
                .landingDirectionUnit = landingDirectionUnit,
                .impactVelocityWorldMetersPerSecond = landingVelocityWorldMetersPerSecond,
                .volumeCubicMeters = volumeCubicMeters,
                .massKilograms = volumeCubicMeters * densityKilogramsPerCubicMeter,
                .temperatureKelvin = static_cast<double>(boulder.temperatureKelvin),
                .specificHeatJoulesPerKilogramKelvin =
                    std::max(static_cast<double>(boulder.specificHeatJoulesPerKilogramKelvin), 100.0),
                .densityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter,
                .impactSpeedMetersPerSecond = glm::length(landingVelocityWorldMetersPerSecond),
            },
        .fallbackBoulder = std::move(fallbackBoulder),
    };
}

void resolveLandedLiquidRockfallHandoff(LiveSeismicSystem& system,
                                        std::span<const LandedLiquidRockfallBoulderPacket> landedBoulders,
                                        std::span<const std::uint8_t> absorbedByFlowPatch,
                                        bool& seismicLedgerChangedOut,
                                        simulation::history::CausalHistoryLedger* historyLedger,
                                        LiveSeismicStepOutcome* historyOutcomeOut) {
    seismicLedgerChangedOut = false;
    if (landedBoulders.empty()) {
        return;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    LiveSeismicStepOutcome localOutcome{};
    LiveSeismicStepOutcome& targetOutcome = historyOutcomeOut != nullptr ? *historyOutcomeOut : localOutcome;
    std::uint32_t depositionSequence = 0U;

    for (std::size_t packetIndex = 0U; packetIndex < landedBoulders.size(); ++packetIndex) {
        const bool wasAbsorbed = packetIndex < absorbedByFlowPatch.size() && absorbedByFlowPatch[packetIndex] != 0U;
        if (wasAbsorbed) {
            continue;
        }
        auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
        const auto& fallbackBoulder = landedBoulders[packetIndex].fallbackBoulder;
        auto committedBoulder = commitLandedRockfallBoulderIntoLedgerWithBatch(
            ledger, fallbackBoulder, system.planetRadiusMeters, &targetOutcome.pendingHistoryEvents,
            system.sourceRunIdentity, ++depositionSequence);
        if (!committedBoulder) {
            targetOutcome.mandatoryWriteFailed = true;
            targetOutcome.historyCommitError = std::move(committedBoulder.error());
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
            seismicLedgerChangedOut = false;
            return;
        }
        if (committedBoulder->emittedHistoryEvent) {
            targetOutcome.pendingHistoryBindings.push_back(LiveSeismicHistoryBinding{
                .targetKind = LiveSeismicHistoryBindingTargetKind::DepositedTalusPatch,
                .batchEntryIndex = committedBoulder->historyBatchIndex,
                .causeBatchEntryIndex = fallbackBoulder.pendingLocalCauseBatchIndex,
                .targetIndex = committedBoulder->patchIndex,
            });
        }
        seismicLedgerChangedOut = true;
    }

    if (mutableLedger) {
        ++mutableLedger->ledgerRevision;
        mutableLedger->currentTimestamp = system.currentTimestamp;
        if (effectiveHistoryLedger != nullptr && !targetOutcome.pendingHistoryEvents.empty()) {
            auto committed =
                effectiveHistoryLedger->recordEventBatch(targetOutcome.pendingHistoryEvents, system.sourceRunIdentity);
            if (!committed) {
                targetOutcome.mandatoryWriteFailed = true;
                targetOutcome.historyCommitError = std::move(committed.error());
                targetOutcome.pendingHistoryEvents.clear();
                targetOutcome.pendingHistoryBindings.clear();
                seismicLedgerChangedOut = false;
                return;
            }
            targetOutcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
            system.seismicLedger = std::move(mutableLedger);
            bindCommittedLiveSeismicHistoryIdentifiers(system, targetOutcome, *committed);
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
        } else {
            system.seismicLedger = std::move(mutableLedger);
        }
        ++system.visualRevision;
    }
}

void bindCommittedLiveSeismicHistoryIdentifiers(LiveSeismicSystem& system, LiveSeismicStepOutcome& outcome,
                                                const simulation::history::CommittedEventBatchResult& committedBatch) {
    const auto resolveIdentifier = [&](std::size_t batchIndex) noexcept -> std::uint64_t {
        if (batchIndex >= committedBatch.assignedEventIdentifiers.size()) {
            return simulation::history::invalidHistoryEventIdentifier;
        }
        return committedBatch.assignedEventIdentifiers[batchIndex];
    };

    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    const auto ensureLedgerForBinding = [&]() -> LiveSeismicLedger* {
        if (!system.seismicLedger) {
            return nullptr;
        }
        if (!mutableLedger) {
            mutableLedger = std::make_shared<LiveSeismicLedger>(*system.seismicLedger);
        }
        return mutableLedger.get();
    };

    for (const auto& binding : outcome.pendingHistoryBindings) {
        const std::uint64_t eventIdentifier = resolveIdentifier(binding.batchEntryIndex);
        const std::uint64_t causeIdentifier =
            binding.causeBatchEntryIndex != simulation::history::noLocalCauseEventIndex
                ? resolveIdentifier(binding.causeBatchEntryIndex)
                : simulation::history::invalidHistoryEventIdentifier;
        switch (binding.targetKind) {
        case LiveSeismicHistoryBindingTargetKind::ActiveWave:
            for (auto& wave : system.activeWaves) {
                if (wave.eventIdentifier == binding.waveEventIdentifier) {
                    wave.historyEventIdentifier = eventIdentifier;
                }
            }
            break;
        case LiveSeismicHistoryBindingTargetKind::NewlyActivatedWave:
            if (binding.targetIndex < outcome.newlyActivatedWaves.size()) {
                outcome.newlyActivatedWaves[binding.targetIndex].historyEventIdentifier = eventIdentifier;
            }
            break;
        case LiveSeismicHistoryBindingTargetKind::FissureEdit:
            if (LiveSeismicLedger* ledger = ensureLedgerForBinding();
                ledger != nullptr && binding.targetIndex < ledger->fissures.size()) {
                auto& fissure = ledger->fissures[binding.targetIndex];
                fissure.historyEventIdentifier = eventIdentifier;
                if (causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                    fissure.causeEventIdentifier = causeIdentifier;
                }
            }
            break;
        case LiveSeismicHistoryBindingTargetKind::NewlyOpenedFissure:
            if (binding.targetIndex < outcome.newlyOpenedFissures.size()) {
                auto& fissure = outcome.newlyOpenedFissures[binding.targetIndex].fissure;
                fissure.historyEventIdentifier = eventIdentifier;
                if (causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                    fissure.causeEventIdentifier = causeIdentifier;
                }
            }
            break;
        case LiveSeismicHistoryBindingTargetKind::RockfallCarve:
            if (LiveSeismicLedger* ledger = ensureLedgerForBinding();
                ledger != nullptr && binding.targetIndex < ledger->rockfallCarves.size()) {
                auto& carve = ledger->rockfallCarves[binding.targetIndex];
                carve.historyEventIdentifier = eventIdentifier;
                if (causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                    carve.causeEventIdentifier = causeIdentifier;
                }
            }
            break;
        case LiveSeismicHistoryBindingTargetKind::DepositedTalusPatch:
            if (LiveSeismicLedger* ledger = ensureLedgerForBinding();
                ledger != nullptr && binding.targetIndex < ledger->depositedTalusPatches.size()) {
                auto& patch = ledger->depositedTalusPatches[binding.targetIndex];
                patch.historyEventIdentifier = eventIdentifier;
                if (causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                    patch.causeEventIdentifier = causeIdentifier;
                }
            }
            break;
        }
    }

    for (auto& boulder : system.rockfallBoulders) {
        if (boulder.pendingLocalCauseBatchIndex != simulation::history::noLocalCauseEventIndex) {
            const std::uint64_t causeIdentifier = resolveIdentifier(boulder.pendingLocalCauseBatchIndex);
            if (causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                boulder.causeHistoryEventIdentifier = causeIdentifier;
            }
            boulder.pendingLocalCauseBatchIndex = simulation::history::noLocalCauseEventIndex;
        }
    }
    for (auto& landedPacket : outcome.landedIntoLiquidRockfallBoulders) {
        auto& fallbackBoulder = landedPacket.fallbackBoulder;
        if (fallbackBoulder.pendingLocalCauseBatchIndex != simulation::history::noLocalCauseEventIndex) {
            const std::uint64_t causeIdentifier = resolveIdentifier(fallbackBoulder.pendingLocalCauseBatchIndex);
            if (causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                fallbackBoulder.causeHistoryEventIdentifier = causeIdentifier;
            }
            fallbackBoulder.pendingLocalCauseBatchIndex = simulation::history::noLocalCauseEventIndex;
        }
    }

    if (mutableLedger) {
        system.seismicLedger = std::move(mutableLedger);
    }
}

LiveSeismicStepOutcome injectPhysicalNearFieldSeismicEvent(LiveSeismicSystem& system, const SeismicWaveEvent& waveEvent,
                                                           const planetRun::Snapshot* snapshot,
                                                           const surfaceExplorer::SurfaceRelief& relief,
                                                           const glm::dvec3& observerDirectionUnit,
                                                           double atmosphericPressureScale, bool allowGroundFissure,
                                                           bool allowNewmarkRockfall,
                                                           simulation::history::CausalHistoryLedger* historyLedger) {
    LiveSeismicStepOutcome outcome{};
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;
    const SeismicStepRollbackSnapshot rollbackSnapshot = captureSeismicStepRollbackSnapshot(system);
    SeismicHistoryBatchContext batchContext{};

    registerSeismicWaveEvent(system, waveEvent);
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    auto& registeredWave = system.activeWaves.back();
    const std::size_t waveBatchIndex =
        ensureEarthquakeHistoryEventQueued(system, registeredWave, outcome, batchContext);
    const std::size_t newlyActivatedIndex = outcome.newlyActivatedWaves.size();
    outcome.newlyActivatedWaves.push_back(registeredWave);
    bindNewlyActivatedWaveToBatch(outcome, newlyActivatedIndex, waveBatchIndex);
    registeredWave.triggeredNearFieldFissure = true;
    registeredWave.triggeredNearFieldRockfall = true;

    const glm::dvec3 targetDirection = glm::normalize(observerDirectionUnit);
    const LocalCrustalElasticProperties elastic =
        sampleLocalCrustalElasticProperties(snapshot, &relief, targetDirection);
    const double epicenterLength = glm::length(waveEvent.epicenterDirectionUnit);
    const glm::dvec3 epicenterUnit = (std::isfinite(epicenterLength) && epicenterLength > 1.0e-9)
                                         ? (waveEvent.epicenterDirectionUnit / epicenterLength)
                                         : targetDirection;
    const double planetRadiusMeters = std::max(waveEvent.planetRadiusMeters, system.planetRadiusMeters);
    const double epicentralAngleRadians = std::acos(std::clamp(glm::dot(targetDirection, epicenterUnit), -1.0, 1.0));
    const double epicentralDistanceMeters = planetRadiusMeters * epicentralAngleRadians;
    const double hypocentralDistanceMeters =
        std::hypot(epicentralDistanceMeters, std::max(waveEvent.hypocenterDepthMeters, 5.0));
    const double referenceNearFieldRadiusMeters = std::max(0.5 * waveEvent.faultLengthMeters, 1'000.0);
    const double distanceAttenuation =
        referenceNearFieldRadiusMeters / std::max(hypocentralDistanceMeters, referenceNearFieldRadiusMeters);
    const double peakAcceleration =
        (waveEvent.seismicMomentNewtonMeters > 0.0 && std::isfinite(waveEvent.momentMagnitude))
            ? std::clamp(0.45 * std::pow(10.0, 0.35 * (waveEvent.momentMagnitude - 3.0)) * distanceAttenuation, 0.0,
                         25.0)
            : 0.0;
    const double dominantFrequencyHertz = std::clamp(waveEvent.dominantFrequencyHertz, 0.5, 12.0);
    const double peakVelocityMetersPerSecond = peakAcceleration / (2.0 * std::numbers::pi * dominantFrequencyHertz);
    const bool supportsShearWaves = elastic.shearModulusPascals > 0.0 &&
                                    std::isfinite(waveEvent.shearWaveSpeedMetersPerSecond) &&
                                    waveEvent.shearWaveSpeedMetersPerSecond > 1.0e-3;
    const double dynamicStress = supportsShearWaves
                                     ? (std::max(waveEvent.crustDensityKilogramsPerCubicMeter, 1'000.0) *
                                        waveEvent.shearWaveSpeedMetersPerSecond * peakVelocityMetersPerSecond)
                                     : 0.0;
    const double effectiveFailureThreshold =
        fissureBrittleFailureStressDropPascals * (1.0 - 0.55 * elastic.plasticDamage);
    if (allowGroundFissure && elastic.shearModulusPascals > 0.0 &&
        (peakAcceleration >= fissureMinimumPeakGroundAccelerationMetersPerSecondSquared ||
         dynamicStress >= effectiveFailureThreshold)) {
        commitNearFieldBrittleFissureForWave(system, registeredWave, system.currentTimestamp, snapshot, relief,
                                             targetDirection, elastic, atmosphericPressureScale, mutableLedger, outcome,
                                             batchContext);
    }
    if (!batchContext.failed && allowNewmarkRockfall && elastic.shearModulusPascals > 0.0 && peakAcceleration > 0.25) {
        registeredWave.highestEvaluatedRockfallAccelerationMetersPerSecondSquared = peakAcceleration;
        CoseismicRockfallSpawnResult rockfall = triggerCoseismicNewmarkRockfall(
            registeredWave.eventIdentifier ^ 0x40C6ULL, system.planetSeed, system.currentTimestamp, targetDirection,
            peakAcceleration, system.planetRadiusMeters, system.surfaceGravityMetersPerSecondSquared,
            atmosphericPressureScale, elastic, relief);
        if (rockfall.triggered) {
            commitNearFieldRockfallForWave(system, registeredWave, system.currentTimestamp, &relief,
                                           std::move(rockfall), mutableLedger, outcome, batchContext);
        }
    }
    const bool hasLedgerUpdate = mutableLedger != nullptr;
    if (mutableLedger) {
        ++mutableLedger->ledgerRevision;
        mutableLedger->currentTimestamp = system.currentTimestamp;
    }
    static_cast<void>(finalizeDirectHistoryLedgerCommit(system, outcome, rollbackSnapshot, batchContext,
                                                        effectiveHistoryLedger, mutableLedger, hasLedgerUpdate,
                                                        hasLedgerUpdate));
    return outcome;
}

LiveSeismicStepOutcome catchUpLiveSeismicHistoryAtRegion(
    LiveSeismicSystem& system, const surfaceBolides::ExactBolideTimestamp& historyStartTimestamp,
    const surfaceBolides::ExactBolideTimestamp& targetTimestamp, const planetRun::Snapshot* snapshot,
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

    surfaceBolides::ExactBolideTimestamp effectiveStart = historyStartTimestamp;
    if (matchedRegionRecord != nullptr && matchedRegionRecord->lastProcessedTimestamp > effectiveStart &&
        matchedRegionRecord->lastProcessedTimestamp <= targetTimestamp) {
        effectiveStart = matchedRegionRecord->lastProcessedTimestamp;
    }

    SeismicStepRollbackSnapshot rollbackSnapshot = captureSeismicStepRollbackSnapshot(system);
    SeismicHistoryBatchContext batchContext{};

    // Separate permanent coseismic terrain scars (replayed across the full elapsed interval in deterministic batches
    // and deduplicated by event ID) from transient shaking waves (kept strictly within a short rolling horizon).
    constexpr double permanentScarBatchDurationSeconds = 3'600.0;
    constexpr double transientSeismicWaveHorizonSeconds = 300.0;
    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    surfaceBolides::ExactBolideTimestamp batchStart = effectiveStart;
    while (batchStart < targetTimestamp && !batchContext.failed) {
        const surfaceBolides::ExactBolideTimestamp nextBatch =
            surfaceBolides::advanceBolideTimestamp(batchStart, permanentScarBatchDurationSeconds);
        const surfaceBolides::ExactBolideTimestamp batchEnd = nextBatch < targetTimestamp ? nextBatch : targetTimestamp;
        const auto historicalEvents = generateTectonicSeismicEventsInInterval(
            system.planetSeed, batchStart, batchEnd, snapshot, &relief, normalizedRegion, system.planetRadiusMeters);

        for (SeismicWaveEvent wave : historicalEvents) {
            if (batchContext.failed) {
                break;
            }
            if (hasProcessedTectonicSeismicEvent(system, wave.eventIdentifier)) {
                continue;
            }
            recordProcessedTectonicSeismicEvent(system, wave.eventIdentifier, rollbackSnapshot, batchContext);
            if (batchContext.failed) {
                break;
            }
            const std::size_t waveBatchIndex = ensureEarthquakeHistoryEventQueued(system, wave, outcome, batchContext);
            system.latestStrongestMagnitude = std::max(system.latestStrongestMagnitude, wave.momentMagnitude);

            // Step the wave across its causal near-field window in canonical integer-second slices matching 1 s live
            // stepping bit-for-bit.
            const surfaceBolides::ExactBolideTimestamp expiryTimestamp =
                surfaceBolides::advanceBolideTimestamp(wave.originTimestamp, wave.maximumPropagationLifetimeSeconds);
            const surfaceBolides::ExactBolideTimestamp evaluationEnd =
                targetTimestamp < expiryTimestamp ? targetTimestamp : expiryTimestamp;
            surfaceBolides::ExactBolideTimestamp sliceStart = wave.originTimestamp;
            while (sliceStart < evaluationEnd && !batchContext.failed) {
                const surfaceBolides::ExactBolideTimestamp nextSlice{sliceStart.wholeSeconds + 1, 0.0};
                const surfaceBolides::ExactBolideTimestamp sliceEnd =
                    nextSlice < evaluationEnd ? nextSlice : evaluationEnd;
                evaluateCausalNearFieldFailuresForWave(system, wave, sliceStart, sliceEnd, snapshot, relief,
                                                       atmosphericPressureScale, mutableLedger, outcome, batchContext);
                sliceStart = sliceEnd;
            }
            if (batchContext.failed) {
                break;
            }
            const double waveAgeAtTargetSeconds =
                surfaceBolides::bolideTimestampDifferenceSeconds(targetTimestamp, wave.originTimestamp);
            if (targetTimestamp < expiryTimestamp && waveAgeAtTargetSeconds <= transientSeismicWaveHorizonSeconds) {
                registerSeismicWaveEvent(system, wave);
                const std::size_t newlyActivatedIndex = outcome.newlyActivatedWaves.size();
                outcome.newlyActivatedWaves.push_back(wave);
                bindNewlyActivatedWaveToBatch(outcome, newlyActivatedIndex, waveBatchIndex);
            }
        }

        advanceRockfallBouldersAndPlumes(system, batchEnd, &relief, mutableLedger, outcome, batchContext);
        batchStart = batchEnd;
    }

    // Settle all historical rockfall boulders whose flight completed by targetTimestamp into permanent talus.
    advanceRockfallBouldersAndPlumes(system, targetTimestamp, &relief, mutableLedger, outcome, batchContext);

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

    if (!finalizeDirectHistoryLedgerCommit(system, outcome, rollbackSnapshot, batchContext, effectiveHistoryLedger,
                                           mutableLedger, hasLedgerUpdate, hasLedgerUpdate)) {
        return outcome;
    }

    if (matchedRegionRecord != nullptr) {
        if (matchedRegionRecord->lastProcessedTimestamp < targetTimestamp) {
            matchedRegionRecord->lastProcessedTimestamp = targetTimestamp;
        }
    } else {
        static_cast<void>(system.caughtUpRegionRecords.append(SeismicRegionCatchUpRecord{
            .regionDirectionUnit = normalizedRegion,
            .lastProcessedTimestamp = targetTimestamp,
        }));
    }
    system.lastCatchUpRegionDirectionUnit = normalizedRegion;
    system.hasCaughtUpRegion = true;
    return outcome;
}

LiveSeismicStepOutcome advanceLiveSeismicSystem(LiveSeismicSystem& system,
                                                const surfaceBolides::ExactBolideTimestamp& targetTimestamp,
                                                const planetRun::Snapshot* snapshot,
                                                const surfaceExplorer::SurfaceRelief& relief,
                                                const surfaceExplorer::SurfaceExplorer& explorer,
                                                double atmosphericPressureScale,
                                                simulation::history::CausalHistoryLedger* historyLedger) {
    LiveSeismicStepOutcome outcome{};
    const double deltaSeconds =
        surfaceBolides::bolideTimestampDifferenceSeconds(targetTimestamp, system.currentTimestamp);
    if (!system.initialized || !(deltaSeconds > 0.0)) {
        return outcome;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;

    const surfaceBolides::ExactBolideTimestamp previousTimestamp = system.currentTimestamp;
    const std::int64_t previousThermalBucket = computeFissureThermalBucket(previousTimestamp);
    const bool wasWarmBefore = anyLiveSeismicFissureVisiblyIncandescent(system.seismicLedger.get(), previousTimestamp);
    const glm::dvec3 observerDirection = surfaceExplorer::surfaceGroundDirection(explorer, system.planetRadiusMeters);

    SeismicStepRollbackSnapshot rollbackSnapshot = captureSeismicStepRollbackSnapshot(system);
    SeismicHistoryBatchContext batchContext{};

    const auto generatedEvents =
        generateTectonicSeismicEventsInInterval(system.planetSeed, previousTimestamp, targetTimestamp, snapshot,
                                                &relief, observerDirection, system.planetRadiusMeters);
    for (SeismicWaveEvent wave : generatedEvents) {
        if (batchContext.failed) {
            break;
        }
        if (!hasProcessedTectonicSeismicEvent(system, wave.eventIdentifier)) {
            recordProcessedTectonicSeismicEvent(system, wave.eventIdentifier, rollbackSnapshot, batchContext);
            if (batchContext.failed) {
                break;
            }
            const std::size_t waveBatchIndex = ensureEarthquakeHistoryEventQueued(system, wave, outcome, batchContext);
            registerSeismicWaveEvent(system, wave);
            const std::size_t newlyActivatedIndex = outcome.newlyActivatedWaves.size();
            outcome.newlyActivatedWaves.push_back(wave);
            bindNewlyActivatedWaveToBatch(outcome, newlyActivatedIndex, waveBatchIndex);
        }
    }

    system.currentTimestamp = targetTimestamp;

    std::shared_ptr<LiveSeismicLedger> mutableLedger;
    for (auto& wave : system.activeWaves) {
        if (batchContext.failed) {
            break;
        }
        evaluateCausalNearFieldFailuresForWave(system, wave, previousTimestamp, targetTimestamp, snapshot, relief,
                                               atmosphericPressureScale, mutableLedger, outcome, batchContext);
    }

    std::erase_if(system.activeWaves, [&](const SeismicWaveEvent& wave) noexcept {
        return surfaceBolides::bolideTimestampDifferenceSeconds(system.currentTimestamp, wave.originTimestamp) >
               wave.maximumPropagationLifetimeSeconds;
    });

    system.latestObserverGroundMotion = evaluateSuperposedSeismicGroundMotion(
        system.activeWaves, system.currentTimestamp, explorer, system.planetRadiusMeters);

    advanceRockfallBouldersAndPlumes(system, system.currentTimestamp, &relief, mutableLedger, outcome, batchContext);

    if (outcome.seismicLedgerChanged) {
        auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
        ++ledger.ledgerRevision;
        ledger.currentTimestamp = system.currentTimestamp;
    }

    const std::int64_t nextThermalBucket = computeFissureThermalBucket(system.currentTimestamp);
    const LiveSeismicLedger* activeLedger = mutableLedger ? mutableLedger.get() : system.seismicLedger.get();
    const bool isWarmNow = anyLiveSeismicFissureVisiblyIncandescent(activeLedger, system.currentTimestamp);
    const bool cooledBelow = wasWarmBefore && !isWarmNow;
    const bool shouldPublishLedger = mutableLedger || isWarmNow || cooledBelow;
    if (shouldPublishLedger) {
        auto& ledger = ensureMutableSeismicLedger(system, mutableLedger);
        ledger.currentTimestamp = system.currentTimestamp;
        if ((isWarmNow && nextThermalBucket > previousThermalBucket) || cooledBelow) {
            ++ledger.thermalBucketRevision;
            outcome.thermalCoolingBucketChanged = true;
        }
    }

    const bool shouldIncrementVisualRevision = !system.activeWaves.empty() || !system.rockfallBoulders.empty() ||
                                               !system.activePlumes.empty() || outcome.seismicLedgerChanged ||
                                               outcome.thermalCoolingBucketChanged;
    static_cast<void>(finalizeDirectHistoryLedgerCommit(system, outcome, rollbackSnapshot, batchContext,
                                                        effectiveHistoryLedger, mutableLedger, shouldPublishLedger,
                                                        shouldIncrementVisualRevision));
    return outcome;
}

} // namespace derivean::engine::seismicMechanics
