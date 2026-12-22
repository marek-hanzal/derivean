#include "seismic-mechanics/fn/InternalLiveSeismicHelpers.hpp"

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/ScanNewmarkCliffScarp.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <utility>

namespace derivean::engine::seismicMechanics::detail {

void commitNearFieldBrittleFissureForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                          const liveSurfaceTime::ExactLiveSurfaceTimestamp& ruptureTimestamp,
                                          const planetRun::Snapshot* snapshot,
                                          const surfaceExplorer::SurfaceRelief& relief,
                                          const glm::dvec3& targetDirectionUnit,
                                          const LocalCrustalElasticProperties& elasticProperties,
                                          double atmosphericPressureScale,
                                          std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                          LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext) {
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
                                    const liveSurfaceTime::ExactLiveSurfaceTimestamp& triggerTimestamp,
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

} // namespace derivean::engine::seismicMechanics::detail
