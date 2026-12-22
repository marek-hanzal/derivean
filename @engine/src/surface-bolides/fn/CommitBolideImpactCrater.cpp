#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"

#include <algorithm>
#include <utility>

namespace derivean::engine::surfaceBolides::detail {

std::optional<std::string> commitBolideDepositedEjectaVoxel(const LiveSurfaceBolideSystem& system,
                                                            LiveBolideStepMutationState& mutationState,
                                                            LiveSurfaceBolideStepOutcome& outcome,
                                                            const ActiveBallisticEjectaVoxel& voxel) {
    auto& ledger = mutationState.ensureMutableLedger(system);
    const auto deposited = commitLandedVoxelIntoDepositedPatchChannelWithBatch(
        ledger.depositedVoxelPatches, voxel, system.planetRadiusMeters, &outcome.pendingHistoryEvents,
        system.sourceRunIdentity, simulation::history::HistoryDomainKind::SurfaceBolides,
        simulation::history::HistoryEventKind::EjectaDeposition, ++mutationState.depositionEventSequence);
    if (!deposited) {
        return deposited.error();
    }
    if (deposited->emittedHistoryEvent) {
        outcome.pendingHistoryBindings.push_back(LiveBolideHistoryBinding{
            .targetKind = LiveBolideHistoryBindingTargetKind::DepositedPatch,
            .batchEntryIndex = deposited->historyBatchIndex,
            .causeBatchEntryIndex = voxel.pendingLocalCauseBatchIndex,
            .targetIndex = deposited->patchIndex,
        });
    }
    mutationState.ledgerGeometryModified = true;
    return std::nullopt;
}

std::expected<CommittedBolideCraterHandle, std::string> commitBolideImpactCraterEdit(
    const LiveSurfaceBolideSystem& system, const ActiveIncomingBolide& bolide, double ambientKelvin,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const simulation::history::CarrierReference& impactSurfaceTileCarrier, std::size_t bolideEntryBatchIndex,
    std::size_t impactEventRecordIndex, surfaceExplorer::SurfaceRelief& effectiveRelief,
    LiveBolideStepMutationState& mutationState, LiveSurfaceBolideStepOutcome& outcome,
    LiveBolideImpactEventRecord& impactRecordInOut) {
    PersistentBolideCraterEdit craterEdit =
        buildPersistentBolideCraterEdit(bolide.forecast, system.planetRadiusMeters, ambientKelvin, speciesCatalog,
                                        system.surfaceGravityMetersPerSecondSquared);
    craterEdit.lastCommittedExcavationStep = evaluateBolideCraterExcavationStep(craterEdit, system.currentTimestamp);
    auto& ledger = mutationState.ensureMutableLedger(system);
    const auto appendedCraterIndex = ledger.craters.append(craterEdit);
    if (!appendedCraterIndex) {
        return std::unexpected(appendedCraterIndex.error());
    }

    const std::size_t craterBatchIndex = outcome.pendingHistoryEvents.entries.size();
    outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
        .record =
            simulation::history::HistoryEventRecord{
                .domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
                .eventKind = simulation::history::HistoryEventKind::CraterFormation,
                .position =
                    simulation::history::HistoryPosition{
                        .runIdentifier = system.sourceRunIdentity,
                        .exactTimeSeconds = craterEdit.impactTimestamp.toExactSeconds(),
                        .clockModeIdentifier = 1U,
                        .phaseIdentifier = 2U,
                        .substepIndex = mutationState.bolideEventSequence,
                    },
                .carrier = impactSurfaceTileCarrier,
                .primaryQuantity = 2.0 * static_cast<double>(craterEdit.crater.rimRadiusMeters),
                .secondaryQuantity = static_cast<double>(craterEdit.crater.excavationDepthMeters),
                .payloadChannelIndex = static_cast<std::uint64_t>(*appendedCraterIndex),
            },
        .localCauseIndex = bolideEntryBatchIndex,
        .stableLocalKey = bolide.forecast.eventIdentifier,
        .mandatory = true,
    });
    const std::size_t newlyImpactedCraterIndex = outcome.newlyImpactedCraters.size();
    outcome.pendingHistoryBindings.push_back(LiveBolideHistoryBinding{
        .targetKind = LiveBolideHistoryBindingTargetKind::CraterEdit,
        .batchEntryIndex = craterBatchIndex,
        .causeBatchEntryIndex = bolideEntryBatchIndex,
        .targetIndex = *appendedCraterIndex,
        .newlyImpactedCraterIndex = newlyImpactedCraterIndex,
        .newlyImpactedEventIndex = impactEventRecordIndex,
    });
    ledger.currentTimestamp = system.currentTimestamp;
    effectiveRelief.liveBolideCraters = mutationState.mutableLedger;
    mutationState.ledgerGeometryModified = true;
    impactRecordInOut.craterEdit = craterEdit;
    outcome.newlyImpactedCraters.push_back(std::move(craterEdit));
    return CommittedBolideCraterHandle{
        .craterLedgerIndex = *appendedCraterIndex,
        .craterBatchIndex = craterBatchIndex,
    };
}

void conserveCraterAndDiscreteEjectaVolume(LiveSurfaceBolideSystem& system, const ActiveIncomingBolide& bolide,
                                           std::size_t firstSpawnedIndex, std::size_t spawnedEndIndex,
                                           std::size_t createdCraterLedgerIndex,
                                           LiveBolideStepMutationState& mutationState,
                                           LiveSurfaceBolideStepOutcome& outcome) {
    if (!mutationState.mutableLedger || createdCraterLedgerIndex >= mutationState.mutableLedger->craters.size()) {
        return;
    }
    double spawnedDiscreteEjectaVolumeCubicMeters = 0.0;
    for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < spawnedEndIndex; ++ejectaIndex) {
        spawnedDiscreteEjectaVolumeCubicMeters +=
            readBallisticEjectaPhysicalVolumeCubicMeters(system.ejectaVoxels[ejectaIndex]);
    }
    auto& committedCrater = mutationState.mutableLedger->craters[createdCraterLedgerIndex];
    const double analyticalPositiveRimVolumeCubicMeters =
        simulation::crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(
            committedCrater.crater, committedCrater.surfaceGravityMetersPerSecondSquared);
    const double projectileVolumeCubicMeters =
        bolide.forecast.predictedAccretedVolumeCubicMeters > 0.0
            ? bolide.forecast.predictedAccretedVolumeCubicMeters
            : (bolide.forecast.projectileMassKilograms /
               std::max(bolide.forecast.projectileDensityKilogramsPerCubicMeter, 1.0));
    if (!(analyticalPositiveRimVolumeCubicMeters > 1.0e-6)) {
        return;
    }
    const double maximumDiscreteEjectaVolume =
        projectileVolumeCubicMeters + 0.85 * analyticalPositiveRimVolumeCubicMeters;
    if (spawnedDiscreteEjectaVolumeCubicMeters > maximumDiscreteEjectaVolume &&
        spawnedDiscreteEjectaVolumeCubicMeters > 0.0) {
        const double heightScale = maximumDiscreteEjectaVolume / spawnedDiscreteEjectaVolumeCubicMeters;
        double rescaledVolumeSum = 0.0;
        for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < spawnedEndIndex; ++ejectaIndex) {
            auto& spawned = system.ejectaVoxels[ejectaIndex];
            for (float& cellAddedHeight : spawned.targetCellAddedHeightMeters) {
                cellAddedHeight = static_cast<float>(static_cast<double>(cellAddedHeight) * heightScale);
            }
            spawned.physicalVolumeCubicMeters = computeBallisticEjectaCellDepositedVolumeCubicMeters(spawned);
            rescaledVolumeSum += spawned.physicalVolumeCubicMeters;
        }
        spawnedDiscreteEjectaVolumeCubicMeters = rescaledVolumeSum;
    }
    const double conservedRimScale =
        std::max(0.15, 1.0 - (spawnedDiscreteEjectaVolumeCubicMeters - projectileVolumeCubicMeters) /
                                 analyticalPositiveRimVolumeCubicMeters);
    committedCrater.analyticalEjectaVolumeScale = conservedRimScale;
    if (!outcome.newlyImpactedCraters.empty()) {
        outcome.newlyImpactedCraters.back().analyticalEjectaVolumeScale = conservedRimScale;
    }
    if (!outcome.newlyImpactedEvents.empty() && outcome.newlyImpactedEvents.back().craterEdit) {
        outcome.newlyImpactedEvents.back().craterEdit->analyticalEjectaVolumeScale = conservedRimScale;
    }
}

} // namespace derivean::engine::surfaceBolides::detail
