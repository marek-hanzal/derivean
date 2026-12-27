#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "ballistic-voxels/fn/AdvanceBallisticVoxelFlight.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceBolides {
namespace detail {

std::optional<std::string> advanceLiveBolideEjectaVoxels(
    LiveSurfaceBolideSystem& system, const surfaceExplorer::SurfaceRelief& effectiveRelief,
    LiveBolideStepMutationState& mutationState, LiveSurfaceBolideStepOutcome& outcome,
    std::vector<ActiveBallisticEjectaVoxel>& newlyLandedLiquidMeteorites) {
    for (std::size_t ejectaIndex = 0U; ejectaIndex < system.ejectaVoxels.size(); ++ejectaIndex) {
        auto& ejecta = system.ejectaVoxels[ejectaIndex];
        if (ejecta.pendingLiquidAbsorption) {
            if (auto depositError = commitBolideDepositedEjectaVoxel(system, mutationState, outcome, ejecta);
                depositError) {
                return depositError;
            }
            ejecta.pendingLiquidAbsorption = false;
            ejecta.settled = true;
            continue;
        }

        const ballisticVoxels::BallisticVoxelFlightPhase flightPhase =
            ballisticVoxels::advanceBallisticVoxelFlightAndCooling(ejecta, system.currentTimestamp);
        if (flightPhase != ballisticVoxels::BallisticVoxelFlightPhase::Landed) {
            continue;
        }

        const glm::dvec3 landingDirectionUnit = glm::normalize(ejecta.targetWorldPositionMeters);
        const double landingLiquidDepthMeters = effectiveRelief.localFlow
                                                    ? surfaceExplorer::sampleLocalSurfaceFlowMobileDepthMeters(
                                                          *effectiveRelief.localFlow, landingDirectionUnit)
                                                    : 0.0;
        if (landingLiquidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
            const double physicalVolumeCubicMeters = readBallisticEjectaPhysicalVolumeCubicMeters(ejecta);
            ejecta.pendingLiquidAbsorption = true;
            outcome.landedIntoLiquidEjecta.push_back(
                ballisticVoxels::buildLandedLiquidVoxelPacket(ejecta, ejectaIndex, physicalVolumeCubicMeters, false));
        } else {
            if (auto depositError = commitBolideDepositedEjectaVoxel(system, mutationState, outcome, ejecta);
                depositError) {
                return depositError;
            }
            ejecta.settled = true;
        }
    }

    for (auto& meteoriteBoulder : newlyLandedLiquidMeteorites) {
        const std::size_t ejectaIndex = system.ejectaVoxels.size();
        const double physicalVolumeCubicMeters = readBallisticEjectaPhysicalVolumeCubicMeters(meteoriteBoulder);
        meteoriteBoulder.pendingLiquidAbsorption = true;
        meteoriteBoulder.settled = false;
        outcome.landedIntoLiquidEjecta.push_back(ballisticVoxels::buildLandedLiquidVoxelPacket(
            meteoriteBoulder, ejectaIndex, physicalVolumeCubicMeters, false));
        system.ejectaVoxels.push_back(meteoriteBoulder);
    }
    return std::nullopt;
}

void compactActiveEjectaAndRemapLiquidPackets(std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxels,
                                              std::vector<LandedLiquidEjectaPacket>& landedPackets) {
    std::vector<std::size_t> remappedIndices(ejectaVoxels.size(), ejectaVoxels.size());
    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 0U; readIndex < ejectaVoxels.size(); ++readIndex) {
        if (ejectaVoxels[readIndex].settled) {
            continue;
        }
        remappedIndices[readIndex] = writeIndex;
        if (writeIndex != readIndex) {
            ejectaVoxels[writeIndex] = ejectaVoxels[readIndex];
        }
        ++writeIndex;
    }
    ejectaVoxels.resize(writeIndex);
    for (auto& packet : landedPackets) {
        if (packet.ejectaVoxelIndex < remappedIndices.size()) {
            packet.ejectaVoxelIndex = remappedIndices[packet.ejectaVoxelIndex];
        }
    }
}

void settleAirborneBolideEjectaIntoLedger(LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& safeTimestamp,
                                          LiveSurfaceBolideStepOutcome* settledOutcomeOut) {
    if (system.ejectaVoxels.empty()) {
        return;
    }
    LiveBolideStepMutationState mutationState{};
    LiveSurfaceBolideStepOutcome localOutcome{};
    LiveSurfaceBolideStepOutcome& targetOutcome = settledOutcomeOut != nullptr ? *settledOutcomeOut : localOutcome;
    for (const auto& ejecta : system.ejectaVoxels) {
        if (ejecta.settled) {
            continue;
        }
        if (auto depositError = commitBolideDepositedEjectaVoxel(system, mutationState, targetOutcome, ejecta);
            depositError) {
            targetOutcome.mandatoryWriteFailed = true;
            targetOutcome.historyCommitError = std::move(*depositError);
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
            return;
        }
    }
    if (system.historyLedger != nullptr && !targetOutcome.pendingHistoryEvents.empty()) {
        auto committed =
            system.historyLedger->recordEventBatch(targetOutcome.pendingHistoryEvents, system.sourceRunIdentity, 0U);
        if (!committed) {
            targetOutcome.mandatoryWriteFailed = true;
            targetOutcome.historyCommitError = std::move(committed.error());
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
            return;
        }
        targetOutcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
        applyCommittedBolideHistoryBindings(mutationState.mutableLedger.get(), system.ejectaVoxels, targetOutcome,
                                            *committed);
        targetOutcome.pendingHistoryEvents.clear();
        targetOutcome.pendingHistoryBindings.clear();
    }
    if (mutationState.ledgerGeometryModified && mutationState.mutableLedger) {
        ++mutationState.mutableLedger->ledgerRevision;
        mutationState.mutableLedger->currentTimestamp = safeTimestamp;
        system.craterLedger = std::move(mutationState.mutableLedger);
        targetOutcome.craterLedgerChanged = true;
    }
}

} // namespace detail

void resolveLandedLiquidEjectaHandoff(LiveSurfaceBolideSystem& system,
                                      std::span<const LandedLiquidEjectaPacket> landedPackets,
                                      std::span<const std::uint8_t> absorbedByFlowPatch, bool& craterLedgerChangedOut,
                                      simulation::history::CausalHistoryLedger* historyLedger,
                                      LiveSurfaceBolideStepOutcome* historyOutcomeOut) {
    craterLedgerChangedOut = false;
    if (landedPackets.empty() || system.ejectaVoxels.empty()) {
        return;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;
    detail::LiveBolideStepMutationState mutationState{};
    LiveSurfaceBolideStepOutcome localOutcome{};
    LiveSurfaceBolideStepOutcome& targetOutcome = historyOutcomeOut != nullptr ? *historyOutcomeOut : localOutcome;

    for (std::size_t packetIndex = 0U; packetIndex < landedPackets.size(); ++packetIndex) {
        const std::size_t ejectaIndex = landedPackets[packetIndex].ejectaVoxelIndex;
        if (ejectaIndex >= system.ejectaVoxels.size()) {
            continue;
        }
        auto& ejecta = system.ejectaVoxels[ejectaIndex];
        if (!ejecta.pendingLiquidAbsorption) {
            continue;
        }
        const bool wasAbsorbed = packetIndex < absorbedByFlowPatch.size() && absorbedByFlowPatch[packetIndex] != 0U;
        if (!wasAbsorbed) {
            if (auto depositError =
                    detail::commitBolideDepositedEjectaVoxel(system, mutationState, targetOutcome, ejecta);
                depositError) {
                targetOutcome.mandatoryWriteFailed = true;
                targetOutcome.historyCommitError = std::move(*depositError);
                targetOutcome.pendingHistoryEvents.clear();
                targetOutcome.pendingHistoryBindings.clear();
                return;
            }
            craterLedgerChangedOut = true;
        }
        ejecta.pendingLiquidAbsorption = false;
        ejecta.settled = true;
    }

    if (effectiveHistoryLedger != nullptr && !targetOutcome.pendingHistoryEvents.empty()) {
        auto committed =
            effectiveHistoryLedger->recordEventBatch(targetOutcome.pendingHistoryEvents, system.sourceRunIdentity, 0U);
        if (!committed) {
            targetOutcome.mandatoryWriteFailed = true;
            targetOutcome.historyCommitError = std::move(committed.error());
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
            craterLedgerChangedOut = false;
            return;
        }
        targetOutcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
        detail::applyCommittedBolideHistoryBindings(mutationState.mutableLedger.get(), system.ejectaVoxels,
                                                    targetOutcome, *committed);
        targetOutcome.pendingHistoryEvents.clear();
        targetOutcome.pendingHistoryBindings.clear();
    }

    std::erase_if(system.ejectaVoxels, [](const ActiveBallisticEjectaVoxel& entry) noexcept {
        return entry.settled;
    });
    if (mutationState.mutableLedger) {
        ++mutationState.mutableLedger->ledgerRevision;
        mutationState.mutableLedger->currentTimestamp = system.currentTimestamp;
        system.craterLedger = std::move(mutationState.mutableLedger);
        ++system.visualRevision;
    }
}

} // namespace derivean::engine::surfaceBolides
