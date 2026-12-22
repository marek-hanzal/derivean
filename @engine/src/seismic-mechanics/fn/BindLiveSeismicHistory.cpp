#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/InternalLiveSeismicHelpers.hpp"

#include "ballistic-voxels/fn/AdvanceBallisticVoxelFlight.hpp"
#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"

#include <utility>

namespace derivean::engine::seismicMechanics {

LandedLiquidRockfallBoulderPacket buildLandedLiquidRockfallBoulderPacket(
    const ballisticVoxels::ActiveBallisticVoxel& boulder) noexcept {
    const double physicalVolumeCubicMeters = depositedVoxelGrid::readBallisticEjectaPhysicalVolumeCubicMeters(boulder);
    ballisticVoxels::ActiveBallisticVoxel fallbackBoulder = boulder;
    fallbackBoulder.pendingLiquidAbsorption = false;
    fallbackBoulder.settled = false;
    return LandedLiquidRockfallBoulderPacket{
        .liquidAbsorptionPacket =
            ballisticVoxels::buildLandedLiquidVoxelPacket(boulder, 0U, physicalVolumeCubicMeters, true),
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
        auto& ledger = detail::ensureMutableSeismicLedger(system, mutableLedger);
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

} // namespace derivean::engine::seismicMechanics
