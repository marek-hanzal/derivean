#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"

#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"

#include <cstddef>

namespace derivean::simulation::planetEvolution::detail {

std::expected<void, std::string> recordPlanetStepHistoryEvents(const PlanetStepResult& result,
                                                               const time::PhysicalInterval& interval,
                                                               const PlanetStepInputs& inputs) {
    if (inputs.historyLedger == nullptr) {
        return {};
    }
    history::CausalEventBatch batch{};
    const history::HistoryPosition position{
        .runIdentifier = inputs.historyRunIdentifier,
        .publishSequence = inputs.historyPublishSequence,
        .exactTimeSeconds = interval.beginSeconds + interval.durationSeconds,
        .phaseIdentifier = 0U,
        .substepIndex = 0U,
    };
    history::LocalCausalEventEntry commitEntry{};
    commitEntry.record.domainKind = history::HistoryDomainKind::PlanetaryRun;
    commitEntry.record.eventKind = history::HistoryEventKind::IntervalCommit;
    commitEntry.record.position = position;
    commitEntry.record.primaryQuantity = result.balance.meanSurfaceTemperatureKelvin;
    commitEntry.record.secondaryQuantity = result.balance.meanMantleTemperatureKelvin;
    batch.entries.push_back(commitEntry);

    if (result.fracture.newlyFracturedEdgeCount > 0U) {
        history::LocalCausalEventEntry fractureEntry{};
        fractureEntry.record.domainKind = history::HistoryDomainKind::CrustalSurface;
        fractureEntry.record.eventKind = history::HistoryEventKind::FissureFormation;
        fractureEntry.record.position = position;
        fractureEntry.record.primaryQuantity = static_cast<double>(result.fracture.newlyFracturedEdgeCount);
        fractureEntry.record.secondaryQuantity = result.fracture.maximumTensileStressPascals;
        batch.entries.push_back(fractureEntry);
    }
    if (result.tectonics.subductedBasaltRecycledKilograms > 0.0) {
        history::LocalCausalEventEntry subductionEntry{};
        subductionEntry.record.domainKind = history::HistoryDomainKind::CrustalSurface;
        subductionEntry.record.eventKind = history::HistoryEventKind::SubductionTransfer;
        subductionEntry.record.position = position;
        subductionEntry.record.primaryQuantity = result.tectonics.subductedBasaltRecycledKilograms;
        subductionEntry.record.secondaryQuantity = result.tectonics.arcFelsicProducedKilograms;
        batch.entries.push_back(subductionEntry);
    }
    if (result.impacts.incomingBolideCount > 0U) {
        const std::size_t bolideEntryIndex = batch.entries.size();
        history::LocalCausalEventEntry bolideEntry{};
        bolideEntry.record.domainKind = history::HistoryDomainKind::CrustalImpacts;
        bolideEntry.record.eventKind = history::HistoryEventKind::BolideEntry;
        bolideEntry.record.position = position;
        bolideEntry.record.primaryQuantity = static_cast<double>(result.impacts.incomingBolideCount);
        bolideEntry.record.secondaryQuantity = result.impacts.deliveredKineticEnergyJoules;
        batch.entries.push_back(bolideEntry);

        if ((result.impacts.resolvedBasinCount + result.impacts.subResolutionCraterCount) > 0U &&
            result.impacts.maximumCraterDiameterMeters > 0.0) {
            history::LocalCausalEventEntry craterEntry{};
            craterEntry.record.domainKind = history::HistoryDomainKind::CrustalImpacts;
            craterEntry.record.eventKind = history::HistoryEventKind::CraterFormation;
            craterEntry.record.position = position;
            craterEntry.record.primaryQuantity = result.impacts.maximumCraterDiameterMeters;
            craterEntry.record.secondaryQuantity = result.impacts.maximumCraterExcavationDepthMeters;
            craterEntry.localCauseIndex = bolideEntryIndex;
            batch.entries.push_back(craterEntry);
        }
    }
    if (auto recorded =
            inputs.historyLedger->recordEventBatch(batch, inputs.historyRunIdentifier, inputs.historyPublishSequence);
        !recorded) {
        return std::unexpected("History commit failed: " + recorded.error());
    }
    return {};
}

} // namespace derivean::simulation::planetEvolution::detail
