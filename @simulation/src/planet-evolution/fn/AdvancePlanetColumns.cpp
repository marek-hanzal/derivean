#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include <limits>
#include <utility>

namespace derivean::simulation::planetEvolution {

std::expected<PlanetStepResult, std::string> advancePlanetColumns(const planetColumns::PlanetColumns& committedColumns,
                                                                  const time::PhysicalInterval& interval,
                                                                  const PlanetStepInputs& inputs) {
    if (interval.durationSeconds <= time::ExactSeconds{0}) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (committedColumns.revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Planet revision exhausted");
    }
    if (auto valid = planetColumns::validatePlanetColumnsState(committedColumns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (inputs.historyLedger && !inputs.historyLedger->hasActiveCandidate()) {
        return std::unexpected("Planet step requires an open history candidate");
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    PlanetStepResult result{};
    result.columns = committedColumns;

    // Engine 1 (Slice 1): Decoupled 1D radiative, conductive, latent-heat, and radiogenic column thermal solver.
    if (auto thermal =
            columnThermal::evolveColumnThermal(result.columns, interval, inputs.cancellation, inputs.workQueue);
        !thermal) {
        return std::unexpected("Column thermal: " + thermal.error());
    }

    // Recompute derived isostatic topography deterministically from updated masses and thermal lithosphere.
    planetColumns::computeColumnIsostasy(result.columns);
    result.columns.revision = committedColumns.revision + 1U;

    // Enforce exact mass and energy conservation before accepting the candidate state.
    if (auto verified = planetColumns::verifyPlanetColumnStep(committedColumns, result.columns); !verified) {
        return std::unexpected(std::move(verified.error()));
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }

    result.balance = planetColumns::computePlanetColumnBalance(result.columns);

    if (inputs.historyLedger != nullptr) {
        history::CausalEventBatch batch{};
        history::LocalCausalEventEntry entry{};
        entry.record.domainKind = history::HistoryDomainKind::PlanetaryRun;
        entry.record.eventKind = history::HistoryEventKind::IntervalCommit;
        entry.record.position = history::HistoryPosition{
            .runIdentifier = inputs.historyRunIdentifier,
            .publishSequence = inputs.historyPublishSequence,
            .exactTimeSeconds = interval.beginSeconds + interval.durationSeconds,
            .phaseIdentifier = 0U,
            .substepIndex = 0U,
        };
        entry.record.primaryQuantity = result.balance.meanSurfaceTemperatureKelvin;
        entry.record.secondaryQuantity = result.balance.meanMantleTemperatureKelvin;
        batch.entries.push_back(entry);
        if (auto recorded = inputs.historyLedger->recordEventBatch(batch, inputs.historyRunIdentifier,
                                                                   inputs.historyPublishSequence);
            !recorded) {
            return std::unexpected("History commit failed: " + recorded.error());
        }
    }

    return result;
}

} // namespace derivean::simulation::planetEvolution
