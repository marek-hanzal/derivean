#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/EvolveColumnFracture.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include <limits>
#include <utility>
#include <vector>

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

    // Capture start-of-step brittle thickness and depth-integrated thermal strain M_th = 0.5*alpha_L*(T_BDT-T_s)*H_b.
    const std::uint32_t columnCount = committedColumns.columnCount();
    std::vector<double> previousBrittleThicknessMeters(columnCount, 0.0);
    std::vector<double> previousBrittleStrainIntegralsMeters(columnCount, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double brittleThickness = columnFracture::computeBrittleLithosphereThicknessMeters(
            committedColumns.lithosphereThicknessMeters[columnIndex],
            committedColumns.surfaceTemperatureKelvin[columnIndex],
            committedColumns.mantleTemperatureKelvin[columnIndex], committedColumns.surfaceLiquidFraction[columnIndex]);
        previousBrittleThicknessMeters[columnIndex] = brittleThickness;
        previousBrittleStrainIntegralsMeters[columnIndex] = columnFracture::computeBrittleThermalStrainIntegralMeters(
            brittleThickness, committedColumns.surfaceTemperatureKelvin[columnIndex]);
    }

    // Engine 1 (Slice 1): Decoupled 1D radiative, conductive, latent-heat, and radiogenic column thermal solver.
    if (auto thermal =
            columnThermal::evolveColumnThermal(result.columns, interval, inputs.cancellation, inputs.workQueue);
        !thermal) {
        return std::unexpected("Column thermal: " + thermal.error());
    }

    // Recompute derived isostatic thicknesses and topography so fracture GPE sees updated crustal geometry.
    planetColumns::computeColumnIsostasy(result.columns);

    // Engine 2 (Slice 2): Decoupled matrix-free spherical lithospheric stress and brittle fracture solver.
    auto fracture = columnFracture::evolveColumnFracture(result.columns, previousBrittleThicknessMeters,
                                                         previousBrittleStrainIntegralsMeters, interval,
                                                         inputs.cancellation, inputs.workQueue);
    if (!fracture) {
        return std::unexpected("Column fracture: " + fracture.error());
    }
    result.fracture = *fracture;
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
        if (auto recorded = inputs.historyLedger->recordEventBatch(batch, inputs.historyRunIdentifier,
                                                                   inputs.historyPublishSequence);
            !recorded) {
            return std::unexpected("History commit failed: " + recorded.error());
        }
    }

    return result;
}

} // namespace derivean::simulation::planetEvolution
