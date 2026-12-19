#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/EvolveColumnFracture.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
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

    // Engine 2 (Slice 3A): Decoupled 2D spherical upper-mantle poloidal convection, basal traction, and conservative
    // horizontal mantle heat transport.
    auto mantle = columnMantle::evolveColumnMantle(result.columns, interval, inputs.cancellation, inputs.workQueue);
    if (!mantle) {
        return std::unexpected("Column mantle: " + mantle.error());
    }
    result.mantle = *mantle;

    // Refresh derived isostatic thicknesses and elevation before lithospheric stress & fracture evaluation.
    planetColumns::computeColumnIsostasy(result.columns);

    // Engine 3 (Slice 2): Decoupled matrix-free spherical lithospheric stress and AT1 brittle fracture solver.
    auto fracture = columnFracture::evolveColumnFracture(result.columns, previousBrittleThicknessMeters,
                                                         previousBrittleStrainIntegralsMeters, interval,
                                                         inputs.cancellation, inputs.workQueue);
    if (!fracture) {
        return std::unexpected("Column fracture: " + fracture.error());
    }
    result.fracture = *fracture;

    // Engine 4 (Slice 3B/3C): Decoupled thin-viscous-sheet plate velocity over fractured lithosphere, conservative
    // crustal transport, mid-ocean ridge basalt emplacement, and subduction recycling + arc felsic differentiation.
    auto tectonics =
        columnTectonics::evolveColumnTectonics(result.columns, interval, inputs.cancellation, inputs.workQueue);
    if (!tectonics) {
        return std::unexpected("Column tectonics: " + tectonics.error());
    }
    result.tectonics = *tectonics;

    // Recompute final Airy + Pratt isostasy from updated basalt, felsic, cratonic keel, and lithosphere columns.
    planetColumns::computeColumnIsostasy(result.columns);
    result.columns.revision = committedColumns.revision + 1U;

    // Enforce exact per-constituent mass and total energy conservation before accepting the candidate state.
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
        if (result.tectonics.subductedBasaltRecycledKilograms > 0.0) {
            history::LocalCausalEventEntry subductionEntry{};
            subductionEntry.record.domainKind = history::HistoryDomainKind::CrustalSurface;
            subductionEntry.record.eventKind = history::HistoryEventKind::SubductionTransfer;
            subductionEntry.record.position = position;
            subductionEntry.record.primaryQuantity = result.tectonics.subductedBasaltRecycledKilograms;
            subductionEntry.record.secondaryQuantity = result.tectonics.arcFelsicProducedKilograms;
            batch.entries.push_back(subductionEntry);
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
