#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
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

#include <algorithm>
#include <cmath>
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

    // Automatically sub-cycle coarse intervals (> 20 Myr) into equal coupled sub-intervals so mantle flow, isostasy,
    // brittle fracture, and thin-viscous-sheet plate velocities stay tightly coupled (zero frozen-velocity drift over
    // thousands of km) while live gameplay (1 Myr/step) executes as a single pass with zero overhead.
    constexpr double maximumCoupledPhysicalStepSeconds = 20.0e6 * chronology::secondsPerJulianYear;
    const double totalDurationSeconds = interval.durationSeconds.toDouble();
    const std::uint32_t coupledSubstepCount =
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(totalDurationSeconds / maximumCoupledPhysicalStepSeconds)));
    const std::uint32_t columnCount = committedColumns.columnCount();
    std::vector<double> previousBrittleThicknessMeters(columnCount, 0.0);
    std::vector<double> previousBrittleStrainIntegralsMeters(columnCount, 0.0);

    time::ExactSeconds substepCursor = interval.beginSeconds;
    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;
    for (std::uint32_t substepIndex = 0U; substepIndex < coupledSubstepCount; ++substepIndex) {
        const time::ExactSeconds substepEnd =
            (substepIndex + 1U == coupledSubstepCount)
                ? intervalEnd
                : (interval.beginSeconds +
                   time::scaleExactSecondsByFraction(interval.durationSeconds, substepIndex + 1U, coupledSubstepCount));
        const time::PhysicalInterval substepInterval{
            .beginSeconds = substepCursor,
            .durationSeconds = substepEnd - substepCursor,
        };
        substepCursor = substepEnd;

        // Capture start-of-substep brittle thickness and depth-integrated thermal strain M_th =
        // 0.5*alpha_L*(T_BDT-T_s)*H_b.
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const double brittleThickness = columnFracture::computeBrittleLithosphereThicknessMeters(
                result.columns.lithosphereThicknessMeters[columnIndex],
                result.columns.surfaceTemperatureKelvin[columnIndex],
                result.columns.mantleTemperatureKelvin[columnIndex], result.columns.surfaceLiquidFraction[columnIndex]);
            previousBrittleThicknessMeters[columnIndex] = brittleThickness;
            previousBrittleStrainIntegralsMeters[columnIndex] =
                columnFracture::computeBrittleThermalStrainIntegralMeters(
                    brittleThickness, result.columns.surfaceTemperatureKelvin[columnIndex]);
        }

        // Engine 1 (Slice 1): Decoupled 1D radiative, conductive, latent-heat, and radiogenic column thermal solver.
        if (auto thermal = columnThermal::evolveColumnThermal(result.columns, substepInterval, inputs.cancellation,
                                                              inputs.workQueue);
            !thermal) {
            return std::unexpected("Column thermal: " + thermal.error());
        }

        // Engine 2 (Slice 3A): Decoupled 2D spherical upper-mantle poloidal convection, basal traction, and
        // conservative horizontal mantle heat transport.
        auto mantle =
            columnMantle::evolveColumnMantle(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!mantle) {
            return std::unexpected("Column mantle: " + mantle.error());
        }
        result.mantle.helmholtzIterations += mantle->helmholtzIterations;
        result.mantle.advectionSubsteps += mantle->advectionSubsteps;
        result.mantle.maximumMantleVelocityMetersPerSecond =
            std::max(result.mantle.maximumMantleVelocityMetersPerSecond, mantle->maximumMantleVelocityMetersPerSecond);
        result.mantle.maximumBasalTractionPascals =
            std::max(result.mantle.maximumBasalTractionPascals, mantle->maximumBasalTractionPascals);

        // Refresh derived isostatic thicknesses and elevation before lithospheric stress & fracture evaluation.
        planetColumns::computeColumnIsostasy(result.columns);

        // Engine 3 (Slice 2): Decoupled matrix-free spherical lithospheric stress and AT1 brittle fracture solver.
        auto fracture = columnFracture::evolveColumnFracture(result.columns, previousBrittleThicknessMeters,
                                                             previousBrittleStrainIntegralsMeters, substepInterval,
                                                             inputs.cancellation, inputs.workQueue);
        if (!fracture) {
            return std::unexpected("Column fracture: " + fracture.error());
        }
        result.fracture.cascadePassesExecuted += fracture->cascadePassesExecuted;
        result.fracture.totalLinearSolverIterations += fracture->totalLinearSolverIterations;
        result.fracture.newlyFracturedEdgeCount += fracture->newlyFracturedEdgeCount;
        result.fracture.activeDamagedEdgeCount = fracture->activeDamagedEdgeCount;
        result.fracture.maximumTensileStressPascals =
            std::max(result.fracture.maximumTensileStressPascals, fracture->maximumTensileStressPascals);
        result.fracture.maximumEdgeDamage = std::max(result.fracture.maximumEdgeDamage, fracture->maximumEdgeDamage);
        result.fracture.maximumStrainRatePerSecond =
            std::max(result.fracture.maximumStrainRatePerSecond, fracture->maximumStrainRatePerSecond);

        // Engine 4 (Slice 3B/3C): Decoupled thin-viscous-sheet plate velocity over fractured lithosphere, conservative
        // crustal transport, mid-ocean ridge basalt emplacement, and subduction recycling + arc felsic differentiation.
        auto tectonics = columnTectonics::evolveColumnTectonics(result.columns, substepInterval, inputs.cancellation,
                                                                inputs.workQueue);
        if (!tectonics) {
            return std::unexpected("Column tectonics: " + tectonics.error());
        }
        result.tectonics.velocitySolverIterations += tectonics->velocitySolverIterations;
        result.tectonics.advectionSubsteps += tectonics->advectionSubsteps;
        result.tectonics.maximumPlateSpeedMetersPerSecond =
            std::max(result.tectonics.maximumPlateSpeedMetersPerSecond, tectonics->maximumPlateSpeedMetersPerSecond);
        result.tectonics.maximumSlabPullLoadKilogramsPerSquareMeter =
            std::max(result.tectonics.maximumSlabPullLoadKilogramsPerSquareMeter,
                     tectonics->maximumSlabPullLoadKilogramsPerSquareMeter);
        result.tectonics.ridgeBasaltEmplacedKilograms += tectonics->ridgeBasaltEmplacedKilograms;
        result.tectonics.subductedBasaltRecycledKilograms += tectonics->subductedBasaltRecycledKilograms;
        result.tectonics.arcFelsicProducedKilograms += tectonics->arcFelsicProducedKilograms;

        // Recompute final Airy + Pratt isostasy from updated basalt, felsic, cratonic keel, and lithosphere columns,
        // then apply spherical elastic lithospheric flexure (foreland basins, rift shoulders, and subduction trenches).
        planetColumns::computeColumnIsostasy(result.columns);
        auto flexure =
            columnFlexure::evolveColumnFlexure(result.columns, substepInterval, inputs.cancellation, inputs.workQueue);
        if (!flexure) {
            return std::unexpected("Column flexure: " + flexure.error());
        }
        result.flexure.solverIterations += flexure->solverIterations;
        result.flexure.solverRelativeResidual = flexure->solverRelativeResidual;
        result.flexure.maximumEffectiveElasticThicknessMeters = std::max(
            result.flexure.maximumEffectiveElasticThicknessMeters, flexure->maximumEffectiveElasticThicknessMeters);
        result.flexure.minimumFlexuralDeflectionMeters = flexure->minimumFlexuralDeflectionMeters;
        result.flexure.maximumFlexuralDeflectionMeters = flexure->maximumFlexuralDeflectionMeters;
    }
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
