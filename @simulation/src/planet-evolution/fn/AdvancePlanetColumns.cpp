// Cohesive planet-columns time-step orchestrator (~292 lines): advances conductive/radiative thermal evolution,
// dt-invariant Maxwell viscoelastic edge thermal eigenstrain, whole-mantle convection, unified visco-plastic plate
// tectonics (vel + damage + advection + differentiation), and viscoelastic lithospheric flexure, followed by exact
// mass/energy balance verification and causal history event recording.
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::simulation::planetEvolution {
namespace {

// Exact dt-invariant Maxwell viscoelastic exponential integration of conductive lithospheric thermal eigenstrain on
// Voronoi edges (preserving continuous cooling strain diagnostics without running a competing fracture damage solver).
void integrateMaxwellEdgeThermalStrain(planetColumns::PlanetColumns& columns,
                                       std::span<const double> previousBrittleThicknessMeters,
                                       std::span<const double> previousBrittleStrainIntegralsMeters,
                                       double durationSeconds, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    std::vector<double> currentBrittleThicknessMeters(cellCount, 0.0);
    std::vector<double> currentBrittleStrainIntegralsMeters(cellCount, 0.0);
    std::vector<double> relaxationTemperaturesKelvin(cellCount,
                                                     columnFracture::brittleDuctileTransitionTemperatureKelvin);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double thickness = columnFracture::computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[cellIndex], columns.surfaceTemperatureKelvin[cellIndex],
                    columns.mantleTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex]);
                currentBrittleThicknessMeters[cellIndex] = thickness;
                currentBrittleStrainIntegralsMeters[cellIndex] =
                    columnFracture::computeBrittleThermalStrainIntegralMeters(
                        thickness, columns.surfaceTemperatureKelvin[cellIndex]);
                relaxationTemperaturesKelvin[cellIndex] = columnFracture::computeBrittleRelaxationTemperatureKelvin(
                    columns.surfaceTemperatureKelvin[cellIndex], columns.mantleTemperatureKelvin[cellIndex],
                    columns.surfaceLiquidFraction[cellIndex]);
            }
        });

    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const double thickness =
                    0.5 * (currentBrittleThicknessMeters[first] + currentBrittleThicknessMeters[second]);
                if (!(thickness > 1.0)) {
                    columns.edgeElasticStrain[edgeIndex] = 0.0;
                    continue;
                }
                const double meanRelaxationTemperature =
                    0.5 * (relaxationTemperaturesKelvin[first] + relaxationTemperaturesKelvin[second]);
                const double maxwellSeconds =
                    columnFracture::computeMaxwellRelaxationSeconds(meanRelaxationTemperature);
                const double dimensionlessMaxwell = durationSeconds / std::max(maxwellSeconds, 1.0);
                const double relaxationDecay = std::exp(-dimensionlessMaxwell);
                const double phiOne = columnFracture::evaluateExponentialIntegratorPhiOne(dimensionlessMaxwell);

                const double previousEdgeThickness =
                    0.5 * (previousBrittleThicknessMeters[first] + previousBrittleThicknessMeters[second]);
                const double deltaStrainIntegral =
                    0.5 *
                    ((currentBrittleStrainIntegralsMeters[first] - previousBrittleStrainIntegralsMeters[first]) +
                     (currentBrittleStrainIntegralsMeters[second] - previousBrittleStrainIntegralsMeters[second]));
                const double previousIntegral = columns.edgeElasticStrain[edgeIndex] * previousEdgeThickness;
                const double nextIntegral = previousIntegral * relaxationDecay + deltaStrainIntegral * phiOne;
                columns.edgeElasticStrain[edgeIndex] = nextIntegral / thickness;
            }
        });
}

} // namespace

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

    // Automatically sub-cycle coarse intervals (> 5 Myr) into equal coupled sub-intervals so mantle flow, isostasy,
    // brittle fracture, and thin-viscous-sheet plate velocities stay tightly coupled and interval-subdivision
    // convergent while live gameplay (1 Myr/step) executes as a single pass with zero overhead.
    constexpr double maximumCoupledPhysicalStepSeconds = 5.0e6 * chronology::secondsPerJulianYear;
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

        // Refresh derived isostatic thicknesses and elevation before lithospheric stress & unified visco-plastic plate
        // evolution.
        planetColumns::computeColumnIsostasy(result.columns);

        // Integrate Maxwell viscoelastic thermal eigenstrain along edges without running a competing fracture cascade.
        integrateMaxwellEdgeThermalStrain(result.columns, previousBrittleThicknessMeters,
                                          previousBrittleStrainIntegralsMeters,
                                          substepInterval.durationSeconds.toDouble(), inputs.workQueue);

        // Engine 3 (Unified Visco-Plastic Plate Tectonics): self-consistent Picard visco-plastic plate velocity,
        // advected strain-weakening plate-boundary damage, conservative crustal transport, ridge basalt emplacement,
        // and subduction recycling + arc felsic differentiation.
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
        result.tectonics.newlyFracturedEdgeCount += tectonics->newlyFracturedEdgeCount;
        result.tectonics.activeDamagedEdgeCount = tectonics->activeDamagedEdgeCount;
        result.tectonics.maximumTectonicStressPascals =
            std::max(result.tectonics.maximumTectonicStressPascals, tectonics->maximumTectonicStressPascals);
        result.tectonics.maximumEdgeDamage = std::max(result.tectonics.maximumEdgeDamage, tectonics->maximumEdgeDamage);
        result.tectonics.maximumStrainRatePerSecond =
            std::max(result.tectonics.maximumStrainRatePerSecond, tectonics->maximumStrainRatePerSecond);

        result.fracture.newlyFracturedEdgeCount += tectonics->newlyFracturedEdgeCount;
        result.fracture.activeDamagedEdgeCount = tectonics->activeDamagedEdgeCount;
        result.fracture.maximumTensileStressPascals =
            std::max(result.fracture.maximumTensileStressPascals, tectonics->maximumTectonicStressPascals);
        result.fracture.maximumEdgeDamage = std::max(result.fracture.maximumEdgeDamage, tectonics->maximumEdgeDamage);
        result.fracture.maximumStrainRatePerSecond =
            std::max(result.fracture.maximumStrainRatePerSecond, tectonics->maximumStrainRatePerSecond);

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
