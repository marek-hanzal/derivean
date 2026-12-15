#include "surface-flow/fn/EvolveSurfaceFlow.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/fn/ApplySurfaceFlowFluxes.hpp"
#include "surface-flow/fn/AssembleSurfaceFlowSystem.hpp"
#include "surface-flow/fn/SolveSurfaceFlowLinearSystem.hpp"
#include "surface-flow/fn/SolveSurfaceFlowThermals.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::surfaceFlow {
namespace {

struct VolumeAndMassTotals {
    double mobileVolumeCubicMeters = 0.0;
    double totalVolumeCubicMeters = 0.0;
    double totalMassKilograms = 0.0;
};

[[nodiscard]] VolumeAndMassTotals computeTotals(const SurfaceFlowGraph& graph, const SurfaceFlowState& state) noexcept {
    world::CompensatedSum mobileVolumeSum{};
    world::CompensatedSum totalVolumeSum{};
    world::CompensatedSum totalMassSum{};
    const std::size_t cellCount = state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double area = graph.cellAreasSquareMeters[cellIndex];
        const double totalVolume = (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area;
        world::accumulate(mobileVolumeSum, cell.mobileDepthMeters * area);
        world::accumulate(totalVolumeSum, totalVolume);
        world::accumulate(totalMassSum, totalVolume * cell.densityKilogramsPerCubicMeter);
    }
    return VolumeAndMassTotals{
        .mobileVolumeCubicMeters = world::combined(mobileVolumeSum),
        .totalVolumeCubicMeters = world::combined(totalVolumeSum),
        .totalMassKilograms = world::combined(totalMassSum),
    };
}

[[nodiscard]] std::expected<void, std::string> validateStepInputs(const SurfaceFlowGraph& graph,
                                                                  const SurfaceFlowState& state,
                                                                  double stepDurationSeconds,
                                                                  const SurfaceFlowConfiguration& configuration) {
    if (auto validGraph = validateSurfaceFlowGraph(graph); !validGraph) {
        return validGraph;
    }
    if (state.cells.size() != graph.cellAreasSquareMeters.size() ||
        state.edgeUnitDischargesSquareMetersPerSecond.size() != graph.edges.size()) {
        return std::unexpected("Surface-flow state dimensions do not match graph topology");
    }
    if (!std::isfinite(stepDurationSeconds) || !(stepDurationSeconds > 0.0)) {
        return std::unexpected("Surface-flow step requires a finite positive duration");
    }
    if (!std::isfinite(configuration.minimumMobileDepthMeters) || !(configuration.minimumMobileDepthMeters > 0.0) ||
        !std::isfinite(configuration.volumeConservationRelativeTolerance) ||
        !(configuration.volumeConservationRelativeTolerance > 0.0)) {
        return std::unexpected("Surface-flow configuration parameters must be finite and positive");
    }
    return {};
}

} // namespace

std::expected<SurfaceFlowLedger, std::string> evolveSurfaceFlow(const SurfaceFlowGraph& graph, SurfaceFlowState& state,
                                                                double stepDurationSeconds,
                                                                const SurfaceFlowConfiguration& configuration,
                                                                SurfaceFlowWorkspace& workspace,
                                                                std::stop_token cancellation,
                                                                core::WorkQueue* workQueue) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow evolution cancelled");
    }
    if (auto valid = validateStepInputs(graph, state, stepDurationSeconds, configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }

    const VolumeAndMassTotals initialTotals = computeTotals(graph, state);
    assembleSurfaceFlowSystem(graph, state, stepDurationSeconds, configuration, workspace, workQueue);

    auto linearIterations = solveSurfaceFlowLinearSystem(
        graph, workspace.diagonalEntriesSquareMeters, workspace.edgeMatrixWeightsSquareMeters,
        workspace.rightHandSideCubicMeters, configuration.conjugateGradientRelativeTolerance,
        configuration.maximumConjugateGradientIterations, workspace, cancellation, workQueue);
    if (!linearIterations) {
        return std::unexpected(std::move(linearIterations.error()));
    }

    const SurfaceFlowFluxSummary fluxSummary =
        applyLimitedSurfaceFlowFluxes(graph, state, stepDurationSeconds, configuration, workspace, workQueue);
    const SurfaceFlowThermalOutcome thermalOutcome =
        evolveSurfaceFlowThermalsAndPhase(graph, state, stepDurationSeconds, configuration, workspace, workQueue);

    const VolumeAndMassTotals finalTotals = computeTotals(graph, state);
    const double volumeResidual = (finalTotals.totalVolumeCubicMeters - initialTotals.totalVolumeCubicMeters) -
                                  fluxSummary.boundaryVolumeFluxCubicMeters;
    const double volumeScale =
        std::max({std::abs(initialTotals.totalVolumeCubicMeters), std::abs(finalTotals.totalVolumeCubicMeters),
                  std::abs(fluxSummary.boundaryVolumeFluxCubicMeters), 1.0});
    const double relativeVolumeError = std::abs(volumeResidual) / volumeScale;
    if (!std::isfinite(relativeVolumeError) ||
        relativeVolumeError > configuration.volumeConservationRelativeTolerance) {
        return std::unexpected(std::format("Surface-flow violated volume conservation (relError {:.3e} > {:.3e})",
                                           relativeVolumeError, configuration.volumeConservationRelativeTolerance));
    }

    const double massResidual =
        (finalTotals.totalMassKilograms - initialTotals.totalMassKilograms) - thermalOutcome.boundaryMassFluxKilograms;
    const double massScale =
        std::max({std::abs(initialTotals.totalMassKilograms), std::abs(finalTotals.totalMassKilograms),
                  std::abs(thermalOutcome.boundaryMassFluxKilograms), 1.0});

    return SurfaceFlowLedger{
        .initialMobileVolumeCubicMeters = initialTotals.mobileVolumeCubicMeters,
        .finalMobileVolumeCubicMeters = finalTotals.mobileVolumeCubicMeters,
        .initialTotalVolumeCubicMeters = initialTotals.totalVolumeCubicMeters,
        .finalTotalVolumeCubicMeters = finalTotals.totalVolumeCubicMeters,
        .boundaryVolumeFluxCubicMeters = fluxSummary.boundaryVolumeFluxCubicMeters,
        .volumeConservationResidualCubicMeters = volumeResidual,
        .relativeVolumeConservationError = relativeVolumeError,
        .massConservationResidualKilograms = massResidual,
        .relativeMassConservationError = std::abs(massResidual) / massScale,
        .maximumSubstepVolumeResidualCubicMeters = std::abs(volumeResidual),
        .maximumSubstepMassResidualKilograms = std::abs(massResidual),
        .netSolidifiedVolumeCubicMeters = thermalOutcome.netSolidifiedVolumeCubicMeters,
        .viscousDissipationEnergyJoules = fluxSummary.viscousDissipationEnergyJoules,
        .radiatedEnergyJoules = thermalOutcome.radiatedEnergyJoules,
        .absorbedSolarEnergyJoules = thermalOutcome.absorbedSolarEnergyJoules,
        .substrateConductionEnergyJoules = thermalOutcome.substrateConductionEnergyJoules,
        .maximumUnitDischargeSquareMetersPerSecond = fluxSummary.maximumUnitDischargeSquareMetersPerSecond,
        .substepCount = 1U,
        .linearSolverIterations = *linearIterations,
    };
}

std::expected<SurfaceFlowLedger, std::string> evolveSurfaceFlow(const SurfaceFlowGraph& graph, SurfaceFlowState& state,
                                                                double stepDurationSeconds,
                                                                const SurfaceFlowConfiguration& configuration,
                                                                std::stop_token cancellation,
                                                                core::WorkQueue* workQueue) {
    SurfaceFlowWorkspace workspace{};
    return evolveSurfaceFlow(graph, state, stepDurationSeconds, configuration, workspace, std::move(cancellation),
                             workQueue);
}

std::expected<SurfaceFlowStepSummary, std::string> evolveSurfaceFlowWithFluxes(
    const SurfaceFlowGraph& graph, SurfaceFlowState& state, double stepDurationSeconds,
    const SurfaceFlowConfiguration& configuration, SurfaceFlowWorkspace& workspace, std::stop_token cancellation,
    core::WorkQueue* workQueue) {
    auto ledger = evolveSurfaceFlow(graph, state, stepDurationSeconds, configuration, workspace,
                                    std::move(cancellation), workQueue);
    if (!ledger) {
        return std::unexpected(std::move(ledger.error()));
    }
    return SurfaceFlowStepSummary{
        .ledger = *ledger,
        .edgeVolumeFluxesCubicMeters = workspace.edgeVolumeFluxesCubicMeters,
        .edgeViscousHeatingJoules = workspace.edgeViscousHeatingJoules,
    };
}

} // namespace derivean::simulation::surfaceFlow
