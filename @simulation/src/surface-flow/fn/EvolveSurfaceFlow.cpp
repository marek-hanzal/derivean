#include "surface-flow/fn/EvolveSurfaceFlow.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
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

    assembleSurfaceFlowSystem(graph, state, stepDurationSeconds, configuration, workspace, workQueue);

    auto linearIterations = solveSurfaceFlowLinearSystem(
        graph, workspace.diagonalEntriesSquareMeters, workspace.edgeMatrixWeightsSquareMeters,
        workspace.rightHandSideCubicMeters, configuration.conjugateGradientRelativeTolerance,
        configuration.maximumConjugateGradientIterations, workspace, cancellation, workQueue);
    if (!linearIterations) {
        return std::unexpected(std::move(linearIterations.error()));
    }

    workspace.rollbackCellsSnapshot.assign(state.cells.begin(), state.cells.end());
    workspace.rollbackEdgeUnitDischargesSnapshot.assign(state.edgeUnitDischargesSquareMetersPerSecond.begin(),
                                                        state.edgeUnitDischargesSquareMetersPerSecond.end());
    const auto restorePreStepState = [&]() noexcept {
        std::ranges::copy(workspace.rollbackCellsSnapshot, state.cells.begin());
        std::ranges::copy(workspace.rollbackEdgeUnitDischargesSnapshot,
                          state.edgeUnitDischargesSquareMetersPerSecond.begin());
    };

    const SurfaceFlowFluxSummary fluxSummary =
        applyLimitedSurfaceFlowFluxes(graph, state, stepDurationSeconds, configuration, workspace, workQueue);
    const SurfaceFlowThermalOutcome thermalOutcome =
        evolveSurfaceFlowThermalsAndPhase(graph, state, stepDurationSeconds, configuration, workspace, workQueue);

    const double initialMobileVolume = workspace.initialMobileVolumeCubicMeters;
    const double initialTotalVolume = workspace.initialTotalVolumeCubicMeters;
    const double initialTotalMass = workspace.initialTotalMassKilograms;
    const double finalMobileVolume = thermalOutcome.finalMobileVolumeCubicMeters;
    const double finalTotalVolume = thermalOutcome.finalTotalVolumeCubicMeters;
    const double finalTotalMass = thermalOutcome.finalTotalMassKilograms;

    const double volumeResidual = (finalTotalVolume - initialTotalVolume) - fluxSummary.boundaryVolumeFluxCubicMeters;
    const double volumeScale = std::max({std::abs(initialTotalVolume), std::abs(finalTotalVolume),
                                         std::abs(fluxSummary.boundaryVolumeFluxCubicMeters), 1.0});
    const double relativeVolumeError = std::abs(volumeResidual) / volumeScale;
    if (!std::isfinite(relativeVolumeError) ||
        relativeVolumeError > configuration.volumeConservationRelativeTolerance) {
        restorePreStepState();
        return std::unexpected(std::format("Surface-flow violated volume conservation (relativeError {:.3e} > {:.3e})",
                                           relativeVolumeError, configuration.volumeConservationRelativeTolerance));
    }

    const double massResidual = (finalTotalMass - initialTotalMass) - thermalOutcome.boundaryMassFluxKilograms;
    const double massScale = std::max({std::abs(initialTotalMass), std::abs(finalTotalMass),
                                       std::abs(thermalOutcome.boundaryMassFluxKilograms), 1.0});
    const double relativeMassError = std::abs(massResidual) / massScale;
    if (!std::isfinite(relativeMassError) || relativeMassError > configuration.volumeConservationRelativeTolerance) {
        restorePreStepState();
        return std::unexpected(std::format("Surface-flow violated mass conservation (relativeError {:.3e} > {:.3e})",
                                           relativeMassError, configuration.volumeConservationRelativeTolerance));
    }

    world::CompensatedSum expectedThermalEnergyChangeSum{};
    world::accumulate(expectedThermalEnergyChangeSum, fluxSummary.viscousDissipationEnergyJoules);
    world::accumulate(expectedThermalEnergyChangeSum, thermalOutcome.absorbedSolarEnergyJoules);
    world::accumulate(expectedThermalEnergyChangeSum, thermalOutcome.substrateConductionEnergyJoules);
    world::accumulate(expectedThermalEnergyChangeSum, -thermalOutcome.radiatedEnergyJoules);
    world::accumulate(expectedThermalEnergyChangeSum, thermalOutcome.boundaryThermalEnergyFluxJoules);
    const double expectedThermalEnergyChange = world::combined(expectedThermalEnergyChangeSum);
    const double actualThermalEnergyChange =
        thermalOutcome.finalTotalThermalEnergyJoules - thermalOutcome.initialTotalThermalEnergyJoules;
    const double thermalEnergyResidual = actualThermalEnergyChange - expectedThermalEnergyChange;
    const double thermalEnergyScale = std::max({
        std::abs(thermalOutcome.initialTotalThermalEnergyJoules),
        std::abs(thermalOutcome.finalTotalThermalEnergyJoules),
        std::abs(fluxSummary.viscousDissipationEnergyJoules),
        std::abs(thermalOutcome.radiatedEnergyJoules),
        std::abs(thermalOutcome.absorbedSolarEnergyJoules),
        std::abs(thermalOutcome.substrateConductionEnergyJoules),
        std::abs(thermalOutcome.boundaryThermalEnergyFluxJoules),
        1.0,
    });
    const double relativeThermalEnergyError = std::abs(thermalEnergyResidual) / thermalEnergyScale;
    if (!std::isfinite(relativeThermalEnergyError) ||
        relativeThermalEnergyError > defaultPlanetEnergyBalanceRelativeTolerance) {
        restorePreStepState();
        return std::unexpected(
            std::format("Surface-flow violated thermal energy conservation (relativeError {:.3e} > {:.3e})",
                        relativeThermalEnergyError, defaultPlanetEnergyBalanceRelativeTolerance));
    }

    return SurfaceFlowLedger{
        .initialMobileVolumeCubicMeters = initialMobileVolume,
        .finalMobileVolumeCubicMeters = finalMobileVolume,
        .initialTotalVolumeCubicMeters = initialTotalVolume,
        .finalTotalVolumeCubicMeters = finalTotalVolume,
        .boundaryVolumeFluxCubicMeters = fluxSummary.boundaryVolumeFluxCubicMeters,
        .volumeConservationResidualCubicMeters = volumeResidual,
        .relativeVolumeConservationError = relativeVolumeError,
        .massConservationResidualKilograms = massResidual,
        .relativeMassConservationError = relativeMassError,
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
