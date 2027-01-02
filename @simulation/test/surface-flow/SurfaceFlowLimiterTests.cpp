// Regression tests for conservative surface-flow positivity limiting: pass-through volume/mass/energy preservation
// and exact pairwise flux conservation when absorbing sub-4-ULP drainage residuals on zero-inflow donor cells.
#include "SimulationTestSupport.hpp"

#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/LimitSurfaceFlowFluxes.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "surface-flow/fn/SurfaceFlowThermalAdvection.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>

namespace derivean::simulation::test {

surfaceFlow::SurfaceFlowCellState makeSilicateLikeSurfaceFlowCell(double bedElevationMeters, double mobileDepthMeters,
                                                                  double temperatureKelvin);

void runSurfaceFlowLimiterConservationChecks(int& failures) {
    using namespace surfaceFlow;

    // 1. Pass-through cell (totalInflow == totalOutflow = 1e10 >> currentVolume = 1e-6) must retain 100% of its
    //    volume, mass, and thermal energy with zero drift.
    auto threeCellGraph = buildRegularGridSurfaceFlowGraph(3U, 1U, 1.0);
    requireSimulationCondition(failures, threeCellGraph.has_value(), "Pass-through three-cell graph builds cleanly");
    if (threeCellGraph) {
        SurfaceFlowState passThroughState{};
        passThroughState.cells = {
            makeSilicateLikeSurfaceFlowCell(0.0, 2.0e10, 1850.0),
            makeSilicateLikeSurfaceFlowCell(0.0, 1.0e-6, 1650.0),
            makeSilicateLikeSurfaceFlowCell(0.0, 0.0, 1450.0),
        };
        passThroughState.edgeUnitDischargesSquareMetersPerSecond.assign(threeCellGraph->edges.size(), 0.0);

        SurfaceFlowWorkspace workspace{};
        workspace.edgeVolumeFluxesCubicMeters = {1.0e10, 1.0e10};
        workspace.boundaryVolumeFluxesCubicMeters.assign(3U, 0.0);
        workspace.cellOutflowLimiterScales.resize(3U);
        workspace.nextMobileVolumesCubicMeters.resize(3U);
        workspace.chunkFlags.resize(1U);

        const double initialTotalVolume = 2.0e10 + 1.0e-6;
        const double cellDensity = passThroughState.cells[1U].densityKilogramsPerCubicMeter;
        const double initialTotalMass = initialTotalVolume * cellDensity;

        const bool volumesComputed =
            detail::applySurfaceFlowPositivityLimiter(*threeCellGraph, passThroughState, workspace, nullptr);
        const double finalTotalVolume = std::accumulate(workspace.nextMobileVolumesCubicMeters.begin(),
                                                        workspace.nextMobileVolumesCubicMeters.end(), 0.0);
        const double volumeDrift = std::abs(finalTotalVolume - initialTotalVolume) / initialTotalVolume;
        const bool passThroughVolumeRetained =
            volumesComputed && workspace.nextMobileVolumesCubicMeters[1U] == 1.0e-6 &&
            workspace.edgeVolumeFluxesCubicMeters[0U] == 1.0e10 &&
            workspace.edgeVolumeFluxesCubicMeters[1U] == 1.0e10 && volumeDrift == 0.0;

        const auto advectionSummary =
            detail::advectSurfaceFlowMassAndThermalEnergy(*threeCellGraph, passThroughState, workspace, nullptr);
        const double finalTotalMass = std::accumulate(workspace.nextMobileMassesKilograms.begin(),
                                                      workspace.nextMobileMassesKilograms.end(), 0.0);
        const double finalTotalEnergy = std::accumulate(workspace.nextThermalEnergiesJoules.begin(),
                                                        workspace.nextThermalEnergiesJoules.end(), 0.0);
        const double massRelativeError = std::abs(finalTotalMass - initialTotalMass) / initialTotalMass;
        const double energyRelativeError =
            std::abs(finalTotalEnergy - advectionSummary.initialTotalThermalEnergyJoules) /
            std::max(std::abs(advectionSummary.initialTotalThermalEnergyJoules), 1.0);
        const double expectedMiddleMass = 1.0e-6 * cellDensity;
        const double middleMassRelativeError =
            std::abs(workspace.nextMobileMassesKilograms[1U] - expectedMiddleMass) / expectedMiddleMass;

        requireSimulationCondition(
            failures,
            passThroughVolumeRetained && middleMassRelativeError < 1.0e-14 &&
                workspace.nextThermalEnergiesJoules[1U] > 0.0 && massRelativeError < 1.0e-14 &&
                energyRelativeError < 1.0e-14,
            "Pass-through cell (totalInflow == totalOutflow = 1e10, currentVolume = 1e-6) retains 100% volume, mass, "
            "and thermal energy with zero drift");
    }

    // 2. Zero-inflow drained donor whose limiter scale leaves a +1 ULP subtraction remainder absorbs that exact
    //    remainder onto its dominant outgoing edge flux so donor volume == 0.0 and pairwise sum(delta V) == 0.
    auto twoCellGraph = buildRegularGridSurfaceFlowGraph(2U, 1U, 1.0);
    requireSimulationCondition(failures, twoCellGraph.has_value(), "Drained-donor two-cell graph builds cleanly");
    if (twoCellGraph) {
        SurfaceFlowState drainedState{};
        drainedState.cells = {
            makeSilicateLikeSurfaceFlowCell(0.0, 1.0, 1800.0),
            makeSilicateLikeSurfaceFlowCell(0.0, 0.0, 600.0),
        };
        drainedState.edgeUnitDischargesSquareMetersPerSecond.assign(twoCellGraph->edges.size(), 0.0);

        SurfaceFlowWorkspace workspace{};
        // 49.0 * (1.0 / 49.0) rounds down by 1 ULP below 1.0 in IEEE-754 float64, triggering residual absorption.
        workspace.edgeVolumeFluxesCubicMeters = {49.0};
        workspace.boundaryVolumeFluxesCubicMeters.assign(2U, 0.0);
        workspace.cellOutflowLimiterScales.resize(2U);
        workspace.nextMobileVolumesCubicMeters.resize(2U);
        workspace.chunkFlags.resize(1U);

        const bool volumesComputed =
            detail::applySurfaceFlowPositivityLimiter(*twoCellGraph, drainedState, workspace, nullptr);
        const double finalEdgeFlux = workspace.edgeVolumeFluxesCubicMeters[0U];
        const double donorNextVolume = std::max(0.0, 1.0 - finalEdgeFlux);
        const double receiverNextVolume = std::max(0.0, 0.0 + finalEdgeFlux);
        requireSimulationCondition(
            failures,
            !volumesComputed && finalEdgeFlux == 1.0 && donorNextVolume == 0.0 && receiverNextVolume == 1.0 &&
                (donorNextVolume + receiverNextVolume) == 1.0,
            "Drained zero-inflow donor absorbs 1-ULP roundoff remainder conservatively onto outgoing edge flux");
    }
}

} // namespace derivean::simulation::test
