#include "SimulationTestSupport.hpp"

#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "surface-flow/fn/SolveSurfaceFlowLinearSystem.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::simulation::test {

surfaceFlow::SurfaceFlowCellState makeSilicateLikeSurfaceFlowCell(double bedElevationMeters, double mobileDepthMeters,
                                                                  double temperatureKelvin);
void runSurfaceFlowLimiterConservationChecks(int& failures);

namespace {

using namespace surfaceFlow;

[[nodiscard]] double computeTotalSurfaceFlowThermalEnergyJoules(const SurfaceFlowGraph& graph,
                                                                const SurfaceFlowState& state) noexcept {
    double totalEnergyJoules = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double areaSquareMeters = graph.cellAreasSquareMeters[cellIndex];
        if (cell.mobileDepthMeters > 0.0) {
            totalEnergyJoules += cell.mobileDepthMeters * areaSquareMeters * cell.densityKilogramsPerCubicMeter *
                                 computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
        }
        if (cell.accretedBedThicknessMeters > 0.0) {
            const double bedTemperatureKelvin = resolveAccretedBedTemperatureKelvin(cell);
            totalEnergyJoules += cell.accretedBedThicknessMeters * areaSquareMeters *
                                 cell.densityKilogramsPerCubicMeter *
                                 computeCellSpecificInternalEnergyJoulesPerKilogram(cell, bedTemperatureKelvin);
        }
    }
    return totalEnergyJoules;
}

[[nodiscard]] bool areSurfaceFlowStatesBitwiseEqual(const SurfaceFlowState& leftState,
                                                    const SurfaceFlowState& rightState) noexcept {
    if (leftState.cells.size() != rightState.cells.size() ||
        leftState.edgeUnitDischargesSquareMetersPerSecond.size() !=
            rightState.edgeUnitDischargesSquareMetersPerSecond.size()) {
        return false;
    }
    return (leftState.cells.empty() || std::memcmp(leftState.cells.data(), rightState.cells.data(),
                                                   leftState.cells.size() * sizeof(SurfaceFlowCellState)) == 0) &&
           (leftState.edgeUnitDischargesSquareMetersPerSecond.empty() ||
            std::memcmp(leftState.edgeUnitDischargesSquareMetersPerSecond.data(),
                        rightState.edgeUnitDischargesSquareMetersPerSecond.data(),
                        leftState.edgeUnitDischargesSquareMetersPerSecond.size() * sizeof(double)) == 0);
}

void checkSurfaceFlowAtomicRollbackOnConservationFailure(int& failures) {
    auto twoCellGraph = buildRegularGridSurfaceFlowGraph(2U, 1U, 2.0);
    requireSimulationCondition(failures, twoCellGraph.has_value(), "Rollback regression two-cell graph builds cleanly");
    if (!twoCellGraph) {
        return;
    }
    SurfaceFlowState massRollbackState{};
    auto heavyDonorCell = makeSilicateLikeSurfaceFlowCell(0.0, 2.0, 1900.0);
    heavyDonorCell.densityKilogramsPerCubicMeter = 3500.0;
    auto lightBedReceiverCell = makeSilicateLikeSurfaceFlowCell(0.0, 0.5, 1900.0);
    lightBedReceiverCell.densityKilogramsPerCubicMeter = 2500.0;
    lightBedReceiverCell.accretedBedThicknessMeters = 2.0;
    lightBedReceiverCell.accretedBedTemperatureKelvin = 1000.0;
    massRollbackState.cells = {heavyDonorCell, lightBedReceiverCell};
    massRollbackState.edgeUnitDischargesSquareMetersPerSecond = {0.5};
    const SurfaceFlowState preStepMassSnapshot = massRollbackState;
    SurfaceFlowConfiguration massRejectionConfiguration{};
    massRejectionConfiguration.enableThermalEvolution = false;
    massRejectionConfiguration.enablePhaseExchange = false;
    SurfaceFlowWorkspace workspace{};
    const auto rejectedMassStep =
        evolveSurfaceFlow(*twoCellGraph, massRollbackState, 0.1, massRejectionConfiguration, workspace);
    requireSimulationCondition(failures,
                               !rejectedMassStep.has_value() &&
                                   areSurfaceFlowStatesBitwiseEqual(massRollbackState, preStepMassSnapshot),
                               "Rejected mass-conservation step restores bit-identical pre-step SurfaceFlowState");

    auto singleCellGraph = buildRegularGridSurfaceFlowGraph(1U, 1U, 4.0);
    requireSimulationCondition(failures, singleCellGraph.has_value(), "Thermal rollback single-cell graph builds");
    if (!singleCellGraph) {
        return;
    }
    SurfaceFlowState thermalRollbackState{};
    auto cryogenicCell = makeSilicateLikeSurfaceFlowCell(0.0, 0.01, 2.0);
    cryogenicCell.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    thermalRollbackState.cells = {cryogenicCell};
    const SurfaceFlowState preStepThermalSnapshot = thermalRollbackState;
    SurfaceFlowConfiguration thermalViolationConfiguration{};
    thermalViolationConfiguration.spaceTemperatureKelvin = 0.0;
    thermalViolationConfiguration.enablePhaseExchange = false;
    const auto rejectedThermalStep =
        evolveSurfaceFlow(*singleCellGraph, thermalRollbackState, 1.0e12, thermalViolationConfiguration, workspace);
    requireSimulationCondition(
        failures,
        !rejectedThermalStep.has_value() &&
            areSurfaceFlowStatesBitwiseEqual(thermalRollbackState, preStepThermalSnapshot),
        "Rejected thermal-energy conservation step restores bit-identical pre-step SurfaceFlowState");
}

void checkWettingFrontAndAccretedBedThermalEnergyClosure(int& failures) {
    auto twoCellGraph = buildRegularGridSurfaceFlowGraph(2U, 1U, 2.0);
    requireSimulationCondition(failures, twoCellGraph.has_value(), "Two-cell wetting-front graph builds cleanly");
    if (!twoCellGraph) {
        return;
    }
    SurfaceFlowState wettingFrontState{};
    auto donorCell = makeSilicateLikeSurfaceFlowCell(0.25, 0.25, 1850.0);
    donorCell.liquidViscosityPascalSeconds = 400.0;
    auto dryReceiverCell = makeSilicateLikeSurfaceFlowCell(0.0, 0.0, 400.0);
    dryReceiverCell.liquidViscosityPascalSeconds = 400.0;
    wettingFrontState.cells = {donorCell, dryReceiverCell};
    wettingFrontState.edgeUnitDischargesSquareMetersPerSecond = {0.0};

    SurfaceFlowConfiguration wettingConfiguration{};
    wettingConfiguration.enablePhaseExchange = false;
    const double initialWettingEnergy = computeTotalSurfaceFlowThermalEnergyJoules(*twoCellGraph, wettingFrontState);
    SurfaceFlowWorkspace workspace{};
    const auto wettingLedger =
        evolveSurfaceFlow(*twoCellGraph, wettingFrontState, 1.0e-3, wettingConfiguration, workspace);
    requireSimulationCondition(failures, wettingLedger.has_value(), "Sub-threshold wetting-front step succeeds");
    if (wettingLedger) {
        const double finalWettingEnergy = computeTotalSurfaceFlowThermalEnergyJoules(*twoCellGraph, wettingFrontState);
        const double expectedChange =
            wettingLedger->viscousDissipationEnergyJoules + wettingLedger->absorbedSolarEnergyJoules +
            wettingLedger->substrateConductionEnergyJoules - wettingLedger->radiatedEnergyJoules;
        const double relativeError = std::abs((finalWettingEnergy - initialWettingEnergy) - expectedChange) /
                                     std::max({initialWettingEnergy, finalWettingEnergy, 1.0});
        requireSimulationCondition(
            failures,
            wettingFrontState.cells[1U].mobileDepthMeters > 0.0 &&
                wettingFrontState.cells[1U].mobileDepthMeters < wettingConfiguration.wettingThresholdMeters &&
                wettingLedger->viscousDissipationEnergyJoules > 0.0 &&
                wettingFrontState.cells[1U].temperatureKelvin > 1000.0 &&
                relativeError < defaultPlanetEnergyBalanceRelativeTolerance,
            "Thin wetting front below wettingThresholdMeters updates temperature, retains viscous heating, and closes "
            "first-law thermal energy");
    }

    auto singleCellGraph = buildRegularGridSurfaceFlowGraph(1U, 1U, 4.0);
    requireSimulationCondition(failures, singleCellGraph.has_value(), "Accreted-bed cooling graph builds cleanly");
    if (!singleCellGraph) {
        return;
    }
    SurfaceFlowState bedCoolingState{};
    auto solidifiedBedCell = makeSilicateLikeSurfaceFlowCell(0.5, 0.0, 1250.0);
    solidifiedBedCell.accretedBedThicknessMeters = 0.5;
    solidifiedBedCell.accretedBedTemperatureKelvin = 1250.0;
    solidifiedBedCell.solarIrradianceWattsPerSquareMeter = 400.0;
    solidifiedBedCell.substrateTemperatureKelvin = 600.0;
    solidifiedBedCell.substrateConductanceWattsPerSquareMeterKelvin = 50.0;
    bedCoolingState.cells = {solidifiedBedCell};

    SurfaceFlowConfiguration bedConfiguration{};
    bedConfiguration.enablePhaseExchange = false;
    const double initialBedEnergy = computeTotalSurfaceFlowThermalEnergyJoules(*singleCellGraph, bedCoolingState);
    const auto bedLedger = evolveSurfaceFlow(*singleCellGraph, bedCoolingState, 10.0, bedConfiguration, workspace);
    requireSimulationCondition(failures, bedLedger.has_value(), "Solidified accreted-bed cooling step succeeds");
    if (bedLedger) {
        const double finalBedEnergy = computeTotalSurfaceFlowThermalEnergyJoules(*singleCellGraph, bedCoolingState);
        const double expectedBedChange = bedLedger->absorbedSolarEnergyJoules +
                                         bedLedger->substrateConductionEnergyJoules - bedLedger->radiatedEnergyJoules;
        const double bedEnergyRelativeError =
            std::abs((finalBedEnergy - initialBedEnergy) - expectedBedChange) / std::max(initialBedEnergy, 1.0);
        requireSimulationCondition(
            failures,
            bedLedger->radiatedEnergyJoules > 0.0 && bedLedger->absorbedSolarEnergyJoules > 0.0 &&
                bedLedger->substrateConductionEnergyJoules < 0.0 &&
                bedCoolingState.cells[0U].accretedBedTemperatureKelvin < 1250.0 &&
                bedEnergyRelativeError < defaultPlanetEnergyBalanceRelativeTolerance,
            "Solidified accreted-bed cooling logs radiation, solar, and conduction fluxes and closes first-law energy");
    }
}

void checkSphericalVoronoiMultigridActivation(int& failures) {
    const auto voronoiGrid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(3U, 6.371e6);
    auto sphericalGraph = buildVoronoiSphereSurfaceFlowGraph(voronoiGrid);
    requireSimulationCondition(
        failures,
        sphericalGraph.has_value() && sphericalGraph->sphericalSubdivisionLevel == 3U &&
            sphericalGraph->cellAreasSquareMeters.size() == voronoiGrid.totalCellCount,
        "buildVoronoiSphereSurfaceFlowGraph populates sphericalSubdivisionLevel and valid compressed-row adjacency");
    if (!sphericalGraph) {
        return;
    }

    // Coupling dominance ~0.96 in (0.90, 0.999) triggers only the sphericalSubdivisionLevel >= 3U multigrid clause.
    const std::size_t cellCount = sphericalGraph->cellAreasSquareMeters.size();
    const std::size_t edgeCount = sphericalGraph->edges.size();
    std::vector<double> edgeWeights(edgeCount, 0.0);
    std::vector<double> diagonalEntries(cellCount, 0.0);
    std::vector<double> rightHandSide(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        diagonalEntries[cellIndex] = sphericalGraph->cellAreasSquareMeters[cellIndex];
        rightHandSide[cellIndex] =
            sphericalGraph->cellAreasSquareMeters[cellIndex] * voronoiGrid.cellDirections[cellIndex].coordinateZ;
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = sphericalGraph->edges[edgeIndex];
        const double weight = 4.0 * std::min(sphericalGraph->cellAreasSquareMeters[edge.firstCellIndex],
                                             sphericalGraph->cellAreasSquareMeters[edge.secondCellIndex]);
        edgeWeights[edgeIndex] = weight;
        diagonalEntries[edge.firstCellIndex] += weight;
        diagonalEntries[edge.secondCellIndex] += weight;
    }

    SurfaceFlowWorkspace multigridWorkspace{};
    const auto multigridIterations = solveSurfaceFlowLinearSystem(*sphericalGraph, diagonalEntries, edgeWeights,
                                                                  rightHandSide, 1.0e-12, 2048U, multigridWorkspace);
    SurfaceFlowGraph unlabeledGraph = *sphericalGraph;
    unlabeledGraph.sphericalSubdivisionLevel = 0U;
    SurfaceFlowWorkspace jacobiWorkspace{};
    const auto jacobiIterations = solveSurfaceFlowLinearSystem(unlabeledGraph, diagonalEntries, edgeWeights,
                                                               rightHandSide, 1.0e-12, 2048U, jacobiWorkspace);

    bool solutionsMatch = multigridIterations.has_value() && jacobiIterations.has_value();
    double maximumDifference = 0.0;
    if (solutionsMatch) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumDifference = std::max(maximumDifference, std::abs(multigridWorkspace.deltaDepthMeters[cellIndex] -
                                                                     jacobiWorkspace.deltaDepthMeters[cellIndex]));
        }
    }
    requireSimulationCondition(
        failures,
        solutionsMatch && multigridWorkspace.usedAlgebraicMultigrid && !jacobiWorkspace.usedAlgebraicMultigrid &&
            *multigridIterations < *jacobiIterations && maximumDifference < 1.0e-9,
        "Stiff spherical level-3 graph activates algebraic multigrid, reduces iterations, and matches Jacobi solution");
}

} // namespace

void runSurfaceFlowConservationAndMultigridChecks(int& failures) {
    checkSurfaceFlowAtomicRollbackOnConservationFailure(failures);
    checkWettingFrontAndAccretedBedThermalEnergyClosure(failures);
    checkSphericalVoronoiMultigridActivation(failures);
    runSurfaceFlowLimiterConservationChecks(failures);
}

} // namespace derivean::simulation::test
