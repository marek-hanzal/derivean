#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::secularThermal {

namespace {

void clearCellConvectionVelocities(std::span<SecularThermalCellState> cells) noexcept {
    for (auto& cell : cells) {
        cell.mantleConvectionPotentialPascals = 0.0;
        cell.mantleHorizontalVelocityMetersPerSecond = math::Vector3Double{0.0, 0.0, 0.0};
        cell.mantleHorizontalSpeedMetersPerSecond = 0.0;
        cell.mantleUpwellingVelocityMetersPerSecond = 0.0;
    }
}

} // namespace

bool evaluateCandidateMantleConvectionPotential(const sphere::VoronoiSphereGrid& grid,
                                                const SecularThermalConfiguration& configuration,
                                                std::span<const double> upperMantleTemperaturesKelvin,
                                                std::span<const double> lowerMantleTemperaturesKelvin,
                                                std::span<const double> initialConvectionPotentialsPascals,
                                                MantleConvectionWorkspace& workspace, bool& hasActiveFlowOut) {
    hasActiveFlowOut = false;
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || upperMantleTemperaturesKelvin.size() != cellCount ||
        lowerMantleTemperaturesKelvin.size() != cellCount || initialConvectionPotentialsPascals.size() != cellCount) {
        return false;
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleTemperaturesKelvin[cellIndex]) ||
            !std::isfinite(lowerMantleTemperaturesKelvin[cellIndex]) ||
            !std::isfinite(initialConvectionPotentialsPascals[cellIndex])) {
            return false;
        }
    }

    const double surfaceGravity = configuration.surfaceGravityMetersPerSecondSquared;
    if (!std::isfinite(surfaceGravity)) {
        return false;
    }
    if (!configuration.enableMantleConvection || surfaceGravity <= 0.0) {
        return true;
    }

    prepareMantleConvectionWorkspace(grid, workspace);

    // 1. Compute mass-weighted column thermal buoyancy anomaly B_i (Pa) relative to planetary mean.
    double weightedBulkTemperatureSum = 0.0;
    double minimumBulkTemperature = std::numeric_limits<double>::infinity();
    double maximumBulkTemperature = -std::numeric_limits<double>::infinity();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double bulkTemperature = upperMantleMassFraction * upperMantleTemperaturesKelvin[cellIndex] +
                                       lowerMantleMassFraction * lowerMantleTemperaturesKelvin[cellIndex];
        minimumBulkTemperature = std::min(minimumBulkTemperature, bulkTemperature);
        maximumBulkTemperature = std::max(maximumBulkTemperature, bulkTemperature);
        weightedBulkTemperatureSum += bulkTemperature * grid.cellAreasSquareMeters[cellIndex];
    }
    const double meanBulkTemperatureKelvin = weightedBulkTemperatureSum / grid.totalSurfaceAreaSquareMeters;

    const double buoyancyPressurePerKelvin = upperMantleReferenceDensityKilogramsPerCubicMeter * surfaceGravity *
                                             mantleThermalExpansivityPerKelvin * mantleTotalThicknessMeters;
    if (!std::isfinite(weightedBulkTemperatureSum) || !std::isfinite(meanBulkTemperatureKelvin) ||
        !std::isfinite(buoyancyPressurePerKelvin)) {
        return false;
    }
    if (buoyancyPressurePerKelvin <= 0.0 || maximumBulkTemperature <= minimumBulkTemperature) {
        return true;
    }

    double rightHandSideNormSquared = 0.0;
    double maximumBuoyancyMagnitudePascals = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double bulkTemperature = upperMantleMassFraction * upperMantleTemperaturesKelvin[cellIndex] +
                                       lowerMantleMassFraction * lowerMantleTemperaturesKelvin[cellIndex];
        const double buoyancyPascals = buoyancyPressurePerKelvin * (bulkTemperature - meanBulkTemperatureKelvin);
        const double weightedSource = grid.cellAreasSquareMeters[cellIndex] * buoyancyPascals;
        if (!std::isfinite(buoyancyPascals) || !std::isfinite(weightedSource)) {
            return false;
        }
        maximumBuoyancyMagnitudePascals = std::max(maximumBuoyancyMagnitudePascals, std::abs(buoyancyPascals));
        workspace.helmholtzRightHandSide[cellIndex] = weightedSource;
        workspace.helmholtzSolution[cellIndex] = initialConvectionPotentialsPascals[cellIndex];
        rightHandSideNormSquared += weightedSource * weightedSource;
    }

    if (!std::isfinite(rightHandSideNormSquared)) {
        return false;
    }
    if (maximumBuoyancyMagnitudePascals <= 1.0e-9 || rightHandSideNormSquared <= 0.0) {
        return true;
    }

    // 2. Solve SPD spherical scalar Brinkman momentum balance (A - L_visc^2 * Laplacian) * Phi = A * B.
    constexpr double shearLengthSquared = mantleViscousShearLengthScaleMeters * mantleViscousShearLengthScaleMeters;
    const bool converged =
        solveScreenedSphericalHelmholtz(grid, workspace, shearLengthSquared, mantleConvectionPotentialRelativeTolerance,
                                        mantleConvectionPotentialMaximumIterations, workspace.helmholtzRightHandSide,
                                        rightHandSideNormSquared, workspace.helmholtzSolution);
    if (!converged) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(workspace.helmholtzSolution[cellIndex])) {
            return false;
        }
    }
    hasActiveFlowOut = true;
    return true;
}

void reconstructMantleConvectionVelocityField(const sphere::VoronoiSphereGrid& grid,
                                              const MantleConvectionWorkspace& workspace, bool hasActiveFlow,
                                              std::span<SecularThermalCellState> candidateCells,
                                              double& rootMeanSquareSpeedMetersPerSecondOut,
                                              double& maximumSpeedMetersPerSecondOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    if (candidateCells.size() != cellCount || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 ||
        (hasActiveFlow && (workspace.preparedGridPointer != &grid || workspace.helmholtzSolution.size() != cellCount ||
                           workspace.compactEdges.size() != edgeCount))) {
        return;
    }

    // Update physical Arrhenius viscosity on every cell regardless of convection ablation.
    for (auto& cell : candidateCells) {
        cell.mantleDynamicViscosityPascalSeconds =
            computeMantleDynamicViscosityPascalSeconds(cell.mantlePotentialTemperatureKelvin);
    }

    if (!hasActiveFlow) {
        clearCellConvectionVelocities(candidateCells);
        rootMeanSquareSpeedMetersPerSecondOut = 0.0;
        maximumSpeedMetersPerSecondOut = 0.0;
        return;
    }

    // 3. Reconstruct SCVT edge velocities, exact discrete upwelling divergence, and Perot (2000) / Ringler (2010)
    // cell-center tangent velocity vectors using the single-owner edge-velocity helper.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = candidateCells[cellIndex];
        cell.mantleConvectionPotentialPascals = workspace.helmholtzSolution[cellIndex];
        cell.mantleHorizontalVelocityMetersPerSecond = math::Vector3Double{0.0, 0.0, 0.0};
        cell.mantleUpwellingVelocityMetersPerSecond = 0.0;
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& compactEdge = workspace.compactEdges[edgeIndex];
        auto& firstCell = candidateCells[compactEdge.firstCellIndex];
        auto& secondCell = candidateCells[compactEdge.secondCellIndex];

        const double edgeVelocity = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
            firstCell.mantleConvectionPotentialPascals, secondCell.mantleConvectionPotentialPascals,
            firstCell.mantleDynamicViscosityPascalSeconds, secondCell.mantleDynamicViscosityPascalSeconds,
            compactEdge.inverseCenterDistancePerMeter);
        const double volumeFluxPerDepth = compactEdge.edgeLengthMeters * edgeVelocity;
        firstCell.mantleUpwellingVelocityMetersPerSecond += volumeFluxPerDepth;
        secondCell.mantleUpwellingVelocityMetersPerSecond -= volumeFluxPerDepth;

        const double vectorWeight = 0.5 * edge.centerDistanceMeters * compactEdge.edgeLengthMeters * edgeVelocity;
        firstCell.mantleHorizontalVelocityMetersPerSecond =
            math::addVectors(firstCell.mantleHorizontalVelocityMetersPerSecond,
                             math::scaleVector(edge.outwardTangentFromFirst, vectorWeight));
        secondCell.mantleHorizontalVelocityMetersPerSecond =
            math::addVectors(secondCell.mantleHorizontalVelocityMetersPerSecond,
                             math::scaleVector(edge.outwardTangentFromSecond, -vectorWeight));
    }

    double speedSquaredAreaSum = 0.0;
    double maximumSpeed = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = candidateCells[cellIndex];
        const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
        cell.mantleUpwellingVelocityMetersPerSecond *= upperMantleThicknessMeters * inverseArea;
        const auto rawVelocity = math::scaleVector(cell.mantleHorizontalVelocityMetersPerSecond, inverseArea);
        const auto tangentVelocity = math::projectOntoTangentPlane(rawVelocity, grid.cellDirections[cellIndex]);
        const double speed = math::computeVectorLength(tangentVelocity);
        cell.mantleHorizontalVelocityMetersPerSecond = tangentVelocity;
        cell.mantleHorizontalSpeedMetersPerSecond = speed;
        speedSquaredAreaSum += speed * speed * grid.cellAreasSquareMeters[cellIndex];
        maximumSpeed = std::max(maximumSpeed, speed);
    }

    rootMeanSquareSpeedMetersPerSecondOut =
        computeAreaWeightedRootMeanSquareSpeedMetersPerSecond(speedSquaredAreaSum, grid.totalSurfaceAreaSquareMeters);
    maximumSpeedMetersPerSecondOut = maximumSpeed;
}

void commitMantleConvectionVelocityField(SecularThermalPlanetState& state, const MantleConvectionWorkspace& workspace,
                                         bool hasActiveFlow) noexcept {
    if (state.grid == nullptr) {
        return;
    }
    reconstructMantleConvectionVelocityField(*state.grid, workspace, hasActiveFlow, state.cells,
                                             state.rootMeanSquareMantleSpeedMetersPerSecond,
                                             state.maximumMantleSpeedMetersPerSecond);
    if (!hasActiveFlow) {
        state.maximumMantleUpwellingVelocityMetersPerSecond = 0.0;
        state.maximumMantleDownwellingVelocityMetersPerSecond = 0.0;
        state.upwellingAreaFraction = 0.0;
        state.activePlumeCount = 0U;
    }
}

bool solveMantleConvectionVelocityField(SecularThermalPlanetState& state, MantleConvectionWorkspace& workspace) {
    if (state.grid == nullptr || state.cells.size() != state.grid->totalCellCount ||
        !std::isfinite(state.grid->totalSurfaceAreaSquareMeters) || state.grid->totalSurfaceAreaSquareMeters <= 0.0) {
        return false;
    }

    const std::size_t cellCount = state.cells.size();
    std::vector<double> upperTemperatures(cellCount, 0.0);
    std::vector<double> lowerTemperatures(cellCount, 0.0);
    std::vector<double> initialPotentials(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        upperTemperatures[cellIndex] = cell.mantlePotentialTemperatureKelvin;
        lowerTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        initialPotentials[cellIndex] = cell.mantleConvectionPotentialPascals;
    }

    bool hasActiveFlow = false;
    if (!evaluateCandidateMantleConvectionPotential(*state.grid, state.configuration, upperTemperatures,
                                                    lowerTemperatures, initialPotentials, workspace, hasActiveFlow)) {
        return false;
    }
    commitMantleConvectionVelocityField(state, workspace, hasActiveFlow);
    return true;
}

} // namespace derivean::simulation::secularThermal
