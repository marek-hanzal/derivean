#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ReconstructCellTangentVelocities.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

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

void reconstructMantleConvectionVelocityField(const sphere::VoronoiSphereGrid& grid,
                                              MantleConvectionWorkspace& workspace, bool hasActiveFlow,
                                              std::span<SecularThermalCellState> candidateCells,
                                              double& rootMeanSquareSpeedMetersPerSecondOut,
                                              double& maximumSpeedMetersPerSecondOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    if (candidateCells.size() != cellCount || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 ||
        (hasActiveFlow && (workspace.preparedGridPointer != &grid || workspace.helmholtzSolution.size() != cellCount ||
                           workspace.compactEdges.size() != edgeCount ||
                           workspace.edgeHorizontalVelocitiesMetersPerSecond.size() != edgeCount ||
                           workspace.cellTangentVelocitiesScratch.size() != cellCount ||
                           workspace.cellHorizontalSpeedsMetersPerSecond.size() != cellCount))) {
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

    // Reconstruct SCVT edge velocities, exact mass-weighted discrete upwelling divergence, and shared Perot (2000) /
    // Ringler (2010) cell-center tangent velocity vectors using the single-owner helpers.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = candidateCells[cellIndex];
        cell.mantleConvectionPotentialPascals = workspace.helmholtzSolution[cellIndex];
        cell.mantleUpwellingVelocityMetersPerSecond = 0.0;
    }

    const double baseUpperMantleColumnMass =
        upperMantleMassFraction * (mantleTotalMassKilograms / grid.totalSurfaceAreaSquareMeters);
    const double inverseBaseUpperMantleColumnMass =
        baseUpperMantleColumnMass > 0.0 ? (1.0 / baseUpperMantleColumnMass) : 0.0;

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& compactEdge = workspace.compactEdges[edgeIndex];
        auto& firstCell = candidateCells[compactEdge.firstCellIndex];
        auto& secondCell = candidateCells[compactEdge.secondCellIndex];

        const double edgeVelocity = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
            firstCell.mantleConvectionPotentialPascals, secondCell.mantleConvectionPotentialPascals,
            firstCell.mantleDynamicViscosityPascalSeconds, secondCell.mantleDynamicViscosityPascalSeconds,
            compactEdge.inverseCenterDistancePerMeter);
        workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex] = edgeVelocity;
        // Use the exact same edge-mean upper-mantle column mass weighting as ApplyMantleUpwindAdvection so
        // mantleUpwellingVelocityMetersPerSecond always agrees in sign and divergence with advective mass transport.
        const double firstUpperMass = firstCell.upperMantleColumnMassKilogramsPerSquareMeter > 0.0
                                          ? firstCell.upperMantleColumnMassKilogramsPerSquareMeter
                                          : baseUpperMantleColumnMass;
        const double secondUpperMass = secondCell.upperMantleColumnMassKilogramsPerSquareMeter > 0.0
                                           ? secondCell.upperMantleColumnMassKilogramsPerSquareMeter
                                           : baseUpperMantleColumnMass;
        const double edgeUpperMassRatio = 0.5 * (firstUpperMass + secondUpperMass) * inverseBaseUpperMantleColumnMass;
        const double massWeightedFluxPerDepth = edgeUpperMassRatio * compactEdge.edgeLengthMeters * edgeVelocity;
        firstCell.mantleUpwellingVelocityMetersPerSecond += massWeightedFluxPerDepth;
        secondCell.mantleUpwellingVelocityMetersPerSecond -= massWeightedFluxPerDepth;
    }

    if (!reconstructCellTangentVelocitiesFromEdgeVelocities(
            grid, workspace.compactEdges, workspace.edgeHorizontalVelocitiesMetersPerSecond,
            workspace.cellTangentVelocitiesScratch, workspace.cellHorizontalSpeedsMetersPerSecond)) {
        clearCellConvectionVelocities(candidateCells);
        rootMeanSquareSpeedMetersPerSecondOut = std::numeric_limits<double>::quiet_NaN();
        maximumSpeedMetersPerSecondOut = std::numeric_limits<double>::quiet_NaN();
        return;
    }

    double speedSquaredAreaSum = 0.0;
    double maximumSpeed = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = candidateCells[cellIndex];
        cell.mantleUpwellingVelocityMetersPerSecond *=
            upperMantleThicknessMeters * grid.cellInverseAreasPerSquareMeter[cellIndex];
        cell.mantleHorizontalVelocityMetersPerSecond = workspace.cellTangentVelocitiesScratch[cellIndex];
        const double speed = workspace.cellHorizontalSpeedsMetersPerSecond[cellIndex];
        cell.mantleHorizontalSpeedMetersPerSecond = speed;
        speedSquaredAreaSum += speed * speed * grid.cellAreasSquareMeters[cellIndex];
        maximumSpeed = std::max(maximumSpeed, speed);
    }

    rootMeanSquareSpeedMetersPerSecondOut =
        computeAreaWeightedRootMeanSquareSpeedMetersPerSecond(speedSquaredAreaSum, grid.totalSurfaceAreaSquareMeters);
    maximumSpeedMetersPerSecondOut = maximumSpeed;
}

} // namespace derivean::simulation::secularThermal
