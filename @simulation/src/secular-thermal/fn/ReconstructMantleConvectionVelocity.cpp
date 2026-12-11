#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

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

    // Reconstruct SCVT edge velocities, exact mass-weighted discrete upwelling divergence, and Perot (2000) /
    // Ringler (2010) cell-center tangent velocity vectors using the single-owner edge-velocity helper.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = candidateCells[cellIndex];
        cell.mantleConvectionPotentialPascals = workspace.helmholtzSolution[cellIndex];
        cell.mantleHorizontalVelocityMetersPerSecond = math::Vector3Double{0.0, 0.0, 0.0};
        cell.mantleUpwellingVelocityMetersPerSecond = 0.0;
    }

    const double baseUpperMantleColumnMass =
        upperMantleMassFraction * (mantleTotalMassKilograms / grid.totalSurfaceAreaSquareMeters);
    const double inverseBaseUpperMantleColumnMass =
        baseUpperMantleColumnMass > 0.0 ? (1.0 / baseUpperMantleColumnMass) : 0.0;

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& compactEdge = workspace.compactEdges[edgeIndex];
        auto& firstCell = candidateCells[compactEdge.firstCellIndex];
        auto& secondCell = candidateCells[compactEdge.secondCellIndex];

        const double edgeVelocity = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
            firstCell.mantleConvectionPotentialPascals, secondCell.mantleConvectionPotentialPascals,
            firstCell.mantleDynamicViscosityPascalSeconds, secondCell.mantleDynamicViscosityPascalSeconds,
            compactEdge.inverseCenterDistancePerMeter);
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

} // namespace derivean::simulation::secularThermal
