// 261 lines. Cohesive spherical mantle convection velocity solver: SCVT workspace preparation,
// scalar Brinkman momentum solve, and Perot (2000) / Ringler (2010) tangent velocity reconstruction.
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

namespace {

void clearConvectionVelocities(SecularThermalPlanetState& state) noexcept {
    for (auto& cell : state.cells) {
        cell.mantleConvectionPotentialPascals = 0.0;
        cell.mantleHorizontalVelocityMetersPerSecond = math::Vector3Double{0.0, 0.0, 0.0};
        cell.mantleHorizontalSpeedMetersPerSecond = 0.0;
        cell.mantleUpwellingVelocityMetersPerSecond = 0.0;
    }
    state.rootMeanSquareMantleSpeedMetersPerSecond = 0.0;
    state.maximumMantleSpeedMetersPerSecond = 0.0;
    state.maximumMantleUpwellingVelocityMetersPerSecond = 0.0;
    state.maximumMantleDownwellingVelocityMetersPerSecond = 0.0;
    state.upwellingAreaFraction = 0.0;
    state.activePlumeCount = 0U;
}

} // namespace

void prepareMantleConvectionWorkspace(
    const sphere::VoronoiSphereGrid& grid,
    MantleConvectionWorkspace& workspace
) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    if (workspace.preparedGridPointer == &grid &&
        workspace.preparedCellCount == cellCount &&
        workspace.preparedEdgeCount == edgeCount &&
        workspace.preparedPlanetRadiusMeters == grid.planetRadiusMeters) {
        return;
    }

    workspace.preparedGridPointer = &grid;
    workspace.preparedCellCount = cellCount;
    workspace.preparedEdgeCount = edgeCount;
    workspace.preparedPlanetRadiusMeters = grid.planetRadiusMeters;
    workspace.cachedDiagonalLengthSquared = -1.0;

    workspace.compactEdges.resize(edgeCount);
    workspace.cellStencilNeighbors.assign(cellCount * 6U, 0U);
    workspace.cellStencilEdgeRatios.assign(cellCount * 6U, 0.0);
    workspace.cellEdgeRatioSums.assign(cellCount, 0.0);
    workspace.helmholtzDiagonal.assign(cellCount, 0.0);
    workspace.helmholtzInverseDiagonal.assign(cellCount, 0.0);
    workspace.helmholtzSolution.assign(cellCount, 0.0);
    workspace.helmholtzRightHandSide.assign(cellCount, 0.0);
    workspace.helmholtzResidual.assign(cellCount, 0.0);
    workspace.helmholtzPreconditionedResidual.assign(cellCount, 0.0);
    workspace.helmholtzSearchDirection.assign(cellCount, 0.0);
    workspace.helmholtzOperatorDirection.assign(cellCount, 0.0);

    workspace.upperSpecificEnthalpies.assign(cellCount, 0.0);
    workspace.lowerSpecificEnthalpies.assign(cellCount, 0.0);
    workspace.upperEnergyDeltasJoules.assign(cellCount, 0.0);
    workspace.lowerEnergyDeltasJoules.assign(cellCount, 0.0);
    workspace.netUpperOutflowFluxPerDepthSquareMetersPerSecond.assign(cellCount, 0.0);
    workspace.edgeHorizontalVelocitiesMetersPerSecond.assign(edgeCount, 0.0);
    workspace.cellOutflowUpperFluxPerDepthSquareMetersPerSecond.assign(cellCount, 0.0);
    workspace.cellOutflowLowerFluxPerDepthSquareMetersPerSecond.assign(cellCount, 0.0);

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double inverseCenterDistance = edge.centerDistanceMeters > 0.0
            ? (1.0 / edge.centerDistanceMeters)
            : 0.0;
        const double ratio = edge.edgeLengthMeters * inverseCenterDistance;
        workspace.compactEdges[edgeIndex] = CompactConvectionEdge{
            .firstCellIndex = edge.firstCellIndex,
            .secondCellIndex = edge.secondCellIndex,
            .edgeGeometryRatio = ratio,
            .edgeLengthMeters = edge.edgeLengthMeters,
            .inverseCenterDistancePerMeter = inverseCenterDistance,
        };
        workspace.cellEdgeRatioSums[edge.firstCellIndex] += ratio;
        workspace.cellEdgeRatioSums[edge.secondCellIndex] += ratio;
    }

    double maximumDiffusionGeometryFactor = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::size_t stencilBase = cellIndex * 6U;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
            if (slot < neighborCount) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& compactEdge = workspace.compactEdges[edgeIndex];
                workspace.cellStencilNeighbors[stencilBase + slot] =
                    compactEdge.firstCellIndex == cellIndex ? compactEdge.secondCellIndex : compactEdge.firstCellIndex;
                workspace.cellStencilEdgeRatios[stencilBase + slot] = compactEdge.edgeGeometryRatio;
            } else {
                workspace.cellStencilNeighbors[stencilBase + slot] = static_cast<std::uint32_t>(cellIndex);
                workspace.cellStencilEdgeRatios[stencilBase + slot] = 0.0;
            }
        }
        maximumDiffusionGeometryFactor = std::max(
            maximumDiffusionGeometryFactor,
            workspace.cellEdgeRatioSums[cellIndex] * grid.cellInverseAreasPerSquareMeter[cellIndex]
        );
    }
    workspace.maximumDiffusionGeometryFactorPerSquareMeter = maximumDiffusionGeometryFactor;
}

bool solveMantleConvectionVelocityField(
    SecularThermalPlanetState& state,
    MantleConvectionWorkspace& workspace
) {
    if (state.grid == nullptr || state.cells.size() != state.grid->totalCellCount ||
        state.grid->totalSurfaceAreaSquareMeters <= 0.0) {
        return false;
    }

    const auto& grid = *state.grid;
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    // Update physical Arrhenius viscosity on every cell regardless of convection ablation.
    for (auto& cell : state.cells) {
        cell.mantleDynamicViscosityPascalSeconds =
            computeMantleDynamicViscosityPascalSeconds(cell.mantlePotentialTemperatureKelvin);
    }

    const double surfaceGravity = state.configuration.surfaceGravityMetersPerSecondSquared;
    if (!state.configuration.enableMantleConvection || !std::isfinite(surfaceGravity) || surfaceGravity <= 0.0) {
        clearConvectionVelocities(state);
        return true;
    }

    prepareMantleConvectionWorkspace(grid, workspace);

    // 1. Compute mass-weighted column thermal buoyancy anomaly B_i (Pa) relative to planetary mean.
    double weightedBulkTemperatureSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double bulkTemperature =
            upperMantleMassFraction * cell.mantlePotentialTemperatureKelvin +
            lowerMantleMassFraction * cell.lowerMantlePotentialTemperatureKelvin;
        weightedBulkTemperatureSum += bulkTemperature * grid.cellAreasSquareMeters[cellIndex];
    }
    const double meanBulkTemperatureKelvin = weightedBulkTemperatureSum / grid.totalSurfaceAreaSquareMeters;

    const double buoyancyPressurePerKelvin =
        upperMantleReferenceDensityKilogramsPerCubicMeter *
        surfaceGravity *
        mantleThermalExpansivityPerKelvin *
        mantleTotalThicknessMeters;
    if (!std::isfinite(buoyancyPressurePerKelvin) || buoyancyPressurePerKelvin <= 0.0) {
        clearConvectionVelocities(state);
        return true;
    }

    double rightHandSideNormSquared = 0.0;
    double maximumBuoyancyMagnitudePascals = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double bulkTemperature =
            upperMantleMassFraction * cell.mantlePotentialTemperatureKelvin +
            lowerMantleMassFraction * cell.lowerMantlePotentialTemperatureKelvin;
        const double buoyancyPascals = buoyancyPressurePerKelvin * (bulkTemperature - meanBulkTemperatureKelvin);
        maximumBuoyancyMagnitudePascals = std::max(maximumBuoyancyMagnitudePascals, std::abs(buoyancyPascals));
        const double weightedSource = grid.cellAreasSquareMeters[cellIndex] * buoyancyPascals;
        workspace.helmholtzRightHandSide[cellIndex] = weightedSource;
        workspace.helmholtzSolution[cellIndex] = cell.mantleConvectionPotentialPascals;
        rightHandSideNormSquared += weightedSource * weightedSource;
    }

    if (maximumBuoyancyMagnitudePascals <= 1.0e-9 ||
        !std::isfinite(rightHandSideNormSquared) || rightHandSideNormSquared <= 0.0) {
        clearConvectionVelocities(state);
        return true;
    }

    // 2. Solve SPD spherical scalar Brinkman momentum balance (A - L_visc^2 * Laplacian) * Phi = A * B.
    constexpr double shearLengthSquared =
        mantleViscousShearLengthScaleMeters * mantleViscousShearLengthScaleMeters;
    const bool converged = solveScreenedSphericalHelmholtz(
        grid,
        workspace,
        shearLengthSquared,
        mantleConvectionPotentialRelativeTolerance,
        mantleConvectionPotentialMaximumIterations,
        workspace.helmholtzRightHandSide,
        rightHandSideNormSquared,
        workspace.helmholtzSolution
    );
    if (!converged) {
        return false;
    }

    // 3. Reconstruct SCVT edge velocities, exact discrete upwelling divergence, and Perot (2000) / Ringler (2010)
    // cell-center tangent velocity vectors using the single-owner edge-velocity helper.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = state.cells[cellIndex];
        cell.mantleConvectionPotentialPascals = workspace.helmholtzSolution[cellIndex];
        cell.mantleHorizontalVelocityMetersPerSecond = math::Vector3Double{0.0, 0.0, 0.0};
        cell.mantleUpwellingVelocityMetersPerSecond = 0.0;
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& compactEdge = workspace.compactEdges[edgeIndex];
        auto& firstCell = state.cells[compactEdge.firstCellIndex];
        auto& secondCell = state.cells[compactEdge.secondCellIndex];

        const double edgeVelocity = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
            firstCell.mantleConvectionPotentialPascals,
            secondCell.mantleConvectionPotentialPascals,
            firstCell.mantleDynamicViscosityPascalSeconds,
            secondCell.mantleDynamicViscosityPascalSeconds,
            compactEdge.inverseCenterDistancePerMeter
        );
        const double volumeFluxPerDepth = compactEdge.edgeLengthMeters * edgeVelocity;
        firstCell.mantleUpwellingVelocityMetersPerSecond += volumeFluxPerDepth;
        secondCell.mantleUpwellingVelocityMetersPerSecond -= volumeFluxPerDepth;

        const double vectorWeight = 0.5 * edge.centerDistanceMeters * compactEdge.edgeLengthMeters * edgeVelocity;
        firstCell.mantleHorizontalVelocityMetersPerSecond = math::addVectors(
            firstCell.mantleHorizontalVelocityMetersPerSecond,
            math::scaleVector(edge.outwardTangentFromFirst, vectorWeight)
        );
        secondCell.mantleHorizontalVelocityMetersPerSecond = math::addVectors(
            secondCell.mantleHorizontalVelocityMetersPerSecond,
            math::scaleVector(edge.outwardTangentFromSecond, -vectorWeight)
        );
    }

    double speedSquaredAreaSum = 0.0;
    double maximumSpeed = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = state.cells[cellIndex];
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

    state.rootMeanSquareMantleSpeedMetersPerSecond = computeAreaWeightedRootMeanSquareSpeedMetersPerSecond(
        speedSquaredAreaSum, grid.totalSurfaceAreaSquareMeters);
    state.maximumMantleSpeedMetersPerSecond = maximumSpeed;
    return true;
}

} // namespace derivean::simulation::secularThermal
