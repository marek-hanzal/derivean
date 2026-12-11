#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::secularThermal {

void prepareMantleConvectionWorkspace(const sphere::VoronoiSphereGrid& grid, MantleConvectionWorkspace& workspace) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    if (workspace.preparedGridPointer == &grid && workspace.preparedCellCount == cellCount &&
        workspace.preparedEdgeCount == edgeCount && workspace.preparedPlanetRadiusMeters == grid.planetRadiusMeters) {
        return;
    }

    workspace.preparedGridPointer = &grid;
    workspace.preparedCellCount = cellCount;
    workspace.preparedEdgeCount = edgeCount;
    workspace.preparedPlanetRadiusMeters = grid.planetRadiusMeters;
    workspace.cachedDiagonalLengthSquared = -1.0;
    workspace.cachedWeightedDiagonalLengthSquared = -1.0;

    workspace.compactEdges.resize(edgeCount);
    workspace.cellStencilNeighbors.assign(cellCount * 6U, 0U);
    workspace.cellStencilEdgeRatios.assign(cellCount * 6U, 0.0);
    workspace.weightedStencilEdgeRatios.assign(cellCount * 6U, 0.0);
    workspace.cellEdgeRatioSums.assign(cellCount, 0.0);
    workspace.upperMassRatios.assign(cellCount, 1.0);
    workspace.helmholtzDiagonal.assign(cellCount, 0.0);
    workspace.helmholtzInverseDiagonal.assign(cellCount, 0.0);
    workspace.weightedHelmholtzDiagonal.assign(cellCount, 0.0);
    workspace.weightedHelmholtzInverseDiagonal.assign(cellCount, 0.0);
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
    workspace.upperSpecificRadiogenic.assign(cellCount, 0.0);
    workspace.lowerSpecificRadiogenic.assign(cellCount, 0.0);
    workspace.upperRadiogenicDeltasKilograms.assign(cellCount, 0.0);
    workspace.lowerRadiogenicDeltasKilograms.assign(cellCount, 0.0);
    workspace.netUpperDivergenceMassRateKilogramsPerSecond.assign(cellCount, 0.0);
    workspace.edgeHorizontalVelocitiesMetersPerSecond.assign(edgeCount, 0.0);
    workspace.cellUpperOutflowMassRateKilogramsPerSecond.assign(cellCount, 0.0);
    workspace.cellLowerOutflowMassRateKilogramsPerSecond.assign(cellCount, 0.0);

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double inverseCenterDistance = edge.centerDistanceMeters > 0.0 ? (1.0 / edge.centerDistanceMeters) : 0.0;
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
        maximumDiffusionGeometryFactor =
            std::max(maximumDiffusionGeometryFactor,
                     workspace.cellEdgeRatioSums[cellIndex] * grid.cellInverseAreasPerSquareMeter[cellIndex]);
    }
    workspace.maximumDiffusionGeometryFactorPerSquareMeter = maximumDiffusionGeometryFactor;
}

} // namespace derivean::simulation::secularThermal
