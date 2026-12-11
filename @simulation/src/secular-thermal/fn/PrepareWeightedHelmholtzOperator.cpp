#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::secularThermal {

bool prepareWeightedSphericalHelmholtzOperator(const sphere::VoronoiSphereGrid& grid,
                                               MantleConvectionWorkspace& workspace,
                                               double operatorLengthSquaredMetersSquared,
                                               std::span<const double> cellMassRatios,
                                               std::span<const double> edgeOperatorLengthSquaredMetersSquared,
                                               bool reuseWeightedOperator) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const bool hasCellMassRatios = !cellMassRatios.empty();
    const bool hasEdgeLengthSquared = !edgeOperatorLengthSquaredMetersSquared.empty();
    if (cellCount == 0U || workspace.preparedGridPointer != &grid || workspace.preparedCellCount != cellCount ||
        workspace.preparedEdgeCount != edgeCount || workspace.cellStencilNeighbors.size() != cellCount * 6U ||
        workspace.cellStencilEdgeRatios.size() != cellCount * 6U ||
        workspace.weightedStencilEdgeRatios.size() != cellCount * 6U ||
        workspace.cachedWeightedCellMassRatios.size() != cellCount ||
        workspace.cachedWeightedEdgeOperatorLengthSquared.size() != edgeCount ||
        workspace.weightedHelmholtzDiagonal.size() != cellCount ||
        workspace.weightedHelmholtzInverseDiagonal.size() != cellCount ||
        (hasCellMassRatios && cellMassRatios.size() != cellCount) ||
        (hasEdgeLengthSquared && edgeOperatorLengthSquaredMetersSquared.size() != edgeCount) ||
        (!hasEdgeLengthSquared &&
         (!std::isfinite(operatorLengthSquaredMetersSquared) || operatorLengthSquaredMetersSquared < 0.0))) {
        return false;
    }

    const double canonicalScalarLength =
        hasEdgeLengthSquared ? -1.0
                             : (operatorLengthSquaredMetersSquared == 0.0 ? 0.0 : operatorLengthSquaredMetersSquared);

    // Always validate finiteness and sign of every input entry even on reuse requests, and compare exact cached
    // arrays element-by-element so distinct valid weight vectors can never collide on a hash.
    bool matchesCachedInputs = reuseWeightedOperator && workspace.hasBuiltWeightedOperator &&
                               workspace.cachedWeightedHasCellMassRatios == hasCellMassRatios &&
                               workspace.cachedWeightedHasEdgeLengthSquared == hasEdgeLengthSquared &&
                               workspace.cachedWeightedOperatorLengthSquared == canonicalScalarLength;
    if (hasCellMassRatios) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double massRatio = cellMassRatios[cellIndex];
            if (!std::isfinite(massRatio) || massRatio <= 0.0) {
                return false;
            }
            if (matchesCachedInputs && workspace.cachedWeightedCellMassRatios[cellIndex] != massRatio) {
                matchesCachedInputs = false;
            }
        }
    }
    if (hasEdgeLengthSquared) {
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double edgeLengthSquared = edgeOperatorLengthSquaredMetersSquared[edgeIndex];
            if (!std::isfinite(edgeLengthSquared) || edgeLengthSquared < 0.0) {
                return false;
            }
            const double canonicalEdgeLength = edgeLengthSquared == 0.0 ? 0.0 : edgeLengthSquared;
            if (matchesCachedInputs &&
                workspace.cachedWeightedEdgeOperatorLengthSquared[edgeIndex] != canonicalEdgeLength) {
                matchesCachedInputs = false;
            }
        }
    }
    if (matchesCachedInputs) {
        return true;
    }

    workspace.hasBuiltWeightedOperator = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::size_t base = cellIndex * 6U;
        const double cellRatio = hasCellMassRatios ? cellMassRatios[cellIndex] : 1.0;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        double weightedRatioSum = 0.0;
        for (std::size_t slot = 0U; slot < 6U; ++slot) {
            if (slot >= neighborCount) {
                workspace.weightedStencilEdgeRatios[base + slot] = 0.0;
                continue;
            }
            const double baseEdgeRatio = workspace.cellStencilEdgeRatios[base + slot];
            const double neighborRatio =
                hasCellMassRatios ? cellMassRatios[workspace.cellStencilNeighbors[base + slot]] : 1.0;
            const double edgeLengthSquared =
                hasEdgeLengthSquared
                    ? edgeOperatorLengthSquaredMetersSquared[grid.cellIncidentEdgeIndices[cellIndex][slot]]
                    : operatorLengthSquaredMetersSquared;
            const double weightedEdgeRatio = edgeLengthSquared * 0.5 * (cellRatio + neighborRatio) * baseEdgeRatio;
            if (!std::isfinite(weightedEdgeRatio) || weightedEdgeRatio < 0.0) {
                return false;
            }
            workspace.weightedStencilEdgeRatios[base + slot] = weightedEdgeRatio;
            weightedRatioSum += weightedEdgeRatio;
        }
        const double diagonal = grid.cellAreasSquareMeters[cellIndex] * cellRatio + weightedRatioSum;
        const double inverseDiagonal = (std::isfinite(diagonal) && diagonal > 0.0) ? (1.0 / diagonal) : 0.0;
        if (!std::isfinite(diagonal) || diagonal <= 0.0 || !std::isfinite(inverseDiagonal) || inverseDiagonal <= 0.0) {
            return false;
        }
        workspace.weightedHelmholtzDiagonal[cellIndex] = diagonal;
        workspace.weightedHelmholtzInverseDiagonal[cellIndex] = inverseDiagonal;
    }

    if (hasCellMassRatios) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            workspace.cachedWeightedCellMassRatios[cellIndex] = cellMassRatios[cellIndex];
        }
    }
    if (hasEdgeLengthSquared) {
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double edgeLengthSquared = edgeOperatorLengthSquaredMetersSquared[edgeIndex];
            workspace.cachedWeightedEdgeOperatorLengthSquared[edgeIndex] =
                edgeLengthSquared == 0.0 ? 0.0 : edgeLengthSquared;
        }
    }
    workspace.hasBuiltWeightedOperator = true;
    workspace.cachedWeightedHasCellMassRatios = hasCellMassRatios;
    workspace.cachedWeightedHasEdgeLengthSquared = hasEdgeLengthSquared;
    workspace.cachedWeightedOperatorLengthSquared = canonicalScalarLength;
    return true;
}

} // namespace derivean::simulation::secularThermal
