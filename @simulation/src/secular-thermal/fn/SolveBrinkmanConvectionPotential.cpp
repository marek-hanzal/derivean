#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"

#include "secular-thermal/fn/SolveScreenedHelmholtzCore.hpp"

#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

namespace {

// Branchless 6-tap gather Helmholtz operator with fused inner product <inputField, A * inputField>.
// Avoids scatter store-to-load pipeline stalls while remaining bit-symmetric on SCVT duals.
[[nodiscard]] double applyHelmholtzGatherOperatorAndDot(std::size_t cellCount, const double* diagonalEntries,
                                                        const std::uint32_t* stencilNeighbors,
                                                        const double* stencilEdgeRatios,
                                                        double operatorLengthSquaredMetersSquared,
                                                        const double* inputField, double* outputVector) noexcept {
    double innerProduct = 0.0;
    if (operatorLengthSquaredMetersSquared <= 0.0) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double inputValue = inputField[cellIndex];
            const double result = diagonalEntries[cellIndex] * inputValue;
            outputVector[cellIndex] = result;
            innerProduct += inputValue * result;
        }
        return innerProduct;
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::size_t base = cellIndex * 6U;
        const double inputValue = inputField[cellIndex];
        const double neighborSum = stencilEdgeRatios[base + 0U] * inputField[stencilNeighbors[base + 0U]] +
                                   stencilEdgeRatios[base + 1U] * inputField[stencilNeighbors[base + 1U]] +
                                   stencilEdgeRatios[base + 2U] * inputField[stencilNeighbors[base + 2U]] +
                                   stencilEdgeRatios[base + 3U] * inputField[stencilNeighbors[base + 3U]] +
                                   stencilEdgeRatios[base + 4U] * inputField[stencilNeighbors[base + 4U]] +
                                   stencilEdgeRatios[base + 5U] * inputField[stencilNeighbors[base + 5U]];
        const double result =
            diagonalEntries[cellIndex] * inputValue - operatorLengthSquaredMetersSquared * neighborSum;
        outputVector[cellIndex] = result;
        innerProduct += inputValue * result;
    }
    return innerProduct;
}

} // namespace

bool solveScreenedSphericalHelmholtz(const sphere::VoronoiSphereGrid& grid, MantleConvectionWorkspace& workspace,
                                     double operatorLengthSquaredMetersSquared, double relativeResidualTolerance,
                                     std::uint32_t maximumIterations, std::span<const double> rightHandSide,
                                     double rightHandSideNormSquared, std::span<double> solutionInOut,
                                     std::span<const double> cellMassRatios, bool reuseWeightedOperator,
                                     std::span<const double> edgeOperatorLengthSquaredMetersSquared) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const bool useWeightedOperator = !cellMassRatios.empty() || !edgeOperatorLengthSquaredMetersSquared.empty();
    if (cellCount == 0U || workspace.preparedGridPointer != &grid || workspace.preparedCellCount != cellCount ||
        workspace.preparedEdgeCount != edgeCount || workspace.helmholtzDiagonal.size() != cellCount ||
        workspace.helmholtzInverseDiagonal.size() != cellCount ||
        workspace.cellStencilNeighbors.size() != cellCount * 6U ||
        workspace.cellStencilEdgeRatios.size() != cellCount * 6U || rightHandSide.size() != cellCount ||
        solutionInOut.size() != cellCount || !std::isfinite(relativeResidualTolerance) ||
        relativeResidualTolerance < 0.0 || !std::isfinite(rightHandSideNormSquared) ||
        rightHandSideNormSquared <= 0.0) {
        return false;
    }

    const double* diagonalPointer = workspace.helmholtzDiagonal.data();
    const double* inverseDiagonalPointer = workspace.helmholtzInverseDiagonal.data();
    const double* edgeRatioPointer = workspace.cellStencilEdgeRatios.data();
    double effectiveOperatorLengthSquared = operatorLengthSquaredMetersSquared;
    if (useWeightedOperator) {
        if (!prepareWeightedSphericalHelmholtzOperator(grid, workspace, operatorLengthSquaredMetersSquared,
                                                       cellMassRatios, edgeOperatorLengthSquaredMetersSquared,
                                                       reuseWeightedOperator)) {
            return false;
        }
        diagonalPointer = workspace.weightedHelmholtzDiagonal.data();
        inverseDiagonalPointer = workspace.weightedHelmholtzInverseDiagonal.data();
        edgeRatioPointer = workspace.weightedStencilEdgeRatios.data();
        effectiveOperatorLengthSquared = 1.0;
    } else {
        if (!std::isfinite(operatorLengthSquaredMetersSquared) || operatorLengthSquaredMetersSquared < 0.0) {
            return false;
        }
        const double canonicalScalarLength =
            operatorLengthSquaredMetersSquared == 0.0 ? 0.0 : operatorLengthSquaredMetersSquared;
        if (workspace.cachedDiagonalLengthSquared != canonicalScalarLength) {
            // Invalidate cache before mutating diagonal buffers so any mid-loop overflow leaves no stale cache hit.
            workspace.cachedDiagonalLengthSquared = -1.0;
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double diagonal = grid.cellAreasSquareMeters[cellIndex] +
                                        canonicalScalarLength * workspace.cellEdgeRatioSums[cellIndex];
                const double inverseDiagonal = (std::isfinite(diagonal) && diagonal > 0.0) ? (1.0 / diagonal) : 0.0;
                if (!std::isfinite(diagonal) || diagonal <= 0.0 || !std::isfinite(inverseDiagonal) ||
                    inverseDiagonal <= 0.0) {
                    return false;
                }
                workspace.helmholtzDiagonal[cellIndex] = diagonal;
                workspace.helmholtzInverseDiagonal[cellIndex] = inverseDiagonal;
            }
            workspace.cachedDiagonalLengthSquared = canonicalScalarLength;
        }
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(solutionInOut[cellIndex])) {
            solutionInOut[cellIndex] = 0.0;
        }
    }

    const std::uint32_t* neighborPointer = workspace.cellStencilNeighbors.data();
    const double targetResidualSquared =
        relativeResidualTolerance * relativeResidualTolerance * rightHandSideNormSquared;
    return runJacobiPreconditionedConjugateGradient(
        cellCount, {}, inverseDiagonalPointer, rightHandSide.data(), solutionInOut.data(),
        workspace.helmholtzResidual.data(), workspace.helmholtzPreconditionedResidual.data(),
        workspace.helmholtzSearchDirection.data(), workspace.helmholtzOperatorDirection.data(), maximumIterations,
        [&](const double* inputField, double* outputVector) noexcept {
            return applyHelmholtzGatherOperatorAndDot(cellCount, diagonalPointer, neighborPointer, edgeRatioPointer,
                                                      effectiveOperatorLengthSquared, inputField, outputVector);
        },
        [&](double residualNormSquared) noexcept {
            return residualNormSquared <= targetResidualSquared;
        });
}

} // namespace derivean::simulation::secularThermal
