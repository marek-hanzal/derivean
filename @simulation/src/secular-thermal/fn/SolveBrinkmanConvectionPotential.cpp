#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"

#include <algorithm>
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

[[nodiscard]] double recomputeTrueResidualAndPrecondition(
    std::size_t cellCount, const double* diagonalPointer, const double* inverseDiagonalPointer,
    const std::uint32_t* neighborPointer, const double* edgeRatioPointer, double operatorLengthSquaredMetersSquared,
    const double* rightHandSidePointer, const double* solutionPointer, double* operatorPointer, double* residualPointer,
    double* preconditionedPointer, double* searchPointer, double& preconditionedDotOut) noexcept {
    static_cast<void>(applyHelmholtzGatherOperatorAndDot(cellCount, diagonalPointer, neighborPointer, edgeRatioPointer,
                                                         operatorLengthSquaredMetersSquared, solutionPointer,
                                                         operatorPointer));

    double residualNormSquared = 0.0;
    double preconditionedDot = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double residual = rightHandSidePointer[cellIndex] - operatorPointer[cellIndex];
        const double preconditioned = inverseDiagonalPointer[cellIndex] * residual;
        residualPointer[cellIndex] = residual;
        preconditionedPointer[cellIndex] = preconditioned;
        searchPointer[cellIndex] = preconditioned;
        residualNormSquared += residual * residual;
        preconditionedDot += residual * preconditioned;
    }
    preconditionedDotOut = preconditionedDot;
    return residualNormSquared;
}

} // namespace

bool solveScreenedSphericalHelmholtz(const sphere::VoronoiSphereGrid& grid, MantleConvectionWorkspace& workspace,
                                     double operatorLengthSquaredMetersSquared, double relativeResidualTolerance,
                                     std::uint32_t maximumIterations, std::span<const double> rightHandSide,
                                     double rightHandSideNormSquared, std::span<double> solutionInOut,
                                     std::span<const double> cellMassRatios, bool reuseWeightedOperator) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const bool useWeightedMasses = !cellMassRatios.empty();
    if (cellCount == 0U || workspace.preparedGridPointer != &grid || workspace.preparedCellCount != cellCount ||
        workspace.helmholtzDiagonal.size() != cellCount || workspace.helmholtzInverseDiagonal.size() != cellCount ||
        workspace.cellStencilNeighbors.size() != cellCount * 6U ||
        workspace.cellStencilEdgeRatios.size() != cellCount * 6U ||
        (useWeightedMasses &&
         (cellMassRatios.size() != cellCount || workspace.weightedStencilEdgeRatios.size() != cellCount * 6U ||
          workspace.weightedHelmholtzDiagonal.size() != cellCount ||
          workspace.weightedHelmholtzInverseDiagonal.size() != cellCount)) ||
        rightHandSide.size() != cellCount || solutionInOut.size() != cellCount ||
        !std::isfinite(operatorLengthSquaredMetersSquared) || operatorLengthSquaredMetersSquared < 0.0 ||
        !std::isfinite(relativeResidualTolerance) || relativeResidualTolerance < 0.0 ||
        !std::isfinite(rightHandSideNormSquared) || rightHandSideNormSquared <= 0.0) {
        return false;
    }

    const double* diagonalPointer = workspace.helmholtzDiagonal.data();
    const double* inverseDiagonalPointer = workspace.helmholtzInverseDiagonal.data();
    const double* edgeRatioPointer = workspace.cellStencilEdgeRatios.data();
    if (useWeightedMasses) {
        if (!reuseWeightedOperator ||
            workspace.cachedWeightedDiagonalLengthSquared != operatorLengthSquaredMetersSquared) {
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (!std::isfinite(cellMassRatios[cellIndex]) || cellMassRatios[cellIndex] <= 0.0) {
                    return false;
                }
            }
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const std::size_t base = cellIndex * 6U;
                const double cellRatio = cellMassRatios[cellIndex];
                double weightedRatioSum = 0.0;
                for (std::size_t slot = 0U; slot < 6U; ++slot) {
                    const double baseEdgeRatio = workspace.cellStencilEdgeRatios[base + slot];
                    const double neighborRatio = cellMassRatios[workspace.cellStencilNeighbors[base + slot]];
                    const double weightedEdgeRatio = 0.5 * (cellRatio + neighborRatio) * baseEdgeRatio;
                    workspace.weightedStencilEdgeRatios[base + slot] = weightedEdgeRatio;
                    weightedRatioSum += weightedEdgeRatio;
                }
                const double diagonal = grid.cellAreasSquareMeters[cellIndex] * cellRatio +
                                        operatorLengthSquaredMetersSquared * weightedRatioSum;
                workspace.weightedHelmholtzDiagonal[cellIndex] = diagonal;
                workspace.weightedHelmholtzInverseDiagonal[cellIndex] = diagonal > 0.0 ? (1.0 / diagonal) : 0.0;
            }
            workspace.cachedWeightedDiagonalLengthSquared = operatorLengthSquaredMetersSquared;
        }
        diagonalPointer = workspace.weightedHelmholtzDiagonal.data();
        inverseDiagonalPointer = workspace.weightedHelmholtzInverseDiagonal.data();
        edgeRatioPointer = workspace.weightedStencilEdgeRatios.data();
    } else if (workspace.cachedDiagonalLengthSquared != operatorLengthSquaredMetersSquared) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double diagonal = grid.cellAreasSquareMeters[cellIndex] +
                                    operatorLengthSquaredMetersSquared * workspace.cellEdgeRatioSums[cellIndex];
            workspace.helmholtzDiagonal[cellIndex] = diagonal;
            workspace.helmholtzInverseDiagonal[cellIndex] = diagonal > 0.0 ? (1.0 / diagonal) : 0.0;
        }
        workspace.cachedDiagonalLengthSquared = operatorLengthSquaredMetersSquared;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(solutionInOut[cellIndex])) {
            solutionInOut[cellIndex] = 0.0;
        }
    }

    const std::uint32_t* neighborPointer = workspace.cellStencilNeighbors.data();
    double* residualPointer = workspace.helmholtzResidual.data();
    double* preconditionedPointer = workspace.helmholtzPreconditionedResidual.data();
    double* searchPointer = workspace.helmholtzSearchDirection.data();
    double* operatorPointer = workspace.helmholtzOperatorDirection.data();
    double* solutionPointer = solutionInOut.data();

    double preconditionedDot = 0.0;
    double residualNormSquared = recomputeTrueResidualAndPrecondition(
        cellCount, diagonalPointer, inverseDiagonalPointer, neighborPointer, edgeRatioPointer,
        operatorLengthSquaredMetersSquared, rightHandSide.data(), solutionPointer, operatorPointer, residualPointer,
        preconditionedPointer, searchPointer, preconditionedDot);

    const double targetResidualSquared =
        relativeResidualTolerance * relativeResidualTolerance * rightHandSideNormSquared;
    if (std::isfinite(residualNormSquared) && residualNormSquared <= targetResidualSquared) {
        return true;
    }

    for (std::uint32_t iteration = 0U; iteration < maximumIterations && std::isfinite(residualNormSquared) &&
                                       residualNormSquared > targetResidualSquared && preconditionedDot > 0.0;
         ++iteration) {
        const double searchCurvature =
            applyHelmholtzGatherOperatorAndDot(cellCount, diagonalPointer, neighborPointer, edgeRatioPointer,
                                               operatorLengthSquaredMetersSquared, searchPointer, operatorPointer);
        if (!std::isfinite(searchCurvature) || searchCurvature <= 0.0) {
            break;
        }

        const double stepAlpha = preconditionedDot / searchCurvature;
        double nextResidualNormSquared = 0.0;
        double nextPreconditionedDot = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            solutionPointer[cellIndex] += stepAlpha * searchPointer[cellIndex];
            const double nextResidual = residualPointer[cellIndex] - stepAlpha * operatorPointer[cellIndex];
            const double nextPreconditioned = inverseDiagonalPointer[cellIndex] * nextResidual;
            residualPointer[cellIndex] = nextResidual;
            preconditionedPointer[cellIndex] = nextPreconditioned;
            nextResidualNormSquared += nextResidual * nextResidual;
            nextPreconditionedDot += nextResidual * nextPreconditioned;
        }

        residualNormSquared = nextResidualNormSquared;
        if (residualNormSquared <= targetResidualSquared) {
            // Recompute exact true residual b - A * x to eliminate CG recurrence drift before declaring convergence.
            residualNormSquared = recomputeTrueResidualAndPrecondition(
                cellCount, diagonalPointer, inverseDiagonalPointer, neighborPointer, edgeRatioPointer,
                operatorLengthSquaredMetersSquared, rightHandSide.data(), solutionPointer, operatorPointer,
                residualPointer, preconditionedPointer, searchPointer, preconditionedDot);
            if (std::isfinite(residualNormSquared) && residualNormSquared <= targetResidualSquared) {
                return true;
            }
            continue;
        }
        const double stepBeta = nextPreconditionedDot / preconditionedDot;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            searchPointer[cellIndex] = preconditionedPointer[cellIndex] + stepBeta * searchPointer[cellIndex];
        }
        preconditionedDot = nextPreconditionedDot;
    }

    // Final exact true-residual check when loop exits without early return.
    const double finalTrueResidualSquared = recomputeTrueResidualAndPrecondition(
        cellCount, diagonalPointer, inverseDiagonalPointer, neighborPointer, edgeRatioPointer,
        operatorLengthSquaredMetersSquared, rightHandSide.data(), solutionPointer, operatorPointer, residualPointer,
        preconditionedPointer, searchPointer, preconditionedDot);
    return std::isfinite(finalTrueResidualSquared) && finalTrueResidualSquared <= targetResidualSquared;
}

} // namespace derivean::simulation::secularThermal
