#pragma once

#include "secular-thermal/fn/SolveScreenedHelmholtzCore.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::secularThermal {

// Evaluates the Higham (2002, Theorem 3.1 & Ch. 7) FP64 sparse-matvec backward-stability rounding floor
//   ||r_round||_2 = 32 * eps * || |b| + |A| |x| ||_2
// for the 6-neighbor spherical Voronoi stencil (<= 8 floating-point rounding operations per row with ~4x margin).
// Shared by both inner PCG convergence (`solveComponentScreenedHelmholtz`) and outer Block Gauss-Seidel sweep
// convergence (`solveWeaklyBridgedMantleSubComponents`) so converged stiff blocks never trigger redundant sweeps.
[[nodiscard]] inline double computeScreenedHelmholtzMatvecRoundingFloor(
    const MantleConvectionWorkspace& workspace, std::size_t totalCellCount,
    std::span<const std::uint32_t> componentCellIndices, const double* rightHandSidePointer,
    const double* solutionPointer, std::uint32_t restrictedSubComponentIdentifier = 0U) noexcept {
    constexpr double matvecRoundingFactor = 32.0 * std::numeric_limits<double>::epsilon();
    const bool useSubset = !componentCellIndices.empty();
    const std::size_t entryCount = useSubset ? componentCellIndices.size() : totalCellCount;
    const double* diagonalPointer = workspace.weightedHelmholtzDiagonal.data();
    const std::uint32_t* neighborPointer = workspace.cellStencilNeighbors.data();
    const double* edgeRatioPointer = workspace.weightedStencilEdgeRatios.data();
    const std::uint32_t* subComponentPointer = workspace.subComponentIdentifiers.data();

    const auto cellAt = [&](std::size_t entryIndex) noexcept -> std::size_t {
        return useSubset ? static_cast<std::size_t>(componentCellIndices[entryIndex]) : entryIndex;
    };
    const auto rowScaleAt = [&](std::size_t cellIndex) noexcept -> double {
        const std::size_t base = cellIndex * 6U;
        double neighborMagnitudeSum = 0.0;
        if (restrictedSubComponentIdentifier == 0U) {
            neighborMagnitudeSum = edgeRatioPointer[base + 0U] * std::abs(solutionPointer[neighborPointer[base + 0U]]) +
                                   edgeRatioPointer[base + 1U] * std::abs(solutionPointer[neighborPointer[base + 1U]]) +
                                   edgeRatioPointer[base + 2U] * std::abs(solutionPointer[neighborPointer[base + 2U]]) +
                                   edgeRatioPointer[base + 3U] * std::abs(solutionPointer[neighborPointer[base + 3U]]) +
                                   edgeRatioPointer[base + 4U] * std::abs(solutionPointer[neighborPointer[base + 4U]]) +
                                   edgeRatioPointer[base + 5U] * std::abs(solutionPointer[neighborPointer[base + 5U]]);
        } else {
            for (std::size_t slot = 0U; slot < 6U; ++slot) {
                const double weight = edgeRatioPointer[base + slot];
                if (weight <= 0.0) {
                    continue;
                }
                const std::uint32_t neighborIndex = neighborPointer[base + slot];
                if (subComponentPointer[neighborIndex] == restrictedSubComponentIdentifier) {
                    neighborMagnitudeSum += weight * std::abs(solutionPointer[neighborIndex]);
                }
            }
        }
        return std::abs(rightHandSidePointer[cellIndex]) +
               diagonalPointer[cellIndex] * std::abs(solutionPointer[cellIndex]) + neighborMagnitudeSum;
    };

    double maximumRowScale = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const double rowScale = rowScaleAt(cellAt(entryIndex));
        if (!std::isfinite(rowScale)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        maximumRowScale = std::max(maximumRowScale, rowScale);
    }
    if (maximumRowScale <= 0.0) {
        return 0.0;
    }
    const double inverseMaximum = 1.0 / maximumRowScale;
    double scaledSumSquared = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const double scaled = rowScaleAt(cellAt(entryIndex)) * inverseMaximum;
        scaledSumSquared += scaled * scaled;
    }
    return matvecRoundingFactor * (maximumRowScale * std::sqrt(scaledSumSquared));
}

// Solves the SPD screened-Helmholtz delta system `(diag(A * r) + L_{r, l^2}) * deltaS = b` on either the full sphere
// (`componentCellIndices` empty), one isolated connected component (`restrictedSubComponentIdentifier == 0`), or one
// strong sub-component block (`restrictedSubComponentIdentifier > 0`, traversing only internal block edges while
// retaining exact diagonal cut-edge weights for M-matrix Block Gauss-Seidel).
// Uses L2 true-residual convergence bounded by both `targetResidual` and the dynamic Higham (2002) sparse-matvec
// rounding floor `32 * eps * || |b| + |A| |x| ||_2`, plus exact power-of-2 (`frexp`/`ldexp`) rescaling whenever tiny
// RHS values would otherwise underflow `r^2` or `r^T D^-1 r` in FP64 (without masking large-value >= 1e50 overflow).
[[nodiscard]] inline bool solveComponentScreenedHelmholtz(MantleConvectionWorkspace& workspace,
                                                          std::size_t totalCellCount,
                                                          std::span<const std::uint32_t> componentCellIndices,
                                                          std::uint32_t maximumIterations, double targetResidual,
                                                          std::uint32_t restrictedSubComponentIdentifier = 0U,
                                                          const double* customRightHandSidePointer = nullptr) noexcept {
    const bool useSubset = !componentCellIndices.empty();
    const std::size_t entryCount = useSubset ? componentCellIndices.size() : totalCellCount;
    if (entryCount == 0U || !workspace.hasBuiltWeightedOperator || !std::isfinite(targetResidual) ||
        targetResidual < 0.0) {
        return false;
    }

    const double* diagonalPointer = workspace.weightedHelmholtzDiagonal.data();
    const double* inverseDiagonalPointer = workspace.weightedHelmholtzInverseDiagonal.data();
    const std::uint32_t* neighborPointer = workspace.cellStencilNeighbors.data();
    const double* edgeRatioPointer = workspace.weightedStencilEdgeRatios.data();
    const std::uint32_t* subComponentPointer = workspace.subComponentIdentifiers.data();
    const double* inputRightHandSidePointer =
        customRightHandSidePointer != nullptr ? customRightHandSidePointer : workspace.helmholtzRightHandSide.data();
    double* solutionPointer = workspace.helmholtzSolution.data();
    double* residualPointer = workspace.helmholtzResidual.data();
    double* preconditionedPointer = workspace.helmholtzPreconditionedResidual.data();
    double* searchPointer = workspace.helmholtzSearchDirection.data();
    double* operatorPointer = workspace.helmholtzOperatorDirection.data();

    const auto cellAt = [&](std::size_t entryIndex) noexcept -> std::size_t {
        return useSubset ? static_cast<std::size_t>(componentCellIndices[entryIndex]) : entryIndex;
    };

    double maximumAbsoluteRightHandSide = 0.0;
    double maximumDiagonal = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = cellAt(entryIndex);
        maximumAbsoluteRightHandSide =
            std::max(maximumAbsoluteRightHandSide, std::abs(inputRightHandSidePointer[cellIndex]));
        maximumDiagonal = std::max(maximumDiagonal, diagonalPointer[cellIndex]);
    }
    if (!std::isfinite(maximumAbsoluteRightHandSide) || !std::isfinite(maximumDiagonal) || maximumDiagonal <= 0.0) {
        return false;
    }

    // Exact power-of-2 rescaling prevents FP64 underflow of `targetResidual^2` and `r^T D^-1 r` on far-field blocks
    // (e.g. ||b|| ~ 1e-152 over planetary cell areas D ~ 1e13) while leaving large overflow inputs (>= 1e50) unscaled.
    int rightHandSideScaleExponent = 0;
    const bool needsUnderflowRescaling =
        maximumAbsoluteRightHandSide > 0.0 && maximumAbsoluteRightHandSide < 1.0e50 &&
        (maximumAbsoluteRightHandSide < 1.0e-100 || targetResidual < 1.0e-120 ||
         (maximumDiagonal > 1.0 && targetResidual * targetResidual < 1.0e-250 * maximumDiagonal));
    const double* activeRightHandSidePointer = inputRightHandSidePointer;
    double activeTargetResidual = targetResidual;
    if (needsUnderflowRescaling) {
        int rightHandSideExponent = 0;
        int diagonalExponent = 0;
        static_cast<void>(std::frexp(maximumAbsoluteRightHandSide, &rightHandSideExponent));
        static_cast<void>(std::frexp(maximumDiagonal, &diagonalExponent));
        // Place scaled RHS near sqrt(maxDiagonal) so both `r^2` and `r^T D^-1 r` stay comfortably near O(1).
        rightHandSideScaleExponent = std::clamp((diagonalExponent / 2) - rightHandSideExponent, 0, 900);
        if (rightHandSideScaleExponent > 0) {
            const double scaleFactor = std::ldexp(1.0, rightHandSideScaleExponent);
            double* scaledPointer = workspace.scaledHelmholtzRightHandSide.data();
            for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
                const std::size_t cellIndex = cellAt(entryIndex);
                scaledPointer[cellIndex] = inputRightHandSidePointer[cellIndex] * scaleFactor;
                solutionPointer[cellIndex] *= scaleFactor;
            }
            activeRightHandSidePointer = scaledPointer;
            activeTargetResidual = targetResidual * scaleFactor;
        }
    }
    const double activeTargetResidualSquared = activeTargetResidual * activeTargetResidual;

    const auto applyOperatorAndDot = [&](const double* inputField, double* outputVector) noexcept {
        double innerProduct = 0.0;
        if (restrictedSubComponentIdentifier == 0U) {
            for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
                const std::size_t cellIndex = cellAt(entryIndex);
                const std::size_t base = cellIndex * 6U;
                const double inputValue = inputField[cellIndex];
                const double neighborSum = edgeRatioPointer[base + 0U] * inputField[neighborPointer[base + 0U]] +
                                           edgeRatioPointer[base + 1U] * inputField[neighborPointer[base + 1U]] +
                                           edgeRatioPointer[base + 2U] * inputField[neighborPointer[base + 2U]] +
                                           edgeRatioPointer[base + 3U] * inputField[neighborPointer[base + 3U]] +
                                           edgeRatioPointer[base + 4U] * inputField[neighborPointer[base + 4U]] +
                                           edgeRatioPointer[base + 5U] * inputField[neighborPointer[base + 5U]];
                const double result = diagonalPointer[cellIndex] * inputValue - neighborSum;
                outputVector[cellIndex] = result;
                innerProduct += inputValue * result;
            }
            return innerProduct;
        }
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            const std::size_t cellIndex = cellAt(entryIndex);
            const std::size_t base = cellIndex * 6U;
            const double inputValue = inputField[cellIndex];
            double neighborSum = 0.0;
            for (std::size_t slot = 0U; slot < 6U; ++slot) {
                const double weight = edgeRatioPointer[base + slot];
                if (weight <= 0.0) {
                    continue;
                }
                const std::uint32_t neighborIndex = neighborPointer[base + slot];
                if (subComponentPointer[neighborIndex] == restrictedSubComponentIdentifier) {
                    neighborSum += weight * inputField[neighborIndex];
                }
            }
            const double result = diagonalPointer[cellIndex] * inputValue - neighborSum;
            outputVector[cellIndex] = result;
            innerProduct += inputValue * result;
        }
        return innerProduct;
    };

    const auto hasConverged = [&](double residualNormSquared) noexcept {
        if (residualNormSquared <= activeTargetResidualSquared) {
            return true;
        }
        const double matvecRoundingFloor = computeScreenedHelmholtzMatvecRoundingFloor(
            workspace, totalCellCount, componentCellIndices, activeRightHandSidePointer, solutionPointer,
            restrictedSubComponentIdentifier);
        return std::isfinite(matvecRoundingFloor) && residualNormSquared <= matvecRoundingFloor * matvecRoundingFloor;
    };

    const bool converged = runJacobiPreconditionedConjugateGradient(
        totalCellCount, componentCellIndices, inverseDiagonalPointer, activeRightHandSidePointer, solutionPointer,
        residualPointer, preconditionedPointer, searchPointer, operatorPointer, maximumIterations, applyOperatorAndDot,
        hasConverged);

    if (rightHandSideScaleExponent > 0) {
        const double inverseScaleFactor = std::ldexp(1.0, -rightHandSideScaleExponent);
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            solutionPointer[cellAt(entryIndex)] *= inverseScaleFactor;
        }
    }
    if (useSubset) {
        for (const std::uint32_t cellIndex : componentCellIndices) {
            searchPointer[cellIndex] = 0.0;
        }
    }
    return converged;
}

} // namespace derivean::simulation::secularThermal
