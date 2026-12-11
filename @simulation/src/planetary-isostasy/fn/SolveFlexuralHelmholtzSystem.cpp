#include "planetary-isostasy/fn/SolveFlexuralHelmholtzSystem.hpp"

#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/fn/BuildFlexuralGraph.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

namespace {

// Cancellation-free gather operator (M + K_flex) * x fused with inner product <x, (M + K_flex) * x>.
// Evaluates c_ij * (x_i - x_j) directly to avoid catastrophic cancellation in the stiff low-gravity limit c_ij >> A_i.
// When ComputeMagnitudeBound is true (true-residual checks only), also writes row-wise (|M + K| * |x|)_i.
template <bool UseSixTapStencil, bool ComputeMagnitudeBound>
[[nodiscard]] double applyFlexuralHelmholtzKernel(std::size_t cellCount, const double* cellAreasSquareMeters,
                                                  const CompressedFlexuralGraph& graph, const double* inputField,
                                                  double* outputField, double* magnitudeBoundOutput) noexcept {
    const std::uint32_t* neighborIndicesPointer = graph.neighborCellIndices.data();
    const double* conductancesPointer = graph.neighborConductancesSquareMeters.data();
    const std::uint32_t* rowOffsetsPointer = UseSixTapStencil ? nullptr : graph.rowOffsets.data();
    double innerProduct = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double inputValue = inputField[cellIndex];
        const double absoluteInput = std::abs(inputValue);
        double fluxSum = 0.0;
        double absoluteFluxSum = 0.0;
        const std::size_t rowBegin = UseSixTapStencil ? (cellIndex * 6U) : rowOffsetsPointer[cellIndex];
        const std::size_t rowEnd = UseSixTapStencil ? (rowBegin + 6U) : rowOffsetsPointer[cellIndex + 1U];
        for (std::size_t entryIndex = rowBegin; entryIndex < rowEnd; ++entryIndex) {
            const double conductance = conductancesPointer[entryIndex];
            const double neighborValue = inputField[neighborIndicesPointer[entryIndex]];
            fluxSum += conductance * (inputValue - neighborValue);
            if constexpr (ComputeMagnitudeBound) {
                absoluteFluxSum += conductance * (absoluteInput + std::abs(neighborValue));
            }
        }
        const double result = cellAreasSquareMeters[cellIndex] * inputValue + fluxSum;
        outputField[cellIndex] = result;
        innerProduct += inputValue * result;
        if constexpr (ComputeMagnitudeBound) {
            magnitudeBoundOutput[cellIndex] = cellAreasSquareMeters[cellIndex] * absoluteInput + absoluteFluxSum;
        }
    }
    return innerProduct;
}

template <bool ComputeMagnitudeBound>
[[nodiscard]] double applyFlexuralHelmholtzOperatorAndDot(std::size_t cellCount, const double* cellAreasSquareMeters,
                                                          const CompressedFlexuralGraph& graph,
                                                          const double* inputField, double* outputField,
                                                          double* magnitudeBoundOutput = nullptr) noexcept {
    return graph.useSixTapStencil
               ? applyFlexuralHelmholtzKernel<true, ComputeMagnitudeBound>(
                     cellCount, cellAreasSquareMeters, graph, inputField, outputField, magnitudeBoundOutput)
               : applyFlexuralHelmholtzKernel<false, ComputeMagnitudeBound>(
                     cellCount, cellAreasSquareMeters, graph, inputField, outputField, magnitudeBoundOutput);
}

} // namespace

bool solveFlexuralHelmholtzSystem(std::size_t cellCount, const double* cellAreasSquareMeters,
                                  const CompressedFlexuralGraph& graph, const double* rightHandSideNewtons,
                                  double* solutionPascals) {
    if (cellCount == 0U || cellAreasSquareMeters == nullptr || rightHandSideNewtons == nullptr ||
        solutionPascals == nullptr || !isCompressedFlexuralGraphValid(cellCount, cellAreasSquareMeters, graph)) {
        return false;
    }

    double maximumAbsoluteRightHandSide = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(rightHandSideNewtons[cellIndex])) {
            return false;
        }
        maximumAbsoluteRightHandSide =
            std::max(maximumAbsoluteRightHandSide, std::abs(rightHandSideNewtons[cellIndex]));
    }
    if (maximumAbsoluteRightHandSide == 0.0) {
        std::fill(solutionPascals, solutionPascals + cellCount, 0.0);
        return true;
    }

    // Normalize right-hand side by max|F_i| so ||b_scaled||_2^2 in [1, cellCount], eliminating norm overflow/underflow
    // across the full binary64 dynamic range (1e-323 .. 1e+308) while preserving exact linearity.
    std::vector<double> solverWorkspace(cellCount * 7U);
    double* inverseDiagonalEntries = solverWorkspace.data();
    double* scaledRightHandSide = inverseDiagonalEntries + cellCount;
    double* scaledSolution = scaledRightHandSide + cellCount;
    double* residualVector = scaledSolution + cellCount;
    double* searchDirection = residualVector + cellCount;
    double* operatorDirection = searchDirection + cellCount;
    double* bestScaledSolution = operatorDirection + cellCount;

    double scaledRightHandSideNormSquared = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double inverseDiagonal = 1.0 / graph.diagonalEntriesSquareMeters[cellIndex];
        const double scaledForce = rightHandSideNewtons[cellIndex] / maximumAbsoluteRightHandSide;
        inverseDiagonalEntries[cellIndex] = inverseDiagonal;
        scaledRightHandSide[cellIndex] = scaledForce;
        scaledSolution[cellIndex] = scaledForce * inverseDiagonal;
        scaledRightHandSideNormSquared += scaledForce * scaledForce;
    }

    const double targetResidualNormSquared = trenchFlexureHelmholtzRelativeTolerance *
                                             trenchFlexureHelmholtzRelativeTolerance * scaledRightHandSideNormSquared;
    const double maximumFloorResidualSquared = trenchFlexureNegativeResidualProjectionLimit *
                                               trenchFlexureNegativeResidualProjectionLimit *
                                               scaledRightHandSideNormSquared;
    double preconditionedDotProduct = 0.0;
    double effectiveFloorSquared = targetResidualNormSquared;
    const auto refreshTrueResidual = [&]() noexcept {
        static_cast<void>(applyFlexuralHelmholtzOperatorAndDot<true>(
            cellCount, cellAreasSquareMeters, graph, scaledSolution, operatorDirection, residualVector));
        double trueResidualNormSquared = 0.0;
        double nextDot = 0.0;
        double operatorScaleNormSquared = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double rowScale = residualVector[cellIndex] + std::abs(scaledRightHandSide[cellIndex]);
            operatorScaleNormSquared += rowScale * rowScale;
            const double residualValue = scaledRightHandSide[cellIndex] - operatorDirection[cellIndex];
            const double preconditionedValue = inverseDiagonalEntries[cellIndex] * residualValue;
            residualVector[cellIndex] = residualValue;
            searchDirection[cellIndex] = preconditionedValue;
            trueResidualNormSquared += residualValue * residualValue;
            nextDot += residualValue * preconditionedValue;
        }
        constexpr double floorFactor =
            trenchFlexureHelmholtzBackwardErrorFloorMultiplier * std::numeric_limits<double>::epsilon();
        const double backwardFloorSquared = floorFactor * floorFactor * operatorScaleNormSquared;
        effectiveFloorSquared = std::isfinite(backwardFloorSquared)
                                    ? std::min(maximumFloorResidualSquared, backwardFloorSquared)
                                    : targetResidualNormSquared;
        preconditionedDotProduct = nextDot;
        return trueResidualNormSquared;
    };
    double residualNormSquared = refreshTrueResidual();
    double bestTrueResidualNormSquared = std::numeric_limits<double>::infinity();
    bool converged = std::isfinite(residualNormSquared) && residualNormSquared <= targetResidualNormSquared;
    if (!converged && std::isfinite(residualNormSquared) && residualNormSquared <= effectiveFloorSquared) {
        bestTrueResidualNormSquared = residualNormSquared;
        std::copy(scaledSolution, scaledSolution + cellCount, bestScaledSolution);
    }

    const std::uint32_t maximumIterationCount = std::max(
        trenchFlexureHelmholtzMinimumMaximumIterations,
        static_cast<std::uint32_t>(std::min<std::size_t>(cellCount * 4U, trenchFlexureHelmholtzMaximumIterationsCap)));
    for (std::uint32_t iterationIndex = 0U;
         !converged && iterationIndex < maximumIterationCount && std::isfinite(residualNormSquared) &&
         residualNormSquared > targetResidualNormSquared && preconditionedDotProduct > 0.0;
         ++iterationIndex) {
        const double searchCurvature = applyFlexuralHelmholtzOperatorAndDot<false>(
            cellCount, cellAreasSquareMeters, graph, searchDirection, operatorDirection);
        if (!std::isfinite(searchCurvature) || searchCurvature <= 0.0) {
            break;
        }
        const double stepAlpha = preconditionedDotProduct / searchCurvature;
        double nextResidualNormSquared = 0.0;
        double nextPreconditionedDotProduct = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            scaledSolution[cellIndex] += stepAlpha * searchDirection[cellIndex];
            const double nextResidual = residualVector[cellIndex] - stepAlpha * operatorDirection[cellIndex];
            residualVector[cellIndex] = nextResidual;
            nextResidualNormSquared += nextResidual * nextResidual;
            nextPreconditionedDotProduct += nextResidual * (inverseDiagonalEntries[cellIndex] * nextResidual);
        }

        residualNormSquared = nextResidualNormSquared;
        if (residualNormSquared <= targetResidualNormSquared || residualNormSquared <= effectiveFloorSquared) {
            residualNormSquared = refreshTrueResidual();
            if (!std::isfinite(residualNormSquared)) {
                break;
            }
            if (residualNormSquared <= targetResidualNormSquared) {
                converged = true;
                break;
            }
            if (residualNormSquared <= effectiveFloorSquared) {
                if (residualNormSquared < bestTrueResidualNormSquared) {
                    const bool stagnated = std::isfinite(bestTrueResidualNormSquared) &&
                                           residualNormSquared >= 0.5 * bestTrueResidualNormSquared;
                    bestTrueResidualNormSquared = residualNormSquared;
                    std::copy(scaledSolution, scaledSolution + cellCount, bestScaledSolution);
                    converged = stagnated;
                } else {
                    std::copy(bestScaledSolution, bestScaledSolution + cellCount, scaledSolution);
                    converged = true;
                }
                if (converged) {
                    break;
                }
            }
            continue;
        }

        const double stepBeta = nextPreconditionedDotProduct / preconditionedDotProduct;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            searchDirection[cellIndex] =
                inverseDiagonalEntries[cellIndex] * residualVector[cellIndex] + stepBeta * searchDirection[cellIndex];
        }
        preconditionedDotProduct = nextPreconditionedDotProduct;
    }

    if (!converged) {
        const double finalResidual = refreshTrueResidual();
        if (std::isfinite(finalResidual) &&
            (finalResidual <= targetResidualNormSquared ||
             (finalResidual <= effectiveFloorSquared && finalResidual <= bestTrueResidualNormSquared))) {
            converged = true;
        } else if (std::isfinite(bestTrueResidualNormSquared) && bestTrueResidualNormSquared <= effectiveFloorSquared) {
            std::copy(bestScaledSolution, bestScaledSolution + cellCount, scaledSolution);
            converged = true;
        }
    }
    if (!converged) {
        return false;
    }

    // Commit-on-success: rescale into Pascal units inside workspace and re-verify residual on the returned output.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        scaledSolution[cellIndex] *= maximumAbsoluteRightHandSide;
        if (!std::isfinite(scaledSolution[cellIndex])) {
            return false;
        }
    }
    static_cast<void>(applyFlexuralHelmholtzOperatorAndDot<false>(cellCount, cellAreasSquareMeters, graph,
                                                                  scaledSolution, operatorDirection));
    double postRescaleResidualNormSquared = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(operatorDirection[cellIndex])) {
            return false;
        }
        const double normalizedResidual =
            (rightHandSideNewtons[cellIndex] - operatorDirection[cellIndex]) / maximumAbsoluteRightHandSide;
        postRescaleResidualNormSquared += normalizedResidual * normalizedResidual;
    }
    if (!std::isfinite(postRescaleResidualNormSquared) ||
        postRescaleResidualNormSquared > std::max(targetResidualNormSquared, effectiveFloorSquared)) {
        return false;
    }
    std::copy(scaledSolution, scaledSolution + cellCount, solutionPascals);
    return true;
}

} // namespace derivean::simulation::planetaryIsostasy
