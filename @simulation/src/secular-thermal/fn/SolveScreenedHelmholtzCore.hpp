#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::secularThermal {

// Single-owner Jacobi-preconditioned Conjugate Gradient iteration core shared by both the full-sphere Brinkman
// velocity potential solver and the unified delta-form lateral diffusion solver (whole-sphere or per-component).
// Always verifies convergence against an explicitly recomputed true residual b - A * x before returning true.
template <typename OperatorAndDotFunction, typename ConvergenceCheckFunction>
[[nodiscard]] inline bool runJacobiPreconditionedConjugateGradient(
    std::size_t totalCellCount, std::span<const std::uint32_t> activeCellIndices, const double* inverseDiagonalPointer,
    const double* rightHandSidePointer, double* solutionPointer, double* residualPointer, double* preconditionedPointer,
    double* searchPointer, double* operatorPointer, std::uint32_t maximumIterations,
    const OperatorAndDotFunction& applyOperatorAndDot, const ConvergenceCheckFunction& hasConverged) noexcept {
    const bool useSubset = !activeCellIndices.empty();
    const std::size_t entryCount = useSubset ? activeCellIndices.size() : totalCellCount;
    const auto cellAt = [&](std::size_t entryIndex) noexcept -> std::size_t {
        return useSubset ? static_cast<std::size_t>(activeCellIndices[entryIndex]) : entryIndex;
    };

    const auto recomputeTrueResidualAndPrecondition = [&](double& preconditionedDotOut) noexcept {
        static_cast<void>(applyOperatorAndDot(solutionPointer, operatorPointer));
        double residualNormSquared = 0.0;
        double preconditionedDot = 0.0;
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            const std::size_t cellIndex = cellAt(entryIndex);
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
    };

    double preconditionedDot = 0.0;
    double residualNormSquared = recomputeTrueResidualAndPrecondition(preconditionedDot);
    if (std::isfinite(residualNormSquared) && hasConverged(residualNormSquared)) {
        return true;
    }

    for (std::uint32_t iteration = 0U;
         iteration < maximumIterations && std::isfinite(residualNormSquared) && preconditionedDot > 0.0; ++iteration) {
        const double searchCurvature = applyOperatorAndDot(searchPointer, operatorPointer);
        if (!std::isfinite(searchCurvature) || searchCurvature <= 0.0) {
            break;
        }
        const double stepAlpha = preconditionedDot / searchCurvature;
        double nextResidualNormSquared = 0.0;
        double nextPreconditionedDot = 0.0;
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            const std::size_t cellIndex = cellAt(entryIndex);
            solutionPointer[cellIndex] += stepAlpha * searchPointer[cellIndex];
            const double nextResidual = residualPointer[cellIndex] - stepAlpha * operatorPointer[cellIndex];
            const double nextPreconditioned = inverseDiagonalPointer[cellIndex] * nextResidual;
            residualPointer[cellIndex] = nextResidual;
            preconditionedPointer[cellIndex] = nextPreconditioned;
            nextResidualNormSquared += nextResidual * nextResidual;
            nextPreconditionedDot += nextResidual * nextPreconditioned;
        }
        residualNormSquared = nextResidualNormSquared;
        if (std::isfinite(residualNormSquared) && hasConverged(residualNormSquared)) {
            residualNormSquared = recomputeTrueResidualAndPrecondition(preconditionedDot);
            if (std::isfinite(residualNormSquared) && hasConverged(residualNormSquared)) {
                return true;
            }
            continue;
        }
        const double stepBeta = nextPreconditionedDot / preconditionedDot;
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            const std::size_t cellIndex = cellAt(entryIndex);
            searchPointer[cellIndex] = preconditionedPointer[cellIndex] + stepBeta * searchPointer[cellIndex];
        }
        preconditionedDot = nextPreconditionedDot;
    }

    const double finalTrueResidualSquared = recomputeTrueResidualAndPrecondition(preconditionedDot);
    return std::isfinite(finalTrueResidualSquared) && hasConverged(finalTrueResidualSquared);
}

} // namespace derivean::simulation::secularThermal
