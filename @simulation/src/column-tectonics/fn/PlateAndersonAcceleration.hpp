// Safeguarded Anderson Acceleration AA(4) least-squares solver on visco-plastic edge log-viscosity fixed-point
// iterations (Anderson 1965, J. ACM 12(4):547-560; Walker & Ni 2011, SIAM J. Numer. Anal. 49(4):1715-1735;
// docs/credits.md).
#pragma once

#include "column-tectonics/schema/PlateVelocityWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnTectonics::detail {

struct AndersonExtrapolationSolution {
    std::array<double, PlateVelocityWorkspace::andersonHistoryCapacity> weights{};
    bool accepted = false;
};

// Solves the Tikhonov-regularized m x m (1 <= m <= 4) normal equations ((Delta G)^T (Delta G) + Lambda) gamma =
// (Delta G)^T g_k via inline Cholesky factorization, clamps ||gamma||_1 <= 3.0 to prevent extrapolation magnification,
// and accepts strictly when ||g_k - Delta G * gamma||_2 < ||g_k||_2.
[[nodiscard]] inline AndersonExtrapolationSolution solveAndersonAccelerationWeights(
    std::size_t historyCount,
    const std::array<std::array<double, PlateVelocityWorkspace::andersonHistoryCapacity>,
                     PlateVelocityWorkspace::andersonHistoryCapacity>& gramMatrix,
    const std::array<double, PlateVelocityWorkspace::andersonHistoryCapacity>& rightHandSide,
    double residualNormSquared) noexcept {
    constexpr std::size_t capacity = PlateVelocityWorkspace::andersonHistoryCapacity;
    if (historyCount == 0U || historyCount > capacity || !(residualNormSquared > 1.0e-24) ||
        !std::isfinite(residualNormSquared)) {
        return {};
    }

    double trace = 0.0;
    for (std::size_t index = 0U; index < historyCount; ++index) {
        trace += gramMatrix[index][index];
    }
    if (!(trace > 1.0e-20) || !std::isfinite(trace)) {
        return {};
    }

    const double meanDiagonal = trace / static_cast<double>(historyCount);
    std::array<std::array<double, capacity>, capacity> regularized = gramMatrix;
    for (std::size_t index = 0U; index < historyCount; ++index) {
        regularized[index][index] += 1.0e-3 * regularized[index][index] + 1.0e-5 * meanDiagonal + 1.0e-20;
    }

    std::array<std::array<double, capacity>, capacity> lowerFactor{};
    for (std::size_t row = 0U; row < historyCount; ++row) {
        for (std::size_t column = 0U; column <= row; ++column) {
            double sum = regularized[row][column];
            for (std::size_t inner = 0U; inner < column; ++inner) {
                sum -= lowerFactor[row][inner] * lowerFactor[column][inner];
            }
            if (row == column) {
                if (!(sum > 1.0e-30) || !std::isfinite(sum)) {
                    return {};
                }
                lowerFactor[row][row] = std::sqrt(sum);
            } else {
                lowerFactor[row][column] = sum / lowerFactor[column][column];
            }
        }
    }

    std::array<double, capacity> intermediate{};
    for (std::size_t row = 0U; row < historyCount; ++row) {
        double sum = rightHandSide[row];
        for (std::size_t column = 0U; column < row; ++column) {
            sum -= lowerFactor[row][column] * intermediate[column];
        }
        intermediate[row] = sum / lowerFactor[row][row];
    }

    std::array<double, capacity> weights{};
    for (std::size_t reverseOffset = 0U; reverseOffset < historyCount; ++reverseOffset) {
        const std::size_t row = historyCount - 1U - reverseOffset;
        double sum = intermediate[row];
        for (std::size_t column = row + 1U; column < historyCount; ++column) {
            sum -= lowerFactor[column][row] * weights[column];
        }
        weights[row] = sum / lowerFactor[row][row];
        if (!std::isfinite(weights[row])) {
            return {};
        }
    }

    double coefficientOneNorm = 0.0;
    for (std::size_t index = 0U; index < historyCount; ++index) {
        coefficientOneNorm += std::abs(weights[index]);
    }
    if (!(coefficientOneNorm > 0.0)) {
        return {};
    }
    constexpr double maximumCoefficientOneNorm = 3.0;
    if (coefficientOneNorm > maximumCoefficientOneNorm) {
        const double scale = maximumCoefficientOneNorm / coefficientOneNorm;
        for (std::size_t index = 0U; index < historyCount; ++index) {
            weights[index] *= scale;
        }
    }

    double linearTerm = 0.0;
    double quadraticTerm = 0.0;
    for (std::size_t row = 0U; row < historyCount; ++row) {
        linearTerm += rightHandSide[row] * weights[row];
        for (std::size_t column = 0U; column < historyCount; ++column) {
            quadraticTerm += weights[row] * gramMatrix[row][column] * weights[column];
        }
    }
    const double predictedResidualNormSquared = residualNormSquared - 2.0 * linearTerm + quadraticTerm;
    if (!(predictedResidualNormSquared < 0.999 * residualNormSquared) || !std::isfinite(predictedResidualNormSquared)) {
        return {};
    }

    return AndersonExtrapolationSolution{
        .weights = weights,
        .accepted = true,
    };
}

} // namespace derivean::simulation::columnTectonics::detail
