#include "mantle-solve/fn/LayeredSystem.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::mantle {
namespace {

double dot(const Field& first, const Field& second) {
    return std::inner_product(first.begin(), first.end(), second.begin(), 0.0);
}

void subtractProduct(const Stencil& matrix, const Field& load, const Field& value, Field& residual) {
    multiply(matrix, value, residual);
    for (std::size_t row = 0; row < load.size(); ++row) {
        residual[row] = load[row] - residual[row];
    }
}

void removeConstant(Field& field) {
    const double mean = std::accumulate(field.begin(), field.end(), 0.0) / static_cast<double>(field.size());
    for (auto& value : field) {
        value -= mean;
    }
}

} // namespace

// The sealed pressure system has exactly one null mode. Solve for the
// zero-mean reduced pressure without introducing a pressure outlet.
bool solvePressure(Levels& levels, const Field& load, Field& pressure, planet::StepProgress* progress) {
    const auto count = load.size();
    Field residual(count), direction(count), work(count);
    removeConstant(pressure);
    subtractProduct(levels.front(), load, pressure, residual);
    removeConstant(residual);
    double residualSquared = dot(residual, residual);
    const double toleranceSquared = 1e-22 * std::max(dot(load, load), residualSquared);
    double previous = 0;
    for (unsigned iteration = 0; iteration < 320; ++iteration) {
        if (progress && progress->cancelled.load()) {
            return false;
        }
        if (residualSquared <= toleranceSquared) {
            removeConstant(pressure);
            return true;
        }
        precondition(levels, residual, work);
        // Preserve the serial order of each reduction. Center each
        // element just before its contribution to the inner product.
        const double mean = std::accumulate(work.begin(), work.end(), 0.0) / static_cast<double>(count);
        double current = 0.0;
        for (std::size_t row = 0; row < count; ++row) {
            work[row] -= mean;
            current += residual[row] * work[row];
        }
        const double scale = iteration == 0 ? 0.0 : current / previous;
        for (std::size_t row = 0; row < count; ++row) {
            direction[row] = work[row] + scale * direction[row];
        }
        multiply(levels.front(), direction, work);
        const double product = dot(work, direction);
        if (!(current > 0.0 && product > 0.0 && std::isfinite(current + product))) {
            return false;
        }
        const double step = current / product;
        residualSquared = 0.0;
        for (std::size_t row = 0; row < count; ++row) {
            pressure[row] += step * direction[row];
            residual[row] -= step * work[row];
            residualSquared += residual[row] * residual[row];
        }
        previous = current;
    }
    return false;
}

// Preconditioned stabilized bi-conjugate gradients for the nonsymmetric
// donor-cell matrix. The same factorization serves enthalpy and every tracer.
bool solveTransport(Levels& levels, const Field& load, Field& result, planet::StepProgress* progress) {
    if (levels.size() == 1) {
        // With one line the block inverse is already exact. Forming a
        // residual would subtract unresolved differences at large Courant number.
        precondition(levels, load, result);
        return std::ranges::all_of(result, [](double value) {
            return std::isfinite(value);
        });
    }
    const auto count = load.size();
    Field residual(count), direction(count), product(count), increment(count), second(count);
    subtractProduct(levels.front(), load, result, residual);
    const Field shadow = residual;
    const double toleranceSquared = dot(load, load) * 1e-26;
    double previous = 1.0;
    double alpha = 1.0;
    double omega = 1.0;
    for (unsigned iteration = 0; iteration < 120; ++iteration) {
        if (progress && progress->cancelled.load()) {
            return false;
        }
        if (dot(residual, residual) <= toleranceSquared) {
            return true;
        }
        const double current = dot(residual, shadow);
        if (current == 0.0 || !std::isfinite(current)) {
            return false;
        }
        const double scale = (current / previous) * (alpha / omega);
        for (std::size_t row = 0; row < count; ++row) {
            direction[row] = residual[row] + scale * (direction[row] - omega * product[row]);
        }
        precondition(levels, direction, increment);
        multiply(levels.front(), increment, product);
        const auto denominator = dot(shadow, product);
        if (denominator == 0.0) {
            return false;
        }
        alpha = current / denominator;
        for (std::size_t row = 0; row < count; ++row) {
            result[row] += alpha * increment[row];
            residual[row] -= alpha * product[row];
        }
        if (dot(residual, residual) <= toleranceSquared) {
            return true;
        }
        precondition(levels, residual, increment);
        multiply(levels.front(), increment, second);
        const auto norm = dot(second, second);
        if (!(norm > 0.0)) {
            return false;
        }
        omega = dot(second, residual) / norm;
        if (omega == 0.0 || !std::isfinite(omega)) {
            return false;
        }
        for (std::size_t row = 0; row < count; ++row) {
            result[row] += omega * increment[row];
            residual[row] -= omega * second[row];
        }
        previous = current;
    }
    return false;
}

} // namespace derivean::simulation::mantle
