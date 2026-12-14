#include "initial-equilibrium-linear/fn/Direction.hpp"
#include <cmath>

namespace derivean::simulation::initialEquilibrium {
namespace {
// Right-looking Cholesky and forward substitution. Preserve coordinate order across platforms and worker counts.
bool factorAndSolve(std::span<double> upper, std::span<double> rightHandSide, std::stop_token cancellation) {
    const auto size = rightHandSide.size();
    for (std::size_t pivot = 0; pivot < size; ++pivot) {
        const auto row = upper.subspan(pivot * size, size);
        if (!(row[pivot] > 0 && std::isfinite(row[pivot])) || cancellation.stop_requested()) {
            return false;
        }
        row[pivot] = std::sqrt(row[pivot]);
        const double inverse = 1 / row[pivot];
        rightHandSide[pivot] *= inverse;
        for (std::size_t column = pivot + 1; column < size; ++column) {
            row[column] *= inverse;
        }
        for (std::size_t next = pivot + 1; next < size; ++next) {
            const auto update = upper.subspan(next * size, size);
            const double coefficient = row[next];
            rightHandSide[next] -= coefficient * rightHandSide[pivot];
            for (std::size_t column = next; column < size; ++column) {
                update[column] -= coefficient * row[column];
            }
        }
    }
    for (std::size_t remaining = size; remaining > 0; --remaining) {
        const auto pivot = remaining - 1;
        const auto row = upper.subspan(pivot * size, size);
        for (std::size_t column = remaining; column < size; ++column) {
            rightHandSide[pivot] -= row[column] * rightHandSide[column];
        }
        rightHandSide[pivot] /= row[pivot];
        if (!std::isfinite(rightHandSide[pivot])) {
            return false;
        }
    }
    return true;
}
} // namespace

std::expected<std::vector<double>, std::string> directionMeters(std::span<const double> stiffness,
                                                                std::span<const double> forceNewtons,
                                                                std::span<const double> shift,
                                                                std::stop_token cancellation) {
    const auto size = forceNewtons.size();
    std::vector<double> upper;
    std::vector<double> direction;
    // A secular or rigid mode can make a trial Hessian indefinite. Increase only the diagonal
    // of the search metric. The line search and stopping test always use the physical forces.
    double weight = 0;
    for (unsigned attempt = 0; attempt < 16; ++attempt) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Initial equilibrium cancelled");
        }
        upper.assign(stiffness.begin(), stiffness.end());
        direction.assign(forceNewtons.begin(), forceNewtons.end());
        for (std::size_t index = 0; index < size; ++index) {
            upper[index * size + index] += weight * shift[index];
        }
        if (factorAndSolve(upper, direction, cancellation)) {
            return direction;
        }
        weight = weight == 0 ? 1. / 16 : 4 * weight;
    }
    return std::unexpected("Initial equilibrium has no resolved descent direction");
}
} // namespace derivean::simulation::initialEquilibrium
