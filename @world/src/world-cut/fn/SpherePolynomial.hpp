#pragma once

#include "world-cut/schema/CarriedCut.hpp"
#include "world-grid/fn/Panel.hpp"
#include <optional>

namespace derivean::world {

// Rebase the local polynomial without evaluating two planetary squared
// radii at every vertex. Product residuals follow Ogita, Rump & Oishi (2005).
inline double evaluateSphere(Vector3Double center, double radius, Vector3Double offset,
                             std::optional<double> residual = {}) {
    double sum = residual.value_or(0.), error = 0.;
    const auto product = [&](double first, double second) {
        const double value = first * second;
        const double next = sum + value;
        error += std::fma(first, second, -value);
        error += std::abs(sum) >= std::abs(value) ? (sum - next) + value : (value - next) + sum;
        sum = next;
    };
    if (!residual) {
        product(-radius, radius);
    }
    for (int axis = 1; axis <= 3; ++axis) {
        const double change = projectAxis(offset, axis);
        const double coordinate = projectAxis(center, axis);
        if (!residual) {
            product(coordinate, coordinate);
        }
        product(2. * coordinate, change);
        product(change, change);
    }
    return sum + error;
}

} // namespace derivean::world
