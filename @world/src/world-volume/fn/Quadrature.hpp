#pragma once

#include <array>
#include <cmath>

namespace derivean::world {

// Gauss-Legendre order 6 (NIST DLMF §3.5). Split broad panels to bound the remainder
// even at width 1. At production resolution each root spans less than 1/6.
template <typename Function> inline void integrateSegment(double center, double halfStep, Function&& function) {
    constexpr std::array nodes{0.23861918608319691, 0.6612093864662645, 0.932469514203152};
    constexpr std::array weights{0.467913934572691, 0.3607615730481386, 0.17132449237917036};
    for (unsigned node = 0; node < nodes.size(); ++node) {
        function(center - nodes[node] * halfStep, weights[node] * halfStep);
        function(center + nodes[node] * halfStep, weights[node] * halfStep);
    }
}

template <typename Function> inline void integrateCoordinate(double lower, double upper, Function&& function) {
    const int segments = static_cast<int>(std::ceil(6 * (upper - lower)));
    const double halfStep = (upper - lower) / (2 * segments);
    for (int segment = 0; segment < segments; ++segment) {
        const double center = lower + (2 * segment + 1) * halfStep;
        integrateSegment(center, halfStep, function);
    }
}

template <typename Function> inline void integratePanel(const auto& bounds, Function&& function) {
    integrateCoordinate(bounds.lower[0], bounds.upper[0], [&](double across, double horizontalWeight) {
        integrateCoordinate(bounds.lower[1], bounds.upper[1], [&](double up, double verticalWeight) {
            function(across, up, horizontalWeight * verticalWeight);
        });
    });
}

} // namespace derivean::world
