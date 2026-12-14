#pragma once

#include "gravity-reference/Assembly.hpp"
#include <numbers>

namespace derivean::simulation::test::gravityReference {

struct WeightedCoordinate {
    double fraction;
    double weight;
};

// Waldvogel (2006), (2.1) and (2.3), second Fejer rule rescaled to [0,1]. No endpoint samples.
inline std::vector<WeightedCoordinate> coordinates(int order) {
    std::vector<WeightedCoordinate> rule;
    for (int index = 1; index < order; ++index) {
        const double angle = std::numbers::pi * index / order;
        double series = 0;
        for (int harmonic = 1; harmonic < order; harmonic += 2) {
            series += std::sin(harmonic * angle) / harmonic;
        }
        rule.push_back({(1 - std::cos(angle)) / 2, 2 * std::sin(angle) * series / order});
    }
    return rule;
}

inline Vector3Double between(Vector3Double first, Vector3Double second, double fraction) {
    return addVectors(first, scaleVector(subtractVectors(second, first), fraction));
}

using Corners = std::array<Vector3Double, 4>;

template <typename Evaluate>
void visitFace(const Corners& corners, std::size_t opposite, std::span<const WeightedCoordinate> rule,
               Evaluate evaluate) {
    const auto first = corners[(opposite + 1) % 4];
    const auto second = corners[(opposite + 2) % 4];
    const auto third = corners[(opposite + 3) % 4];
    for (auto [along, edgeWeight] : rule) {
        const auto edge = between(second, third, along);
        for (auto [outward, radialWeight] : rule) {
            evaluate(between(first, edge, outward), 2 * outward * radialWeight * edgeWeight);
        }
    }
}

} // namespace derivean::simulation::test::gravityReference
