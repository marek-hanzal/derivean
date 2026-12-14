#pragma once
#include "material-geometry/fn/ScaledInteger.hpp"
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::world {
using FaceRational = boost::multiprecision::cpp_rational;

// Clip the ordered boundary once per half-space, using exact crossing parameters.
// See Sutherland and Hodgman in docs/credits.md.
template <std::size_t dimensions, typename Evaluate>
[[nodiscard]] std::vector<std::array<FaceRational, dimensions>> clipExactPolygon(
    const std::vector<std::array<FaceRational, dimensions>>& polygon, const Evaluate& evaluate,
    bool keepInside = true) {
    std::vector<std::array<FaceRational, dimensions>> clipped;
    if (polygon.empty()) {
        return clipped;
    }
    clipped.reserve(polygon.size() + 1);
    auto previous = polygon.back();
    FaceRational previousValue = evaluate(previous);
    for (const auto& current : polygon) {
        const FaceRational value = evaluate(current);
        if (previousValue.sign() * value.sign() < 0) {
            const FaceRational fraction = previousValue / (previousValue - value);
            std::array<FaceRational, dimensions> crossing;
            for (std::size_t axis = 0; axis < dimensions; ++axis) {
                crossing[axis] = previous[axis] + fraction * (current[axis] - previous[axis]);
            }
            clipped.push_back(std::move(crossing));
        }
        if (keepInside ? value >= 0 : value <= 0) {
            clipped.push_back(current);
        }
        previous = current;
        previousValue = value;
    }
    return clipped;
}
} // namespace derivean::world
