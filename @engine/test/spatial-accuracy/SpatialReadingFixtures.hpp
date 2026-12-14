#pragma once

#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <expected>
#include <format>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::fixtures {
template <typename Result> Result checked(std::expected<Result, std::string> reading, std::string_view operation) {
    if (!reading) {
        throw std::runtime_error(std::format("{}: {}", operation, reading.error()));
    }
    return *std::move(reading);
}

inline void require(bool condition, std::string_view description) {
    if (!condition) {
        throw std::runtime_error(std::string(description));
    }
}

inline void compare(double actual, double expected, double tolerance, std::string_view quantity) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(
            std::format("{} observed {:.17g}, expected {:.17g} within {:.2g}", quantity, actual, expected, tolerance));
    }
}

// One monotone path through the box corners per permutation of its axes. Matching faces have matching diagonals.
template <typename Material>
void appendBox(std::vector<world::MaterialPointInput>& inputs, world::SpaceBox box, Material material) {
    std::array<unsigned, 3> order{1, 2, 4};
    const auto corner = [&](unsigned mask) {
        return world::Vector3Double{(mask & 1U) ? box.upperMeters.coordinateX : box.lowerMeters.coordinateX,
                                    (mask & 2U) ? box.upperMeters.coordinateY : box.lowerMeters.coordinateY,
                                    (mask & 4U) ? box.upperMeters.coordinateZ : box.lowerMeters.coordinateZ};
    };
    do {
        const world::MaterialVolume extent{{corner(0), corner(order[0]), corner(order[0] + order[1]), corner(7)}};
        inputs.push_back(material(extent));
    } while (std::next_permutation(order.begin(), order.end()));
}
} // namespace derivean::engine::test::spatialAccuracy::fixtures
