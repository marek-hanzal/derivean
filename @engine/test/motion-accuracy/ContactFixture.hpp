#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <stdexcept>
#include <vector>

namespace derivean::engine::test::motionAccuracy {
inline world::MaterialPointInput wedge(double centerMeters, double heightMeters, double ironKilograms) {
    // At |height| = 3/4 m each tetrahedron occupies 1/4 m³. Its longest edge straddles the zero of the gap rate.
    using Position = world::Vector3Double;
    return {{{Position{centerMeters - 1, 0, 0}, Position{centerMeters + 1, 0, 0}, Position{centerMeters, 1, 0},
              Position{centerMeters, 0, heightMeters}}},
            {{simulation::thermodynamics::ironComponent, ironKilograms},
             {simulation::thermodynamics::forsteriteComponent, 1000 - ironKilograms}},
            3e9,
            {}};
}

inline std::vector<world::MaterialPointInput> contactPairs() {
    std::vector points{wedge(-3, -0.75, 100), wedge(-3, 0.75, 900), wedge(3, -0.75, 300), wedge(3, 0.75, 300)};
    // On the second pair the lower normal velocity in m/s is 2(x − 3), with zero integrated momentum.
    points[2].fieldGradients.push_back({world::MaterialFieldQuantity::momentumZ, 0, {8000, 0, 0}});
    return points;
}

inline world::MatterView assemble(const std::vector<world::MaterialPointInput>& points) {
    auto result = world::makeMatterView(points, 7, {{{-8, -8, -8}, {8, 8, 8}}, 1, 4096});
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return *result;
}
} // namespace derivean::engine::test::motionAccuracy
