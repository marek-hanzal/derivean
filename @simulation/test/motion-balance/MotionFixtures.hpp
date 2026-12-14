#pragma once
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <stdexcept>

namespace derivean::simulation::test::motionFixtures {
using world::MaterialFieldQuantity;
using world::Vector3Double;

inline world::MaterialPointInput simplex(Vector3Double anchor = {}, Vector3Double momentum = {}) {
    world::MaterialVolume extent{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    for (auto& corner : extent.cornersMeters) {
        corner = world::addVectors(anchor, corner);
    }
    return {extent, {{7, 24}, {19, 16}}, 100, momentum};
}

inline void rotate(world::MaterialPointInput& owner, double angularSpeedRadiansPerSecond) {
    const double slope = 240 * angularSpeedRadiansPerSecond;
    owner.fieldGradients = {{MaterialFieldQuantity::momentumX, 0, {0, -slope, 0}},
                            {MaterialFieldQuantity::momentumY, 0, {slope, 0, 0}}};
}

inline std::shared_ptr<const world::MaterialFields> inventory(std::span<const world::MaterialPointInput> owners) {
    auto result = world::assembleMaterialFields(owners, 27);
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return *result;
}

inline gravity::GravityMechanics endpoint(std::span<const world::MaterialPointInput> owners,
                                          double potentialJoules = -100) {
    auto field = gravity::assembleGravityField(inventory(owners));
    if (!field) {
        throw std::runtime_error(field.error());
    }
    return {*field, std::vector<gravity::VolumeGravity>(owners.size()), potentialJoules};
}
} // namespace derivean::simulation::test::motionFixtures
