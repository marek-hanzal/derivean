#pragma once

#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>

namespace derivean::engine::test::spatialAccuracy::remap {
inline constexpr double rotationDensity = 6;
inline constexpr double angularSpeed = 2;

struct RotationFrame {
    world::Vector3Double center;
    bool cycleAxes;

    world::Vector3Double direction(world::Vector3Double local) const {
        return cycleAxes ? world::Vector3Double{local.coordinateZ, local.coordinateX, local.coordinateY} : local;
    }

    world::Vector3Double position(world::Vector3Double local) const {
        return world::addVectors(center, direction(local));
    }

    world::SpaceBox box(world::SpaceBox local) const {
        return {position(local.lowerMeters), position(local.upperMeters)};
    }

    world::MaterialVolume localExtent(world::MaterialVolume extent) const {
        for (auto& corner : extent.cornersMeters) {
            const auto displacement = world::subtractVectors(corner, center);
            corner = cycleAxes ? world::Vector3Double{displacement.coordinateY, displacement.coordinateZ,
                                                      displacement.coordinateX}
                               : displacement;
        }
        return extent;
    }
};

inline world::Vector3Double rotationVelocity(world::Vector3Double local) {
    return {-angularSpeed * local.coordinateY, angularSpeed * local.coordinateX, 0};
}

inline double rotationEnergyDensity(world::Vector3Double local) {
    return -8 + 4 * local.coordinateX + 2 * local.coordinateY;
}

inline std::array<world::MaterialFieldGradient, 5> rotationGradients(const RotationFrame& frame) {
    using Quantity = world::MaterialFieldQuantity;
    return {{{Quantity::componentMass, 0, frame.direction({1, 0, 0})},
             {Quantity::componentMass, 1, frame.direction({-1, 0, 0})},
             {Quantity::internalEnergy, 0, frame.direction({4, 2, 0})},
             {frame.cycleAxes ? Quantity::momentumY : Quantity::momentumX, 0,
              frame.direction({0, -rotationDensity * angularSpeed, 0})},
             {frame.cycleAxes ? Quantity::momentumZ : Quantity::momentumY, 0,
              frame.direction({rotationDensity * angularSpeed, 0, 0})}}};
}

inline world::Vector3Double centroid(const world::MaterialVolume& extent) {
    world::Vector3Double center{};
    for (const auto& corner : extent.cornersMeters) {
        center = world::addVectors(center, world::scaleVector(corner, 0.25));
    }
    return center;
}

inline double simplexVolume(const world::MaterialVolume& extent) {
    const auto& corners = extent.cornersMeters;
    return std::abs(
               world::computeDotProduct(world::subtractVectors(corners[1], corners[0]),
                                        world::computeCrossProduct(world::subtractVectors(corners[2], corners[0]),
                                                                   world::subtractVectors(corners[3], corners[0])))) /
           6;
}

inline world::Vector3Double angularMomentum(const world::MaterialVolume& extent, world::Vector3Double origin,
                                            world::Vector3Double center, double volume) {
    const auto momentum = world::scaleVector(rotationVelocity(center), rotationDensity * volume);
    auto result = world::computeCrossProduct(world::subtractVectors(center, origin), momentum);
    // The covariance of a uniform simplex is the sum of outer products of centered corners divided by 20.
    for (const auto& corner : extent.cornersMeters) {
        const auto offset = world::subtractVectors(corner, center);
        result =
            world::addVectors(result, world::scaleVector(world::computeCrossProduct(offset, rotationVelocity(offset)),
                                                         rotationDensity * volume / 20));
    }
    return result;
}
} // namespace derivean::engine::test::spatialAccuracy::remap
