#pragma once
#include "planet-motion/schema/MotionGravity.hpp"
#include <bit>
#include <cstdint>

namespace derivean::simulation::test {
// Include signed zero. Compare individual numbers so object padding cannot affect the result.
inline bool sameMotionGravity(const motion::MotionGravity& first, const motion::MotionGravity& second) {
    const auto identical = [](double left, double right) {
        return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
    };
    const auto sameVector = [&](world::Vector3Double left, world::Vector3Double right) {
        return identical(left.coordinateX, right.coordinateX) && identical(left.coordinateY, right.coordinateY) &&
               identical(left.coordinateZ, right.coordinateZ);
    };
    const auto count = first.mechanics.volumes.size();
    if (!first.mechanics.field || !second.mechanics.field ||
        first.mechanics.field->fields != second.mechanics.field->fields || count != second.mechanics.volumes.size() ||
        count != first.cornerForcesNewtons.size() || count != second.cornerForcesNewtons.size() ||
        !identical(first.mechanics.potentialEnergyJoules, second.mechanics.potentialEnergyJoules)) {
        return false;
    }
    for (std::size_t point = 0; point < count; ++point) {
        const auto& left = first.mechanics.volumes[point];
        const auto& right = second.mechanics.volumes[point];
        if (!sameVector(left.centroidMeters, right.centroidMeters) ||
            !sameVector(left.meanAccelerationMetersPerSecondSquared, right.meanAccelerationMetersPerSecondSquared) ||
            !sameVector(left.forceNewtons, right.forceNewtons) ||
            !sameVector(left.torqueAboutCentroidNewtonMeters, right.torqueAboutCentroidNewtonMeters) ||
            !identical(left.selfEnergyJoules, right.selfEnergyJoules)) {
            return false;
        }
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (!sameVector(first.cornerForcesNewtons[point][corner], second.cornerForcesNewtons[point][corner])) {
                return false;
            }
        }
    }
    return true;
}
} // namespace derivean::simulation::test
