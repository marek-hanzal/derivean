#pragma once
#include "world-body/schema/MovingPart.hpp"
#include "world-body/schema/PartMotion.hpp"
#include "world-frame/fn/Transform.hpp"

namespace derivean::world {

[[nodiscard]] std::optional<PartMotion> partMotion(const MovingPart& body);

[[nodiscard]] inline Vector3Double velocityMetersPerSecond(const PartMotion& motion, Vector3Double positionMeters) {
    const auto offset = subtractVectors(positionMeters, motion.centerOfMassMeters);
    return addVectors(scaleVector(motion.momentumKilogramMetersPerSecond, 1. / motion.massKilograms),
                      computeCrossProduct(motion.angularVelocityRadiansPerSecond, offset));
}

} // namespace derivean::world
