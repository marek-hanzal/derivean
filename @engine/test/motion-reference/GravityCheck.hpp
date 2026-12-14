#pragma once
#include "Observation.hpp"
#include "RadialCheck.hpp"

namespace derivean::engine::test::motionReference {
struct GravityCheck {
    Vector3Double newtons;
    double uncertaintyNewtons;
    Vector3Double continuousMetersPerSecondSquared;
    Vector3Double directMetersPerSecondSquared;
};

[[nodiscard]] GravityCheck checkGravity(const Observation& observation, const world::MaterialFields& fields,
                                        const RadialSolution& occupied, const RadialSolution& radial,
                                        const Profile& reference);
} // namespace derivean::engine::test::motionReference
