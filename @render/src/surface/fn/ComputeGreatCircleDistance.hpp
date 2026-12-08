#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"

namespace derivean::render::simulation {

double computeGreatCircleDistanceMeters(
    const derivean::simulation::math::Vector3Double& firstDirection,
    const derivean::simulation::math::Vector3Double& secondDirection,
    double planetRadiusMeters
) noexcept;

} // namespace derivean::render::simulation
