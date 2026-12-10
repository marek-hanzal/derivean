#pragma once

#include "math/type/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

struct LunarSurfaceLight {
    math::Vector3Double directionUnit{};
    double angularRadiusRadians = 0.0;
    double facingMoonWattsPerSquareMeter = 0.0;
    double ontoSurfaceWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::astronomy
