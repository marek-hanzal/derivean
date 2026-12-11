#pragma once

#include "lunar-observation/schema/LunarPhase.hpp"
#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

struct LunarObservation {
    math::Vector3Double directionUnit;
    math::Vector3Double sunwardDirectionUnit;
    double distanceMeters;
    double angularRadiusRadians;
    double illuminatedFraction;
    double incidentSolarWattsPerSquareMeter;
    LunarPhase phase;
};

} // namespace derivean::simulation::astronomy
