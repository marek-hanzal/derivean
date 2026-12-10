#pragma once

#include "math/type/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

struct PlanetHorizon {
    math::Vector3Double upDirectionUnit;
    double minimumVisibleAltitudeSine;
};

} // namespace derivean::simulation::astronomy
