#pragma once

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "lunar-orbit/schema/LunarOrbitState.hpp"

namespace derivean::simulation::astronomy {

struct PlanetSkyAstronomyState {
    PlanetaryAstronomyState planet;
    LunarOrbitState moon;
};

} // namespace derivean::simulation::astronomy
