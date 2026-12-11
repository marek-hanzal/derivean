#pragma once

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "lunar-orbit/schema/LunarOrbitState.hpp"
#include "solar-corona/schema/SolarCoronaState.hpp"

namespace derivean::simulation::astronomy {

struct PlanetSkyAstronomyState {
    PlanetaryAstronomyState planet;
    LunarOrbitState moon;
    math::Vector3Double earthCenteredSunPositionMeters{astronomicalUnitMeters, 0.0, 0.0};
    SolarCoronaState solarCorona{};
};

} // namespace derivean::simulation::astronomy
