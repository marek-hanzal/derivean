#pragma once

#include "astronomy/schema/GalacticSupernovaState.hpp"
#include "astronomy/schema/PeriodicCometState.hpp"
#include "astronomy/schema/SolarSystemPlanetState.hpp"
#include "math/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>

namespace derivean::simulation::astronomy {

inline constexpr std::size_t solarSystemVisiblePlanetCount = 7U;

// Planet indices: 0=Mercury, 1=Venus, 2=Mars, 3=Jupiter, 4=Saturn, 5=Uranus, 6=Neptune.
struct SolarSystemEphemerisState {
    std::array<SolarSystemPlanetState, solarSystemVisiblePlanetCount> planets{};
    PeriodicCometState periodicComet{};
    GalacticSupernovaState galacticSupernova{};
    math::Vector3Double eclipticNorthDirectionUnit{0.0, 1.0, 0.0};
    double hadeanZodiacalDustBoost = 1.0;
    double hadeanZodiacalDustWarmth = 0.0;
};

} // namespace derivean::simulation::astronomy
