#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>

namespace derivean::application {

struct SurfaceCoolingRequest {
    simulation::time::SimulationClock clock;
    std::uint64_t impactSeed = simulation::secularThermal::defaultPlanetImpactSeed;
    std::uint32_t subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
    std::uint64_t worldRunIdentifier = 1U;
};

} // namespace derivean::application
