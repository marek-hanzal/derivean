#pragma once

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "planet/schema/PlanetConfiguration.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "time/schema/SimulationClock.hpp"

#include <memory>

namespace derivean::simulation::planet {

struct PlanetState {
    PlanetConfiguration configuration;
    std::shared_ptr<const sphere::VoronoiSphereGrid> grid;
    time::SimulationClock clock{};
    astronomy::PlanetSkyAstronomyState astronomy;
};

} // namespace derivean::simulation::planet
