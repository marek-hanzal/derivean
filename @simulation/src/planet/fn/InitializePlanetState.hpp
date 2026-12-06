#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Initializes Year-0 post-Theia global silicate magma ocean state with deterministic
// seeded planetary-scale impact sloshing and thermal heterogeneity (Solomatov 2000;
// Elkins-Tanton 2012).
PlanetState initializePlanetState(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration
);

} // namespace derivean::simulation::planet
