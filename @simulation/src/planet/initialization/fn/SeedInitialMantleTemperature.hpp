#pragma once

#include "planet/initialization/type/InitialMantleTemperatureDeltas.hpp"

namespace derivean::simulation::sphere {
struct VoronoiSphereGrid;
}

namespace derivean::simulation::planet {

struct PlanetConfiguration;

InitialMantleTemperatureDeltas seedInitialMantleTemperature(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration
);

} // namespace derivean::simulation::planet
