#pragma once

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "insolation/schema/IncidentSolarEnergy.hpp"
#include "planet/schema/PlanetConfiguration.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "time/schema/SimulationClock.hpp"

#include <memory>
#include <optional>
#include <vector>

namespace derivean::simulation::planet {

struct PlanetState {
    PlanetConfiguration configuration;
    std::shared_ptr<const sphere::VoronoiSphereGrid> grid;
    std::shared_ptr<const PlanetMaterials> materials;
    time::SimulationClock clock{};
    astronomy::PlanetSkyAstronomyState astronomy;
    std::vector<double> incidentSolarIrradianceWattsPerSquareMeter; // Whole-cell means at clock, before attenuation.
    std::optional<insolation::IncidentSolarEnergy> incidentSolarEnergy;
};

} // namespace derivean::simulation::planet
