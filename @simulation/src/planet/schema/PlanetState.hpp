#pragma once

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "insolation-mean/schema/SpinProjection.hpp"
#include "insolation/schema/IncidentSolarEnergy.hpp"
#include "planet/schema/PlanetConfiguration.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "thermal-history/schema/ThermalHistory.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <memory>
#include <optional>
#include <vector>

namespace derivean::simulation::planet {

struct PlanetState {
    PlanetConfiguration configuration;
    std::shared_ptr<const world::WorldGrid> grid;
    std::shared_ptr<const PlanetMaterials> materials;
    time::SimulationClock clock{};
    astronomy::PlanetSkyAstronomyState astronomy;
    std::vector<double> incidentSolarIrradianceWattsPerSquareMeter; // Whole-cell means at clock, before attenuation.
    std::optional<insolation::IncidentSolarEnergy> incidentSolarEnergy;
    ThermalHistory thermal{};
    // Derived quadrature for this grid and tilt. A cold load starts empty.
    insolation::SpinProjection spinProjection{};
};

} // namespace derivean::simulation::planet
