#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "insolation/schema/IncidentSolarEnergy.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "time/schema/SimulationClock.hpp"

#include <optional>
#include <vector>

namespace derivean::simulation::insolation {

[[nodiscard]] bool evaluateIncidentIrradiance(const sphere::VoronoiSphereGrid& grid,
                                              const astronomy::PlanetaryAstronomyState& planet,
                                              std::vector<double>& wattsPerSquareMeter);

// Returns false for a rejected calculation. A valid jump beyond one
// mean solar day has no energy result and clears the previous interval.
[[nodiscard]] bool integrateIncidentSunlight(const sphere::VoronoiSphereGrid& grid,
                                             const astronomy::PlanetaryOrbitConfiguration& orbit,
                                             time::SimulationClock start, time::SimulationClock target,
                                             double solarDaySeconds, std::optional<IncidentSolarEnergy>& result);

} // namespace derivean::simulation::insolation
