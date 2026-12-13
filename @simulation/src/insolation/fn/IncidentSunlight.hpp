#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "insolation/schema/IncidentSolarEnergy.hpp"
#include "planet/schema/StepProgress.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <vector>

namespace derivean::simulation::insolation {

[[nodiscard]] bool evaluateIncidentIrradiance(const world::WorldGrid& grid,
                                              const astronomy::PlanetaryAstronomyState& planet,
                                              std::vector<double>& wattsPerSquareMeter);

// Returns false for a rejected calculation. A valid jump beyond one
// mean solar day has no energy result and clears the previous interval.
[[nodiscard]] bool integrateIncidentSunlight(const world::WorldGrid& grid,
                                             const astronomy::PlanetaryOrbitConfiguration& orbit,
                                             time::SimulationClock start, time::SimulationClock target,
                                             double solarDaySeconds, std::optional<IncidentSolarEnergy>& result,
                                             planet::StepProgress* progress = nullptr);

} // namespace derivean::simulation::insolation
