#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "insolation-mean/schema/SpinProjection.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <vector>

namespace derivean::simulation::insolation {

// Incident flux before reflection or absorption, averaged over rotation and orbit for a rapidly rotating sphere.
// Freeze stellar age and orbital elements at the supplied physical midpoint.
[[nodiscard]] std::optional<std::vector<double>> meanSunlightWattsPerSquareMeter(
    const world::WorldGrid& grid, const astronomy::PlanetaryOrbitConfiguration& orbit, time::SimulationClock clock,
    SpinProjection* reuse = nullptr);

} // namespace derivean::simulation::insolation
