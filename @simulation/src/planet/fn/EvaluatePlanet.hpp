#pragma once
#include "planet/schema/PlanetState.hpp"

namespace derivean::simulation::planet {
// Derive instantaneous readings without taking a step when there is no preceding interval.
[[nodiscard]] std::optional<PlanetState> evaluatePlanet(PlanetConfiguration configuration,
                                                        std::shared_ptr<const world::WorldGrid> grid,
                                                        std::shared_ptr<const PlanetMaterials> materials,
                                                        time::SimulationClock target, const PlanetState* confirmed);
} // namespace derivean::simulation::planet
