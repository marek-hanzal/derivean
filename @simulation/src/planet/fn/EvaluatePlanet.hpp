#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "planet/schema/PlanetState.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] astronomy::PlanetaryOrbitConfiguration planetOrbit();
[[nodiscard]] bool hasReferenceGrid(const PlanetState& state);

// Evaluate a private candidate at its split clock. An interval reading is supplied
// separately, either by the current step or by the checkpoint that recorded it.
[[nodiscard]] bool evaluatePlanet(PlanetState& candidate);

} // namespace derivean::simulation::planet
