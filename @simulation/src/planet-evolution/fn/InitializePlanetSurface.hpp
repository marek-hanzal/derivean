#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "planet-evolution/schema/InitialPlanetSurface.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::planetEvolution {

[[nodiscard]] std::expected<InitialPlanetSurface, std::string> initializePlanetSurface(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states);

} // namespace derivean::simulation::planetEvolution
