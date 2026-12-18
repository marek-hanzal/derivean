#pragma once

#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "planet-evolution/schema/PlanetStepResult.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::planetEvolution {

// One physical interval. The caller retains the committed state until it accepts the complete candidate.
[[nodiscard]] std::expected<PlanetStepResult, std::string> advancePlanet(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const time::PhysicalInterval& interval, const PlanetStepInputs& inputs = {});

} // namespace derivean::simulation::planetEvolution
