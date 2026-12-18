#pragma once

#include "planet-evolution/schema/PlanetStepResult.hpp"

#include <expected>
#include <string>

namespace derivean::simulation::planetEvolution {

[[nodiscard]] std::expected<void, std::string> verifyPlanetStep(const world::MaterialFields& beforeFields,
                                                                const PlanetStepResult& step);

} // namespace derivean::simulation::planetEvolution
