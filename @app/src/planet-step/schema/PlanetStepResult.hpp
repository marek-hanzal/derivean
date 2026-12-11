#pragma once

#include "planet/schema/PlanetState.hpp"

#include <optional>

namespace derivean::application {

struct PlanetStepResult {
    std::optional<simulation::planet::PlanetState> candidate;
    double computeWallMilliseconds = 0.0;
};

} // namespace derivean::application
