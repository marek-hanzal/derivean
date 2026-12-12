#pragma once

#include "query/schema/PlanetQuery.hpp"

#include <span>

namespace derivean::simulation::query {

[[nodiscard]] PlanetQuery readPlanetQuery(std::span<char* const> arguments);

} // namespace derivean::simulation::query
