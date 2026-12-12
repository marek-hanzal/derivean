#pragma once

#include "planet/schema/PlanetState.hpp"
#include "query/schema/PlanetQuery.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::query {

[[nodiscard]] nlohmann::json describeSnapshot(const planet::PlanetState& state, const PlanetQuery& query,
                                              std::uint64_t revision);

} // namespace derivean::simulation::query
