#pragma once

#include "column-impacts/schema/MacroCraterEvolutionWorkspace.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <expected>
#include <string>

namespace derivean::simulation::columnImpacts::detail {

[[nodiscard]] std::expected<void, std::string> retainOrEvictMacroCraters(planetColumns::PlanetColumns& columns,
                                                                         std::size_t inputCount,
                                                                         double gravityMetersPerSecondSquared,
                                                                         MacroCraterEvolutionWorkspace& workspace);

} // namespace derivean::simulation::columnImpacts::detail
