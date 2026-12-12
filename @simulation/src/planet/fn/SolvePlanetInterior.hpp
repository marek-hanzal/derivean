#pragma once

#include "planet/schema/PlanetInterior.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetInterior> solvePlanetInterior(std::uint64_t seed, double planetMassKilograms);

} // namespace derivean::simulation::planet
