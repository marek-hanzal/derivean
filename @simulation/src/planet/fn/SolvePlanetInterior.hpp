#pragma once

#include "planet/schema/PlanetInterior.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<PlanetInterior> solvePlanetInterior(const formation::PreImpactState& preImpact,
                                                                std::uint32_t panelWidth);

[[nodiscard]] std::optional<PlanetInterior> selectPlanetInterior(std::uint64_t seed, double planetMassKilograms);
} // namespace derivean::simulation::planet
