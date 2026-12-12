#pragma once

#include "planet/schema/ChemicalBalance.hpp"
#include "planet/schema/PlanetMaterials.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Call after reducing the confirmed material inventory into magmaOcean.
[[nodiscard]] std::optional<ChemicalBalance> chemicalBalance(const PlanetMaterials& materials) noexcept;

} // namespace derivean::simulation::planet
