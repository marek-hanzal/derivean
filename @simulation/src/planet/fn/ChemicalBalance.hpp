#pragma once

#include "planet/schema/ChemicalBalance.hpp"
#include "planet/schema/PlanetMaterials.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Check all owners against the reduction before publishing or saving a candidate.
// Reads backing storage and propagates block failures to the transaction boundary.
[[nodiscard]] std::optional<ChemicalBalance> chemicalBalance(const PlanetMaterials& materials);

// Probes of a validated immutable snapshot must not fault in the entire inventory.
[[nodiscard]] std::optional<ChemicalBalance> chemistryFromReadings(const PlanetMaterials& materials) noexcept;

} // namespace derivean::simulation::planet
