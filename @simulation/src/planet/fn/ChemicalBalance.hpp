#pragma once

#include "planet/schema/ChemicalBalance.hpp"
#include "planet/schema/PlanetMaterials.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Check a snapshot against its stored portions before saving it.
// Reads backing storage and propagates block failures to the transaction boundary.
[[nodiscard]] std::optional<ChemicalBalance> chemicalBalance(const PlanetMaterials& materials);

// Only immediately after refreshMagmaOcean has read every range of the pressure
// layers. Inspect the remaining planes without paging in those ranges again.
[[nodiscard]] std::optional<ChemicalBalance> chemicalBalanceAfterRefresh(const PlanetMaterials& materials);

// Probes of a validated immutable snapshot must not fault in the entire inventory.
[[nodiscard]] std::optional<ChemicalBalance> chemistryFromReadings(const PlanetMaterials& materials) noexcept;

} // namespace derivean::simulation::planet
