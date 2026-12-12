#pragma once

#include "world-material/schema/MaterialContribution.hpp"
#include "world-material/schema/MaterialView.hpp"

#include <optional>

namespace derivean::world {

[[nodiscard]] std::optional<MaterialInventory> makeInventory(std::shared_ptr<const WorldGrid> grid,
                                                             std::vector<MaterialDefinition> definitions,
                                                             std::vector<MaterialComposition> compositions,
                                                             std::vector<std::string> events);

[[nodiscard]] bool validPortion(const MaterialInventory& inventory, const MaterialPortion& portion);

// Only private working inventories can have their ranges reorganized.
[[nodiscard]] bool replaceMaterial(MaterialInventory& inventory, const VolumeAddress& address,
                                   std::span<const MaterialContribution> contributions, bool mixed = false);
MaterialBlock& writableBlock(MaterialInventory& inventory, const VolumeAddress& address);

// Assembly only. An explicit empty range is distinct from a missing profile.
[[nodiscard]] bool assignMaterial(MaterialInventory& inventory, const VolumeAddress& address,
                                  std::span<const MaterialContribution> contributions, bool mixed = false);

[[nodiscard]] MaterialView materialAt(const MaterialInventory& inventory, const VolumeAddress& address);
[[nodiscard]] const MaterialDefinition& definitionAt(const MaterialView& view, std::size_t index);
[[nodiscard]] std::optional<double> specificEnthalpyJoulesPerKilogram(const MaterialView& view);

} // namespace derivean::world
