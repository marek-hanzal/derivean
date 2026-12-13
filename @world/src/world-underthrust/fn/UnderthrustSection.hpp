#pragma once

#include "world-underthrust/schema/Underthrust.hpp"
#include "world-underthrust/schema/UnderthrustColumn.hpp"
#include "world-underthrust/schema/UnderthrustSection.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <optional>

namespace derivean::world {

struct MaterialInventory;
struct TerrainColumn;

// Resolve one coherent part from its host's current root stock and displaced faces.
[[nodiscard]] std::optional<UnderthrustSection> underthrustSection(const MaterialInventory& inventory,
                                                                   const Underthrust& part) noexcept;

// The coarse bend uses the host's volume-equivalent surface. Distance is
// the swept area divided by edge length, from zero through the full reach.
[[nodiscard]] std::optional<UnderthrustSpan> underthrustSpan(const UnderthrustSection& section,
                                                             double distanceMeters) noexcept;

// The same marked volume along a particular ray, excluding void and deposited lava.
[[nodiscard]] std::optional<UnderthrustColumn> underthrustColumn(const UnderthrustSection& section,
                                                                 double distanceMeters,
                                                                 const TerrainColumn& terrain) noexcept;

// Borrows the matching part in a validated inventory. Calculation cuts never change its owner.
[[nodiscard]] const Underthrust* underthrustAtPoint(const MaterialInventory& inventory,
                                                    Vector3Double positionMeters) noexcept;
[[nodiscard]] bool validUnderthrusts(const MaterialInventory& inventory) noexcept;

} // namespace derivean::world
