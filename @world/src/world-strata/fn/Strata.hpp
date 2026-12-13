#pragma once

#include "world-material/schema/MaterialView.hpp"
#include "world-strata/schema/MaterialStratum.hpp"

namespace derivean::world {

// Exterior to interior, radial sides first. An empty list leaves the ordinary layout in charge.
[[nodiscard]] std::optional<std::vector<MaterialStratum>> materialStrata(const MaterialView& view);
[[nodiscard]] std::optional<std::size_t> stratumAtPoint(const MaterialView& view, Vector3Double positionMeters);
[[nodiscard]] bool strataClearOfInserts(const MaterialView& view);
[[nodiscard]] VolumeBounds sphericalBounds(const MaterialInventory& inventory, VolumeAddress root);

} // namespace derivean::world
