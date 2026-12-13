#pragma once

#include "silicate-thermal/schema/SilicateThermalState.hpp"
#include "world-layout/schema/MaterialRegion.hpp"
#include "world-material/schema/MaterialView.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] bool isDrySilicate(const world::MaterialInventory& inventory, const world::MaterialIdentity& identity,
                                 const world::MaterialPortion& portion);

// All portions must share the same physical support for a volume average to represent the point.
[[nodiscard]] std::optional<SilicateThermalState> sampleSilicate(const world::MaterialView& view,
                                                                 double pressurePascals);

[[nodiscard]] std::optional<SilicateThermalState> sampleSilicate(const world::MaterialInventory& inventory,
                                                                 const world::MaterialRegion& region,
                                                                 double pressurePascals);

} // namespace derivean::simulation::planet
