#pragma once

#include "interior/schema/MantleProfile.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "magma/schema/SettledSilicates.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] std::optional<MagmaOcean> initializeMagmaOcean(world::MaterialInventory& inventory,
                                                             const SettledSilicates& settled);

} // namespace derivean::simulation::magma
