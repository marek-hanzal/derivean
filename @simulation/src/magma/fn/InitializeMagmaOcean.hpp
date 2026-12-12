#pragma once

#include "impact/schema/ImpactBudget.hpp"
#include "interior/schema/MantleProfile.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "magma/schema/SettledSilicates.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] std::optional<MagmaOcean> initializeMagmaOcean(world::MaterialInventory& inventory,
                                                             const chemistry::ElementMasses& elements,
                                                             const SettledSilicates& settled,
                                                             const impact::ImpactBudget& budget);

} // namespace derivean::simulation::magma
