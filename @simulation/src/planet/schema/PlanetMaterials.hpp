#pragma once
#include "planet/schema/FlowOrigin.hpp"

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "formation/schema/PreImpactState.hpp"
#include "impact/schema/ImpactBudget.hpp"
#include "interior/schema/LiquidCore.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include <optional>

namespace derivean::simulation::planet {

// One immutable snapshot of all three reservoirs, published together.
struct PlanetMaterials {
    formation::PreImpactState preImpact;
    impact::ImpactBudget impactBudget;
    interior::LiquidCore liquidCore{};
    atmosphere::InitialAtmosphere atmosphere;
    std::shared_ptr<const world::MaterialInventory> inventory;
    magma::MagmaOcean magmaOcean;
    std::optional<FlowOrigin> flowOrigin{};
};

} // namespace derivean::simulation::planet
