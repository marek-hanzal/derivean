#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "formation/schema/PreImpactState.hpp"
#include "impact/schema/ImpactBudget.hpp"
#include "interior/schema/LiquidCore.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::planet {

// One immutable snapshot of all three reservoirs, published together.
struct PlanetMaterials {
    formation::PreImpactState preImpact;
    impact::ImpactBudget impactBudget;
    interior::LiquidCore liquidCore{};
    atmosphere::InitialAtmosphere atmosphere;
    magma::MagmaOcean magmaOcean;
    time::SimulationClock mixingClock{};
};

} // namespace derivean::simulation::planet
