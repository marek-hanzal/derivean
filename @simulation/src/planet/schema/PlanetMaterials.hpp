#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "convection/schema/MantleStep.hpp"
#include "formation/schema/PreImpactState.hpp"
#include "impact/schema/ImpactBudget.hpp"
#include "interior/schema/LiquidCore.hpp"
#include "magma/schema/MagmaOcean.hpp"

namespace derivean::simulation::planet {

// One immutable snapshot of all three reservoirs, published together.
struct PlanetMaterials {
    formation::PreImpactState preImpact;
    impact::ImpactBudget impactBudget;
    interior::LiquidCore liquidCore{};
    atmosphere::InitialAtmosphere atmosphere;
    magma::MagmaOcean magmaOcean;
    convection::MantleContinuation mantleStep{};
};

} // namespace derivean::simulation::planet
