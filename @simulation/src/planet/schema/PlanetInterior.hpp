#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "formation/schema/PreImpactState.hpp"
#include "impact/schema/ImpactBudget.hpp"
#include "interior/schema/LiquidCore.hpp"
#include "magma/schema/SettledSilicates.hpp"

namespace derivean::simulation::planet {

struct PlanetInterior {
    formation::PreImpactState preImpact;
    impact::ImpactBudget impactBudget;
    double radiusMeters;
    interior::LiquidCore liquidCore;
    chemistry::ElementMasses retainedSilicate;
    atmosphere::InitialAtmosphere atmosphere;
    magma::SettledSilicates silicates{};
};

} // namespace derivean::simulation::planet
