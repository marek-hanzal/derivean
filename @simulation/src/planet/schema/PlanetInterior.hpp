#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "formation/schema/PreImpactState.hpp"
#include "impact/schema/ImpactBudget.hpp"
#include "interior/schema/LiquidCore.hpp"

namespace derivean::simulation::planet {

struct PlanetInterior {
    formation::PreImpactState preImpact;
    impact::ImpactBudget impactBudget;
    double referencePotentialTemperatureKelvin;
    double radiusMeters;
    interior::LiquidCore liquidCore;
    chemistry::ElementMasses retainedSilicate;
    atmosphere::InitialAtmosphere atmosphere;
};

} // namespace derivean::simulation::planet
