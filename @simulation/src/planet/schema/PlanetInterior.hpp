#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "formation/schema/PreImpactState.hpp"
#include "interior/schema/LiquidCore.hpp"

namespace derivean::simulation::planet {

struct PlanetInterior {
    formation::PreImpactState preImpact;
    double radiusMeters;
    interior::LiquidCore liquidCore;
    chemistry::ElementMasses retainedSilicate;
    atmosphere::InitialAtmosphere atmosphere;
};

} // namespace derivean::simulation::planet
