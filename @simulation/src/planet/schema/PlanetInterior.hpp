#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "interior/schema/LiquidCore.hpp"

namespace derivean::simulation::planet {

struct PlanetInterior {
    double radiusMeters;
    interior::LiquidCore liquidCore;
    chemistry::ElementMasses retainedSilicate;
    atmosphere::InitialAtmosphere atmosphere;
};

} // namespace derivean::simulation::planet
