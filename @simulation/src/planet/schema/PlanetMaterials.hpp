#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "magma/schema/MagmaOcean.hpp"

namespace derivean::simulation::planet {

// One immutable snapshot of all three reservoirs, replaced together on reset.
struct PlanetMaterials {
    chemistry::ElementMasses liquidCore{};
    atmosphere::InitialAtmosphere atmosphere;
    magma::MagmaOcean magmaOcean;
};

} // namespace derivean::simulation::planet
