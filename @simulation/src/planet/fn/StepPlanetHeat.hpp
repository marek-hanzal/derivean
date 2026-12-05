#pragma once

#include "planet/fn/PlanetHeat.hpp"

namespace derivean::planet {

// Solves planetary heat balance over `seconds` against an explicit pre-exchange surface enthalpy
// baseline (`priorSurfaceEnthalpyJm2`, J/m^2) when non-null, so conservative phase transfers
// applied immediately before the thermal solve (such as continental ice-sheet melt/growth)
// transfer their exact latent + sensible enthalpy without double-counting on subsequent substeps.
PlanetHeatFlux stepPlanetHeatWithPriorEnthalpy(
    Planet& planet, double midAge, double seconds,
    const rheology::LidConductance& lid, const radiation::HeatContext* context = nullptr,
    const radiation::PlanetClouds* initialClouds = nullptr,
    radiation::PlanetClouds* initialCloudsOut = nullptr,
    const double* priorSurfaceEnthalpyJm2 = nullptr);

} // namespace derivean::planet
