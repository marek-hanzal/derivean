#pragma once

#include "planet/type/Planet.hpp"
#include "radiation/type/HeatContext.hpp"

namespace derivean::radiation {
struct PlanetClouds;
} // namespace derivean::radiation

namespace derivean::rheology {
struct LidConductance;
} // namespace derivean::rheology

namespace derivean::planet {

struct PlanetHeatFlux {
    double absorbed;   // W/m^2, stellar shortwave
    double outgoing;   // W/m^2, longwave to space
    double mantle;     // W/m^2, upwards across the interior boundary
    double radiogenic; // W/m^2, total interior heat input (BSE radiogenics + CMB cooling)
    double conductive; // W/m^2 across the conductive lid, excluding heat pipes
    double mantleBoundaryM; // m equivalent thermal boundary-layer thickness below the lid
};

radiation::HeatContext planetHeatContext(const Planet& planet);
double mobileLidShareFor(const Planet& planet);
void initializePlanetHeat(Planet& planet);
PlanetHeatFlux stepPlanetHeat(Planet& planet, double midAge, double seconds,
                              const rheology::LidConductance& lid, const radiation::HeatContext* context = nullptr,
                              const radiation::PlanetClouds* initialClouds = nullptr,
                              radiation::PlanetClouds* initialCloudsOut = nullptr);
double surfaceEnthalpyJm2(const Planet& planet);
double planetTropopauseKelvin(const Planet& planet);
void updateSurfaceBoilingPoint(Planet& planet);

} // namespace derivean::planet
