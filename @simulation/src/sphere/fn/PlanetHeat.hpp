#pragma once

#include "radiation/type/HeatContext.hpp"
#include "planet/type/Planet.hpp"

namespace derivean::radiation {
struct PlanetClouds;
} // namespace derivean::radiation

namespace derivean::rheology {
struct LidConductance;
} // namespace derivean::rheology

namespace derivean::sim {

struct PlanetHeatFlux {
    double absorbed;   // W/m², stellar shortwave
    double outgoing;   // W/m², longwave to space
    double mantle;     // W/m², upwards across the interior boundary
    double radiogenic; // W/m², total interior heat input (BSE radiogenics + CMB cooling)
    double conductive; // W/m² across the conductive lid, excluding heat pipes
    double mantleBoundaryM; // m equivalent thermal boundary-layer thickness below the lid
};

radiation::HeatContext planetHeatContext(const planet::Planet& planet);
double mobileLidShareFor(const planet::Planet& planet);
void initializePlanetHeat(planet::Planet& planet);
PlanetHeatFlux stepPlanetHeat(planet::Planet& planet, double midAge, double seconds,
                              const rheology::LidConductance& lid, const radiation::HeatContext* context = nullptr,
                              const radiation::PlanetClouds* initialClouds = nullptr,
                              radiation::PlanetClouds* initialCloudsOut = nullptr);
double surfaceEnthalpyJm2(const planet::Planet& planet);
double planetTropopauseKelvin(const planet::Planet& planet);
void updateSurfaceBoilingPoint(planet::Planet& planet);

} // namespace derivean::sim
