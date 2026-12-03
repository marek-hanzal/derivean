#pragma once

#include "radiation/type/HeatContext.hpp"
#include "sphere/type/SpherePlanet.hpp"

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

radiation::HeatContext planetHeatContext(const SpherePlanet& planet);
double mobileLidShareFor(const SpherePlanet& planet);
void initializePlanetHeat(SpherePlanet& planet);
PlanetHeatFlux stepPlanetHeat(SpherePlanet& planet, double midAge, double seconds,
                              const rheology::LidConductance& lid, const radiation::HeatContext* context = nullptr,
                              const radiation::PlanetClouds* initialClouds = nullptr,
                              radiation::PlanetClouds* initialCloudsOut = nullptr);
double surfaceEnthalpyJm2(const SpherePlanet& planet);
double planetTropopauseKelvin(const SpherePlanet& planet);
void updateSurfaceBoilingPoint(SpherePlanet& planet);

} // namespace derivean::sim
