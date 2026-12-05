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

// Core geodynamo buoyancy power, surface dipole moment, and deterministic deep-time polarity state
// (Christensen & Aubert 2006; Driscoll & Bercovici 2014; Nimmo 2015).
struct GeodynamoState {
    double dynamoPowerWatts{};      // W, net thermal + latent + compositional buoyancy power
    double adiabaticHeatWatts{};    // W, conductive heat flow down outer-core adiabat
    double supercriticality{};      // Q_cmb / Q_ad
    double unreversedDipoleMicroT{};// uT, stable-chron surface dipole intensity
    double dipoleFieldMicroT{};     // uT, effective surface dipole attenuated during reversal windows
    int magneticPolarity{1};        // +1 normal, -1 reversed
    double reversalFactor{0.0};     // [0, 1] reversal/excursion intensity
};

GeodynamoState evaluateGeodynamo(uint64_t seed, double timeYears, double coreCmbK,
                                 double qCmbSurfaceWm2, double innerCoreRadiusM,
                                 double dInnerCoreMassKgS);
// Chapman-Ferraro magnetopause standoff radius R_mp / R_p from dipole field & solar wind pressure ratio
// (R_mp / R_p = max(1, 10 * (B / 30 uT)^(1/3) * P_sw^(-1/6)); Gunell et al. 2018).
double magnetopauseStandoffRp(double magneticFieldMicroT, double solarWindPressureRatio = 1.0);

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
