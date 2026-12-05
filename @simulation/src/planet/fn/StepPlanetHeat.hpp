#pragma once

#include "planet/fn/PlanetHeat.hpp"

namespace derivean::planet {

// Two-channel non-thermal solar-wind escape exposure (Gunell et al. 2018, A&A 614, L3):
// combines unmagnetized/weak-field direct pick-up & sputtering with magnetized open polar-cap
// polar-wind & cusp outflow scaling with open polar-cap solid angle (~R_p / R_mp).
struct NonThermalEscapeExposure {
    double pickup{};    // direct solar-wind pick-up / sputtering channel
    double polarCusp{}; // magnetized polar-cap polar-wind & cusp outflow channel
    double total{};     // combined dimensionless exposure (1.0 when unmagnetized)
};

NonThermalEscapeExposure nonThermalEscapeExposure(double magneticFieldMicroT, double solarWindPressureRatio = 1.0);

// Time-averaged non-thermal escape exposure across [startAgeYears, endAgeYears], integrating
// through every geomagnetic reversal/excursion window traversed over long thermal steps.
double meanNonThermalEscapeExposure(uint64_t seed, double startAgeYears, double endAgeYears,
                                    double unreversedDipoleMicroT, double supercriticality,
                                    double solarWindPressureRatio = 1.0);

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
