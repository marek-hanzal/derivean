#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"

namespace derivean::simulation::interior {

// Authoritative Bulk Silicate Earth (BSE) 4-isotope radiogenic heat-production parameters
// (Turcotte & Schubert 2014 Table 4.2; Steiger & Jager 1977 K-40 half-life 1.251 Gyr;
// Dye 2012 BSE ~20 TW total budget; Korenaga 2008).
struct PlanetInteriorConfiguration {
    bool enableRadiogenicDecay = true;

    // Present-day (t_ref = 4.568 Gyr) Bulk Silicate Earth 4-isotope radiogenic specific powers [W/kg]
    // and half-lives [s], derived from the unified planetary horizon:
    // Present-day total = 5.218e-12 W/kg (~20.9 TW at 4.568 Gyr); Year-0 = ~104.6 TW.
    double radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds;
    double uranium238PresentPowerWattsPerKilogram = 2.02e-12;
    double uranium238HalfLifeSeconds = 4.468e9 * 365.25 * 86400.0;
    double uranium235PresentPowerWattsPerKilogram = 0.088e-12;
    double uranium235HalfLifeSeconds = 0.7038e9 * 365.25 * 86400.0;
    double thorium232PresentPowerWattsPerKilogram = 2.21e-12;
    double thorium232HalfLifeSeconds = 14.05e9 * 365.25 * 86400.0;
    double potassium40PresentPowerWattsPerKilogram = 0.90e-12;
    double potassium40HalfLifeSeconds = 1.251e9 * 365.25 * 86400.0;
};

} // namespace derivean::simulation::interior
