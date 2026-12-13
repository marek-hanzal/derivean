#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "solar-corona/schema/SolarCoronaDensityModel.hpp"
#include "solar-orbit/schema/SolarOrbitElements.hpp"

#include <optional>

namespace derivean::simulation::astronomy {

// Authoritative planetary orbit, stellar luminosity evolution, axial obliquity, and continuous
// Earth-Moon tidal spin-down parameters (Darwin 1879; Goldreich & Soter 1966; Laskar et al. 2004;
// Gough 1981; Williams 1994; Kopp & Lean 2011; Farhat et al. 2022).
struct PlanetaryOrbitConfiguration {
    bool enableSolarInsolation = true;
    bool enableTidalSpinEvolution = true;

    // Present-day total solar irradiance at 1 AU [W/m^2] (Kopp & Lean 2011) and solar age [s] (Gough 1981),
    // derived from the single unified 4.568 billion Julian year planetary horizon.
    double presentSolarConstantWattsPerSquareMeter = 1361.0;
    double solarMainSequenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds;

    // At one astronomical unit, the reference flux grows from about 972 to 1361 W/m².
    // Epoch zero and the generation horizon anchor the stellar and tidal histories.
    double initialEpochAgeSeconds = 0.0;

    // If elements are prescribed, use them at all epochs. Otherwise sample La2004.
    std::optional<SolarOrbitElements> fixedSolarOrbit;
    double orbitalPeriodSeconds = 365.25636 * 86400.0;
    double initialMeanSolarLongitudeRadians = 0.0;
    double initialSpinPhaseRadians = 0.0;

    // Continuous Earth-Moon tidal braking parameters (Darwin 1879; Goldreich & Soter 1966; Farhat et al. 2022).
    double earthMassKilograms = static_cast<double>(planet::planetMassKilograms);
    double moonMassKilograms = 7.342e22;
    double earthMomentOfInertiaKilogramMetersSquared = 8.034e37;
    double initialEarthMoonDistanceMeters = 4.0 * planet::planetReferenceRadiusMeters;
    double presentEarthMoonDistanceMeters = 3.844e8;
    double tidalCalibrationHorizonSeconds = chronology::planetGenerationEnd.epochSeconds;
    double presentSiderealAngularVelocityRadiansPerSecond = 7.2921159e-5;
    SolarCoronaDensityModel modernSolarCoronaDensityModel = SolarCoronaDensityModel::SaitoQuietSun;
};

} // namespace derivean::simulation::astronomy
