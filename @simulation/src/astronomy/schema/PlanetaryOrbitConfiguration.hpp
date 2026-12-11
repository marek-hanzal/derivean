#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "solar-corona/schema/SolarCoronaDensityModel.hpp"

#include <numbers>

namespace derivean::simulation::astronomy {

// Authoritative planetary orbit, stellar luminosity evolution, axial obliquity, and continuous
// Earth-Moon tidal spin-down parameters (Darwin 1879; Goldreich & Soter 1966; Berger 1978;
// Gough 1981; Williams 1994; Kopp & Lean 2011; Farhat et al. 2022).
struct PlanetaryOrbitConfiguration {
    bool enableSolarInsolation = true;
    bool enableTidalSpinEvolution = true;

    // Present-day total solar irradiance at 1 AU [W/m^2] (Kopp & Lean 2011) and solar age [s] (Gough 1981),
    // derived from the single unified 4.568 billion Julian year planetary horizon.
    double presentSolarConstantWattsPerSquareMeter = 1361.0;
    double solarMainSequenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds;

    // Geological epoch at simulation t = 0 [s]. 0.0 = Year-0 post-impact Hadean (~972 W/m^2, ~5.18 h day);
    // 4.568e9 Julian yr = present-day Earth (1361.0 W/m^2, 24.0 h day, 384,400 km Moon).
    double initialEpochAgeSeconds = 0.0;

    // Axial obliquity [rad] (23.4393 deg) and sidereal orbital period [s] (Berger 1978).
    double axialObliquityRadians = 23.4393 * (std::numbers::pi / 180.0);
    double orbitalPeriodSeconds = 365.25636 * 86400.0;
    double initialOrbitalLongitudeRadians = 0.0;
    double initialSpinPhaseRadians = 0.0;

    // Continuous Earth-Moon tidal braking parameters (Darwin 1879; Goldreich & Soter 1966; Farhat et al. 2022).
    double earthMassKilograms = 5.9722e24;
    double moonMassKilograms = 7.342e22;
    double earthMomentOfInertiaKilogramMetersSquared = 8.034e37;
    double initialEarthMoonDistanceMeters = 4.0 * 6371000.0;
    double presentEarthMoonDistanceMeters = 3.844e8;
    double tidalCalibrationHorizonSeconds = chronology::planetGenerationEnd.epochSeconds;
    double presentSiderealAngularVelocityRadiansPerSecond = 7.2921159e-5;
    SolarCoronaDensityModel modernSolarCoronaDensityModel = SolarCoronaDensityModel::SaitoQuietSun;
};

} // namespace derivean::simulation::astronomy
