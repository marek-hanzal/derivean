#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"

namespace derivean::simulation::astronomy {

// Continuous Earth-Moon tidal spin-down parameters (Darwin 1879; Goldreich & Soter 1966; Farhat et al. 2022).
struct TidalSpinConfiguration {
    bool enableTidalSpinEvolution = true;
    double earthMassKilograms = 5.9722e24;
    double moonMassKilograms = 7.342e22;
    double earthMomentOfInertiaKilogramMetersSquared = 8.034e37;
    double initialEarthMoonDistanceMeters = 4.0 * 6'371'000.0;
    double presentEarthMoonDistanceMeters = 3.844e8;
    double tidalCalibrationHorizonSeconds = chronology::planetGenerationEnd.epochSeconds;
    double presentSiderealAngularVelocityRadiansPerSecond = 7.2921159e-5;
};

} // namespace derivean::simulation::astronomy
