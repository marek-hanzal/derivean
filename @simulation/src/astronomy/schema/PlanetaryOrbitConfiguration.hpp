#pragma once

#include "astronomy/solar/constant/ReferenceSolarConstant.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "solar-orbit/schema/SolarOrbitElements.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::astronomy {

// Reference Earth orbit, stellar luminosity evolution, axial obliquity, and continuous
// Earth-Moon tidal spin-down parameters (Darwin 1879; Goldreich & Soter 1966; Laskar et al. 2004;
// Gough 1981; Williams 1994; Kopp & Lean 2011; Farhat et al. 2022).
struct PlanetaryOrbitConfiguration {
    bool enableSolarInsolation = true;
    bool enableTidalSpinEvolution = true;

    // Present-day total solar irradiance at 1 AU [W/m^2] (Kopp & Lean 2011) and solar age [s] (Gough 1981),
    // derived from the single unified 4.568 billion Julian year planetary horizon.
    double presentSolarConstantWattsPerSquareMeter = referencePresentSolarConstantWattsPerSquareMeter;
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
    // Rounded JPL Earth mass and mean radius for the reference orbit only (docs/credits.md).
    double earthMassKilograms = 5.9722e24;
    double moonMassKilograms = 7.342e22;
    double earthMomentOfInertiaKilogramMetersSquared = 8.034e37;
    double initialEarthMoonDistanceMeters = 4.0 * 6'371'000.0;
    double presentEarthMoonDistanceMeters = 3.844e8;
    double tidalCalibrationHorizonSeconds = chronology::planetGenerationEnd.epochSeconds;
    double presentSiderealAngularVelocityRadiansPerSecond = 7.2921159e-5;

    // Deterministic world seed governing rare deep-time sky apparitions (Great Comets, Galactic Supernovae).
    std::uint64_t astronomySeed = 0U;
};

} // namespace derivean::simulation::astronomy
