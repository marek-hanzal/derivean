#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

[[nodiscard]] inline PlanetaryOrbitConfiguration makePostImpactOrbitConfiguration() noexcept {
    PlanetaryOrbitConfiguration configuration{};
    // Present mean tropical year in the fixed-equinox orbit. See Earth's Seasons in docs/credits.md.
    constexpr double tropicalYearSeconds = 365.2422 * chronology::secondsPerJulianDay;
    constexpr double revolutionRadians = 2.0 * std::numbers::pi;
    constexpr double decemberSolsticeRadians = -std::numbers::pi / 2.0;
    const double generationOrbitRemainderSeconds =
        std::fmod(chronology::planetGenerationEnd.epochSeconds, tropicalYearSeconds);
    configuration.solarMainSequenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds;
    configuration.tidalCalibrationHorizonSeconds = chronology::planetGenerationEnd.epochSeconds;
    configuration.orbitalPeriodSeconds = tropicalYearSeconds;
    configuration.initialOrbitalLongitudeRadians =
        decemberSolsticeRadians - revolutionRadians * (generationOrbitRemainderSeconds / tropicalYearSeconds);
    return configuration;
}

} // namespace derivean::simulation::astronomy
