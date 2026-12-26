#pragma once

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "solar-orbit/fn/EarthSolarOrbit.hpp"
#include "solar-orbit/fn/SolarOrbitGeometry.hpp"

#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::astronomy {

[[nodiscard]] inline PlanetaryOrbitConfiguration makeInitialOrbitConfiguration() noexcept {
    PlanetaryOrbitConfiguration configuration{};
    // Present mean tropical year measured from the equinox of date. See Earth's Seasons in docs/credits.md.
    constexpr double tropicalYearSeconds = 365.2422 * chronology::secondsPerJulianDay;
    constexpr double revolutionRadians = 2.0 * std::numbers::pi;
    constexpr double decemberSolsticeRadians = -std::numbers::pi / 2.0;
    const double generationOrbitRemainderSeconds =
        std::fmod(chronology::planetGenerationEnd.epochSeconds, tropicalYearSeconds);
    configuration.solarMainSequenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds;
    configuration.tidalCalibrationHorizonSeconds = chronology::planetGenerationEnd.epochSeconds;
    configuration.orbitalPeriodSeconds = tropicalYearSeconds;
    static const double meanLongitudeAtSolstice = meanSolarLongitude(decemberSolsticeRadians, earthSolarOrbit({}));
    configuration.initialMeanSolarLongitudeRadians =
        meanLongitudeAtSolstice - revolutionRadians * (generationOrbitRemainderSeconds / tropicalYearSeconds);

    // Calibrate the initial spin phase once so that the 4.568 Gyr generation boundary (21 Dec 0000 00:00:00 UTC)
    // aligns with mean solar midnight at the 0° Prime Meridian (+X facing away from the mean Sun).
    static const double calibratedInitialSpinPhaseRadians = [&]() noexcept -> double {
        const auto baseline = evaluatePlanetaryAstronomy(configuration, chronology::planetGenerationEnd);
        const DoubleDoubleValue normalizedDays =
            makeDoubleDoubleFromSum(baseline.elapsedMeanSolarDays.highPart, baseline.elapsedMeanSolarDays.lowPart);
        const double wholeDays = std::floor(normalizedDays.highPart);
        const DoubleDoubleValue fractionalDays =
            makeDoubleDoubleFromSum(normalizedDays.highPart - wholeDays, normalizedDays.lowPart);
        const DoubleDoubleValue shiftToMidnightDays = subtractDoubleDouble(makeDoubleDouble(0.5), fractionalDays);
        double spinPhaseRadians = toDoubleValue(
            wrapAngleToMinusPiPiDoubleDouble(multiplyDoubleDouble(shiftToMidnightDays, twoPiDoubleDouble)));

        PlanetaryOrbitConfiguration verifiedConfiguration = configuration;
        verifiedConfiguration.initialSpinPhaseRadians = spinPhaseRadians;
        auto verifiedState = evaluatePlanetaryAstronomy(verifiedConfiguration, chronology::planetGenerationEnd);
        for (int iteration = 0;
             iteration < 8 && computeMeanSolarCalendar(verifiedState.elapsedMeanSolarDays, 0.0).secondOfDay != 0;
             ++iteration) {
            spinPhaseRadians = std::nextafter(spinPhaseRadians, std::numeric_limits<double>::infinity());
            verifiedConfiguration.initialSpinPhaseRadians = spinPhaseRadians;
            verifiedState = evaluatePlanetaryAstronomy(verifiedConfiguration, chronology::planetGenerationEnd);
        }
        return spinPhaseRadians;
    }();
    configuration.initialSpinPhaseRadians = calibratedInitialSpinPhaseRadians;
    return configuration;
}

} // namespace derivean::simulation::astronomy
