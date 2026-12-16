#include "SimulationTestSupport.hpp"

#include "astronomy/fn/GalacticSupernovaEphemeris.hpp"
#include "astronomy/fn/HadeanZodiacalDust.hpp"
#include "astronomy/fn/LunarEarthshine.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PeriodicCometEphemeris.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::test {

int runDeluxeNightSkyTests() {
    using namespace astronomy;
    using namespace math;
    int failureCount = 0;
    const double modernEpochSeconds = chronology::planetGenerationEnd.epochSeconds;

    // 1. Seed-driven Great Comet rarity (~15..25%), determinism, and multi-week Day-Time visibility.
    {
        int activeCount = 0;
        constexpr int totalSamples = 200;
        std::uint64_t sampleActiveSeed = 0U;
        double sampleActiveEpochSeconds = modernEpochSeconds;
        bool foundActive = false;
        bool foundInactive = false;

        for (int seedIndex = 0; seedIndex < 100; ++seedIndex) {
            auto configuration = makeInitialOrbitConfiguration();
            configuration.astronomySeed = static_cast<std::uint64_t>(seedIndex + 1);
            for (int epochOffset = 0; epochOffset < 2; ++epochOffset) {
                const double epochSeconds =
                    modernEpochSeconds - static_cast<double>(epochOffset) * periodicCometEpochDurationSeconds;
                const auto sky = evaluatePlanetSkyAstronomy(configuration, {epochSeconds, 0.0});
                const bool isActive = sky.solarSystem.periodicComet.activityIntensity > 0.0;
                if (isActive) {
                    ++activeCount;
                    if (!foundActive && sky.solarSystem.periodicComet.activityIntensity > 0.25) {
                        foundActive = true;
                        sampleActiveSeed = configuration.astronomySeed;
                        sampleActiveEpochSeconds = epochSeconds;
                    }
                } else {
                    foundInactive = true;
                }
            }
        }
        const double activeFraction = static_cast<double>(activeCount) / static_cast<double>(totalSamples);

        auto activeConfiguration = makeInitialOrbitConfiguration();
        activeConfiguration.astronomySeed = sampleActiveSeed;
        const auto replayFirst = evaluatePlanetSkyAstronomy(activeConfiguration, {sampleActiveEpochSeconds, 0.0});
        const auto replaySecond = evaluatePlanetSkyAstronomy(activeConfiguration, {sampleActiveEpochSeconds, 0.0});
        const bool replayExact =
            replayFirst.solarSystem.periodicComet.activityIntensity ==
                replaySecond.solarSystem.periodicComet.activityIntensity &&
            computeVectorLength(subtractVectors(replayFirst.solarSystem.periodicComet.geocentricDirectionUnit,
                                                replaySecond.solarSystem.periodicComet.geocentricDirectionUnit)) == 0.0;

        int visibleDays = 0;
        for (int dayIndex = 0; dayIndex < 65; ++dayIndex) {
            const double offsetSeconds = static_cast<double>(dayIndex) * chronology::secondsPerJulianDay;
            const auto daySky =
                evaluatePlanetSkyAstronomy(activeConfiguration, {sampleActiveEpochSeconds, offsetSeconds});
            if (daySky.solarSystem.periodicComet.activityIntensity > 0.05 &&
                daySky.solarSystem.periodicComet.apparentTailLengthRadians > 0.01) {
                ++visibleDays;
            }
        }
        const auto farFutureSky = evaluatePlanetSkyAstronomy(
            activeConfiguration, {sampleActiveEpochSeconds, 6.0 * chronology::secondsPerJulianYear});

        requireSimulationCondition(
            failureCount,
            foundActive && foundInactive && activeFraction >= 0.14 && activeFraction <= 0.26 && replayExact &&
                visibleDays >= 35 && farFutureSky.solarSystem.periodicComet.activityIntensity == 0.0,
            "Seed-driven Great Comet rarity (~15..25%), determinism, >=35-day visibility window, and distant fadeout");
    }

    // 2. Seed-driven Galactic Supernova rarity (~8..18%), Milky Way plane confinement (|b| < 7 deg), and outburst->SNR.
    {
        int activeSupernovae = 0;
        double maximumObservedLatitudeDegrees = 0.0;
        constexpr double radiansToDegrees = 180.0 / std::numbers::pi;
        constexpr int totalSupernovaRolls = 400;

        for (int seedIndex = 0; seedIndex < 200; ++seedIndex) {
            for (int epochIndex = 0; epochIndex < 2; ++epochIndex) {
                const double ageSeconds =
                    modernEpochSeconds - static_cast<double>(epochIndex) * galacticSupernovaEpochDurationSeconds;
                const auto supernova = evaluateGalacticSupernovaState(makeDoubleDouble(ageSeconds),
                                                                      static_cast<std::uint64_t>(seedIndex + 100));
                if (supernova.active) {
                    ++activeSupernovae;
                    const double latitudeDegrees =
                        std::abs(std::asin(std::clamp(supernova.galacticDirectionUnit.coordinateZ, -1.0, 1.0))) *
                        radiansToDegrees;
                    maximumObservedLatitudeDegrees = std::max(maximumObservedLatitudeDegrees, latitudeDegrees);
                }
            }
        }
        const double supernovaRate = static_cast<double>(activeSupernovae) / static_cast<double>(totalSupernovaRolls);

        const Vector3Double testDirection{0.96, 0.27, 0.05};
        const auto peakOutburst =
            evaluateGalacticSupernovaPhase(testDirection, 0.05, 1.2, 10.0 * chronology::secondsPerJulianDay);
        const auto transitionPhase =
            evaluateGalacticSupernovaPhase(testDirection, 0.05, 1.2, 125.0 * chronology::secondsPerJulianDay);
        const auto youngRemnant =
            evaluateGalacticSupernovaPhase(testDirection, 0.05, 1.2, 1'000.0 * chronology::secondsPerJulianYear);
        const auto oldRemnant =
            evaluateGalacticSupernovaPhase(testDirection, 0.05, 1.2, 10'000.0 * chronology::secondsPerJulianYear);
        const auto expiredRemnant =
            evaluateGalacticSupernovaPhase(testDirection, 0.05, 1.2, 20'000.0 * chronology::secondsPerJulianYear);
        const double youngRadiusDegrees = youngRemnant.remnantAngularRadiusRadians * radiansToDegrees;
        const double oldRadiusDegrees = oldRemnant.remnantAngularRadiusRadians * radiansToDegrees;

        requireSimulationCondition(
            failureCount,
            supernovaRate >= 0.07 && supernovaRate <= 0.18 && maximumObservedLatitudeDegrees < 7.0 &&
                peakOutburst.active && peakOutburst.outburstIntensity > 5.0 && peakOutburst.remnantIntensity == 0.0 &&
                transitionPhase.active && transitionPhase.outburstIntensity > 0.0 &&
                transitionPhase.remnantIntensity > 0.0 && youngRemnant.active &&
                youngRemnant.outburstIntensity == 0.0 && youngRemnant.remnantIntensity > 0.2 &&
                youngRadiusDegrees > 0.55 && youngRadiusDegrees < 1.25 && oldRadiusDegrees > youngRadiusDegrees &&
                oldRadiusDegrees <= 1.60 && !expiredRemnant.active,
            "Galactic Supernova rarity, |b| < 7 deg galactic-plane confinement, and continuous outburst->SNR ring");
    }

    // 3. Hadean protoplanetary zodiacal dust boost (0 Myr > 3.5x, 200 Myr ~= 1.0x).
    {
        const auto ageZero = evaluateHadeanZodiacalDust(0.0);
        const auto ageTwentyFive = evaluateHadeanZodiacalDust(25'000'000.0);
        const auto ageTwoHundred = evaluateHadeanZodiacalDust(200'000'000.0);
        const auto ageModern = evaluateHadeanZodiacalDust(chronology::planetGenerationYears);

        requireSimulationCondition(
            failureCount,
            ageZero.densityBoostMultiplier > 3.5 && ageZero.warmthFraction > 0.99 &&
                ageTwentyFive.densityBoostMultiplier < ageZero.densityBoostMultiplier &&
                ageTwentyFive.densityBoostMultiplier > ageTwoHundred.densityBoostMultiplier &&
                std::abs(ageTwoHundred.densityBoostMultiplier - 1.0) < 0.005 &&
                std::abs(ageModern.densityBoostMultiplier - 1.0) < 1.0e-9 && ageModern.warmthFraction < 1.0e-9,
            "Hadean protoplanetary zodiacal dust boost decays smoothly from 3.8x at 0 Myr to 1.0x by 200 Myr");
    }

    // 4. Physical Lunar Earthshine: Hadean 1600 K magma glow on lunar night, cool silver crescent, zero at Full Moon.
    {
        constexpr double earthRadiusMeters = 6'371'000.0;
        constexpr double hadeanLunarDistanceMeters = 4.0 * earthRadiusMeters;
        constexpr double modernLunarDistanceMeters = 384'400'000.0;

        const Vector3Double sunUnit{1.0, 0.0, 0.0};
        const Vector3Double crescentMoonUnit = normalizeVector({0.95, 0.31225, 0.0});
        const Vector3Double fullMoonUnit{-1.0, 0.0, 0.0};

        PlanetEarthshineState hadeanMagmaPlanet{};
        hadeanMagmaPlanet.globalMeanSurfaceTemperatureKelvin = 1600.0;
        hadeanMagmaPlanet.meanSurfaceBondAlbedo = 0.12;
        hadeanMagmaPlanet.meanSurfaceReflectanceRgb = {0.10, 0.09, 0.08};
        const auto hadeanNightEarthshine = evaluateLunarEarthshine(fullMoonUnit, sunUnit, earthRadiusMeters,
                                                                   hadeanLunarDistanceMeters, 0.0, hadeanMagmaPlanet);

        PlanetEarthshineState cooledRockyPlanet{};
        cooledRockyPlanet.globalMeanSurfaceTemperatureKelvin = 288.0;
        cooledRockyPlanet.meanSurfaceBondAlbedo = 0.14;
        cooledRockyPlanet.meanSurfaceReflectanceRgb = {0.14, 0.14, 0.15};
        const auto cooledCrescentEarthshine = evaluateLunarEarthshine(
            crescentMoonUnit, sunUnit, earthRadiusMeters, modernLunarDistanceMeters, 1.0, cooledRockyPlanet);
        const auto cooledFullMoonEarthshine = evaluateLunarEarthshine(
            fullMoonUnit, sunUnit, earthRadiusMeters, modernLunarDistanceMeters, 1.0, cooledRockyPlanet);

        PlanetEarthshineState oceanCloudPlanet = cooledRockyPlanet;
        oceanCloudPlanet.meanSurfaceBondAlbedo = 0.30;
        oceanCloudPlanet.meanSurfaceReflectanceRgb = {0.24, 0.30, 0.38};
        const auto oceanCrescentEarthshine = evaluateLunarEarthshine(crescentMoonUnit, sunUnit, earthRadiusMeters,
                                                                     modernLunarDistanceMeters, 1.0, oceanCloudPlanet);

        requireSimulationCondition(
            failureCount,
            hadeanNightEarthshine.strength > 0.03 && hadeanNightEarthshine.strength <= 0.065 &&
                hadeanNightEarthshine.colorLinearRgb.coordinateX >
                    hadeanNightEarthshine.colorLinearRgb.coordinateY * 1.4 &&
                hadeanNightEarthshine.colorLinearRgb.coordinateY >
                    hadeanNightEarthshine.colorLinearRgb.coordinateZ * 2.5 &&
                cooledCrescentEarthshine.strength > 0.002 && cooledCrescentEarthshine.strength < 0.015 &&
                cooledCrescentEarthshine.colorLinearRgb.coordinateZ >=
                    cooledCrescentEarthshine.colorLinearRgb.coordinateX &&
                oceanCrescentEarthshine.strength > cooledCrescentEarthshine.strength * 2.0 &&
                cooledFullMoonEarthshine.strength == 0.0,
            "Lunar Earthshine: Hadean 1600 K warm orange lunar-night glow, cool silver crescent, zero at Full Moon");
    }

    return failureCount;
}

} // namespace derivean::simulation::test
