// Cohesive astronomy, exact jump schedule, clock precision, and solar geometry fixtures (1602 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "time/type/SimulationClock.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/ComputeElevationHistogram.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <numeric>
#include <vector>

namespace derivean::simulation::test {

namespace {

int checkAstronomyCondition(bool condition, const char* description) {
    if (condition) {
        std::printf("PASS: %s\n", description);
        return 0;
    }
    std::fprintf(stderr, "FAIL: %s\n", description);
    return 1;
}

} // namespace

int runPlanetaryAstronomyAndCoriolisTests() {
    int failureCount = 0;
    constexpr double kSecondsPerSiderealYear = 365.25636 * 86400.0;
    constexpr double kGravitationalConstant = 6.67430e-11;
    constexpr double kTwoPi = 2.0 * std::numbers::pi;

    {
        const astronomy::PlanetaryOrbitConfiguration reference{};
        const auto young = astronomy::evaluatePlanetaryAstronomy(reference, 0.0);
        auto modernReference = reference;
        modernReference.initialEpochAgeSeconds = reference.tidalCalibrationHorizonSeconds;
        const auto modern = astronomy::evaluatePlanetaryAstronomy(modernReference, 0.0);
        const auto noon = astronomy::computeMeanSolarCalendar(young.elapsedMeanSolarDays);
        const auto easternTime = astronomy::computeMeanSolarCalendar(young.elapsedMeanSolarDays, 90.0);
        const auto westernTime = astronomy::computeMeanSolarCalendar(young.elapsedMeanSolarDays, -90.0);
        const auto midnight = astronomy::computeMeanSolarCalendar({0.5, 0.0});
        const auto deepBeforeMidnight = astronomy::computeMeanSolarCalendar({1'000'000'000'000.5, -0.5 / 86400.0});
        const auto deepAfterMidnight = astronomy::computeMeanSolarCalendar({1'000'000'000'000.5, 0.5 / 86400.0});
        failureCount += checkAstronomyCondition(young.solarDaySeconds > 5.1 * 3600 && young.solarDaySeconds < 5.3 * 3600 &&
            std::abs(modern.solarDaySeconds - 86400.0) < 1.0,
            "The same spin model gives a roughly 5.2 hour day after Theia and a 24 hour day at modern age");
        failureCount += checkAstronomyCondition(noon.dayNumber == 1 && noon.secondOfDay == 43200 &&
            easternTime.secondOfDay == 64800 && westernTime.secondOfDay == 21600 &&
            midnight.dayNumber == 2 && midnight.secondOfDay == 0 &&
            deepBeforeMidnight.dayNumber == 1'000'000'000'001 && deepBeforeMidnight.secondOfDay == 86399 &&
            deepAfterMidnight.dayNumber == 1'000'000'000'002 && deepAfterMidnight.secondOfDay == 0,
            "Post-impact calendar keeps Greenwich noon, east-positive longitude and midnight at a trillion days");
    }

    {
        const auto boundary = chronology::planetGenerationEnd;
        const auto before = time::advanceSimulationClock(boundary, -0.125);
        const auto overshoot = chronology::planPlanetAdvance(before, 10.0e9 * chronology::secondsPerJulianYear);
        const auto exactlyRemaining = chronology::planPlanetAdvance(before, 0.125);
        const auto firstDate = chronology::readPlanetCalendarDate(boundary);
        const auto justBeforeMidnight = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, chronology::secondsPerJulianDay - 0.001));
        const auto leapDay = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, 1165 * chronology::secondsPerJulianDay));
        const auto secondYear = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, 11 * chronology::secondsPerJulianDay));
        const auto fullCycle = chronology::readPlanetCalendarDate(
            time::advanceSimulationClock(boundary, 146097 * chronology::secondsPerJulianDay));
        const auto midnightCenturiesLater = time::advanceSimulationClock(boundary, 3 * 146097 * chronology::secondsPerJulianDay);
        const auto justBeforeThatMidnight = chronology::readPlanetCalendarDate(time::advanceSimulationClock(midnightCenturiesLater, -1.0e-6));
        failureCount += checkAstronomyCondition(overshoot && time::areSimulationClocksEqual(*overshoot, boundary) &&
            exactlyRemaining && time::areSimulationClocksEqual(*exactlyRemaining, boundary) &&
            !chronology::readPlanetCalendarDate(before) &&
            firstDate && firstDate->year == 0 && firstDate->month == 12 && firstDate->dayOfMonth == 21 && firstDate->secondOfDay == 0 &&
            justBeforeMidnight && justBeforeMidnight->dayOfMonth == 21 && justBeforeMidnight->secondOfDay == 86399 &&
            leapDay && leapDay->year == 4 && leapDay->month == 2 && leapDay->dayOfMonth == 29 &&
            secondYear && secondYear->year == 1 && secondYear->month == 1 && secondYear->dayOfMonth == 1 &&
            fullCycle && fullCycle->year == 400 && fullCycle->month == 12 && fullCycle->dayOfMonth == 21 &&
            justBeforeThatMidnight && justBeforeThatMidnight->year == 1200 && justBeforeThatMidnight->month == 12 &&
            justBeforeThatMidnight->dayOfMonth == 20 && justBeforeThatMidnight->secondOfDay == 86399 &&
            chronology::planPlanetAdvance(boundary, chronology::maximumLiveAdvanceSeconds) &&
            !chronology::planPlanetAdvance(boundary, chronology::maximumLiveAdvanceSeconds + 1.0),
            "Planet generation clamps to the exact split-clock boundary and enables a Gregorian calendar in year 0000");
        const auto gameOrbit = astronomy::makePostImpactOrbitConfiguration();
        const auto lateGeneration = time::makeSimulationClock(4.4e9 * chronology::secondsPerJulianYear);
        const auto generationGoal = chronology::planPlanetAdvance(lateGeneration, 10.0e9 * chronology::secondsPerJulianYear);
        const auto liveGoal = chronology::planPlanetAdvance(boundary, 64.125);
        const auto intermediate = chronology::nextPlanetAdvancePublication(boundary, *liveGoal);
        const auto final = chronology::nextPlanetAdvancePublication(intermediate, *liveGoal);
        failureCount += checkAstronomyCondition(generationGoal &&
            time::areSimulationClocksEqual(chronology::nextPlanetAdvancePublication(lateGeneration, *generationGoal), boundary) &&
            time::computeSimulationClockDifferenceSeconds(intermediate, boundary) == 60.0 &&
            time::computeSimulationClockDifferenceSeconds(final, intermediate) == 4.125,
            "Fast-forward publishes a regular intermediate sky and stops at the exact fractional endpoint");
        const auto boundarySky = astronomy::evaluatePlanetSkyAstronomy(gameOrbit, boundary);
        const auto priorSky = astronomy::evaluatePlanetSkyAstronomy(gameOrbit, before);
        const auto nextSky = astronomy::evaluatePlanetSkyAstronomy(gameOrbit, time::advanceSimulationClock(boundary, 0.125));
        failureCount += checkAstronomyCondition(
            std::abs(boundarySky.planet.earthMoonDistanceMeters - 384'400'000.0) < 0.01 &&
            std::abs(boundarySky.planet.solarDeclinationRadians + gameOrbit.axialObliquityRadians) < 1.0e-12 &&
            astronomy::evaluatePlanetaryAstronomy(gameOrbit,
                time::advanceSimulationClock(boundary, 182.0 * chronology::secondsPerJulianDay)).solarDeclinationRadians > 0.40 &&
            math::computeDotProduct(priorSky.planet.sunDirectionUnit, nextSky.planet.sunDirectionUnit) > 0.999999999 &&
            math::computeDotProduct(math::normalizeVector(priorSky.moon.earthCenteredPositionMeters),
                math::normalizeVector(nextSky.moon.earthCenteredPositionMeters)) > 0.999999999,
            "The generation boundary has solstice sunlight and continuous lunar and solar directions");
    }

    // #185: Constant rotation and zero obliquity give a signed, linear solar hour-angle sweep.
    {
        astronomy::PlanetaryOrbitConfiguration orbit{};
        orbit.enableTidalSpinEvolution = false;
        orbit.axialObliquityRadians = 0.0;
        orbit.orbitalPeriodSeconds = 86400.0;
        orbit.initialSpinPhaseRadians = 0.125;
        const double orbitalAngularSpeedRadiansPerSecond = kTwoPi / orbit.orbitalPeriodSeconds;
        const double solarDayDurationSeconds = 2.0 * orbit.orbitalPeriodSeconds;
        const double intervalSeconds = 2.25 * solarDayDurationSeconds;
        constexpr double angleToleranceRadians = 1.0e-12;
        bool passed = true;
        constexpr std::array directions{-1.0, 1.0};
        for (const double direction : directions) {
            orbit.presentSiderealAngularVelocityRadiansPerSecond =
                (1.0 + 0.5 * direction) * orbitalAngularSpeedRadiansPerSecond;
            const auto start = astronomy::evaluatePlanetaryAstronomy(orbit, 0.0);
            const auto end = astronomy::evaluatePlanetaryAstronomy(orbit, intervalSeconds);
            const auto arc = astronomy::computeSolarIntervalArcParameters(orbit, 0.0, intervalSeconds);
            const double expectedEndRadians = std::remainder(
                arc.startSubsolarWestRadians + arc.totalDeltaHourAngleRadians, kTwoPi
            );
            passed = passed &&
                std::abs(arc.totalDeltaHourAngleRadians - direction * 2.25 * kTwoPi) < angleToleranceRadians &&
                arc.fullSolarDayCount == 2.0 &&
                std::abs(arc.remainderDeltaHourAngleRadians - 0.25 * kTwoPi) < angleToleranceRadians &&
                std::abs(expectedEndRadians - end.wrappedSubsolarWestAngleRadians) < angleToleranceRadians &&
                std::abs(start.solarDaySeconds / solarDayDurationSeconds - 1.0) < 1.0e-12;
        }
        failureCount += checkAstronomyCondition(
            passed, "#185: both solar-day directions preserve the endpoint, elapsed duration, full days and remainder"
        );
    }

    // 1. Continuous Darwin-Goldreich-Soter / Farhat (2022) tidal spin-down & angular momentum conservation.
    {
        astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const auto yearZeroState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.0);
        const auto fiveHundredMillionYearsState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 500.0e6 * kSecondsPerSiderealYear);
        const auto twoPointFiveBillionYearsState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 2.5e9 * kSecondsPerSiderealYear);
        const auto presentState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 4.5e9 * kSecondsPerSiderealYear);

        const double totalMass = orbitConfiguration.earthMassKilograms + orbitConfiguration.moonMassKilograms;
        const double reducedMass =
            (orbitConfiguration.earthMassKilograms * orbitConfiguration.moonMassKilograms) / totalMass;
        auto computeTotalAngularMomentum = [&](const astronomy::PlanetaryAstronomyState& state) {
            return orbitConfiguration.earthMomentOfInertiaKilogramMetersSquared *
                       state.spinAngularVelocityRadiansPerSecond +
                   reducedMass * std::sqrt(kGravitationalConstant * totalMass * state.earthMoonDistanceMeters);
        };
        const double initialAngularMomentum = computeTotalAngularMomentum(yearZeroState);
        const double midEpochAngularMomentum = computeTotalAngularMomentum(fiveHundredMillionYearsState);
        const double presentAngularMomentum = computeTotalAngularMomentum(presentState);
        const double angularMomentumDrift =
            std::max(
                std::abs(midEpochAngularMomentum - initialAngularMomentum),
                std::abs(presentAngularMomentum - initialAngularMomentum)
            ) /
            initialAngularMomentum;

        const auto frameStepState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 1.0 / 60.0);
        const double numericInitialSpinRate = frameStepState.integratedSpinAngleRadians * 60.0;
        const double phaseDerivativeError =
            std::abs(numericInitialSpinRate - yearZeroState.spinAngularVelocityRadiansPerSecond) /
            yearZeroState.spinAngularVelocityRadiansPerSecond;

        astronomy::PlanetaryOrbitConfiguration shiftedConfiguration = orbitConfiguration;
        shiftedConfiguration.initialEpochAgeSeconds = 100.0e6 * kSecondsPerSiderealYear;
        const auto firstHundredMillionState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 100.0e6 * kSecondsPerSiderealYear);
        const auto secondHundredMillionState =
            astronomy::evaluatePlanetaryAstronomy(shiftedConfiguration, 100.0e6 * kSecondsPerSiderealYear);
        const auto fullTwoHundredMillionState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 200.0e6 * kSecondsPerSiderealYear);
        const double phaseSemigroupError =
            std::abs(
                (firstHundredMillionState.integratedSpinAngleRadians +
                 secondHundredMillionState.integratedSpinAngleRadians) -
                fullTwoHundredMillionState.integratedSpinAngleRadians
            ) /
            fullTwoHundredMillionState.integratedSpinAngleRadians;

        const double yearZeroDayHours = yearZeroState.solarDaySeconds / 3600.0;
        const double fiveHundredMillionDayHours = fiveHundredMillionYearsState.solarDaySeconds / 3600.0;
        const double twoPointFiveBillionDayHours = twoPointFiveBillionYearsState.solarDaySeconds / 3600.0;
        const double presentDayHours = presentState.solarDaySeconds / 3600.0;

        failureCount += checkAstronomyCondition(
            yearZeroDayHours > 4.5 && yearZeroDayHours < 6.0 &&
                yearZeroDayHours < fiveHundredMillionDayHours &&
                fiveHundredMillionDayHours < twoPointFiveBillionDayHours &&
                twoPointFiveBillionDayHours < presentDayHours &&
                std::abs(presentDayHours - 24.0) < 0.01 &&
                angularMomentumDrift < 1.0e-13 &&
                phaseDerivativeError < 1.0e-10 &&
                phaseSemigroupError < 1.0e-12,
            "Slice 3: Continuous tidal spin-down slows smoothly (~5.18 h -> 24.00 h) while conserving Earth-Moon L to < 1e-13"
        );
    }

    // 2. Gough (1981) Faint Young Sun, Berger (1978) axial obliquity solstices/equinoxes & East-to-West Sun motion.
    {
        astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const auto hadeanState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.0);
        const auto modernState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, orbitConfiguration.solarMainSequenceAgeSeconds);
        const auto springEquinoxState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.0);
        const auto juneSolsticeState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.25 * orbitConfiguration.orbitalPeriodSeconds);
        const auto autumnEquinoxState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.5 * orbitConfiguration.orbitalPeriodSeconds);
        const auto decemberSolsticeState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.75 * orbitConfiguration.orbitalPeriodSeconds);

        const math::Vector3Double northPoleNormal{0.0, 1.0, 0.0};
        const math::Vector3Double southPoleNormal{0.0, -1.0, 0.0};
        const double expectedSineObliquity = std::sin(orbitConfiguration.axialObliquityRadians);
        const double northPoleJuneCosineZenith =
            math::computeDotProduct(northPoleNormal, juneSolsticeState.sunDirectionUnit);
        const double southPoleJuneCosineZenith =
            math::computeDotProduct(southPoleNormal, juneSolsticeState.sunDirectionUnit);

        const auto quarterDayState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.25 * hadeanState.solarDaySeconds);
        failureCount += checkAstronomyCondition(
            std::abs(hadeanState.solarConstantWattsPerSquareMeter - 1361.0 / 1.4) < 0.1 &&
                std::abs(modernState.solarConstantWattsPerSquareMeter - 1361.0) < 0.1 &&
                std::abs(springEquinoxState.solarDeclinationRadians) < 1.0e-12 &&
                std::abs(autumnEquinoxState.solarDeclinationRadians) < 1.0e-12 &&
                std::abs(juneSolsticeState.solarDeclinationRadians - orbitConfiguration.axialObliquityRadians) < 1.0e-9 &&
                std::abs(decemberSolsticeState.solarDeclinationRadians + orbitConfiguration.axialObliquityRadians) < 1.0e-9 &&
                std::abs(northPoleJuneCosineZenith - expectedSineObliquity) < 1.0e-12 &&
                std::abs(southPoleJuneCosineZenith + expectedSineObliquity) < 1.0e-12 &&
                quarterDayState.sunDirectionUnit.coordinateZ > 0.9,
            "Slice 3: Faint Young Sun (~972 -> 1361 W/m^2), solstice/equinox axial obliquity geometry, and East-to-West Sun motion"
        );
    }

    // 3. Right ascension & octant day/night terminator geometry (#82).
    {
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const double octantTimeSeconds = orbitConfiguration.orbitalPeriodSeconds * 0.125;
        const astronomy::PlanetaryAstronomyState octantState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, octantTimeSeconds);

        const double expectedOrbitalLongitude = std::numbers::pi * 0.25;
        const double expectedDeclination =
            std::asin(std::sin(orbitConfiguration.axialObliquityRadians) * std::sin(expectedOrbitalLongitude));
        const double expectedRightAscension = std::atan2(
            std::cos(orbitConfiguration.axialObliquityRadians) * std::sin(expectedOrbitalLongitude),
            std::cos(expectedOrbitalLongitude)
        );
        const double expectedSubsolarWest =
            orbitConfiguration.initialSpinPhaseRadians + octantState.integratedSpinAngleRadians - expectedRightAscension;
        const math::Vector3Double expectedSunDirection = math::normalizeVector(math::Vector3Double{
            std::cos(expectedDeclination) * std::cos(expectedSubsolarWest),
            std::sin(expectedDeclination),
            std::cos(expectedDeclination) * std::sin(expectedSubsolarWest),
        });
        const double angularErrorRadians = std::acos(
            std::clamp(math::computeDotProduct(octantState.sunDirectionUnit, expectedSunDirection), -1.0, 1.0)
        );

        const double probeLongitudeEastRadians = 124.916941 * (std::numbers::pi / 180.0);
        const math::Vector3Double equatorialProbe{
            std::cos(probeLongitudeEastRadians), 0.0, -std::sin(probeLongitudeEastRadians)
        };
        const double solarAltitudeDegrees =
            std::asin(std::clamp(math::computeDotProduct(equatorialProbe, octantState.sunDirectionUnit), -1.0, 1.0)) *
            (180.0 / std::numbers::pi);

        astronomy::PlanetaryOrbitConfiguration zeroTiltConfiguration = orbitConfiguration;
        zeroTiltConfiguration.axialObliquityRadians = 0.0;
        const astronomy::PlanetaryAstronomyState zeroTiltState =
            astronomy::evaluatePlanetaryAstronomy(zeroTiltConfiguration, octantTimeSeconds);
        const double zeroTiltSubsolarWest =
            zeroTiltConfiguration.initialSpinPhaseRadians + zeroTiltState.integratedSpinAngleRadians -
            expectedOrbitalLongitude;
        const math::Vector3Double expectedZeroTiltSun{std::cos(zeroTiltSubsolarWest), 0.0, std::sin(zeroTiltSubsolarWest)};
        const double zeroTiltErrorRadians = std::acos(
            std::clamp(math::computeDotProduct(zeroTiltState.sunDirectionUnit, expectedZeroTiltSun), -1.0, 1.0)
        );

        failureCount += checkAstronomyCondition(
            angularErrorRadians < 1.0e-12 &&
                std::abs(octantState.solarDeclinationRadians - expectedDeclination) < 1.0e-12 &&
                solarAltitudeDegrees > 1.15 && solarAltitudeDegrees < 1.22 &&
                zeroTiltErrorRadians < 1.0e-12,
            "#82: Tilted-orbit right ascension places octant subsolar longitude & 124.917E horizon crossing accurately"
        );
    }

    // 4. Canonical macro-step quantum decomposition and GPU solar-arc uniform parameter invariants (#79, #80).
    {
        constexpr double kCanonicalMonthSeconds = 2629800.0;
        constexpr double kFullDaySeconds = 86400.0;
        constexpr double kQuarterDaySeconds = 21600.0;
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};

        const bool macroQuantaValid =
            astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 0.0) == 0.0 &&
            astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, -10.0) == 0.0 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 300.0) - 300.0) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 301.0) - 301.0) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, kQuarterDaySeconds) - kQuarterDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, kFullDaySeconds) - kQuarterDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 10.0 * kFullDaySeconds) - kFullDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0, 365.25 * kFullDaySeconds) - kCanonicalMonthSeconds) < 1.0e-12;

        astronomy::PlanetaryOrbitConfiguration disabledSolarConfiguration = orbitConfiguration;
        disabledSolarConfiguration.enableSolarInsolation = false;
        const auto disabledArc = astronomy::computeSolarIntervalArcParameters(disabledSolarConfiguration, 0.0, 3600.0);
        const auto zeroDeltaArc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, 0.0);

        const auto arc300 = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, 300.0);
        const auto arc301 = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, 301.0);
        const double ratioTotalHourAngle = arc301.totalDeltaHourAngleRadians / arc300.totalDeltaHourAngleRadians;
        const double ratioOrbitalLongitude = arc301.deltaOrbitalLongitudeRadians / arc300.deltaOrbitalLongitudeRadians;
        const bool continuousAcross300Seconds =
            std::abs(ratioTotalHourAngle - (301.0 / 300.0)) < 1.0e-6 &&
            std::abs(ratioOrbitalLongitude - (301.0 / 300.0)) < 1.0e-12;

        // Decomposition identity across 60 Hz through multi-orbit spans.
        const double probeDurationsSeconds[] = {
            1.0 / 60.0, 300.0, kQuarterDaySeconds, kFullDaySeconds, kCanonicalMonthSeconds, 1.5 * orbitConfiguration.orbitalPeriodSeconds
        };
        bool decompositionValid = true;
        for (double durationSeconds : probeDurationsSeconds) {
            const auto arc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 12345.0, durationSeconds);
            const double reconstructedTotal = arc.fullSolarDayCount * kTwoPi + arc.remainderDeltaHourAngleRadians;
            const bool wrappedBoundsValid =
                arc.startOrbitalLongitudeRadians > -std::numbers::pi &&
                arc.startOrbitalLongitudeRadians <= std::numbers::pi &&
                arc.startSubsolarWestRadians > -std::numbers::pi &&
                arc.startSubsolarWestRadians <= std::numbers::pi;
            if (!wrappedBoundsValid ||
                arc.remainderDeltaHourAngleRadians < 0.0 ||
                arc.remainderDeltaHourAngleRadians >= kTwoPi ||
                std::abs(reconstructedTotal - arc.totalDeltaHourAngleRadians) > 1.0e-10) {
                decompositionValid = false;
            }
        }

        // Additivity of orbital longitude & total hour-angle sweep across sub-intervals (1d = 288x300s, 1 month = 30x1d + rem).
        const auto fullDayArc = astronomy::computeSolarIntervalArcParameters(orbitConfiguration, 0.0, kFullDaySeconds);
        double splitDayDeltaHourAngleSum = 0.0;
        double splitDayDeltaLongitudeSum = 0.0;
        for (int intervalIndex = 0; intervalIndex < 288; ++intervalIndex) {
            const auto sliceArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration, static_cast<double>(intervalIndex) * 300.0, 300.0
            );
            splitDayDeltaHourAngleSum += sliceArc.totalDeltaHourAngleRadians;
            splitDayDeltaLongitudeSum += sliceArc.deltaOrbitalLongitudeRadians;
        }
        const double dayAdditivityError = std::max(
            std::abs(splitDayDeltaHourAngleSum - fullDayArc.totalDeltaHourAngleRadians) / fullDayArc.totalDeltaHourAngleRadians,
            std::abs(splitDayDeltaLongitudeSum - fullDayArc.deltaOrbitalLongitudeRadians) / fullDayArc.deltaOrbitalLongitudeRadians
        );

        // Equinox-centered monthly arc parameters (#79) & 4.5 Gyr FP64 cancellation-free 60 Hz sweep.
        astronomy::PlanetaryOrbitConfiguration springEquinoxConfiguration = orbitConfiguration;
        const double halfMonthLongitudeRadians =
            std::numbers::pi * kCanonicalMonthSeconds / springEquinoxConfiguration.orbitalPeriodSeconds;
        springEquinoxConfiguration.initialOrbitalLongitudeRadians = -halfMonthLongitudeRadians;
        const auto equinoxMonthArc =
            astronomy::computeSolarIntervalArcParameters(springEquinoxConfiguration, 0.0, kCanonicalMonthSeconds);
        double splitMonthDeltaHourAngleSum = 0.0;
        double splitMonthDeltaLongitudeSum = 0.0;
        for (int dayIndex = 0; dayIndex < 30; ++dayIndex) {
            const auto daySlice = astronomy::computeSolarIntervalArcParameters(
                springEquinoxConfiguration, static_cast<double>(dayIndex) * kFullDaySeconds, kFullDaySeconds
            );
            splitMonthDeltaHourAngleSum += daySlice.totalDeltaHourAngleRadians;
            splitMonthDeltaLongitudeSum += daySlice.deltaOrbitalLongitudeRadians;
        }
        const double remainderMonthSeconds = kCanonicalMonthSeconds - 30.0 * kFullDaySeconds;
        const auto finalSlice = astronomy::computeSolarIntervalArcParameters(
            springEquinoxConfiguration, 30.0 * kFullDaySeconds, remainderMonthSeconds
        );
        splitMonthDeltaHourAngleSum += finalSlice.totalDeltaHourAngleRadians;
        splitMonthDeltaLongitudeSum += finalSlice.deltaOrbitalLongitudeRadians;
        const double monthAdditivityError = std::max(
            std::abs(splitMonthDeltaHourAngleSum - equinoxMonthArc.totalDeltaHourAngleRadians) /
                equinoxMonthArc.totalDeltaHourAngleRadians,
            std::abs(splitMonthDeltaLongitudeSum - equinoxMonthArc.deltaOrbitalLongitudeRadians) /
                equinoxMonthArc.deltaOrbitalLongitudeRadians
        );

        const double lateEpochSeconds = 4.5e9 * kSecondsPerSiderealYear;
        const auto lateFrameArc =
            astronomy::computeSolarIntervalArcParameters(orbitConfiguration, lateEpochSeconds, 1.0 / 60.0);
        const auto lateInstantState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, lateEpochSeconds);
        const double expectedLateFrameHourAngle = (kTwoPi / lateInstantState.solarDaySeconds) * (1.0 / 60.0);
        const double lateFrameRelativeError =
            std::abs(lateFrameArc.totalDeltaHourAngleRadians - expectedLateFrameHourAngle) / expectedLateFrameHourAngle;

        failureCount += checkAstronomyCondition(
            macroQuantaValid &&
                disabledArc.solarConstantWattsPerSquareMeter == 0.0 &&
                disabledArc.totalDeltaHourAngleRadians == 0.0 &&
                zeroDeltaArc.solarConstantWattsPerSquareMeter == 0.0 &&
                continuousAcross300Seconds &&
                decompositionValid &&
                dayAdditivityError < 1.0e-11 &&
                monthAdditivityError < 1.0e-11 &&
                std::abs(equinoxMonthArc.startOrbitalLongitudeRadians + halfMonthLongitudeRadians) < 1.0e-12 &&
                std::abs(equinoxMonthArc.deltaOrbitalLongitudeRadians - 2.0 * halfMonthLongitudeRadians) < 1.0e-12 &&
                std::abs(equinoxMonthArc.midpointDeclinationRadians) < 1.0e-12 &&
                std::abs(equinoxMonthArc.sineAxialObliquity - std::sin(orbitConfiguration.axialObliquityRadians)) < 1.0e-12 &&
                lateFrameRelativeError < 0.01,
            "#79/#80: Canonical macro quanta and computeSolarIntervalArcParameters satisfy continuity, additivity, equinox geometry, and 4.5 Gyr precision"
        );
    }

    // 5. Canonical jumps retain the epoch quanta and drain any remainder to the target.
    {
        constexpr double kCanonicalMonthSeconds = 2629800.0;
        constexpr double kCanonicalJulianYearSeconds = 12.0 * kCanonicalMonthSeconds;
        constexpr double kCanonicalCenturySeconds = 100.0 * kCanonicalJulianYearSeconds;
        constexpr double kCanonicalMillenniumSeconds = 1000.0 * kCanonicalJulianYearSeconds;
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};

        auto traceDiscreteStepSequence = [&](double totalDurationSeconds, double startElapsedSeconds = 0.0) {
            std::vector<double> stepSizesSeconds;
            double elapsedSeconds = startElapsedSeconds;
            double remainingSeconds = totalDurationSeconds;
            while (remainingSeconds > 1.0e-6) {
                const double stepSeconds = astronomy::computeCanonicalMacroStepQuantumSeconds(
                    orbitConfiguration, elapsedSeconds, remainingSeconds
                );
                if (stepSeconds <= 0.0) {
                    stepSizesSeconds.clear();
                    return stepSizesSeconds;
                }
                stepSizesSeconds.push_back(stepSeconds);
                elapsedSeconds += stepSeconds;
                remainingSeconds -= stepSeconds;
            }
            return stepSizesSeconds;
        };

        const std::vector<double> steps100Years = traceDiscreteStepSequence(100.0 * kCanonicalJulianYearSeconds);
        const std::vector<double> steps1Kiloyear = traceDiscreteStepSequence(1000.0 * kCanonicalJulianYearSeconds);
        const std::vector<double> steps100Kiloyears = traceDiscreteStepSequence(100000.0 * kCanonicalJulianYearSeconds);
        const std::vector<double> steps1Megayear = traceDiscreteStepSequence(1000000.0 * kCanonicalJulianYearSeconds);

        const auto stepsDeepCentury = traceDiscreteStepSequence(kCanonicalCenturySeconds, 11000.0 * kCanonicalJulianYearSeconds);
        const auto stepsAcrossDeepBoundary = traceDiscreteStepSequence(
            1101.0 * kCanonicalJulianYearSeconds, 9999.0 * kCanonicalJulianYearSeconds
        );
        const auto stepsAcrossCenturyBoundary = traceDiscreteStepSequence(
            kCanonicalCenturySeconds, kCanonicalCenturySeconds - 1000.0
        );

        // Verify exact solar longitude & hour-angle additivity across 10 x 1ky vs 1 x 10ky.
        const auto singleTenKiloyearArc = astronomy::computeSolarIntervalArcParameters(
            orbitConfiguration, 0.0, 10.0 * kCanonicalMillenniumSeconds
        );
        double splitTenKiloyearHourAngleSum = 0.0;
        double splitTenKiloyearLongitudeSum = 0.0;
        for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
            const auto millenniumArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration,
                static_cast<double>(stepIndex) * kCanonicalMillenniumSeconds,
                kCanonicalMillenniumSeconds
            );
            splitTenKiloyearHourAngleSum += millenniumArc.totalDeltaHourAngleRadians;
            splitTenKiloyearLongitudeSum += millenniumArc.deltaOrbitalLongitudeRadians;
        }
        const double geologicalAdditivityError = std::max(
            std::abs(splitTenKiloyearHourAngleSum - singleTenKiloyearArc.totalDeltaHourAngleRadians) /
                singleTenKiloyearArc.totalDeltaHourAngleRadians,
            std::abs(splitTenKiloyearLongitudeSum - singleTenKiloyearArc.deltaOrbitalLongitudeRadians) /
                singleTenKiloyearArc.deltaOrbitalLongitudeRadians
        );

        failureCount += checkAstronomyCondition(
            steps100Years.size() == 1200U &&
                steps1Kiloyear.size() == 1209U &&
                steps100Kiloyears.size() == 1389U &&
                steps1Megayear.size() == 2289U &&
                stepsDeepCentury == std::vector<double>{kCanonicalCenturySeconds} &&
                stepsAcrossDeepBoundary == std::vector<double>{
                    kCanonicalJulianYearSeconds, kCanonicalMillenniumSeconds, kCanonicalCenturySeconds
                } &&
                !stepsAcrossCenturyBoundary.empty() &&
                stepsAcrossCenturyBoundary.front() == 1000.0 &&
                *std::max_element(stepsAcrossCenturyBoundary.begin(), stepsAcrossCenturyBoundary.end()) ==
                    kCanonicalMonthSeconds &&
                std::accumulate(stepsAcrossCenturyBoundary.begin(), stepsAcrossCenturyBoundary.end(), 0.0) ==
                    kCanonicalCenturySeconds &&
                geologicalAdditivityError < 1.0e-11,
            "#196: Exact jump targets across epochs and 10ky solar arc additivity"
        );
    }

    // 6. Slice 4.4 (#97): Area-weighted hypsometric elevation histogram & quantile summary invariants.
    {
        // Bimodal synthetic basin (-2000 m, 70% area) + highland (+4000 m, 30% area).
        const std::array<double, 4> bimodalElevations = {-2000.0, -2000.0, 4000.0, 4000.0};
        const std::array<double, 4> bimodalAreas = {35.0, 35.0, 15.0, 15.0};
        const planet::ElevationHistogram bimodalHistogram =
            planet::computeAreaWeightedElevationHistogram(bimodalElevations, bimodalAreas);
        const double expectedMeanElevation = 0.70 * (-2000.0) + 0.30 * 4000.0;
        double manualBinSum = 0.0;
        for (double fraction : bimodalHistogram.binAreaFractions) {
            manualBinSum += fraction;
        }

        // Flat constant elevation field must still sum to 1.0 without NaN or division by zero.
        const std::array<double, 3> flatElevations = {125.0, 125.0, 125.0};
        const std::array<double, 3> flatAreas = {10.0, 20.0, 30.0};
        const planet::ElevationHistogram flatHistogram =
            planet::computeAreaWeightedElevationHistogram(flatElevations, flatAreas);

        failureCount += checkAstronomyCondition(
            std::abs(bimodalHistogram.totalSurfaceAreaFraction - 1.0) < 1.0e-12 &&
                std::abs(manualBinSum - 1.0) < 1.0e-12 &&
                std::abs(bimodalHistogram.minimumElevationMeters - (-2000.0)) < 1.0e-12 &&
                std::abs(bimodalHistogram.maximumElevationMeters - 4000.0) < 1.0e-12 &&
                std::abs(bimodalHistogram.meanElevationMeters - expectedMeanElevation) < 1.0e-12 &&
                std::abs(bimodalHistogram.percentile10ElevationMeters - (-2000.0)) < 1.0e-12 &&
                std::abs(bimodalHistogram.percentile50ElevationMeters - (-2000.0)) < 1.0e-12 &&
                std::abs(bimodalHistogram.percentile90ElevationMeters - 4000.0) < 1.0e-12 &&
                std::abs(bimodalHistogram.binAreaFractions[0] - 0.70) < 1.0e-12 &&
                std::abs(bimodalHistogram.binAreaFractions[planet::kElevationHistogramBinCount - 1U] - 0.30) < 1.0e-12 &&
                std::abs(flatHistogram.totalSurfaceAreaFraction - 1.0) < 1.0e-12 &&
                std::abs(flatHistogram.meanElevationMeters - 125.0) < 1.0e-12,
            "#97: Area-weighted elevation histogram conserves 100% area fraction and matches exact bimodal/flat quantiles"
        );
    }

    // 7. Issue #139: Tidal rotation integral quadratic Taylor coefficient (-2/169), branch-boundary continuity, and analytic agreement.
    {
        const astronomy::PlanetaryOrbitConfiguration baseConfiguration{};
        const double normalizedInitialDistance =
            baseConfiguration.initialEarthMoonDistanceMeters / baseConfiguration.presentEarthMoonDistanceMeters;
        const double normalizedDistancePowerZero = std::pow(normalizedInitialDistance, 6.5);
        const double normalizedDistancePowerRatePerSecond =
            (1.0 - normalizedDistancePowerZero) / baseConfiguration.tidalCalibrationHorizonSeconds;
        const double totalMass = baseConfiguration.earthMassKilograms + baseConfiguration.moonMassKilograms;
        const double reducedMass =
            (baseConfiguration.earthMassKilograms * baseConfiguration.moonMassKilograms) / totalMass;
        const double orbitalAngularMomentumScale =
            (reducedMass * std::sqrt(kGravitationalConstant * totalMass * baseConfiguration.presentEarthMoonDistanceMeters)) /
            baseConfiguration.earthMomentOfInertiaKilogramMetersSquared;

        // 4-point Gauss-Legendre nodes and weights on [-1, 1] (Abramowitz & Stegun 1964, Table 25.4).
        const double radicalSixFifths = std::sqrt(6.0 / 5.0);
        const double outerQuadratureNode = std::sqrt((3.0 + 2.0 * radicalSixFifths) / 7.0);
        const double innerQuadratureNode = std::sqrt((3.0 - 2.0 * radicalSixFifths) / 7.0);
        const double outerQuadratureWeight = (18.0 - std::sqrt(30.0)) / 36.0;
        const double innerQuadratureWeight = (18.0 + std::sqrt(30.0)) / 36.0;
        const std::array<double, 4> quadratureNodes = {
            -outerQuadratureNode,
            -innerQuadratureNode,
            innerQuadratureNode,
            outerQuadratureNode,
        };
        const std::array<double, 4> quadratureWeights = {
            outerQuadratureWeight,
            innerQuadratureWeight,
            innerQuadratureWeight,
            outerQuadratureWeight,
        };

        auto evaluateQuadratureSpinPhaseRadians =
            [&](const astronomy::PlanetaryOrbitConfiguration& epochConfiguration, double durationSeconds, int panelCount) {
                const double panelDurationSeconds = durationSeconds / static_cast<double>(panelCount);
                double accumulatedSpinPhaseRadians = 0.0;
                for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
                    const double panelStartSeconds = static_cast<double>(panelIndex) * panelDurationSeconds;
                    double panelMeanAngularVelocityRadiansPerSecond = 0.0;
                    for (std::size_t nodeIndex = 0U; nodeIndex < quadratureNodes.size(); ++nodeIndex) {
                        const double sampleElapsedSeconds =
                            panelStartSeconds + 0.5 * panelDurationSeconds * (quadratureNodes[nodeIndex] + 1.0);
                        const auto sampleState =
                            astronomy::evaluatePlanetaryAstronomy(epochConfiguration, sampleElapsedSeconds);
                        panelMeanAngularVelocityRadiansPerSecond +=
                            0.5 * quadratureWeights[nodeIndex] * sampleState.spinAngularVelocityRadiansPerSecond;
                    }
                    accumulatedSpinPhaseRadians += panelDurationSeconds * panelMeanAngularVelocityRadiansPerSecond;
                }
                return accumulatedSpinPhaseRadians;
            };

        const std::array<double, 2> probeInitialAgesSeconds = {
            0.0,
            baseConfiguration.tidalCalibrationHorizonSeconds,
        };
        const std::array<double, 9> probeRelativeProgressValues = {
            1.0e-8,
            1.0e-6,
            0.999e-5,
            1.001e-5,
            1.0e-4,
            1.0e-2,
            0.499,
            0.501,
            1.0,
        };
        const std::array<double, 2> branchBoundaries = {1.0e-5, 0.5};

        double maximumQuadratureRelativeError = 0.0;
        double maximumBoundaryContinuityError = 0.0;
        double maximumBoundarySemigroupError = 0.0;
        double presentTaylorBoundaryAbsoluteJumpRadians = 0.0;

        for (double initialAgeSeconds : probeInitialAgesSeconds) {
            astronomy::PlanetaryOrbitConfiguration epochConfiguration = baseConfiguration;
            epochConfiguration.initialEpochAgeSeconds = initialAgeSeconds;
            const double normalizedDistancePowerStart =
                normalizedDistancePowerZero + normalizedDistancePowerRatePerSecond * initialAgeSeconds;

            for (double targetRelativeProgress : probeRelativeProgressValues) {
                const double stepDurationSeconds =
                    (targetRelativeProgress * normalizedDistancePowerStart) / normalizedDistancePowerRatePerSecond;
                const auto evaluatedState =
                    astronomy::evaluatePlanetaryAstronomy(epochConfiguration, stepDurationSeconds);
                const int panelCount = (targetRelativeProgress > 0.05) ? 16 : 1;
                const double referenceSpinPhaseRadians =
                    evaluateQuadratureSpinPhaseRadians(epochConfiguration, stepDurationSeconds, panelCount);
                const double relativeSpinPhaseError =
                    std::abs(evaluatedState.integratedSpinAngleRadians - referenceSpinPhaseRadians) /
                    referenceSpinPhaseRadians;
                maximumQuadratureRelativeError = std::max(maximumQuadratureRelativeError, relativeSpinPhaseError);
            }

            // Direct continuity and semigroup additivity across EVERY branch boundary (|x| = 1e-5 and |x| = 0.5).
            for (double boundaryRelativeProgress : branchBoundaries) {
                const int boundaryPanelCount = (boundaryRelativeProgress > 0.05) ? 16 : 1;
                const double belowBoundaryDurationSeconds =
                    (boundaryRelativeProgress * (1.0 - 1.0e-9) * normalizedDistancePowerStart) /
                    normalizedDistancePowerRatePerSecond;
                const double aboveBoundaryDurationSeconds =
                    (boundaryRelativeProgress * (1.0 + 1.0e-9) * normalizedDistancePowerStart) /
                    normalizedDistancePowerRatePerSecond;
                const auto belowBoundaryState =
                    astronomy::evaluatePlanetaryAstronomy(epochConfiguration, belowBoundaryDurationSeconds);
                const auto aboveBoundaryState =
                    astronomy::evaluatePlanetaryAstronomy(epochConfiguration, aboveBoundaryDurationSeconds);
                const double belowBoundaryMeanRate =
                    belowBoundaryState.integratedSpinAngleRadians / belowBoundaryDurationSeconds;
                const double aboveBoundaryMeanRate =
                    aboveBoundaryState.integratedSpinAngleRadians / aboveBoundaryDurationSeconds;
                const double expectedBelowPhaseRadians = evaluateQuadratureSpinPhaseRadians(
                    epochConfiguration, belowBoundaryDurationSeconds, boundaryPanelCount
                );
                const double expectedAbovePhaseRadians = evaluateQuadratureSpinPhaseRadians(
                    epochConfiguration, aboveBoundaryDurationSeconds, boundaryPanelCount
                );
                const double expectedBelowReferenceRate = expectedBelowPhaseRadians / belowBoundaryDurationSeconds;
                const double expectedAboveReferenceRate = expectedAbovePhaseRadians / aboveBoundaryDurationSeconds;
                const double boundaryContinuityError =
                    std::abs((aboveBoundaryMeanRate - belowBoundaryMeanRate) -
                             (expectedAboveReferenceRate - expectedBelowReferenceRate)) /
                    expectedBelowReferenceRate;
                maximumBoundaryContinuityError = std::max(maximumBoundaryContinuityError, boundaryContinuityError);

                if (initialAgeSeconds == baseConfiguration.tidalCalibrationHorizonSeconds &&
                    boundaryRelativeProgress == 1.0e-5) {
                    presentTaylorBoundaryAbsoluteJumpRadians = std::abs(
                        (aboveBoundaryState.integratedSpinAngleRadians - belowBoundaryState.integratedSpinAngleRadians) -
                        (expectedAbovePhaseRadians - expectedBelowPhaseRadians)
                    );
                }

                // Semigroup additivity crossing the branch boundary: one span at 1.2 * boundary == two half-steps at 0.6 * boundary.
                const double spanningDurationSeconds =
                    (1.2 * boundaryRelativeProgress * normalizedDistancePowerStart) /
                    normalizedDistancePowerRatePerSecond;
                const double halfSpanDurationSeconds = 0.5 * spanningDurationSeconds;
                astronomy::PlanetaryOrbitConfiguration midpointConfiguration = epochConfiguration;
                midpointConfiguration.initialEpochAgeSeconds = initialAgeSeconds + halfSpanDurationSeconds;
                const auto firstHalfState =
                    astronomy::evaluatePlanetaryAstronomy(epochConfiguration, halfSpanDurationSeconds);
                const auto secondHalfState =
                    astronomy::evaluatePlanetaryAstronomy(midpointConfiguration, halfSpanDurationSeconds);
                const auto fullSpanState =
                    astronomy::evaluatePlanetaryAstronomy(epochConfiguration, spanningDurationSeconds);
                const double boundarySemigroupError =
                    std::abs((firstHalfState.integratedSpinAngleRadians + secondHalfState.integratedSpinAngleRadians) -
                             fullSpanState.integratedSpinAngleRadians) /
                    fullSpanState.integratedSpinAngleRadians;
                maximumBoundarySemigroupError = std::max(maximumBoundarySemigroupError, boundarySemigroupError);
            }
        }

        // Large multi-epoch steps (x >> 1) against the direct closed-form antiderivative without cancellation.
        const std::array<double, 2> largeSpanDurationsSeconds = {
            100.0e6 * kSecondsPerSiderealYear,
            baseConfiguration.tidalCalibrationHorizonSeconds,
        };
        double maximumLargeSpanRelativeError = 0.0;
        for (double largeSpanDurationSeconds : largeSpanDurationsSeconds) {
            const auto evaluatedLargeState =
                astronomy::evaluatePlanetaryAstronomy(baseConfiguration, largeSpanDurationSeconds);
            const double normalizedDistancePowerEnd =
                normalizedDistancePowerZero + normalizedDistancePowerRatePerSecond * largeSpanDurationSeconds;
            const double analyticIntegral =
                (13.0 / (14.0 * normalizedDistancePowerRatePerSecond)) *
                (std::pow(normalizedDistancePowerEnd, 14.0 / 13.0) -
                 std::pow(normalizedDistancePowerZero, 14.0 / 13.0));
            const double analyticSpinPhaseRadians =
                (baseConfiguration.presentSiderealAngularVelocityRadiansPerSecond + orbitalAngularMomentumScale) *
                    largeSpanDurationSeconds -
                orbitalAngularMomentumScale * analyticIntegral;
            const double largeSpanRelativeError =
                std::abs(evaluatedLargeState.integratedSpinAngleRadians - analyticSpinPhaseRadians) /
                analyticSpinPhaseRadians;
            maximumLargeSpanRelativeError = std::max(maximumLargeSpanRelativeError, largeSpanRelativeError);
        }

        // High-precision (100-digit decimal arithmetic over the exact IEEE 754 binary inputs of default
        // PlanetaryOrbitConfiguration) absolute phase, adjacent-double smoothness, and Sun direction regression
        // at 4.5 Gyr (tidalCalibrationHorizonSeconds, x ~ 4.57e7) and +-8 adjacent std::nextafter double timestamps.
        // Splitting the reference phase into exact integer (< 2^53) + fractional parts eliminates FP64 representation
        // loss in the reference itself; over +-128 s around 4.5 Gyr, quadratic tidal deceleration is < 2e-18 rad.
        constexpr double kReferenceHorizonPhaseIntegerRadians = 13962164103125.0;
        constexpr double kReferenceHorizonPhaseFractionalRadians = 0.10354825085266333167;
        constexpr double kReferenceHorizonSubsolarWestModuloTwoPiRadians = -2.64059991078486740453;
        constexpr double kReferenceHorizonOrbitalLongitudeModuloTwoPiRadians = -0.00000043535382536831;
        const math::Vector3Double referenceHorizonSunDirectionUnit{
            -0.87710618326902245,
            -1.7317386844669308e-07,
            -0.48029651598904827,
        };

        const double horizonSeconds = baseConfiguration.tidalCalibrationHorizonSeconds;
        std::array<double, 17> deepEpochTimestampsSeconds{};
        deepEpochTimestampsSeconds[8] = horizonSeconds;
        for (int offset = 1; offset <= 8; ++offset) {
            deepEpochTimestampsSeconds[static_cast<std::size_t>(8 - offset)] =
                std::nextafter(deepEpochTimestampsSeconds[static_cast<std::size_t>(9 - offset)], 0.0);
            deepEpochTimestampsSeconds[static_cast<std::size_t>(8 + offset)] =
                std::nextafter(deepEpochTimestampsSeconds[static_cast<std::size_t>(7 + offset)],
                               std::numeric_limits<double>::infinity());
        }

        const double cosineObliquity = std::cos(baseConfiguration.axialObliquityRadians);
        const double sineObliquity = std::sin(baseConfiguration.axialObliquityRadians);
        const double orbitalAngularRateRadiansPerSecond = kTwoPi / baseConfiguration.orbitalPeriodSeconds;
        const double horizonReferenceRightAscensionModuloTwoPi = std::atan2(
            cosineObliquity * std::sin(kReferenceHorizonOrbitalLongitudeModuloTwoPiRadians),
            std::cos(kReferenceHorizonOrbitalLongitudeModuloTwoPiRadians)
        );

        double maximumDeepEpochAbsolutePhaseErrorRadians = 0.0;
        double maximumDeepEpochAdjacentIncrementErrorRadians = 0.0;
        double maximumDeepEpochSunDirectionErrorRadians = 0.0;
        double previousSignedPhaseErrorRadians = 0.0;
        bool hasPreviousDeepEpochSample = false;

        for (std::size_t sampleIndex = 0U; sampleIndex < deepEpochTimestampsSeconds.size(); ++sampleIndex) {
            const double sampleTimestampSeconds = deepEpochTimestampsSeconds[sampleIndex];
            const double deltaFromHorizonSeconds = sampleTimestampSeconds - horizonSeconds;
            const auto sampleAstronomyState =
                astronomy::evaluatePlanetaryAstronomy(baseConfiguration, sampleTimestampSeconds);

            const double exactPhaseIncrementFromHorizonRadians =
                deltaFromHorizonSeconds * baseConfiguration.presentSiderealAngularVelocityRadiansPerSecond;
            const double signedPhaseErrorRadians =
                (sampleAstronomyState.integratedSpinAngleRadians - kReferenceHorizonPhaseIntegerRadians) -
                (kReferenceHorizonPhaseFractionalRadians + exactPhaseIncrementFromHorizonRadians);
            maximumDeepEpochAbsolutePhaseErrorRadians =
                std::max(maximumDeepEpochAbsolutePhaseErrorRadians, std::abs(signedPhaseErrorRadians));

            if (hasPreviousDeepEpochSample) {
                const double adjacentIncrementErrorRadians =
                    std::abs(signedPhaseErrorRadians - previousSignedPhaseErrorRadians);
                maximumDeepEpochAdjacentIncrementErrorRadians =
                    std::max(maximumDeepEpochAdjacentIncrementErrorRadians, adjacentIncrementErrorRadians);
            }
            previousSignedPhaseErrorRadians = signedPhaseErrorRadians;
            hasPreviousDeepEpochSample = true;

            const double sampleOrbitalLongitudeModuloTwoPi =
                kReferenceHorizonOrbitalLongitudeModuloTwoPiRadians +
                orbitalAngularRateRadiansPerSecond * deltaFromHorizonSeconds;
            const double sampleReferenceRightAscensionModuloTwoPi = std::atan2(
                cosineObliquity * std::sin(sampleOrbitalLongitudeModuloTwoPi),
                std::cos(sampleOrbitalLongitudeModuloTwoPi)
            );
            const double sampleReferenceSubsolarWestRadians =
                kReferenceHorizonSubsolarWestModuloTwoPiRadians +
                exactPhaseIncrementFromHorizonRadians -
                (sampleReferenceRightAscensionModuloTwoPi - horizonReferenceRightAscensionModuloTwoPi);
            const double sampleReferenceSineDeclination = sineObliquity * std::sin(sampleOrbitalLongitudeModuloTwoPi);
            const double sampleReferenceCosineDeclination =
                std::sqrt(std::max(0.0, 1.0 - sampleReferenceSineDeclination * sampleReferenceSineDeclination));
            const math::Vector3Double sampleReferenceSunDirectionUnit =
                (sampleIndex == 8U)
                    ? referenceHorizonSunDirectionUnit
                    : math::normalizeVector(math::Vector3Double{
                          sampleReferenceCosineDeclination * std::cos(sampleReferenceSubsolarWestRadians),
                          sampleReferenceSineDeclination,
                          sampleReferenceCosineDeclination * std::sin(sampleReferenceSubsolarWestRadians),
                      });
            const double sampleSunDirectionErrorRadians = std::acos(std::clamp(
                math::computeDotProduct(sampleAstronomyState.sunDirectionUnit, sampleReferenceSunDirectionUnit),
                -1.0,
                1.0
            ));
            maximumDeepEpochSunDirectionErrorRadians =
                std::max(maximumDeepEpochSunDirectionErrorRadians, sampleSunDirectionErrorRadians);
        }

        // Edge cases: zero duration, zero tidal recession rate (initialDistance == presentDistance),
        // and tiny initial distance triggering the normalizedDistancePower clamp.
        const auto zeroDurationState = astronomy::evaluatePlanetaryAstronomy(baseConfiguration, 0.0);
        astronomy::PlanetaryOrbitConfiguration constantDistanceConfiguration = baseConfiguration;
        constantDistanceConfiguration.initialEarthMoonDistanceMeters =
            constantDistanceConfiguration.presentEarthMoonDistanceMeters;
        const double constantDistanceDurationSeconds = 86400.0;
        const auto constantDistanceState =
            astronomy::evaluatePlanetaryAstronomy(constantDistanceConfiguration, constantDistanceDurationSeconds);
        const double expectedConstantDistancePhaseRadians =
            constantDistanceConfiguration.presentSiderealAngularVelocityRadiansPerSecond *
            constantDistanceDurationSeconds;
        astronomy::PlanetaryOrbitConfiguration clampedInitialDistanceConfiguration = baseConfiguration;
        clampedInitialDistanceConfiguration.initialEarthMoonDistanceMeters = 1.0e6;
        const auto clampedInitialDistanceState = astronomy::evaluatePlanetaryAstronomy(
            clampedInitialDistanceConfiguration, baseConfiguration.tidalCalibrationHorizonSeconds
        );
        const bool edgeCasesValid =
            zeroDurationState.integratedSpinAngleRadians == 0.0 &&
            std::isfinite(constantDistanceState.integratedSpinAngleRadians) &&
            std::abs(constantDistanceState.integratedSpinAngleRadians - expectedConstantDistancePhaseRadians) /
                    expectedConstantDistancePhaseRadians <
                1.0e-14 &&
            std::isfinite(clampedInitialDistanceState.integratedSpinAngleRadians) &&
            clampedInitialDistanceState.integratedSpinAngleRadians > 0.0;

        failureCount += checkAstronomyCondition(
            maximumQuadratureRelativeError < 1.0e-14 &&
                maximumBoundaryContinuityError < 1.0e-14 &&
                maximumBoundarySemigroupError < 1.0e-14 &&
                presentTaylorBoundaryAbsoluteJumpRadians < 1.0e-5 &&
                maximumLargeSpanRelativeError < 1.0e-13 &&
                maximumDeepEpochAbsolutePhaseErrorRadians < 0.006 &&
                maximumDeepEpochAdjacentIncrementErrorRadians < 0.008 &&
                maximumDeepEpochSunDirectionErrorRadians < 0.007 &&
                edgeCasesValid,
            "#139: Tidal rotation integral matches quadrature/analytic references across all branches (-2/169 Taylor, small-x expm1, large-x antiderivative) and preserves 4.5 Gyr absolute phase & Sun direction"
        );

        // 8. Issue #139 v3: Clamped-start (u_unclamped < 1e-12) phase continuity across x = 0.5,
        // across the u = 1e-12 unclamp crossing, and against piecewise quadrature/analytic integrals.
        astronomy::PlanetaryOrbitConfiguration clampedReviewConfiguration = baseConfiguration;
        clampedReviewConfiguration.initialEarthMoonDistanceMeters = 14.0e6;
        clampedReviewConfiguration.presentEarthMoonDistanceMeters = 1.2e9;

        constexpr double kClampedFloorNormalizedDistancePower = 1.0e-12;
        const double clampedNormalizedInitialDistance =
            clampedReviewConfiguration.initialEarthMoonDistanceMeters /
            clampedReviewConfiguration.presentEarthMoonDistanceMeters;
        const double clampedNormalizedDistancePowerZero = std::pow(clampedNormalizedInitialDistance, 6.5);
        const double clampedNormalizedDistancePowerRatePerSecond =
            (1.0 - clampedNormalizedDistancePowerZero) / clampedReviewConfiguration.tidalCalibrationHorizonSeconds;
        const double clampedOrbitalAngularMomentumScale =
            (reducedMass *
             std::sqrt(kGravitationalConstant * totalMass * clampedReviewConfiguration.presentEarthMoonDistanceMeters)) /
            clampedReviewConfiguration.earthMomentOfInertiaKilogramMetersSquared;
        const double unclampTransitionSeconds =
            clampedReviewConfiguration.tidalCalibrationHorizonSeconds *
            ((kClampedFloorNormalizedDistancePower - clampedNormalizedDistancePowerZero) /
             (1.0 - clampedNormalizedDistancePowerZero));

        // Exact review probe timestamps straddling x = 0.5 while strictly below u = 1e-12.
        constexpr double kBeforeHalfProgressSeconds = 71005.835674;
        constexpr double kAfterHalfProgressSeconds = 71005.837094;
        constexpr double kHalfProgressDeltaSeconds = kAfterHalfProgressSeconds - kBeforeHalfProgressSeconds;
        const auto beforeHalfProgressState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, kBeforeHalfProgressSeconds);
        const auto afterHalfProgressState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, kAfterHalfProgressSeconds);
        const double expectedClampedSpinRateRadiansPerSecond =
            beforeHalfProgressState.spinAngularVelocityRadiansPerSecond;
        const double expectedHalfProgressIncrementRadians =
            expectedClampedSpinRateRadiansPerSecond * kHalfProgressDeltaSeconds;
        const double measuredHalfProgressIncrementRadians =
            afterHalfProgressState.integratedSpinAngleRadians - beforeHalfProgressState.integratedSpinAngleRadians;
        const double halfProgressIncrementRelativeError =
            std::abs(measuredHalfProgressIncrementRadians - expectedHalfProgressIncrementRadians) /
            expectedHalfProgressIncrementRadians;
        const double beforeHalfProgressAbsoluteRelativeError =
            std::abs(beforeHalfProgressState.integratedSpinAngleRadians -
                     expectedClampedSpinRateRadiansPerSecond * kBeforeHalfProgressSeconds) /
            (expectedClampedSpinRateRadiansPerSecond * kBeforeHalfProgressSeconds);
        const double afterHalfProgressAbsoluteRelativeError =
            std::abs(afterHalfProgressState.integratedSpinAngleRadians -
                     expectedClampedSpinRateRadiansPerSecond * kAfterHalfProgressSeconds) /
            (expectedClampedSpinRateRadiansPerSecond * kAfterHalfProgressSeconds);

        astronomy::PlanetaryOrbitConfiguration shiftedBeforeHalfConfiguration = clampedReviewConfiguration;
        shiftedBeforeHalfConfiguration.initialEpochAgeSeconds = kBeforeHalfProgressSeconds;
        const auto shiftedHalfProgressState =
            astronomy::evaluatePlanetaryAstronomy(shiftedBeforeHalfConfiguration, kHalfProgressDeltaSeconds);
        const double shiftedHalfProgressRelativeError =
            std::abs(shiftedHalfProgressState.integratedSpinAngleRadians - expectedHalfProgressIncrementRadians) /
            expectedHalfProgressIncrementRadians;
        const double halfProgressSunDirectionDeltaRadians = std::acos(std::clamp(
            math::computeDotProduct(beforeHalfProgressState.sunDirectionUnit, afterHalfProgressState.sunDirectionUnit),
            -1.0,
            1.0
        ));

        // Helper for split 4-point Gauss-Legendre quadrature across [0, T] respecting the slope kink at t_unclamp.
        auto evaluateSplitQuadratureSpinPhaseRadians =
            [&](const astronomy::PlanetaryOrbitConfiguration& epochConfiguration,
                double startEpochAgeSeconds,
                double durationSeconds,
                int unclampedPanelCount) {
                const double remainingClampedSeconds =
                    std::clamp(unclampTransitionSeconds - startEpochAgeSeconds, 0.0, durationSeconds);
                const double remainingUnclampedSeconds = durationSeconds - remainingClampedSeconds;
                double totalPhaseRadians = 0.0;
                if (remainingClampedSeconds > 0.0) {
                    totalPhaseRadians +=
                        evaluateQuadratureSpinPhaseRadians(epochConfiguration, remainingClampedSeconds, 1);
                }
                if (remainingUnclampedSeconds > 0.0) {
                    astronomy::PlanetaryOrbitConfiguration unclampedSegmentConfiguration = epochConfiguration;
                    unclampedSegmentConfiguration.initialEpochAgeSeconds =
                        startEpochAgeSeconds + remainingClampedSeconds;
                    totalPhaseRadians += evaluateQuadratureSpinPhaseRadians(
                        unclampedSegmentConfiguration, remainingUnclampedSeconds, unclampedPanelCount
                    );
                }
                return totalPhaseRadians;
            };

        // Direct continuity and shifted-epoch quadrature agreement right across the u = 1e-12 unclamp crossing.
        constexpr double kUnclampCrossingHalfWidthSeconds = 1.0e-3;
        const double belowUnclampSeconds = unclampTransitionSeconds - kUnclampCrossingHalfWidthSeconds;
        const double aboveUnclampSeconds = unclampTransitionSeconds + kUnclampCrossingHalfWidthSeconds;
        const auto belowUnclampState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, belowUnclampSeconds);
        const auto aboveUnclampState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, aboveUnclampSeconds);
        astronomy::PlanetaryOrbitConfiguration shiftedBelowUnclampConfiguration = clampedReviewConfiguration;
        shiftedBelowUnclampConfiguration.initialEpochAgeSeconds = belowUnclampSeconds;
        const auto shiftedAcrossUnclampState = astronomy::evaluatePlanetaryAstronomy(
            shiftedBelowUnclampConfiguration, 2.0 * kUnclampCrossingHalfWidthSeconds
        );
        const double expectedAcrossUnclampQuadratureRadians = evaluateSplitQuadratureSpinPhaseRadians(
            shiftedBelowUnclampConfiguration, belowUnclampSeconds, 2.0 * kUnclampCrossingHalfWidthSeconds, 1
        );
        const double directAcrossUnclampRelativeError =
            std::abs((aboveUnclampState.integratedSpinAngleRadians - belowUnclampState.integratedSpinAngleRadians) -
                     expectedAcrossUnclampQuadratureRadians) /
            expectedAcrossUnclampQuadratureRadians;
        const double shiftedAcrossUnclampRelativeError =
            std::abs(shiftedAcrossUnclampState.integratedSpinAngleRadians - expectedAcrossUnclampQuadratureRadians) /
            expectedAcrossUnclampQuadratureRadians;

        // Multi-regime quadrature agreement across all 3 unclamped regimes after unclampTransitionSeconds.
        double maximumClampedStartQuadratureRelativeError = 0.0;
        for (double targetUnclampedRelativeProgress : probeRelativeProgressValues) {
            const double unclampedSuffixDurationSeconds =
                (targetUnclampedRelativeProgress * kClampedFloorNormalizedDistancePower) /
                clampedNormalizedDistancePowerRatePerSecond;
            const double totalDurationSeconds = unclampTransitionSeconds + unclampedSuffixDurationSeconds;
            const auto evaluatedClampedStartState =
                astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, totalDurationSeconds);
            const int suffixPanelCount = (targetUnclampedRelativeProgress > 0.05) ? 16 : 1;
            const double referenceSplitPhaseRadians = evaluateSplitQuadratureSpinPhaseRadians(
                clampedReviewConfiguration, 0.0, totalDurationSeconds, suffixPanelCount
            );
            const double splitRelativeError =
                std::abs(evaluatedClampedStartState.integratedSpinAngleRadians - referenceSplitPhaseRadians) /
                referenceSplitPhaseRadians;
            maximumClampedStartQuadratureRelativeError =
                std::max(maximumClampedStartQuadratureRelativeError, splitRelativeError);
        }

        // Continuity across x_unclamped = 0.5 after crossing u = 1e-12.
        const double belowUnclampedHalfSeconds =
            unclampTransitionSeconds +
            (0.5 * (1.0 - 1.0e-9) * kClampedFloorNormalizedDistancePower) / clampedNormalizedDistancePowerRatePerSecond;
        const double aboveUnclampedHalfSeconds =
            unclampTransitionSeconds +
            (0.5 * (1.0 + 1.0e-9) * kClampedFloorNormalizedDistancePower) / clampedNormalizedDistancePowerRatePerSecond;
        const auto belowUnclampedHalfState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, belowUnclampedHalfSeconds);
        const auto aboveUnclampedHalfState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, aboveUnclampedHalfSeconds);
        const double expectedBelowUnclampedHalfRadians = evaluateSplitQuadratureSpinPhaseRadians(
            clampedReviewConfiguration, 0.0, belowUnclampedHalfSeconds, 16
        );
        const double expectedAboveUnclampedHalfRadians = evaluateSplitQuadratureSpinPhaseRadians(
            clampedReviewConfiguration, 0.0, aboveUnclampedHalfSeconds, 16
        );
        const double unclampedHalfBoundaryContinuityError =
            std::abs(((aboveUnclampedHalfState.integratedSpinAngleRadians / aboveUnclampedHalfSeconds) -
                      (belowUnclampedHalfState.integratedSpinAngleRadians / belowUnclampedHalfSeconds)) -
                     ((expectedAboveUnclampedHalfRadians / aboveUnclampedHalfSeconds) -
                      (expectedBelowUnclampedHalfRadians / belowUnclampedHalfSeconds))) /
            (expectedBelowUnclampedHalfRadians / belowUnclampedHalfSeconds);

        // Semigroup additivity crossing u = 1e-12 into the unclamped large-x regime.
        const double clampedSplitFirstDurationSeconds = 0.5 * unclampTransitionSeconds;
        const double clampedSplitTotalDurationSeconds = unclampTransitionSeconds + 1.0e5;
        const double clampedSplitSecondDurationSeconds =
            clampedSplitTotalDurationSeconds - clampedSplitFirstDurationSeconds;
        astronomy::PlanetaryOrbitConfiguration clampedSplitMidpointConfiguration = clampedReviewConfiguration;
        clampedSplitMidpointConfiguration.initialEpochAgeSeconds = clampedSplitFirstDurationSeconds;
        const auto clampedSplitFirstState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, clampedSplitFirstDurationSeconds);
        const auto clampedSplitSecondState =
            astronomy::evaluatePlanetaryAstronomy(clampedSplitMidpointConfiguration, clampedSplitSecondDurationSeconds);
        const auto clampedSplitFullState =
            astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, clampedSplitTotalDurationSeconds);
        const double clampedCrossingSemigroupError =
            std::abs((clampedSplitFirstState.integratedSpinAngleRadians +
                      clampedSplitSecondState.integratedSpinAngleRadians) -
                     clampedSplitFullState.integratedSpinAngleRadians) /
            clampedSplitFullState.integratedSpinAngleRadians;

        // Large multi-epoch spans from clamped start against the exact piecewise closed-form analytic integral.
        double maximumClampedLargeSpanRelativeError = 0.0;
        for (double largeSpanDurationSeconds : largeSpanDurationsSeconds) {
            const auto evaluatedLargeClampedState =
                astronomy::evaluatePlanetaryAstronomy(clampedReviewConfiguration, largeSpanDurationSeconds);
            const double unclampedSpanSeconds = largeSpanDurationSeconds - unclampTransitionSeconds;
            const double normalizedDistancePowerEnd =
                clampedNormalizedDistancePowerZero +
                clampedNormalizedDistancePowerRatePerSecond * largeSpanDurationSeconds;
            const double analyticUnclampedIntegral =
                (13.0 / (14.0 * clampedNormalizedDistancePowerRatePerSecond)) *
                (std::pow(normalizedDistancePowerEnd, 14.0 / 13.0) -
                 std::pow(kClampedFloorNormalizedDistancePower, 14.0 / 13.0));
            const double analyticClampedPhaseRadians =
                unclampTransitionSeconds * expectedClampedSpinRateRadiansPerSecond +
                (clampedReviewConfiguration.presentSiderealAngularVelocityRadiansPerSecond +
                 clampedOrbitalAngularMomentumScale) *
                    unclampedSpanSeconds -
                clampedOrbitalAngularMomentumScale * analyticUnclampedIntegral;
            const double clampedLargeSpanRelativeError =
                std::abs(evaluatedLargeClampedState.integratedSpinAngleRadians - analyticClampedPhaseRadians) /
                analyticClampedPhaseRadians;
            maximumClampedLargeSpanRelativeError =
                std::max(maximumClampedLargeSpanRelativeError, clampedLargeSpanRelativeError);
        }

        failureCount += checkAstronomyCondition(
            clampedNormalizedDistancePowerZero < kClampedFloorNormalizedDistancePower &&
                beforeHalfProgressState.spinAngularVelocityRadiansPerSecond ==
                    afterHalfProgressState.spinAngularVelocityRadiansPerSecond &&
                halfProgressIncrementRelativeError < 1.0e-7 &&
                beforeHalfProgressAbsoluteRelativeError < 1.0e-14 &&
                afterHalfProgressAbsoluteRelativeError < 1.0e-14 &&
                shiftedHalfProgressRelativeError < 1.0e-14 &&
                halfProgressSunDirectionDeltaRadians < 1.0e-5 &&
                directAcrossUnclampRelativeError < 1.0e-7 &&
                shiftedAcrossUnclampRelativeError < 1.0e-14 &&
                maximumClampedStartQuadratureRelativeError < 1.0e-14 &&
                unclampedHalfBoundaryContinuityError < 1.0e-14 &&
                clampedCrossingSemigroupError < 1.0e-14 &&
                maximumClampedLargeSpanRelativeError < 1.0e-13,
            "#139 v3: Clamped-start (u < 1e-12) phase integrates constant floor smoothly across x = 0.5, u = 1e-12 transition, and all unclamped regimes"
        );
    }

    // 9. Issue #132: Split SimulationClock live 1x ticking (60 canonical 1/60 s ticks) and smooth
    //    solar azimuth + arc interval progression at t = 0, 1 My, 9 My (>= 2^48 s), and 4.5 Gyr,
    //    plus clock-precision-derived epoch-transition and step-alignment tolerances.
    {
        constexpr double kCanonicalMonthSeconds = 2629800.0;
        constexpr double kCanonicalJulianYearSeconds = 12.0 * kCanonicalMonthSeconds;
        constexpr double kCanonicalCenturySeconds = 100.0 * kCanonicalJulianYearSeconds;
        constexpr double kCanonicalMillenniumSeconds = 1000.0 * kCanonicalJulianYearSeconds;
        constexpr double kDeepGeologicalEpochStartSeconds = 10000.0 * kCanonicalJulianYearSeconds;
        constexpr double kCanonicalMicroStepSeconds = 1.0 / 60.0;

        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const std::array<double, 4> probeEpochSeconds = {
            0.0,
            1.0e6 * kCanonicalJulianYearSeconds,
            9.0e6 * kCanonicalJulianYearSeconds, // > 2^48 s (284,018,400,000,000 s)
            orbitConfiguration.tidalCalibrationHorizonSeconds, // ~4.5 Gyr (~1.42e17 s)
        };

        auto wrapSignedAngleRadians = [&](double angleRadians) noexcept {
            double wrapped = std::remainder(angleRadians, kTwoPi);
            if (wrapped <= -std::numbers::pi) {
                wrapped += kTwoPi;
            } else if (wrapped > std::numbers::pi) {
                wrapped -= kTwoPi;
            }
            return wrapped;
        };

        bool allEpochsTickAndAzimuthValid = true;
        for (double epochSeconds : probeEpochSeconds) {
            const time::SimulationClock startClock = time::makeSimulationClock(epochSeconds, 0.0);
            time::SimulationClock currentClock = startClock;
            const auto initialAstronomy = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, startClock);
            auto previousAstronomy = initialAstronomy;
            double previousArcStartSubsolarWestRadians = 0.0;
            bool hasPreviousArcStart = false;
            double accumulatedSubsolarAzimuthSweepRadians = 0.0;
            double accumulatedArcHourAngleSweepRadians = 0.0;

            for (int tickIndex = 0; tickIndex < 60; ++tickIndex) {
                const time::SimulationClock tickStartClock = currentClock;
                const time::SimulationClock tickEndClock =
                    time::advanceSimulationClock(tickStartClock, kCanonicalMicroStepSeconds);
                const double tickDurationSeconds =
                    time::computeSimulationClockDifferenceSeconds(tickEndClock, tickStartClock);
                if (time::compareSimulationClocks(tickEndClock, tickStartClock) <= 0 ||
                    std::abs(tickDurationSeconds - kCanonicalMicroStepSeconds) > 1.0e-13) {
                    allEpochsTickAndAzimuthValid = false;
                }

                // Round-trip subtraction reconstructing stepStartClock from tickEndClock must stay exact.
                const time::SimulationClock reconstructedStartClock =
                    time::clampNonNegativeSimulationClock(
                        time::advanceSimulationClock(tickEndClock, -kCanonicalMicroStepSeconds)
                    );
                if (std::abs(time::computeSimulationClockDifferenceSeconds(reconstructedStartClock, tickStartClock)) >
                    1.0e-13) {
                    allEpochsTickAndAzimuthValid = false;
                }

                const auto tickAstronomy = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, tickEndClock);
                const double previousAzimuthRadians = std::atan2(
                    previousAstronomy.sunDirectionUnit.coordinateZ,
                    previousAstronomy.sunDirectionUnit.coordinateX
                );
                const double currentAzimuthRadians = std::atan2(
                    tickAstronomy.sunDirectionUnit.coordinateZ,
                    tickAstronomy.sunDirectionUnit.coordinateX
                );
                const double stepAzimuthDeltaRadians =
                    wrapSignedAngleRadians(currentAzimuthRadians - previousAzimuthRadians);
                if (stepAzimuthDeltaRadians <= 0.0) {
                    allEpochsTickAndAzimuthValid = false;
                }
                accumulatedSubsolarAzimuthSweepRadians += stepAzimuthDeltaRadians;

                const auto tickArc = astronomy::computeSolarIntervalArcParameters(
                    orbitConfiguration, tickStartClock, kCanonicalMicroStepSeconds
                );
                if (tickArc.totalDeltaHourAngleRadians <= 0.0) {
                    allEpochsTickAndAzimuthValid = false;
                }
                if (hasPreviousArcStart) {
                    const double arcStartAdvanceRadians = wrapSignedAngleRadians(
                        tickArc.startSubsolarWestRadians - previousArcStartSubsolarWestRadians
                    );
                    if (arcStartAdvanceRadians <= 0.0 ||
                        std::abs(arcStartAdvanceRadians - tickArc.totalDeltaHourAngleRadians) /
                                tickArc.totalDeltaHourAngleRadians >
                            1.0e-5) {
                        allEpochsTickAndAzimuthValid = false;
                    }
                }
                previousArcStartSubsolarWestRadians = tickArc.startSubsolarWestRadians;
                hasPreviousArcStart = true;
                accumulatedArcHourAngleSweepRadians += tickArc.totalDeltaHourAngleRadians;

                previousAstronomy = tickAstronomy;
                currentClock = tickEndClock;
            }

            const double totalElapsedOneSecond =
                time::computeSimulationClockDifferenceSeconds(currentClock, startClock);
            const auto wholeSecondArc =
                astronomy::computeSolarIntervalArcParameters(orbitConfiguration, startClock, 1.0);
            const double azimuthRelativeError =
                std::abs(accumulatedSubsolarAzimuthSweepRadians - wholeSecondArc.totalDeltaHourAngleRadians) /
                wholeSecondArc.totalDeltaHourAngleRadians;
            const double arcAdditivityRelativeError =
                std::abs(accumulatedArcHourAngleSweepRadians - wholeSecondArc.totalDeltaHourAngleRadians) /
                wholeSecondArc.totalDeltaHourAngleRadians;
            if (std::abs(totalElapsedOneSecond - 1.0) > 1.0e-12 ||
                azimuthRelativeError > 1.0e-5 ||
                arcAdditivityRelativeError > 1.0e-9) {
                allEpochsTickAndAzimuthValid = false;
            }
        }

        // Split-clock equivalence, negative local offset around rollover, and clock-derived tolerances.
        const time::SimulationClock splitClockA = time::makeSimulationClock(86400.0, 2.0);
        const time::SimulationClock splitClockB = time::makeSimulationClock(86402.0, 0.0);
        const time::SimulationClock rolloverStartClock = time::makeSimulationClock(
            9.0e6 * kCanonicalJulianYearSeconds,
            time::kLocalClockRolloverThresholdSeconds - kCanonicalMicroStepSeconds
        );
        const time::SimulationClock rolloverEndClock =
            time::advanceSimulationClock(rolloverStartClock, kCanonicalMicroStepSeconds);
        const time::SimulationClock rolloverStepBackClock =
            time::advanceSimulationClock(rolloverEndClock, -kCanonicalMicroStepSeconds);
        const double rolloverDifferenceSeconds =
            time::computeSimulationClockDifferenceSeconds(rolloverEndClock, rolloverStartClock);
        const double rolloverBackDifferenceSeconds =
            time::computeSimulationClockDifferenceSeconds(rolloverStepBackClock, rolloverStartClock);
        const auto rolloverBeforeAstronomy =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, rolloverStepBackClock);
        const auto rolloverAfterAstronomy =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, rolloverEndClock);
        const auto rolloverReferenceArc = astronomy::computeSolarIntervalArcParameters(
            orbitConfiguration, rolloverStepBackClock, kCanonicalMicroStepSeconds
        );
        const double rolloverAzimuthStepRadians = wrapSignedAngleRadians(
            rolloverAfterAstronomy.wrappedSubsolarWestAngleRadians -
            rolloverBeforeAstronomy.wrappedSubsolarWestAngleRadians
        );
        const double rolloverAzimuthErrorRadians =
            std::abs(rolloverAzimuthStepRadians - rolloverReferenceArc.totalDeltaHourAngleRadians);

        // Epoch-transition tolerance derived from SimulationClock precision must never swallow a live
        // 1/60 s micro-step before 100 y or 10 ky, while sub-nanosecond boundary drift snaps cleanly.
        const time::SimulationClock oneTickBeforeCenturyClock =
            time::makeSimulationClock(kCanonicalCenturySeconds, -kCanonicalMicroStepSeconds);
        const time::SimulationClock subNanosecondBeforeCenturyClock =
            time::makeSimulationClock(kCanonicalCenturySeconds, -1.0e-12);
        const time::SimulationClock oneTickBeforeDeepEpochClock =
            time::makeSimulationClock(kDeepGeologicalEpochStartSeconds, -kCanonicalMicroStepSeconds);
        const time::SimulationClock subNanosecondBeforeDeepEpochClock =
            time::makeSimulationClock(kDeepGeologicalEpochStartSeconds, -1.0e-12);
        const double centuryToleranceSeconds =
            astronomy::computeEpochTransitionToleranceSeconds(oneTickBeforeCenturyClock, kCanonicalCenturySeconds);
        const double deepEpochToleranceSeconds =
            astronomy::computeEpochTransitionToleranceSeconds(
                oneTickBeforeDeepEpochClock, kDeepGeologicalEpochStartSeconds
            );
        const double clampedBeforeCenturyQuantum =
            astronomy::computeCanonicalGeologicalEpochQuantumSeconds(oneTickBeforeCenturyClock);
        const double snappedAtCenturyQuantum =
            astronomy::computeCanonicalGeologicalEpochQuantumSeconds(subNanosecondBeforeCenturyClock);
        const double clampedBeforeDeepEpochQuantum =
            astronomy::computeCanonicalGeologicalEpochQuantumSeconds(oneTickBeforeDeepEpochClock);
        const double snappedAtDeepEpochQuantum =
            astronomy::computeCanonicalGeologicalEpochQuantumSeconds(subNanosecondBeforeDeepEpochClock);
        const double millenniumAlignmentToleranceSeconds =
            astronomy::computeStepAlignmentToleranceSeconds(
                time::makeSimulationClock(9.0e6 * kCanonicalJulianYearSeconds, 1.0),
                kCanonicalMillenniumSeconds
            );

        const bool splitAndToleranceChecksValid =
            time::areSimulationClocksEqual(splitClockA, splitClockB) &&
            std::abs(time::computeSimulationClockDifferenceSeconds(splitClockA, splitClockB)) == 0.0 &&
            std::abs(rolloverDifferenceSeconds - kCanonicalMicroStepSeconds) < 1.0e-10 &&
            std::abs(rolloverBackDifferenceSeconds) < 1.0e-10 &&
            rolloverAzimuthStepRadians > 0.0 &&
            rolloverAzimuthErrorRadians < 1.0e-11 &&
            centuryToleranceSeconds < 1.0e-6 &&
            deepEpochToleranceSeconds < 1.0e-6 &&
            std::abs(clampedBeforeCenturyQuantum - kCanonicalMicroStepSeconds) < 1.0e-12 &&
            std::abs(snappedAtCenturyQuantum - kCanonicalCenturySeconds) < 1.0e-9 &&
            std::abs(clampedBeforeDeepEpochQuantum - kCanonicalMicroStepSeconds) < 1.0e-12 &&
            std::abs(snappedAtDeepEpochQuantum - kCanonicalMillenniumSeconds) < 1.0e-9 &&
            millenniumAlignmentToleranceSeconds > 0.0 &&
            millenniumAlignmentToleranceSeconds < 0.1;

        failureCount += checkAstronomyCondition(
            allEpochsTickAndAzimuthValid && splitAndToleranceChecksValid,
            "#132: Split SimulationClock advances exact 1.0000 s over 60x(1/60s) with monotonic solar azimuth & arc starts at 0, 1 My, 9 My, and 4.5 Gyr, and clock-derived tolerances preserve sub-tick boundaries"
        );
    }

    // 10. Issue #132 v2 Finding 1: Exact 1-day clock rollover at 4.5 Gyr after ~5,184,000 live 1/60 s ticks,
    //     arbitrary (epochSeconds, localSeconds) decomposition invariance, and solar-arc end-to-start continuity.
    {
        constexpr double kCanonicalMicroStepSeconds = 1.0 / 60.0;
        constexpr double kFullDaySeconds = 86400.0;
        constexpr double kCanonicalJulianYearSeconds = 12.0 * 2629800.0;
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};

        auto wrapSignedAngleRadians = [&](double angleRadians) noexcept {
            double wrapped = std::remainder(angleRadians, kTwoPi);
            if (wrapped <= -std::numbers::pi) {
                wrapped += kTwoPi;
            } else if (wrapped > std::numbers::pi) {
                wrapped -= kTwoPi;
            }
            return wrapped;
        };

        auto computeMaximumStatePhaseDifferenceRadians = [&](
            const astronomy::PlanetaryAstronomyState& leftState,
            const astronomy::PlanetaryAstronomyState& rightState
        ) noexcept {
            const double spinPhaseDifference = std::abs(wrapSignedAngleRadians(
                leftState.wrappedIntegratedSpinAngleRadians - rightState.wrappedIntegratedSpinAngleRadians
            ));
            const double orbitalLongitudeDifference = std::abs(wrapSignedAngleRadians(
                leftState.wrappedOrbitalLongitudeRadians - rightState.wrappedOrbitalLongitudeRadians
            ));
            const double subsolarWestDifference = std::abs(wrapSignedAngleRadians(
                leftState.wrappedSubsolarWestAngleRadians - rightState.wrappedSubsolarWestAngleRadians
            ));
            const double sunDirectionChordLength = math::computeVectorLength(
                math::subtractVectors(leftState.sunDirectionUnit, rightState.sunDirectionUnit)
            );
            const double sunDirectionDifference =
                2.0 * std::asin(std::clamp(0.5 * sunDirectionChordLength, 0.0, 1.0));
            return std::max({
                spinPhaseDifference,
                orbitalLongitudeDifference,
                subsolarWestDifference,
                sunDirectionDifference,
            });
        };

        // Reproduce the exact 5,184,000-tick 1-day rollover from 4.5 Gyr using production advanceSimulationClock.
        const double horizonEpochSeconds = orbitConfiguration.tidalCalibrationHorizonSeconds;
        time::SimulationClock liveClock = time::makeSimulationClock(horizonEpochSeconds, 0.0);
        time::SimulationClock preRolloverClock = liveClock;
        time::SimulationClock postRolloverClock = liveClock;
        int rolloverTickIndex = -1;
        for (int tickIndex = 1; tickIndex <= 5184005; ++tickIndex) {
            const time::SimulationClock nextClock =
                time::advanceSimulationClock(liveClock, kCanonicalMicroStepSeconds);
            if (nextClock.epochSeconds != liveClock.epochSeconds) {
                preRolloverClock = liveClock;
                postRolloverClock = nextClock;
                rolloverTickIndex = tickIndex;
                break;
            }
            liveClock = nextClock;
        }

        const time::SimulationClock unrolledPostRolloverClock = time::makeSimulationClock(
            preRolloverClock.epochSeconds, preRolloverClock.localSeconds + kCanonicalMicroStepSeconds
        );
        const auto preRolloverState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, preRolloverClock);
        const auto postRolloverRolledState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, postRolloverClock);
        const auto postRolloverUnrolledState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, unrolledPostRolloverClock);
        const double rolledVersusUnrolledPhaseDifferenceRadians =
            computeMaximumStatePhaseDifferenceRadians(postRolloverRolledState, postRolloverUnrolledState);

        const double rolloverSubsolarIncrementRadians = wrapSignedAngleRadians(
            postRolloverRolledState.wrappedSubsolarWestAngleRadians -
            preRolloverState.wrappedSubsolarWestAngleRadians
        );
        const double unrolledSubsolarIncrementRadians = wrapSignedAngleRadians(
            postRolloverUnrolledState.wrappedSubsolarWestAngleRadians -
            preRolloverState.wrappedSubsolarWestAngleRadians
        );
        const double rolloverTickJumpErrorRadians =
            std::abs(rolloverSubsolarIncrementRadians - unrolledSubsolarIncrementRadians);

        const auto preRolloverArc = astronomy::computeSolarIntervalArcParameters(
            orbitConfiguration, preRolloverClock, kCanonicalMicroStepSeconds
        );
        const auto postRolloverArc = astronomy::computeSolarIntervalArcParameters(
            orbitConfiguration, postRolloverClock, kCanonicalMicroStepSeconds
        );
        const double preRolloverArcEndSubsolarWestRadians = wrapSignedAngleRadians(
            preRolloverArc.startSubsolarWestRadians + preRolloverArc.totalDeltaHourAngleRadians
        );
        const double rolloverArcContinuityErrorRadians = std::abs(wrapSignedAngleRadians(
            postRolloverArc.startSubsolarWestRadians - preRolloverArcEndSubsolarWestRadians
        ));
        const double rolloverIncrementVersusArcErrorRadians =
            std::abs(rolloverSubsolarIncrementRadians - preRolloverArc.totalDeltaHourAngleRadians);

        // Decomposition invariance across arbitrary exact splits at 9 My and 4.5 Gyr (tidal on and off).
        double maximumDecompositionPhaseDifferenceRadians = 0.0;
        const std::array<double, 2> decompositionEpochsSeconds = {
            9.0e6 * kCanonicalJulianYearSeconds,
            horizonEpochSeconds,
        };
        for (double baseEpochSeconds : decompositionEpochsSeconds) {
            constexpr double kSampleLocalOffsetSeconds = 12345.6875; // Exact dyadic fraction so subtracting 86400 and 1e6 is bit-exact in binary64
            const time::SimulationClock splitOriginal =
                time::makeSimulationClock(baseEpochSeconds, kSampleLocalOffsetSeconds);
            const time::SimulationClock splitNormalized = time::normalizeSimulationClock(splitOriginal);
            const time::SimulationClock splitPlusOneDay = time::makeSimulationClock(
                baseEpochSeconds + kFullDaySeconds, kSampleLocalOffsetSeconds - kFullDaySeconds
            );
            const time::SimulationClock splitPlusOneMillion = time::makeSimulationClock(
                baseEpochSeconds + 1.0e6, kSampleLocalOffsetSeconds - 1.0e6
            );

            const auto referenceState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, splitOriginal);
            for (const time::SimulationClock& alternateClock : {splitNormalized, splitPlusOneDay, splitPlusOneMillion}) {
                if (!time::areSimulationClocksEqual(splitOriginal, alternateClock)) {
                    maximumDecompositionPhaseDifferenceRadians = 1.0;
                }
                const auto alternateState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, alternateClock);
                maximumDecompositionPhaseDifferenceRadians = std::max(
                    maximumDecompositionPhaseDifferenceRadians,
                    computeMaximumStatePhaseDifferenceRadians(referenceState, alternateState)
                );
            }

            astronomy::PlanetaryOrbitConfiguration constantSpinConfiguration = orbitConfiguration;
            constantSpinConfiguration.enableTidalSpinEvolution = false;
            const auto constantOriginalState =
                astronomy::evaluatePlanetaryAstronomy(constantSpinConfiguration, splitOriginal);
            const auto constantShiftedState =
                astronomy::evaluatePlanetaryAstronomy(constantSpinConfiguration, splitPlusOneDay);
            maximumDecompositionPhaseDifferenceRadians = std::max(
                maximumDecompositionPhaseDifferenceRadians,
                computeMaximumStatePhaseDifferenceRadians(constantOriginalState, constantShiftedState)
            );
        }

        failureCount += checkAstronomyCondition(
            rolloverTickIndex >= 5183999 &&
                rolloverTickIndex <= 5184002 &&
                std::abs(postRolloverClock.localSeconds) < 1.0 &&
                rolledVersusUnrolledPhaseDifferenceRadians < 1.0e-12 &&
                std::abs(rolloverSubsolarIncrementRadians - 1.212308e-6) < 1.0e-9 &&
                rolloverTickJumpErrorRadians < 1.0e-12 &&
                rolloverIncrementVersusArcErrorRadians < 1.0e-11 &&
                rolloverArcContinuityErrorRadians < 1.0e-11 &&
                maximumDecompositionPhaseDifferenceRadians < 1.0e-12,
            "#132 v2: 4.5 Gyr 1-day rollover (5,184,000 ticks), arbitrary clock splits, and solar arc endpoints are jump-free (< 1e-11 rad)"
        );
    }

    // 11. Signed offsets and clock rollover preserve tidal rotation and solar arc continuity at 9 Myr, 1 Gyr,
    //     and 4.5 Gyr. Only elapsed time before the simulation origin is clamped (#132, #186).
    {
        constexpr double kCanonicalMicroStepSeconds = 1.0 / 60.0;
        constexpr double kFullDaySeconds = 86400.0;
        constexpr double kCanonicalJulianYearSeconds = 12.0 * 2629800.0;
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};

        auto wrapSignedAngleRadians = [&](double angleRadians) noexcept {
            double wrapped = std::remainder(angleRadians, kTwoPi);
            if (wrapped <= -std::numbers::pi) {
                wrapped += kTwoPi;
            } else if (wrapped > std::numbers::pi) {
                wrapped -= kTwoPi;
            }
            return wrapped;
        };

        bool negativeOffsetSymmetryValid = true;
        struct SignedLocalOffsetScenario {
            double epochSeconds;
            double stepSeconds;
        };
        const std::array<SignedLocalOffsetScenario, 3> signedLocalOffsetScenarios = {{
            {9.0e6 * kCanonicalJulianYearSeconds, kCanonicalMicroStepSeconds},
            {1.0e9 * kCanonicalJulianYearSeconds, 0.01}, // Original #186 reproduction.
            {orbitConfiguration.tidalCalibrationHorizonSeconds, kCanonicalMicroStepSeconds},
        }};
        for (const SignedLocalOffsetScenario& scenario : signedLocalOffsetScenarios) {
            const time::SimulationClock minusTickClock =
                time::makeSimulationClock(scenario.epochSeconds, -scenario.stepSeconds);
            const time::SimulationClock zeroLocalClock = time::makeSimulationClock(scenario.epochSeconds, 0.0);
            const time::SimulationClock plusTickClock =
                time::makeSimulationClock(scenario.epochSeconds, scenario.stepSeconds);

            const auto minusTickState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, minusTickClock);
            const auto zeroLocalState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, zeroLocalClock);
            const auto plusTickState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, plusTickClock);

            const double negativeToZeroSpinStepRadians = wrapSignedAngleRadians(
                zeroLocalState.wrappedIntegratedSpinAngleRadians - minusTickState.wrappedIntegratedSpinAngleRadians
            );
            const double zeroToPositiveSpinStepRadians = wrapSignedAngleRadians(
                plusTickState.wrappedIntegratedSpinAngleRadians - zeroLocalState.wrappedIntegratedSpinAngleRadians
            );
            const double expectedSpinStepRadians =
                zeroLocalState.spinAngularVelocityRadiansPerSecond * scenario.stepSeconds;

            const double negativeToZeroSubsolarStepRadians = wrapSignedAngleRadians(
                zeroLocalState.wrappedSubsolarWestAngleRadians - minusTickState.wrappedSubsolarWestAngleRadians
            );
            const double zeroToPositiveSubsolarStepRadians = wrapSignedAngleRadians(
                plusTickState.wrappedSubsolarWestAngleRadians - zeroLocalState.wrappedSubsolarWestAngleRadians
            );
            const auto negativeToZeroArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration, minusTickClock, scenario.stepSeconds
            );
            const auto zeroToPositiveArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration, zeroLocalClock, scenario.stepSeconds
            );
            const double negativeArcEndSubsolarWestRadians = wrapSignedAngleRadians(
                negativeToZeroArc.startSubsolarWestRadians + negativeToZeroArc.totalDeltaHourAngleRadians
            );
            const double negativeArcContinuityErrorRadians = std::abs(wrapSignedAngleRadians(
                zeroToPositiveArc.startSubsolarWestRadians - negativeArcEndSubsolarWestRadians
            ));

            const bool offsetsPreservePhase =
                std::abs(negativeToZeroSpinStepRadians - expectedSpinStepRadians) <= 1.0e-11 &&
                std::abs(zeroToPositiveSpinStepRadians - expectedSpinStepRadians) <= 1.0e-11 &&
                std::abs(negativeToZeroSpinStepRadians - zeroToPositiveSpinStepRadians) <= 1.0e-11 &&
                std::abs(negativeToZeroSubsolarStepRadians - zeroToPositiveSubsolarStepRadians) <= 1.0e-11 &&
                std::abs(negativeToZeroSubsolarStepRadians - negativeToZeroArc.totalDeltaHourAngleRadians) <= 1.0e-11 &&
                negativeArcContinuityErrorRadians <= 1.0e-11;
            negativeOffsetSymmetryValid = negativeOffsetSymmetryValid && offsetsPreservePhase;
        }

        // Actual negative TwoSum residuals produced by advanceSimulationClock at 9 My (ULP 0.0625 s)
        // and 4.5 Gyr (ULP 16 s), stepping smoothly across localSeconds < 0 -> localSeconds > 0.
        bool negativeTwoSumResidualValid = true;
        struct NegativeResidualScenario {
            double epochSeconds;
            double initialLocalSeconds;
            double rolloverAdvanceSeconds;
            int followUpTicks;
        };
        const std::array<NegativeResidualScenario, 2> residualScenarios = {{
            {9.0e6 * kCanonicalJulianYearSeconds, kFullDaySeconds - 0.01, 0.05, 4},
            {orbitConfiguration.tidalCalibrationHorizonSeconds, kFullDaySeconds - kCanonicalMicroStepSeconds, 10.0, 400},
        }};
        for (const NegativeResidualScenario& scenario : residualScenarios) {
            const time::SimulationClock beforeRolloverClock =
                time::makeSimulationClock(scenario.epochSeconds, scenario.initialLocalSeconds);
            const time::SimulationClock rolledNegativeResidualClock =
                time::advanceSimulationClock(beforeRolloverClock, scenario.rolloverAdvanceSeconds);
            if (!(rolledNegativeResidualClock.localSeconds < 0.0)) {
                negativeTwoSumResidualValid = false;
                continue;
            }

            const auto beforeRolloverState =
                astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, beforeRolloverClock);
            const auto rolledResidualState =
                astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, rolledNegativeResidualClock);
            const auto rolloverArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration, beforeRolloverClock, scenario.rolloverAdvanceSeconds
            );
            const double actualRolloverSubsolarDeltaRadians = wrapSignedAngleRadians(
                rolledResidualState.wrappedSubsolarWestAngleRadians -
                beforeRolloverState.wrappedSubsolarWestAngleRadians
            );
            const double rolloverArcEndRadians = wrapSignedAngleRadians(
                rolloverArc.startSubsolarWestRadians + rolloverArc.totalDeltaHourAngleRadians
            );
            const auto afterRolloverArc = astronomy::computeSolarIntervalArcParameters(
                orbitConfiguration, rolledNegativeResidualClock, kCanonicalMicroStepSeconds
            );
            if (std::abs(actualRolloverSubsolarDeltaRadians - rolloverArc.totalDeltaHourAngleRadians) > 1.0e-10 ||
                std::abs(wrapSignedAngleRadians(afterRolloverArc.startSubsolarWestRadians - rolloverArcEndRadians)) >
                    1.0e-10) {
                negativeTwoSumResidualValid = false;
            }

            // Step 1/60 s ticks through the negative TwoSum residual and across localSeconds == 0.
            time::SimulationClock cursorClock = rolledNegativeResidualClock;
            bool crossedZeroLocal = false;
            for (int tickIndex = 0; tickIndex < scenario.followUpTicks; ++tickIndex) {
                const time::SimulationClock nextClock =
                    time::advanceSimulationClock(cursorClock, kCanonicalMicroStepSeconds);
                if (cursorClock.localSeconds < 0.0 && nextClock.localSeconds >= 0.0) {
                    crossedZeroLocal = true;
                }
                const auto cursorState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, cursorClock);
                const auto nextState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, nextClock);
                const double spinIncrementRadians = wrapSignedAngleRadians(
                    nextState.wrappedIntegratedSpinAngleRadians - cursorState.wrappedIntegratedSpinAngleRadians
                );
                const double expectedSpinIncrementRadians =
                    cursorState.spinAngularVelocityRadiansPerSecond * kCanonicalMicroStepSeconds;
                const auto stepArc = astronomy::computeSolarIntervalArcParameters(
                    orbitConfiguration, cursorClock, kCanonicalMicroStepSeconds
                );
                const auto nextArc = astronomy::computeSolarIntervalArcParameters(
                    orbitConfiguration, nextClock, kCanonicalMicroStepSeconds
                );
                const double stepArcEndRadians = wrapSignedAngleRadians(
                    stepArc.startSubsolarWestRadians + stepArc.totalDeltaHourAngleRadians
                );
                if (std::abs(spinIncrementRadians - expectedSpinIncrementRadians) > 1.0e-11 ||
                    std::abs(wrapSignedAngleRadians(nextArc.startSubsolarWestRadians - stepArcEndRadians)) > 1.0e-11) {
                    negativeTwoSumResidualValid = false;
                }
                cursorClock = nextClock;
            }
            if (!crossedZeroLocal) {
                negativeTwoSumResidualValid = false;
            }
        }

        failureCount += checkAstronomyCondition(
            negativeOffsetSymmetryValid && negativeTwoSumResidualValid,
            "Signed local clock offsets preserve tidal rotation and solar arc continuity at 9 Myr, 1 Gyr and 4.5 Gyr"
        );

        constexpr double kOriginProbeSeconds = 0.01;
        const auto originState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, time::SimulationClock{});
        const auto beforeOriginState = astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration, time::makeSimulationClock(kOriginProbeSeconds, -2.0 * kOriginProbeSeconds)
        );
        const auto afterOriginState = astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration, time::makeSimulationClock(2.0 * kOriginProbeSeconds, -kOriginProbeSeconds)
        );
        const double observedOriginSpinStepRadians =
            afterOriginState.wrappedIntegratedSpinAngleRadians - originState.wrappedIntegratedSpinAngleRadians;
        const double expectedOriginSpinStepRadians =
            originState.spinAngularVelocityRadiansPerSecond * kOriginProbeSeconds;
        failureCount += checkAstronomyCondition(
            originState.geologicalAgeSeconds == 0.0 && beforeOriginState.geologicalAgeSeconds == 0.0 &&
            beforeOriginState.wrappedIntegratedSpinAngleRadians == originState.wrappedIntegratedSpinAngleRadians &&
            afterOriginState.geologicalAgeSeconds == kOriginProbeSeconds &&
            std::abs(observedOriginSpinStepRadians - expectedOriginSpinStepRadians) < 1.0e-11,
            "Tidal rotation clamps elapsed time before the simulation origin and integrates the first positive interval"
        );
    }

    return failureCount;
}

} // namespace derivean::simulation::test
