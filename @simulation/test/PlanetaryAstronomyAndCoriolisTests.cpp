// Cohesive CPU planetary astronomy kinematics, tidal spin-down, right-ascension, macro-quantum, and GPU arc-parameter contract tests (317 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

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
            astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 0.0) == 0.0 &&
            astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, -10.0) == 0.0 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 300.0) - 300.0) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 301.0) - 301.0) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, kQuarterDaySeconds) - kQuarterDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, kFullDaySeconds) - kQuarterDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 10.0 * kFullDaySeconds) - kFullDaySeconds) < 1.0e-12 &&
            std::abs(astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfiguration, 365.25 * kFullDaySeconds) - kCanonicalMonthSeconds) < 1.0e-12;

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

    return failureCount;
}

} // namespace derivean::simulation::test
