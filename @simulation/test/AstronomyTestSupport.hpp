#pragma once

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

inline astronomy::PlanetaryOrbitConfiguration circularOrbit() {
    astronomy::PlanetaryOrbitConfiguration configuration{};
    configuration.fixedSolarOrbit =
        astronomy::SolarOrbitElements{.axialObliquityRadians = 23.4393 * std::numbers::pi / 180.0};
    return configuration;
}

inline constexpr double testTwoPiRadians = 2.0 * std::numbers::pi;
inline constexpr double testSecondsPerSiderealYear = 365.25636 * 86400.0;
inline constexpr double testGravitationalConstant = 6.67430e-11;
inline constexpr double testFullDaySeconds = 86400.0;
inline constexpr double testQuarterDaySeconds = 21600.0;
inline constexpr double testCanonicalMonthSeconds = 2629800.0;
inline constexpr double testCanonicalJulianYearSeconds = 12.0 * testCanonicalMonthSeconds;
inline constexpr double testCanonicalCenturySeconds = 100.0 * testCanonicalJulianYearSeconds;
inline constexpr double testCanonicalMillenniumSeconds = 1000.0 * testCanonicalJulianYearSeconds;
inline constexpr double testDeepGeologicalEpochStartSeconds = 10000.0 * testCanonicalJulianYearSeconds;
inline constexpr double testCanonicalMicroStepSeconds = 1.0 / 60.0;

[[nodiscard]] inline double wrapSignedAngleRadians(double angleRadians) noexcept {
    double wrapped = std::remainder(angleRadians, testTwoPiRadians);
    if (wrapped <= -std::numbers::pi) {
        wrapped += testTwoPiRadians;
    } else if (wrapped > std::numbers::pi) {
        wrapped -= testTwoPiRadians;
    }
    return wrapped;
}

[[nodiscard]] inline double computeMaximumAstronomyPhaseDifferenceRadians(
    const astronomy::PlanetaryAstronomyState& leftState,
    const astronomy::PlanetaryAstronomyState& rightState) noexcept {
    const double spinPhaseDifference = std::abs(wrapSignedAngleRadians(leftState.wrappedIntegratedSpinAngleRadians -
                                                                       rightState.wrappedIntegratedSpinAngleRadians));
    const double orbitalLongitudeDifference = std::abs(
        wrapSignedAngleRadians(leftState.wrappedOrbitalLongitudeRadians - rightState.wrappedOrbitalLongitudeRadians));
    const double subsolarWestDifference = std::abs(
        wrapSignedAngleRadians(leftState.wrappedSubsolarWestAngleRadians - rightState.wrappedSubsolarWestAngleRadians));
    const double sunDirectionChordLength =
        math::computeVectorLength(math::subtractVectors(leftState.sunDirectionUnit, rightState.sunDirectionUnit));
    const double sunDirectionDifference = 2.0 * std::asin(std::clamp(0.5 * sunDirectionChordLength, 0.0, 1.0));
    return std::max({
        spinPhaseDifference,
        orbitalLongitudeDifference,
        subsolarWestDifference,
        sunDirectionDifference,
    });
}

// 4-point Gauss-Legendre quadrature (Abramowitz & Stegun 1964, Table 25.4) of spin angular velocity over [0, duration].
[[nodiscard]] inline double evaluateFourPointQuadratureSpinPhaseRadians(
    const astronomy::PlanetaryOrbitConfiguration& epochConfiguration, double durationSeconds, int panelCount) noexcept {
    const double radicalSixFifths = std::sqrt(6.0 / 5.0);
    const double outerNode = std::sqrt((3.0 + 2.0 * radicalSixFifths) / 7.0);
    const double innerNode = std::sqrt((3.0 - 2.0 * radicalSixFifths) / 7.0);
    const double outerWeight = (18.0 - std::sqrt(30.0)) / 36.0;
    const double innerWeight = (18.0 + std::sqrt(30.0)) / 36.0;
    const std::array<double, 4> nodes{-outerNode, -innerNode, innerNode, outerNode};
    const std::array<double, 4> weights{outerWeight, innerWeight, innerWeight, outerWeight};

    const double panelDurationSeconds = durationSeconds / static_cast<double>(panelCount);
    double accumulatedSpinPhaseRadians = 0.0;
    for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
        const double panelStartSeconds = static_cast<double>(panelIndex) * panelDurationSeconds;
        double panelMeanRate = 0.0;
        for (std::size_t nodeIndex = 0U; nodeIndex < nodes.size(); ++nodeIndex) {
            const double sampleElapsedSeconds =
                panelStartSeconds + 0.5 * panelDurationSeconds * (nodes[nodeIndex] + 1.0);
            const auto sampleState = astronomy::evaluatePlanetaryAstronomy(epochConfiguration, sampleElapsedSeconds);
            panelMeanRate += 0.5 * weights[nodeIndex] * sampleState.spinAngularVelocityRadiansPerSecond;
        }
        accumulatedSpinPhaseRadians += panelDurationSeconds * panelMeanRate;
    }
    return accumulatedSpinPhaseRadians;
}

} // namespace derivean::simulation::test
