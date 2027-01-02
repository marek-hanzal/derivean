#pragma once

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/schema/SyzygyCandidate.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

// Golden-section maximization of a unimodal scalar function over [leftBound, rightBound].
template <typename EvaluateScore>
[[nodiscard]] inline double maximizeScalarByGoldenSection(double leftBound, double rightBound, int iterationCount,
                                                          const EvaluateScore& evaluateScore) noexcept {
    constexpr double goldenRatioConjugate = 0.6180339887498948482;
    double left = leftBound;
    double right = rightBound;
    double probeLeft = right - goldenRatioConjugate * (right - left);
    double probeRight = left + goldenRatioConjugate * (right - left);
    double scoreLeft = evaluateScore(probeLeft);
    double scoreRight = evaluateScore(probeRight);
    for (int iteration = 0; iteration < iterationCount; ++iteration) {
        if (scoreLeft < scoreRight) {
            left = probeLeft;
            probeLeft = probeRight;
            scoreLeft = scoreRight;
            probeRight = left + goldenRatioConjugate * (right - left);
            scoreRight = evaluateScore(probeRight);
        } else {
            right = probeRight;
            probeRight = probeLeft;
            scoreRight = scoreLeft;
            probeLeft = right - goldenRatioConjugate * (right - left);
            scoreLeft = evaluateScore(probeLeft);
        }
    }
    return 0.5 * (left + right);
}

// Bisects a boolean eclipse condition between insideOffsetSeconds (true) and outsideOffsetSeconds (false).
template <typename EvaluateInside>
[[nodiscard]] inline double bisectEclipseBoundarySeconds(double insideOffsetSeconds, double outsideOffsetSeconds,
                                                         int iterationCount,
                                                         const EvaluateInside& evaluateInside) noexcept {
    double insideSeconds = insideOffsetSeconds;
    double outsideSeconds = outsideOffsetSeconds;
    for (int iteration = 0; iteration < iterationCount; ++iteration) {
        const double midpointSeconds = 0.5 * (insideSeconds + outsideSeconds);
        if (evaluateInside(midpointSeconds)) {
            insideSeconds = midpointSeconds;
        } else {
            outsideSeconds = midpointSeconds;
        }
    }
    return 0.5 * (insideSeconds + outsideSeconds);
}

// Estimates the instantaneous Earth-Moon synodic period in seconds from the current orbital separation so
// eclipse searches step efficiently across both early close-Moon Hadean orbits and modern 29.53-day synodic months.
[[nodiscard]] inline double estimateInstantaneousSynodicPeriodSeconds(const PlanetaryOrbitConfiguration& configuration,
                                                                      const PlanetSkyAstronomyState& sky) noexcept {
    const double lunarDistanceMeters = math::computeVectorLength(sky.moon.earthCenteredPositionMeters);
    if (!(lunarDistanceMeters > 1.0e6) || !std::isfinite(lunarDistanceMeters)) {
        return 29.530588 * chronology::secondsPerJulianDay;
    }
    const double earthMoonGravitationalParameter =
        gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        (configuration.earthMassKilograms + configuration.moonMassKilograms);
    const double lunarMeanMotionRadiansPerSecond =
        std::sqrt(earthMoonGravitationalParameter / (lunarDistanceMeters * lunarDistanceMeters * lunarDistanceMeters));
    const double solarMeanMotionRadiansPerSecond =
        (2.0 * std::numbers::pi) / (365.25636 * chronology::secondsPerJulianDay);
    const double synodicAngularRate = std::abs(lunarMeanMotionRadiansPerSecond - solarMeanMotionRadiansPerSecond);
    if (!(synodicAngularRate > 1.0e-9)) {
        return 29.530588 * chronology::secondsPerJulianDay;
    }
    return std::clamp((2.0 * std::numbers::pi) / synodicAngularRate, 3'600.0, 45.0 * chronology::secondsPerJulianDay);
}

// Evaluates the rotation-invariant cosine of the geocentric Sun-Moon elongation at startClock + offsetSeconds.
[[nodiscard]] inline double evaluateGeocentricSunMoonAlignment(const PlanetaryOrbitConfiguration& configuration,
                                                               const time::SimulationClock& startClock,
                                                               double offsetSeconds) noexcept {
    const auto sky = evaluatePlanetSkyAstronomy(configuration, time::advanceSimulationClock(startClock, offsetSeconds));
    const auto sunUnit = math::normalizeVector(sky.earthCenteredSunPositionMeters);
    const auto moonUnit = math::normalizeVector(sky.moon.earthCenteredPositionMeters);
    return math::computeDotProduct(sunUnit, moonUnit);
}

// Locates the next geocentric syzygy (targetAlignmentSign = +1.0 for New Moon conjunction, -1.0 for Full Moon
// opposition) at or after startClock + initialOffsetSeconds within maximumSearchSeconds.
[[nodiscard]] inline SyzygyCandidate findNextGeocentricSyzygy(const PlanetaryOrbitConfiguration& configuration,
                                                              const time::SimulationClock& startClock,
                                                              double initialOffsetSeconds, double maximumSearchSeconds,
                                                              double targetAlignmentSign) noexcept {
    const double remainingWindowSeconds = maximumSearchSeconds - initialOffsetSeconds;
    if (!(remainingWindowSeconds > 0.0) || !(targetAlignmentSign == 1.0 || targetAlignmentSign == -1.0)) {
        return {};
    }
    const auto initialSky =
        evaluatePlanetSkyAstronomy(configuration, time::advanceSimulationClock(startClock, initialOffsetSeconds));
    const double synodicPeriodSeconds = estimateInstantaneousSynodicPeriodSeconds(configuration, initialSky);
    const double orbitalStepSeconds =
        std::clamp(synodicPeriodSeconds / 16.0, 600.0, 2.0 * chronology::secondsPerJulianDay);
    // Cap coarse step to at most a quarter of the remaining search window so short windows (e.g. 1 hour enclosing
    // a syzygy asymmetrically) always take interior samples and bracket the peak cleanly.
    const double coarseStepSeconds = std::min(orbitalStepSeconds, std::max(1.0, 0.25 * remainingWindowSeconds));

    const auto scoreAt = [&](double offsetSeconds) noexcept {
        return targetAlignmentSign * evaluateGeocentricSunMoonAlignment(configuration, startClock, offsetSeconds);
    };

    double previousOffset = initialOffsetSeconds;
    double previousScore = scoreAt(previousOffset);
    double currentOffset = std::min(maximumSearchSeconds, previousOffset + coarseStepSeconds);
    double currentScore = scoreAt(currentOffset);
    // Endpoint threshold 0.90 sits strictly below the worst-case half-step cosine cos(11.25 deg) * cos(5.14 deg) ~
    // 0.9768 so syzygies lying 0.5-1.0 days inside either boundary are never missed, while rejecting past syzygies
    // whose refined peak lies more than 5 hours before initialOffsetSeconds.
    constexpr double endpointSyzygyScoreThreshold = 0.90;
    constexpr double inProgressGraceSeconds = 18'000.0;
    if (previousScore > endpointSyzygyScoreThreshold && previousScore >= currentScore) {
        const double unclampedPeakOffset =
            maximizeScalarByGoldenSection(previousOffset - orbitalStepSeconds, currentOffset, 32, scoreAt);
        if (unclampedPeakOffset >= initialOffsetSeconds - inProgressGraceSeconds) {
            const double peakOffset = std::clamp(unclampedPeakOffset, initialOffsetSeconds, maximumSearchSeconds);
            return SyzygyCandidate{
                .found = true,
                .elapsedFromStartSeconds = peakOffset,
                .clock = time::advanceSimulationClock(startClock, peakOffset),
                .alignmentDotProduct = targetAlignmentSign * scoreAt(peakOffset),
            };
        }
    }

    while (currentOffset < maximumSearchSeconds) {
        const double nextOffset = std::min(maximumSearchSeconds, currentOffset + coarseStepSeconds);
        const double nextScore = scoreAt(nextOffset);
        if (currentScore >= previousScore && currentScore >= nextScore && currentScore > 0.70) {
            const double peakOffset = maximizeScalarByGoldenSection(previousOffset, nextOffset, 36, scoreAt);
            return SyzygyCandidate{
                .found = true,
                .elapsedFromStartSeconds = peakOffset,
                .clock = time::advanceSimulationClock(startClock, peakOffset),
                .alignmentDotProduct = targetAlignmentSign * scoreAt(peakOffset),
            };
        }
        previousOffset = currentOffset;
        previousScore = currentScore;
        currentOffset = nextOffset;
        currentScore = nextScore;
    }

    // Refine a syzygy rising cleanly toward the end of a truncated search window.
    if (currentScore > endpointSyzygyScoreThreshold && currentScore >= previousScore) {
        const double unclampedPeakOffset =
            maximizeScalarByGoldenSection(previousOffset, currentOffset + orbitalStepSeconds, 32, scoreAt);
        if (unclampedPeakOffset <= maximumSearchSeconds + inProgressGraceSeconds) {
            const double peakOffset = std::clamp(unclampedPeakOffset, initialOffsetSeconds, maximumSearchSeconds);
            return SyzygyCandidate{
                .found = true,
                .elapsedFromStartSeconds = peakOffset,
                .clock = time::advanceSimulationClock(startClock, peakOffset),
                .alignmentDotProduct = targetAlignmentSign * scoreAt(peakOffset),
            };
        }
    }
    return {};
}

} // namespace derivean::simulation::astronomy
