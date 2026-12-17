#pragma once

#include "astronomy/fn/AstronomyRandomHash.hpp"
#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/schema/GalacticSupernovaState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::astronomy {

inline constexpr double galacticSupernovaEpochDurationSeconds = 1'000'000.0 * chronology::secondsPerJulianYear;
inline constexpr double galacticSupernovaEpochOccurrenceProbability = 0.12;
inline constexpr double galacticSupernovaMaximumLatitudeDegrees = 6.5;
inline constexpr double galacticSupernovaOutburstPeakDays = 120.0;
inline constexpr double galacticSupernovaRemnantMaximumYears = 15'000.0;
inline constexpr std::uint64_t galacticSupernovaHashDomainSalt = 0x535550524E4F5641ULL;

[[nodiscard]] inline double smoothstepSupernovaWindow(double lowerEdge, double upperEdge, double value) noexcept {
    if (upperEdge <= lowerEdge) {
        return value >= upperEdge ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - lowerEdge) / (upperEdge - lowerEdge), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Evaluates a continuous two-phase visual Galactic Supernova light curve and heuristic expanding remnant
// shell from elapsed time since core-collapse (not a physical Sedov-Taylor R ~ t^(2/5) shock solution):
//   Phase 1 (0..120 days): bright blue-white optical beacon (V ~ -4.5).
//   Phase 2 (120 days..15 kyr): heuristic O[III] cyan-teal + H-alpha crimson-rose remnant ring (0.35..1.60 deg).
[[nodiscard]] inline GalacticSupernovaState evaluateGalacticSupernovaPhase(
    const math::Vector3Double& galacticDirectionUnit, double galacticLatitudeRadians, double filamentPhaseRadians,
    double elapsedSinceCollapseSeconds) noexcept {
    if (!(elapsedSinceCollapseSeconds >= 0.0)) {
        return {};
    }
    const double elapsedDays = elapsedSinceCollapseSeconds / chronology::secondsPerJulianDay;
    const double elapsedYears = elapsedSinceCollapseSeconds / chronology::secondsPerJulianYear;
    if (elapsedYears > galacticSupernovaRemnantMaximumYears) {
        return {};
    }

    // Phase 1: Optical outburst beacon peaking near V ~ -4.5 during 0..120 days, tapering smoothly by day 155.
    const double breakoutRise = 0.42 + 0.58 * smoothstepSupernovaWindow(0.0, 4.0, elapsedDays);
    const double radioactiveDecline = std::exp(-std::max(0.0, elapsedDays - 14.0) / 52.0);
    const double outburstCutoff = 1.0 - smoothstepSupernovaWindow(96.0, 155.0, elapsedDays);
    const double outburstIntensity = 8.8 * breakoutRise * radioactiveDecline * outburstCutoff;

    // Color cools subtly from intense hot blue-white (shock breakout) toward warm ivory during plateau decay.
    const double coolingProgress = smoothstepSupernovaWindow(8.0, 110.0, elapsedDays);
    const math::Vector3Double colorLinearRgb{
        0.74 + 0.24 * coolingProgress,
        0.89 + 0.05 * coolingProgress,
        1.16 - 0.30 * coolingProgress,
    };

    // Phase 2: Heuristic visual expanding supernova remnant ring (0.35 deg .. 1.60 deg) across 120 days .. 15 kyr.
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    const double remnantOnset = smoothstepSupernovaWindow(95.0, 155.0, elapsedDays);
    const double remnantFade =
        1.0 - smoothstepSupernovaWindow(8'000.0, galacticSupernovaRemnantMaximumYears, elapsedYears);
    const double remnantIntensity = 0.25 * remnantOnset * remnantFade;
    double remnantAngularRadiusRadians = 0.0;
    if (remnantIntensity > 0.0) {
        constexpr double minimumAgeDays = galacticSupernovaOutburstPeakDays;
        constexpr double maximumAgeDays = galacticSupernovaRemnantMaximumYears * 365.25;
        const double logAgeRatio = std::clamp(std::log(std::max(elapsedDays, minimumAgeDays) / minimumAgeDays) /
                                                  std::log(maximumAgeDays / minimumAgeDays),
                                              0.0, 1.0);
        const double apparentRadiusDegrees = 0.35 + 1.25 * std::pow(logAgeRatio, 1.75);
        remnantAngularRadiusRadians = apparentRadiusDegrees * degreesToRadians;
    }

    const bool active = (outburstIntensity > 1.0e-5) || (remnantIntensity > 1.0e-5);
    return {
        .galacticDirectionUnit = math::normalizeVector(galacticDirectionUnit),
        .colorLinearRgb = colorLinearRgb,
        .outburstIntensity = outburstIntensity,
        .remnantIntensity = remnantIntensity,
        .remnantAngularRadiusRadians = remnantAngularRadiusRadians,
        .filamentPhaseRadians = filamentPhaseRadians,
        .elapsedSinceCollapseSeconds = elapsedSinceCollapseSeconds,
        .galacticLatitudeRadians = galacticLatitudeRadians,
        .active = active,
    };
}

// Evaluates the rare seed-driven Galactic Supernova / SNR (~12% of 1 Myr epochs, strictly |b| < 7 deg).
[[nodiscard]] inline GalacticSupernovaState evaluateGalacticSupernovaState(
    const DoubleDoubleValue& geologicalAgeSeconds, std::uint64_t astronomySeed = 0U) noexcept {
    const AstronomyEpochLocation epoch =
        locateAstronomyEpoch(geologicalAgeSeconds, galacticSupernovaEpochDurationSeconds);
    std::uint64_t hashState = mixAstronomySplitMix64(astronomySeed ^ (epoch.epochIndex * 0x9E3779B97F4A7C15ULL) ^
                                                     galacticSupernovaHashDomainSalt);
    if (unitDoubleFromAstronomyHash(hashState) >= galacticSupernovaEpochOccurrenceProbability) {
        return {};
    }

    const auto nextUnitDouble = [&hashState]() noexcept {
        hashState = mixAstronomySplitMix64(hashState);
        return unitDoubleFromAstronomyHash(hashState);
    };

    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    // Place progenitors along the Milky Way plane strictly within |b| <= 6.5 deg (< 7 deg).
    const double galacticLongitudeRadians = 2.0 * std::numbers::pi * nextUnitDouble();
    const double galacticLatitudeRadians =
        (-galacticSupernovaMaximumLatitudeDegrees + 2.0 * galacticSupernovaMaximumLatitudeDegrees * nextUnitDouble()) *
        degreesToRadians;
    const double cosineLatitude = std::cos(galacticLatitudeRadians);
    const math::Vector3Double galacticDirectionUnit{
        cosineLatitude * std::cos(galacticLongitudeRadians),
        cosineLatitude * std::sin(galacticLongitudeRadians),
        std::sin(galacticLatitudeRadians),
    };
    const double filamentPhaseRadians = 2.0 * std::numbers::pi * nextUnitDouble();
    const double phaseRoll = nextUnitDouble();
    const double ageAtEpochStartSeconds =
        phaseRoll < 0.60 ? ((2.0 + 43.0 * nextUnitDouble()) * chronology::secondsPerJulianDay)
                         : ((250.0 + 8'250.0 * nextUnitDouble()) * chronology::secondsPerJulianYear);
    const double elapsedSinceCollapseSeconds = toDoubleValue(epoch.localSecondsInEpoch) + ageAtEpochStartSeconds;
    return evaluateGalacticSupernovaPhase(galacticDirectionUnit, galacticLatitudeRadians, filamentPhaseRadians,
                                          elapsedSinceCollapseSeconds);
}

} // namespace derivean::simulation::astronomy
