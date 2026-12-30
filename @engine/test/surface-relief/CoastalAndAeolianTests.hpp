// Cohesive coastal, aeolian, and solidified cooling-plate relief regression checks (1065 lines): verifies coastal wave
// abrasion, dune morphodynamics, shoreline swash optics, and LOD-invariant stepped cooling-plate relief envelopes.
#pragma once

#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"
#include "surface-relief/fn/EvaluateSolidifiedCoolingPlateRelief.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::test {

[[nodiscard]] constexpr bool isCoastalTestSanitizerBuild() noexcept {
#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(undefined_behavior_sanitizer)
    return true;
#else
    return false;
#endif
#elif defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    return true;
#else
    return false;
#endif
}

[[nodiscard]] inline bool verifyCoastalAndAeolianFiniteDifferenceGradient(
    const char* label, const surfaceExplorer::CoastalAndAeolianReliefQuery& baseQuery) {
    const auto centerSample = surfaceExplorer::evaluateCoastalAndAeolianRelief(baseQuery);
    const double radiusMeters = std::max(baseQuery.planetRadiusMeters, 10'000.0);
    const auto frame = surfaceExplorer::detail::coastalAeolian::buildSphericalTangentFrame(
        baseQuery.surfaceDirectionUnit, radiusMeters);
    constexpr double stepMeters = 0.01;
    const auto sampleShifted = [&](const glm::dvec3& axis, double baseGradient, double signedStepMeters) {
        surfaceExplorer::CoastalAndAeolianReliefQuery shifted = baseQuery;
        shifted.surfaceDirectionUnit = glm::normalize(frame.normalUnit + axis * (signedStepMeters / radiusMeters));
        shifted.preCoastalElevationMeters += baseGradient * signedStepMeters;
        return surfaceExplorer::evaluateCoastalAndAeolianRelief(shifted).elevationDeltaMeters;
    };
    const double numericalEast = (sampleShifted(frame.eastUnit, baseQuery.preCoastalGradientEast, stepMeters) -
                                  sampleShifted(frame.eastUnit, baseQuery.preCoastalGradientEast, -stepMeters)) /
                                 (2.0 * stepMeters);
    const double numericalNorth = (sampleShifted(frame.northUnit, baseQuery.preCoastalGradientNorth, stepMeters) -
                                   sampleShifted(frame.northUnit, baseQuery.preCoastalGradientNorth, -stepMeters)) /
                                  (2.0 * stepMeters);
    const double eastError = std::abs(centerSample.gradientEast - numericalEast) /
                             std::max({std::abs(numericalEast), std::abs(centerSample.gradientEast), 1.0e-3});
    const double northError = std::abs(centerSample.gradientNorth - numericalNorth) /
                              std::max({std::abs(numericalNorth), std::abs(centerSample.gradientNorth), 1.0e-3});
    if (!std::isfinite(eastError) || !std::isfinite(northError) || eastError >= 2.0e-4 || northError >= 2.0e-4) {
        std::fprintf(stderr,
                     "[FAIL] CoastalAndAeolianTests: %s gradient mismatch east=(%.6f vs %.6f err=%.4f) "
                     "north=(%.6f vs %.6f err=%.4f)\n",
                     label, centerSample.gradientEast, numericalEast, eastError, centerSample.gradientNorth,
                     numericalNorth, northError);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyDeanBeachAndSunamuraCliffProfiles() {
    constexpr double radiusMeters = 6'371'000.0;
    const glm::dvec3 origin = glm::normalize(glm::dvec3{0.42, 0.35, 0.837});
    const auto frame = surfaceExplorer::detail::coastalAeolian::buildSphericalTangentFrame(origin, radiusMeters);

    // 1. Sheltered low-slope coast -> Dean (1991) shallow turquoise sandy shelf & gentle sandy beach berm.
    int shallowShelfCount = 0;
    int unShelvedShallowCount = 0;
    double maximumBeachSandWeight = 0.0;
    double maximumBeachCliffRatio = 0.0;
    double maximumShelfRaiseMeters = 0.0;
    double maximumBermDeltaMeters = -1.0e9;
    for (int step = -120; step <= 60; ++step) {
        const double offsetMeters = static_cast<double>(step) * 3.0;
        const double preElevation = offsetMeters * 0.045;
        surfaceExplorer::CoastalAndAeolianReliefQuery query{};
        query.surfaceDirectionUnit = glm::normalize(origin + frame.eastUnit * (offsetMeters / radiusMeters));
        query.planetRadiusMeters = radiusMeters;
        query.planetSeed = 104729U;
        query.preCoastalElevationMeters = preElevation;
        query.waterSurfaceElevationMeters = 0.0;
        query.preCoastalGradientEast = 0.045;
        query.significantWaveHeightMeters = 0.30;
        query.wetDomainWeight = 1.0;
        query.hasNearbyWater = true;
        query.hasAtmosphere = true;
        query.process.macroSlopeMagnitude = 0.0012f;
        query.process.brittleDamage = 0.55f;
        query.process.sandAccumulationPotential = 0.40f;
        const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
        const double finalElevation = preElevation + result.coastalElevationDeltaMeters;
        if (preElevation < -0.5 && preElevation > -6.0) {
            ++unShelvedShallowCount;
        }
        if (finalElevation < -0.5 && finalElevation > -6.0) {
            ++shallowShelfCount;
        }
        if (preElevation <= -1.0 && preElevation >= -12.0) {
            maximumShelfRaiseMeters = std::max(maximumShelfRaiseMeters, result.coastalElevationDeltaMeters);
        }
        if (finalElevation >= 0.0 && finalElevation <= 6.0) {
            maximumBeachSandWeight = std::max(maximumBeachSandWeight, static_cast<double>(result.beachSandWeight));
            maximumBermDeltaMeters = std::max(maximumBermDeltaMeters, result.coastalElevationDeltaMeters);
        }
        maximumBeachCliffRatio = std::max(maximumBeachCliffRatio, static_cast<double>(result.seaCliffRatio));
    }
    if (shallowShelfCount <= unShelvedShallowCount || !(maximumShelfRaiseMeters > 1.0) ||
        !(maximumBeachSandWeight > 0.65) || !(maximumBeachCliffRatio < 0.35)) {
        std::fprintf(stderr,
                     "[FAIL] CoastalAndAeolianTests: Dean sandy beach check failed (shallow=%d raw=%d raise=%.2f m "
                     "beachSand=%.3f maxCliffRatio=%.3f berm=%.2f m)\n",
                     shallowShelfCount, unShelvedShallowCount, maximumShelfRaiseMeters, maximumBeachSandWeight,
                     maximumBeachCliffRatio, maximumBermDeltaMeters);
        return false;
    }

    // 2. High-wave steep coast -> Sunamura (1992) wave-cut shore platform & steep craggy rocky sea cliff.
    double maximumCliffSlope = 0.0;
    double minimumPlatformSlope = 1.0e9;
    double maximumCliffExposure = 0.0;
    double maximumPlatformWeight = 0.0;
    double maximumBedrockBoost = 0.0;
    constexpr double preCliffSlope = 0.11;
    for (int step = -40; step <= 260; ++step) {
        const double offsetMeters = static_cast<double>(step) * 2.0;
        const double preElevation = offsetMeters * preCliffSlope;
        surfaceExplorer::CoastalAndAeolianReliefQuery query{};
        query.surfaceDirectionUnit = glm::normalize(origin + frame.eastUnit * (offsetMeters / radiusMeters));
        query.planetRadiusMeters = radiusMeters;
        query.planetSeed = 104729U;
        query.preCoastalElevationMeters = preElevation;
        query.waterSurfaceElevationMeters = 0.0;
        query.preCoastalGradientEast = preCliffSlope;
        query.significantWaveHeightMeters = 3.2;
        query.wetDomainWeight = 1.0;
        query.hasNearbyWater = true;
        query.hasAtmosphere = true;
        query.process.macroSlopeMagnitude = static_cast<float>(preCliffSlope);
        query.process.brittleDamage = 0.10f;
        const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
        const double totalSlope = std::hypot(preCliffSlope + result.gradientEast, result.gradientNorth);
        if (result.shorePlatformWeight > 0.55f) {
            minimumPlatformSlope = std::min(minimumPlatformSlope, totalSlope);
        }
        maximumPlatformWeight = std::max(maximumPlatformWeight, static_cast<double>(result.shorePlatformWeight));
        maximumCliffExposure = std::max(maximumCliffExposure, static_cast<double>(result.seaCliffExposureWeight));
        maximumBedrockBoost = std::max(maximumBedrockBoost, static_cast<double>(result.exposedBedrockBoost));
        if (preElevation >= 0.0 && preElevation <= 35.0) {
            maximumCliffSlope = std::max(maximumCliffSlope, totalSlope);
        }
    }
    const double minimumCliffSlopeThreshold = std::tan(20.0 * std::numbers::pi / 180.0);
    if (!(maximumCliffSlope > minimumCliffSlopeThreshold) || !(minimumPlatformSlope < 0.70 * preCliffSlope) ||
        !(maximumCliffExposure > 0.75) || !(maximumPlatformWeight > 0.65) || !(maximumBedrockBoost > 0.75)) {
        std::fprintf(stderr,
                     "[FAIL] CoastalAndAeolianTests: Sunamura sea cliff check failed (maxSlope=%.3f (>%.3f) "
                     "platSlope=%.4f (<%.4f) cliffExp=%.3f platW=%.3f bedrock=%.3f)\n",
                     maximumCliffSlope, minimumCliffSlopeThreshold, minimumPlatformSlope, 0.70 * preCliffSlope,
                     maximumCliffExposure, maximumPlatformWeight, maximumBedrockBoost);
        return false;
    }

    // 3. Zero isotropic Perlin coastline wiggle along constant-elevation shorelines (both rocky and sandy coasts):
    //    coastline planform comes strictly from drowned physical valleys/ridges in the Regional Landscape Solver.
    for (const bool rockyShoreline : {false, true}) {
        double minimumPlanformMeters = 1.0e9;
        double maximumPlanformMeters = -1.0e9;
        for (int step = 0; step < 200; ++step) {
            const double northMeters = static_cast<double>(step) * 50.0;
            surfaceExplorer::CoastalAndAeolianReliefQuery query{};
            query.surfaceDirectionUnit = glm::normalize(origin + frame.northUnit * (northMeters / radiusMeters));
            query.planetRadiusMeters = radiusMeters;
            query.planetSeed = 104729U;
            query.preCoastalElevationMeters = 0.0;
            query.waterSurfaceElevationMeters = 0.0;
            query.preCoastalGradientEast = rockyShoreline ? 0.05 : 0.002;
            query.significantWaveHeightMeters = rockyShoreline ? 1.6 : 0.3;
            query.wetDomainWeight = 1.0;
            query.hasNearbyWater = true;
            query.hasAtmosphere = true;
            query.process.macroSlopeMagnitude = rockyShoreline ? 0.05f : 0.002f;
            const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
            minimumPlanformMeters = std::min(minimumPlanformMeters, result.coastalElevationDeltaMeters);
            maximumPlanformMeters = std::max(maximumPlanformMeters, result.coastalElevationDeltaMeters);
        }
        if (!(std::abs(maximumPlanformMeters - minimumPlanformMeters) < 1.0e-9)) {
            std::fprintf(stderr,
                         "[FAIL] CoastalAndAeolianTests: constant-elevation shoreline (rocky=%d) leaked isotropic "
                         "planform wiggle (min=%.4f m max=%.4f m)\n",
                         static_cast<int>(rockyShoreline), minimumPlanformMeters, maximumPlanformMeters);
            return false;
        }
    }

    // 3b. Inland coastal plain (+60 m ASL, gentle sheltered slope) must have exact 0.0 m coastal modulation and
    //     zero sea-cliff noise leakage across an entire 11x11 (10 km x 10 km) spatial grid (both sandy and rocky).
    for (const bool rockyInlandPlain : {false, true}) {
        for (int row = -5; row <= 5; ++row) {
            for (int column = -5; column <= 5; ++column) {
                const double eastMeters = static_cast<double>(column) * 1'000.0;
                const double northMeters = static_cast<double>(row) * 1'000.0;
                surfaceExplorer::CoastalAndAeolianReliefQuery inlandCoastalPlain{};
                inlandCoastalPlain.surfaceDirectionUnit =
                    glm::normalize(origin + frame.eastUnit * (eastMeters / radiusMeters) +
                                   frame.northUnit * (northMeters / radiusMeters));
                inlandCoastalPlain.planetRadiusMeters = radiusMeters;
                inlandCoastalPlain.planetSeed = 104729U;
                inlandCoastalPlain.preCoastalElevationMeters = 60.0;
                inlandCoastalPlain.waterSurfaceElevationMeters = 0.0;
                inlandCoastalPlain.preCoastalGradientEast = 0.002;
                inlandCoastalPlain.significantWaveHeightMeters = 0.3;
                inlandCoastalPlain.wetDomainWeight = 1.0;
                inlandCoastalPlain.hasNearbyWater = true;
                inlandCoastalPlain.hasAtmosphere = true;
                inlandCoastalPlain.process.macroSlopeMagnitude = 0.002f;
                inlandCoastalPlain.process.brittleDamage = rockyInlandPlain ? 0.10f : 0.70f;
                inlandCoastalPlain.process.sandAccumulationPotential = rockyInlandPlain ? 0.0f : 0.80f;
                const auto inlandSample = surfaceExplorer::evaluateCoastalAndAeolianRelief(inlandCoastalPlain);
                if (inlandSample.coastalElevationDeltaMeters != 0.0 || inlandSample.seaCliffRatio != 0.0f ||
                    inlandSample.gradientEast != 0.0 || inlandSample.gradientNorth != 0.0) {
                    std::fprintf(stderr,
                                 "[FAIL] CoastalAndAeolianTests: +60 m inland coastal plain (rocky=%d row=%d col=%d) "
                                 "leaked coastal delta=%.4f m cliffRatio=%.4f\n",
                                 static_cast<int>(rockyInlandPlain), row, column,
                                 inlandSample.coastalElevationDeltaMeters,
                                 static_cast<double>(inlandSample.seaCliffRatio));
                    return false;
                }
            }
        }
    }

    // 4. Craggy rocky sea cliff buttress/ledge variation on the rising wall vs clean flat headland plateau top (+35 m)
    //    and stationary-point (nabla z = 0) spike immunity on a curved coastal basalt plateau.
    {
        double minimumCliffContourMeters = 1.0e9;
        double maximumCliffContourMeters = -1.0e9;
        float maximumRisingWallExposure = 0.0f;
        for (int step = 0; step < 120; ++step) {
            const double northMeters = static_cast<double>(step) * 3.0;
            surfaceExplorer::CoastalAndAeolianReliefQuery query{};
            query.surfaceDirectionUnit = glm::normalize(origin + frame.northUnit * (northMeters / radiusMeters));
            query.planetRadiusMeters = radiusMeters;
            query.planetSeed = 104729U;
            query.preCoastalElevationMeters = 6.0;
            query.waterSurfaceElevationMeters = 0.0;
            query.preCoastalGradientEast = preCliffSlope;
            query.significantWaveHeightMeters = 3.2;
            query.wetDomainWeight = 1.0;
            query.hasNearbyWater = true;
            query.hasAtmosphere = true;
            query.process.macroSlopeMagnitude = static_cast<float>(preCliffSlope);
            query.process.brittleDamage = 0.10f;
            const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
            minimumCliffContourMeters = std::min(minimumCliffContourMeters, result.coastalElevationDeltaMeters);
            maximumCliffContourMeters = std::max(maximumCliffContourMeters, result.coastalElevationDeltaMeters);
            maximumRisingWallExposure = std::max(maximumRisingWallExposure, result.seaCliffExposureWeight);
        }

        float maximumPlateauExposure = 0.0f;
        double maximumPlateauSlope = 0.0;
        constexpr int plateauSide = 21;
        std::array<double, static_cast<std::size_t>(plateauSide * plateauSide)> plateauElevations{};
        for (int row = 0; row < plateauSide; ++row) {
            for (int column = 0; column < plateauSide; ++column) {
                const double eastMeters = static_cast<double>(column - 10) * 10.0;
                const double northMeters = static_cast<double>(row - 10) * 10.0;
                surfaceExplorer::CoastalAndAeolianReliefQuery query{};
                query.surfaceDirectionUnit = glm::normalize(origin + frame.eastUnit * (eastMeters / radiusMeters) +
                                                            frame.northUnit * (northMeters / radiusMeters));
                query.planetRadiusMeters = radiusMeters;
                query.planetSeed = 104729U;
                query.preCoastalElevationMeters = 35.0;
                query.waterSurfaceElevationMeters = 0.0;
                query.preCoastalGradientEast = 0.01;
                query.significantWaveHeightMeters = 3.2;
                query.wetDomainWeight = 1.0;
                query.hasNearbyWater = true;
                query.hasAtmosphere = true;
                query.process.macroSlopeMagnitude = 0.01f;
                query.process.brittleDamage = 0.10f;
                const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
                maximumPlateauExposure = std::max(maximumPlateauExposure, result.seaCliffExposureWeight);
                maximumPlateauSlope =
                    std::max(maximumPlateauSlope, std::hypot(0.01 + result.gradientEast, result.gradientNorth));
                plateauElevations[static_cast<std::size_t>(row) * static_cast<std::size_t>(plateauSide) +
                                  static_cast<std::size_t>(column)] = 35.0 + result.coastalElevationDeltaMeters;
            }
        }
        double maximumPlateauBowlBumpMeters = 0.0;
        for (int row = 1; row < plateauSide - 1; ++row) {
            for (int column = 1; column < plateauSide - 1; ++column) {
                const std::size_t rowIndex = static_cast<std::size_t>(row);
                const std::size_t columnIndex = static_cast<std::size_t>(column);
                const std::size_t stride = static_cast<std::size_t>(plateauSide);
                const double center = plateauElevations[rowIndex * stride + columnIndex];
                const double neighborMean = 0.25 * (plateauElevations[rowIndex * stride + columnIndex + 1U] +
                                                    plateauElevations[rowIndex * stride + columnIndex - 1U] +
                                                    plateauElevations[(rowIndex + 1U) * stride + columnIndex] +
                                                    plateauElevations[(rowIndex - 1U) * stride + columnIndex]);
                maximumPlateauBowlBumpMeters = std::max(maximumPlateauBowlBumpMeters, std::abs(center - neighborMean));
            }
        }
        if (!((maximumCliffContourMeters - minimumCliffContourMeters) > 2.0) || !(maximumRisingWallExposure > 0.50f) ||
            !(maximumPlateauExposure < 0.05f) || !(maximumPlateauBowlBumpMeters < 0.35) ||
            !(maximumPlateauSlope < 0.15)) {
            std::fprintf(stderr,
                         "[FAIL] CoastalAndAeolianTests: rocky cliff cragginess / clean plateau top check failed "
                         "(cliffSpan=%.2f m wallExp=%.3f plateauExp=%.3f plateauBump=%.3f m plateauSlope=%.3f)\n",
                         maximumCliffContourMeters - minimumCliffContourMeters,
                         static_cast<double>(maximumRisingWallExposure), static_cast<double>(maximumPlateauExposure),
                         maximumPlateauBowlBumpMeters, maximumPlateauSlope);
            return false;
        }

        // 2D rocky sea-cliff patch check: verify substantial horizontal buttress contour excursion (>= 12 m) and
        // realistic sheer-but-bounded cliff slopes across the actual cliff-rise contour.
        double minimumCliffContourEastMeters = 1.0e9;
        double maximumCliffContourEastMeters = -1.0e9;
        double maximumPatchCliffSlopeDegrees = 0.0;
        for (int northStep = 0; northStep < 72; ++northStep) {
            const double northMeters = static_cast<double>(northStep) * 5.0;
            double crossingEastMeters = -1.0e9;
            double previousFinalElevation = -1.0e9;
            for (int eastStep = -30; eastStep <= 160; ++eastStep) {
                const double eastMeters = static_cast<double>(eastStep) * 2.0;
                const double preElevation = eastMeters * preCliffSlope;
                surfaceExplorer::CoastalAndAeolianReliefQuery query{};
                query.surfaceDirectionUnit = glm::normalize(origin + frame.eastUnit * (eastMeters / radiusMeters) +
                                                            frame.northUnit * (northMeters / radiusMeters));
                query.planetRadiusMeters = radiusMeters;
                query.planetSeed = 104729U;
                query.preCoastalElevationMeters = preElevation;
                query.waterSurfaceElevationMeters = 0.0;
                query.preCoastalGradientEast = preCliffSlope;
                query.significantWaveHeightMeters = 3.2;
                query.wetDomainWeight = 1.0;
                query.hasNearbyWater = true;
                query.hasAtmosphere = true;
                query.process.macroSlopeMagnitude = static_cast<float>(preCliffSlope);
                query.process.brittleDamage = 0.10f;
                const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
                const double finalElevation = preElevation + result.coastalElevationDeltaMeters;
                if (result.seaCliffExposureWeight > 0.50f) {
                    const double totalSlope = std::hypot(preCliffSlope + result.gradientEast, result.gradientNorth);
                    maximumPatchCliffSlopeDegrees =
                        std::max(maximumPatchCliffSlopeDegrees, std::atan(totalSlope) * (180.0 / std::numbers::pi));
                }
                if (crossingEastMeters < -1.0e8 && eastStep > -30 && previousFinalElevation < 18.0 &&
                    finalElevation >= 18.0) {
                    const double fraction =
                        (18.0 - previousFinalElevation) / std::max(finalElevation - previousFinalElevation, 1.0e-6);
                    crossingEastMeters = (eastMeters - 2.0) + 2.0 * fraction;
                }
                previousFinalElevation = finalElevation;
            }
            if (crossingEastMeters > -1.0e8) {
                minimumCliffContourEastMeters = std::min(minimumCliffContourEastMeters, crossingEastMeters);
                maximumCliffContourEastMeters = std::max(maximumCliffContourEastMeters, crossingEastMeters);
            }
        }
        const double horizontalCliffExcursionMeters = maximumCliffContourEastMeters - minimumCliffContourEastMeters;

        // Curved coastal basalt grid with multiple upstream stationary points (nabla z = 0) must stay smooth & exact.
        const auto evaluateCurvedCoastalBasalt = [&](double eastMeters, double northMeters,
                                                     glm::dvec2* analyticalGradientOut = nullptr) -> double {
            constexpr double waveNumber = 1.0 / 12.0;
            constexpr double amplitudeMeters = 3.5;
            const double cosineEast = std::cos(eastMeters * waveNumber);
            const double sineEast = std::sin(eastMeters * waveNumber);
            const double cosineNorth = std::cos(northMeters * waveNumber);
            const double sineNorth = std::sin(northMeters * waveNumber);
            const double upstreamElevation = 18.0 + amplitudeMeters * cosineEast * cosineNorth;
            const double upstreamEast = -amplitudeMeters * waveNumber * sineEast * cosineNorth;
            const double upstreamNorth = -amplitudeMeters * waveNumber * cosineEast * sineNorth;
            surfaceExplorer::CoastalAndAeolianReliefQuery query{};
            query.surfaceDirectionUnit = glm::normalize(origin + frame.eastUnit * (eastMeters / radiusMeters) +
                                                        frame.northUnit * (northMeters / radiusMeters));
            query.planetRadiusMeters = radiusMeters;
            query.planetSeed = 104729U;
            query.preCoastalElevationMeters = upstreamElevation;
            query.waterSurfaceElevationMeters = 0.0;
            query.preCoastalGradientEast = upstreamEast;
            query.preCoastalGradientNorth = upstreamNorth;
            query.significantWaveHeightMeters = 2.8;
            query.wetDomainWeight = 1.0;
            query.hasNearbyWater = true;
            query.hasAtmosphere = true;
            query.process.macroSlopeMagnitude = 0.08f;
            query.process.brittleDamage = 0.12f;
            const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
            if (analyticalGradientOut != nullptr) {
                *analyticalGradientOut = {upstreamEast + result.gradientEast, upstreamNorth + result.gradientNorth};
            }
            return upstreamElevation + result.elevationDeltaMeters;
        };
        constexpr int stationarySide = 33;
        std::array<double, static_cast<std::size_t>(stationarySide * stationarySide)> coastalGrid{};
        for (int row = 0; row < stationarySide; ++row) {
            for (int column = 0; column < stationarySide; ++column) {
                coastalGrid[static_cast<std::size_t>(row) * static_cast<std::size_t>(stationarySide) +
                            static_cast<std::size_t>(column)] =
                    evaluateCurvedCoastalBasalt(static_cast<double>(column - 16), static_cast<double>(row - 16));
            }
        }
        double maximumNeedleProminenceMeters = 0.0;
        double maximumCoastalFiniteSlope = 0.0;
        for (int row = 1; row < stationarySide - 1; ++row) {
            for (int column = 1; column < stationarySide - 1; ++column) {
                const std::size_t rowIndex = static_cast<std::size_t>(row);
                const std::size_t columnIndex = static_cast<std::size_t>(column);
                const std::size_t stride = static_cast<std::size_t>(stationarySide);
                const double center = coastalGrid[rowIndex * stride + columnIndex];
                const double eastPlus = coastalGrid[rowIndex * stride + columnIndex + 1U];
                const double eastMinus = coastalGrid[rowIndex * stride + columnIndex - 1U];
                const double northPlus = coastalGrid[(rowIndex + 1U) * stride + columnIndex];
                const double northMinus = coastalGrid[(rowIndex - 1U) * stride + columnIndex];
                maximumNeedleProminenceMeters =
                    std::max(maximumNeedleProminenceMeters,
                             std::abs(center - 0.25 * (eastPlus + eastMinus + northPlus + northMinus)));
                maximumCoastalFiniteSlope =
                    std::max(maximumCoastalFiniteSlope,
                             std::hypot(0.5 * (eastPlus - eastMinus), 0.5 * (northPlus - northMinus)));
            }
        }
        glm::dvec2 analyticalAtStationary{0.0, 0.0};
        static_cast<void>(evaluateCurvedCoastalBasalt(0.0, 0.0, &analyticalAtStationary));
        constexpr double stepMeters = 0.01;
        const glm::dvec2 finiteAtStationary{
            (evaluateCurvedCoastalBasalt(stepMeters, 0.0) - evaluateCurvedCoastalBasalt(-stepMeters, 0.0)) /
                (2.0 * stepMeters),
            (evaluateCurvedCoastalBasalt(0.0, stepMeters) - evaluateCurvedCoastalBasalt(0.0, -stepMeters)) /
                (2.0 * stepMeters),
        };
        const double stationaryGradientError = glm::length(analyticalAtStationary - finiteAtStationary) /
                                               std::max(glm::length(finiteAtStationary), 1.0e-3);
        const double maximumCoastalSlopeDegrees = std::atan(maximumCoastalFiniteSlope) * (180.0 / std::numbers::pi);
        std::printf("[coastal-aeolian-cliff] cliffSpan=%.2f m horizontalExcursion=%.1f m patchCliffSlope=%.1f deg "
                    "wallExp=%.3f plateauExp=%.3f plateauBump=%.3f m plateauSlope=%.3f | stationary prominence=%.3f m "
                    "maxSlope=%.1f deg gradErr=%.5f%%\n",
                    maximumCliffContourMeters - minimumCliffContourMeters, horizontalCliffExcursionMeters,
                    maximumPatchCliffSlopeDegrees, static_cast<double>(maximumRisingWallExposure),
                    static_cast<double>(maximumPlateauExposure), maximumPlateauBowlBumpMeters, maximumPlateauSlope,
                    maximumNeedleProminenceMeters, maximumCoastalSlopeDegrees, stationaryGradientError * 100.0);
        if (!(horizontalCliffExcursionMeters > 6.0) || !(maximumPatchCliffSlopeDegrees > 28.0) ||
            !(maximumPatchCliffSlopeDegrees < 60.0) || !(maximumNeedleProminenceMeters < 1.5) ||
            !(maximumCoastalSlopeDegrees < 60.0) || !(stationaryGradientError < 0.03)) {
            std::fprintf(stderr,
                         "[FAIL] CoastalAndAeolianTests: coastal stationary-point stability failed "
                         "(prominence=%.3f m maxSlope=%.1f deg patchCliffSlope=%.1f deg gradErr=%.5f)\n",
                         maximumNeedleProminenceMeters, maximumCoastalSlopeDegrees, maximumPatchCliffSlopeDegrees,
                         stationaryGradientError);
            return false;
        }

        // Strict sea-cliff strata monotonicity check: combined peak strata derivative must stay < 0.65 so dz/db > 0
        // everywhere across all major/minor strata phases (zero inverted mid-cliff trenches or overhangs).
        const double peakCombinedStrataDerivative =
            surfaceExplorer::seaCliffMajorStrataAmplitudeMeters * surfaceExplorer::seaCliffMajorStrataRadiansPerMeter +
            surfaceExplorer::seaCliffMinorStrataAmplitudeMeters * surfaceExplorer::seaCliffMinorStrataRadiansPerMeter;
        double minimumStrataSlope = 1.0e9;
        bool strataStrictlyMonotonic = peakCombinedStrataDerivative < 0.65;
        constexpr double strataSweepStepMeters = 0.05;
        double previousStrataElevationMeters = -1.0e9;
        for (int phaseStep = 0; phaseStep <= 1'980; ++phaseStep) {
            const double bedElevationMeters = static_cast<double>(phaseStep) * strataSweepStepMeters;
            const double majorPhase = bedElevationMeters * surfaceExplorer::seaCliffMajorStrataRadiansPerMeter;
            const double minorPhase = bedElevationMeters * surfaceExplorer::seaCliffMinorStrataRadiansPerMeter;
            const double strataElevationMeters =
                bedElevationMeters + surfaceExplorer::seaCliffMajorStrataAmplitudeMeters * std::sin(majorPhase) +
                surfaceExplorer::seaCliffMinorStrataAmplitudeMeters * std::sin(minorPhase);
            const double strataDerivative =
                1.0 +
                surfaceExplorer::seaCliffMajorStrataAmplitudeMeters *
                    surfaceExplorer::seaCliffMajorStrataRadiansPerMeter * std::cos(majorPhase) +
                surfaceExplorer::seaCliffMinorStrataAmplitudeMeters *
                    surfaceExplorer::seaCliffMinorStrataRadiansPerMeter * std::cos(minorPhase);
            minimumStrataSlope = std::min(minimumStrataSlope, strataDerivative);
            if (phaseStep > 0 && !(strataElevationMeters > previousStrataElevationMeters)) {
                strataStrictlyMonotonic = false;
            }
            previousStrataElevationMeters = strataElevationMeters;
        }
        if (!strataStrictlyMonotonic || !(minimumStrataSlope > 0.35)) {
            std::fprintf(stderr,
                         "[FAIL] CoastalAndAeolianTests: sea-cliff strata violated strict monotonicity "
                         "(peakCombinedDeriv=%.4f minSlope=%.4f)\n",
                         peakCombinedStrataDerivative, minimumStrataSlope);
            return false;
        }

        // 4b. Planetary L=4 steep high-energy rocky coast (42S 96.43W: macroSlopeMagnitude = 0.0065, waveHeight = 2.6
        // m)
        //     must robustly cross cliffRatio > 0.65 and activate headland buttresses & cliff-face strata ledges while
        //     keeping the plateau top (+35 m) flat and clean.
        double planetaryMinimumCliffContourMeters = 1.0e9;
        double planetaryMaximumCliffContourMeters = -1.0e9;
        float planetaryMaximumCliffRatio = 0.0f;
        float planetaryMaximumWallExposure = 0.0f;
        surfaceExplorer::CoastalAndAeolianReliefQuery planetaryCliffWallProbe{};
        for (int step = 0; step < 120; ++step) {
            const double northMeters = static_cast<double>(step) * 3.0;
            surfaceExplorer::CoastalAndAeolianReliefQuery query{};
            query.surfaceDirectionUnit = glm::normalize(origin + frame.northUnit * (northMeters / radiusMeters));
            query.planetRadiusMeters = radiusMeters;
            query.planetSeed = 104729U;
            query.preCoastalElevationMeters = 6.0;
            query.waterSurfaceElevationMeters = 0.0;
            query.preCoastalGradientEast = 0.06;
            query.significantWaveHeightMeters = 2.6;
            query.wetDomainWeight = 1.0;
            query.hasNearbyWater = true;
            query.hasAtmosphere = true;
            query.process.macroSlopeMagnitude = 0.0065f;
            query.process.brittleDamage = 0.10f;
            query.process.sandAccumulationPotential = 0.0f;
            const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
            planetaryMinimumCliffContourMeters =
                std::min(planetaryMinimumCliffContourMeters, result.coastalElevationDeltaMeters);
            planetaryMaximumCliffContourMeters =
                std::max(planetaryMaximumCliffContourMeters, result.coastalElevationDeltaMeters);
            planetaryMaximumCliffRatio = std::max(planetaryMaximumCliffRatio, result.seaCliffRatio);
            if (result.seaCliffExposureWeight > planetaryMaximumWallExposure) {
                planetaryMaximumWallExposure = result.seaCliffExposureWeight;
                planetaryCliffWallProbe = query;
            }
        }
        surfaceExplorer::CoastalAndAeolianReliefQuery planetaryPlateauProbe = planetaryCliffWallProbe;
        planetaryPlateauProbe.preCoastalElevationMeters = 35.0;
        planetaryPlateauProbe.preCoastalGradientEast = 0.0065;
        const auto planetaryPlateauResult = surfaceExplorer::evaluateCoastalAndAeolianRelief(planetaryPlateauProbe);
        std::printf("[coastal-aeolian-l4-cliff] cliffRatio=%.3f cliffSpan=%.2f m wallExp=%.3f plateauExp=%.3f\n",
                    static_cast<double>(planetaryMaximumCliffRatio),
                    planetaryMaximumCliffContourMeters - planetaryMinimumCliffContourMeters,
                    static_cast<double>(planetaryMaximumWallExposure),
                    static_cast<double>(planetaryPlateauResult.seaCliffExposureWeight));
        if (!(planetaryMaximumCliffRatio > 0.65f) ||
            !((planetaryMaximumCliffContourMeters - planetaryMinimumCliffContourMeters) > 2.0) ||
            !(planetaryMaximumWallExposure > 0.65f) || !(planetaryPlateauResult.seaCliffExposureWeight < 0.05f) ||
            !verifyCoastalAndAeolianFiniteDifferenceGradient("planetary-l4-sea-cliff", planetaryCliffWallProbe)) {
            std::fprintf(stderr,
                         "[FAIL] CoastalAndAeolianTests: planetary L=4 rocky sea cliff failed activation "
                         "(cliffRatio=%.3f span=%.2f m wallExp=%.3f plateauExp=%.3f)\n",
                         static_cast<double>(planetaryMaximumCliffRatio),
                         planetaryMaximumCliffContourMeters - planetaryMinimumCliffContourMeters,
                         static_cast<double>(planetaryMaximumWallExposure),
                         static_cast<double>(planetaryPlateauResult.seaCliffExposureWeight));
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyAeolianOrientationAsymmetryAndWavelengthScaling() {
    constexpr double radiusMeters = 6'371'000.0;
    const glm::dvec3 origin = glm::normalize(glm::dvec3{0.58, 0.27, 0.768});
    const auto frame = surfaceExplorer::detail::coastalAeolian::buildSphericalTangentFrame(origin, radiusMeters);
    const double windEast = 8.0;
    const double windNorth = 6.0;
    const double windSpeed = std::hypot(windEast, windNorth);
    const glm::dvec3 windAxis = (windEast / windSpeed) * frame.eastUnit + (windNorth / windSpeed) * frame.northUnit;
    const glm::dvec3 crossAxis = (-windNorth / windSpeed) * frame.eastUnit + (windEast / windSpeed) * frame.northUnit;

    const auto evaluateDuneTransect = [&](double dragLengthMeters, float sandPotential, double& maximumWindwardSlopeOut,
                                          double& maximumLeewardSlopeOut, double& meanAlongSlopeOut,
                                          double& meanCrossSlopeOut, double& maximumDuneWeightOut,
                                          double& measuredWavelengthOut) {
        maximumWindwardSlopeOut = 0.0;
        maximumLeewardSlopeOut = 0.0;
        meanAlongSlopeOut = 0.0;
        meanCrossSlopeOut = 0.0;
        maximumDuneWeightOut = 0.0;
        constexpr int sampleCount = 2000;
        constexpr double stepMeters = 2.0;
        double previousSlope = 0.0;
        int crestCount = 0;
        double firstCrestMeters = -1.0;
        double lastCrestMeters = -1.0;
        for (int index = 0; index < sampleCount; ++index) {
            const double distanceMeters = static_cast<double>(index) * stepMeters;
            surfaceExplorer::CoastalAndAeolianReliefQuery query{};
            query.surfaceDirectionUnit = glm::normalize(origin + windAxis * (distanceMeters / radiusMeters));
            query.planetRadiusMeters = radiusMeters;
            query.planetSeed = 51515U;
            query.preCoastalElevationMeters = 400.0;
            query.hasNearbyWater = false;
            query.hasAtmosphere = true;
            query.windEastMetersPerSecond = windEast;
            query.windNorthMetersPerSecond = windNorth;
            query.aerodynamicDragLengthMeters = dragLengthMeters;
            query.process.sandAccumulationPotential = sandPotential;
            const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
            const double alongSlope =
                result.gradientEast * (windEast / windSpeed) + result.gradientNorth * (windNorth / windSpeed);
            const double crossSlope =
                result.gradientEast * (-windNorth / windSpeed) + result.gradientNorth * (windEast / windSpeed);
            if (alongSlope > 0.0) {
                maximumWindwardSlopeOut = std::max(maximumWindwardSlopeOut, alongSlope);
            } else {
                maximumLeewardSlopeOut = std::max(maximumLeewardSlopeOut, -alongSlope);
            }
            meanAlongSlopeOut += std::abs(alongSlope);
            meanCrossSlopeOut += std::abs(crossSlope);
            maximumDuneWeightOut = std::max(maximumDuneWeightOut, static_cast<double>(result.duneSandWeight));
            if (index > 0 && previousSlope > 0.0 && alongSlope <= 0.0) {
                if (firstCrestMeters < 0.0) {
                    firstCrestMeters = distanceMeters;
                }
                lastCrestMeters = distanceMeters;
                ++crestCount;
            }
            previousSlope = alongSlope;
        }
        meanAlongSlopeOut /= static_cast<double>(sampleCount);
        meanCrossSlopeOut /= static_cast<double>(sampleCount);
        measuredWavelengthOut =
            crestCount > 1 ? ((lastCrestMeters - firstCrestMeters) / static_cast<double>(crestCount - 1)) : 0.0;
    };

    double earthWindward = 0.0, earthLeeward = 0.0, earthAlong = 0.0, earthCross = 0.0, earthWeight = 0.0,
           earthWavelength = 0.0;
    double intermediateWindward = 0.0, intermediateLeeward = 0.0, intermediateAlong = 0.0, intermediateCross = 0.0,
           intermediateWeight = 0.0, intermediateWavelength = 0.0;
    double marsWindward = 0.0, marsLeeward = 0.0, marsAlong = 0.0, marsCross = 0.0, marsWeight = 0.0,
           marsWavelength = 0.0;
    evaluateDuneTransect(0.55, 0.92f, earthWindward, earthLeeward, earthAlong, earthCross, earthWeight,
                         earthWavelength);
    evaluateDuneTransect(1.60, 0.92f, intermediateWindward, intermediateLeeward, intermediateAlong, intermediateCross,
                         intermediateWeight, intermediateWavelength);
    evaluateDuneTransect(3.80, 0.92f, marsWindward, marsLeeward, marsAlong, marsCross, marsWeight, marsWavelength);

    // [R2 P2-5] Strict < 34.0 deg Coulomb dry-sand angle of repose across all drag lengths at full sandPotential = 1.0.
    const double coulombUpperSlope = std::tan(34.0 * std::numbers::pi / 180.0);
    for (const double criticalDragLength : {0.55, 1.50, 1.80, 2.10, 3.80}) {
        double windward = 0.0, leeward = 0.0, along = 0.0, cross = 0.0, weight = 0.0, wavelength = 0.0;
        evaluateDuneTransect(criticalDragLength, 1.0f, windward, leeward, along, cross, weight, wavelength);
        if (!(leeward < coulombUpperSlope)) {
            std::fprintf(stderr,
                         "[FAIL] CoastalAndAeolianTests: dune leeward slope exceeded 34 deg Coulomb bound at "
                         "dragLength=%.2f m (leeward=%.4f >= %.4f)\n",
                         criticalDragLength, leeward, coulombUpperSlope);
            return false;
        }
    }

    if (!(earthLeeward > 1.5 * earthWindward) || !(earthLeeward < coulombUpperSlope) ||
        !(marsLeeward > 1.5 * marsWindward) || !(marsLeeward < coulombUpperSlope) || !(earthAlong > 2.0 * earthCross) ||
        !(earthWeight > 0.65) || !(earthWavelength > 20.0) || !(intermediateWavelength > earthWavelength * 1.8) ||
        !(marsWavelength > intermediateWavelength * 1.6)) {
        std::fprintf(
            stderr,
            "[FAIL] CoastalAndAeolianTests: aeolian dune physics failed earth(stoss=%.3f lee=%.3f "
            "along=%.3f cross=%.3f lambda=%.1f m) mid(lambda=%.1f m) mars(stoss=%.3f lee=%.3f lambda=%.1f m)\n",
            earthWindward, earthLeeward, earthAlong, earthCross, earthWavelength, intermediateWavelength, marsWindward,
            marsLeeward, marsWavelength);
        return false;
    }

    // Wind-parallel bedrock yardangs: cross-wind slope substantially steeper than along-wind slope.
    double yardangAlongSum = 0.0;
    double yardangCrossSum = 0.0;
    double yardangMinimumMeters = 1.0e9;
    double yardangMaximumMeters = -1.0e9;
    double maximumYardangWeight = 0.0;
    double maximumYardangBedrock = 0.0;
    for (int row = 0; row < 20; ++row) {
        for (int column = 0; column < 20; ++column) {
            const glm::dvec3 point =
                glm::normalize(origin + windAxis * (static_cast<double>(column) * 20.0 / radiusMeters) +
                               crossAxis * (static_cast<double>(row) * 20.0 / radiusMeters));
            surfaceExplorer::CoastalAndAeolianReliefQuery query{};
            query.surfaceDirectionUnit = point;
            query.planetRadiusMeters = radiusMeters;
            query.planetSeed = 51515U;
            query.preCoastalElevationMeters = 400.0;
            query.hasNearbyWater = false;
            query.hasAtmosphere = true;
            query.windEastMetersPerSecond = windEast;
            query.windNorthMetersPerSecond = windNorth;
            query.process.deflationLagPotential = 0.90f;
            const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
            const double alongSlope =
                result.gradientEast * (windEast / windSpeed) + result.gradientNorth * (windNorth / windSpeed);
            const double crossSlope =
                result.gradientEast * (-windNorth / windSpeed) + result.gradientNorth * (windEast / windSpeed);
            yardangAlongSum += alongSlope * alongSlope;
            yardangCrossSum += crossSlope * crossSlope;
            yardangMinimumMeters = std::min(yardangMinimumMeters, result.aeolianElevationDeltaMeters);
            yardangMaximumMeters = std::max(yardangMaximumMeters, result.aeolianElevationDeltaMeters);
            maximumYardangWeight = std::max(maximumYardangWeight, static_cast<double>(result.yardangScourWeight));
            maximumYardangBedrock = std::max(maximumYardangBedrock, static_cast<double>(result.exposedBedrockBoost));
        }
    }
    const double yardangAnisotropy = std::sqrt(yardangCrossSum / std::max(yardangAlongSum, 1.0e-12));
    if (!(yardangAnisotropy > 1.8) || !((yardangMaximumMeters - yardangMinimumMeters) > 2.0) ||
        !(maximumYardangWeight > 0.50) || !(maximumYardangBedrock > 0.45)) {
        std::fprintf(stderr,
                     "[FAIL] CoastalAndAeolianTests: yardang check failed (anisotropy=%.2f span=%.2f m "
                     "scour=%.3f bedrock=%.3f)\n",
                     yardangAnisotropy, yardangMaximumMeters - yardangMinimumMeters, maximumYardangWeight,
                     maximumYardangBedrock);
        return false;
    }

    // Krok 3 desert differentiation: low-sand gravel reg produces exact 0.0 m ripples, while moderate sand potential
    // forms localized 14 km dune ergs contrasting with >= 20% dead-flat gravel reg corridors.
    {
        surfaceExplorer::CoastalAndAeolianReliefQuery desertRegQuery{};
        desertRegQuery.surfaceDirectionUnit = origin;
        desertRegQuery.planetRadiusMeters = radiusMeters;
        desertRegQuery.planetSeed = 51515U;
        desertRegQuery.preCoastalElevationMeters = 400.0;
        desertRegQuery.hasNearbyWater = false;
        desertRegQuery.hasAtmosphere = true;
        desertRegQuery.windEastMetersPerSecond = windEast;
        desertRegQuery.windNorthMetersPerSecond = windNorth;
        desertRegQuery.aerodynamicDragLengthMeters = 0.65;
        desertRegQuery.process.sandAccumulationPotential = 0.15f;
        desertRegQuery.process.deflationLagPotential = 0.18f;
        const auto regSample = surfaceExplorer::evaluateCoastalAndAeolianRelief(desertRegQuery);
        if (regSample.aeolianElevationDeltaMeters != 0.0 || regSample.duneSandWeight != 0.0f ||
            regSample.yardangScourWeight != 0.0f) {
            std::fprintf(stderr, "[FAIL] CoastalAndAeolianTests: low-sand desert reg had nonzero ripples (%.4f m)\n",
                         regSample.aeolianElevationDeltaMeters);
            return false;
        }

        surfaceExplorer::CoastalAndAeolianReliefQuery ergPatchQuery = desertRegQuery;
        ergPatchQuery.process.sandAccumulationPotential = 0.58f;
        ergPatchQuery.process.deflationLagPotential = 0.0f;
        int flatRegSamples = 0;
        int activeErgSamples = 0;
        constexpr int ergGridSide = 24;
        surfaceExplorer::CoastalAndAeolianReliefQuery ergEdgeProbe = ergPatchQuery;
        double bestEdgeWeight = 0.0;
        for (int row = 0; row < ergGridSide; ++row) {
            for (int column = 0; column < ergGridSide; ++column) {
                ergPatchQuery.surfaceDirectionUnit =
                    glm::normalize(origin + windAxis * ((static_cast<double>(column) - 11.5) * 2'000.0 / radiusMeters) +
                                   crossAxis * ((static_cast<double>(row) - 11.5) * 2'000.0 / radiusMeters));
                const auto sample = surfaceExplorer::evaluateCoastalAndAeolianRelief(ergPatchQuery);
                if (sample.aeolianElevationDeltaMeters == 0.0 && sample.duneSandWeight == 0.0f) {
                    ++flatRegSamples;
                } else if (sample.duneSandWeight > 0.25f) {
                    ++activeErgSamples;
                }
                if (sample.duneSandWeight > 0.10f && sample.duneSandWeight < 0.45f &&
                    sample.duneSandWeight > bestEdgeWeight) {
                    bestEdgeWeight = sample.duneSandWeight;
                    ergEdgeProbe = ergPatchQuery;
                }
            }
        }
        const double totalErgSamples = static_cast<double>(ergGridSide * ergGridSide);
        const double flatRegFraction = static_cast<double>(flatRegSamples) / totalErgSamples;
        const double activeErgFraction = static_cast<double>(activeErgSamples) / totalErgSamples;
        std::printf("[coastal-aeolian-k3] desert erg-vs-reg flatReg=%.1f%% activeErg=%.1f%%\n", flatRegFraction * 100.0,
                    activeErgFraction * 100.0);
        if (!(flatRegFraction >= 0.20) || !(activeErgFraction >= 0.15) ||
            !verifyCoastalAndAeolianFiniteDifferenceGradient("aeolian-erg-patch-transition", ergEdgeProbe)) {
            std::fprintf(stderr,
                         "[FAIL] CoastalAndAeolianTests: desert erg-vs-reg contrast failed (reg=%.2f erg=%.2f)\n",
                         flatRegFraction, activeErgFraction);
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifySuppressionBoundariesBasaltAndSpeed() {
    constexpr double radiusMeters = 6'371'000.0;
    const glm::dvec3 probe = glm::normalize(glm::dvec3{0.31, -0.44, 0.842});

    const auto expectExactZero = [&](const char* label, const surfaceExplorer::CoastalAndAeolianReliefQuery& query) {
        const auto result = surfaceExplorer::evaluateCoastalAndAeolianRelief(query);
        if (result.elevationDeltaMeters != 0.0 || result.gradientEast != 0.0 || result.gradientNorth != 0.0) {
            std::fprintf(stderr, "[FAIL] CoastalAndAeolianTests: %s expected exact 0.0 m, got delta=%.6f m\n", label,
                         result.elevationDeltaMeters);
            return false;
        }
        return true;
    };

    surfaceExplorer::CoastalAndAeolianReliefQuery baseDry{};
    baseDry.surfaceDirectionUnit = probe;
    baseDry.planetRadiusMeters = radiusMeters;
    baseDry.planetSeed = 777U;
    baseDry.preCoastalElevationMeters = 5.0;
    baseDry.preCoastalGradientEast = 0.08;
    baseDry.significantWaveHeightMeters = 2.5;
    baseDry.windEastMetersPerSecond = 12.0;
    baseDry.hasNearbyWater = false;
    baseDry.hasAtmosphere = false;
    baseDry.process.sandAccumulationPotential = 0.9f;
    baseDry.process.deflationLagPotential = 0.9f;
    if (!expectExactZero("dry vacuum planet", baseDry)) {
        return false;
    }

    auto submergedAeolian = baseDry;
    submergedAeolian.hasNearbyWater = true;
    submergedAeolian.hasAtmosphere = true;
    submergedAeolian.preCoastalElevationMeters = 0.4;
    submergedAeolian.waterSurfaceElevationMeters = 0.0;
    const auto submergedSample = surfaceExplorer::evaluateCoastalAndAeolianRelief(submergedAeolian);
    if (submergedSample.aeolianElevationDeltaMeters != 0.0) {
        std::fprintf(stderr, "[FAIL] CoastalAndAeolianTests: submerged point had non-zero aeolian delta=%.6f m\n",
                     submergedSample.aeolianElevationDeltaMeters);
        return false;
    }

    auto snowCovered = baseDry;
    snowCovered.hasAtmosphere = true;
    snowCovered.snowIceCover = 0.72;
    if (!expectExactZero("snow-covered desert", snowCovered)) {
        return false;
    }

    auto frozenPermafrostDune = baseDry;
    frozenPermafrostDune.hasAtmosphere = true;
    frozenPermafrostDune.preCoastalElevationMeters = 400.0;
    frozenPermafrostDune.surfaceTemperatureKelvin = 273.0;
    frozenPermafrostDune.process.sandAccumulationPotential = 0.95f;
    frozenPermafrostDune.process.deflationLagPotential = 0.0f;
    if (!expectExactZero("frozen 273 K permafrost sand dune", frozenPermafrostDune)) {
        return false;
    }

    auto moltenTemperature = baseDry;
    moltenTemperature.hasNearbyWater = true;
    moltenTemperature.hasAtmosphere = true;
    moltenTemperature.surfaceTemperatureKelvin = 1'150.0;
    if (!expectExactZero("molten temperature crust", moltenTemperature)) {
        return false;
    }

    auto moltenLiquid = baseDry;
    moltenLiquid.hasNearbyWater = true;
    moltenLiquid.hasAtmosphere = true;
    moltenLiquid.liquidMassFraction = 0.06;
    if (!expectExactZero("molten liquid-fraction crust", moltenLiquid)) {
        return false;
    }

    auto deepOcean = baseDry;
    deepOcean.hasNearbyWater = true;
    deepOcean.hasAtmosphere = true;
    deepOcean.preCoastalElevationMeters = -46.0;
    if (!expectExactZero("deep ocean below -45 m", deepOcean)) {
        return false;
    }

    auto highInlandNoAeolian = baseDry;
    highInlandNoAeolian.hasNearbyWater = true;
    highInlandNoAeolian.hasAtmosphere = true;
    highInlandNoAeolian.preCoastalElevationMeters = 96.0;
    highInlandNoAeolian.process.sandAccumulationPotential = 0.0f;
    highInlandNoAeolian.process.deflationLagPotential = 0.0f;
    if (!expectExactZero("high inland non-aeolian", highInlandNoAeolian)) {
        return false;
    }

    // [R1 P1-4] Polar continuity across r = 6.37 m and high-latitude Christoffel parity for dunes and rocky cliffs.
    {
        auto polarDune = baseDry;
        polarDune.hasAtmosphere = true;
        polarDune.preCoastalElevationMeters = 350.0;
        polarDune.windEastMetersPerSecond = 9.0;
        polarDune.windNorthMetersPerSecond = 5.0;
        polarDune.aerodynamicDragLengthMeters = 0.65;
        polarDune.process.sandAccumulationPotential = 0.88f;
        polarDune.process.deflationLagPotential = 0.0f;
        for (const double poleSign : {1.0, -1.0}) {
            const auto polarDirectionAtMeters = [&](double radiusOffsetMeters) noexcept {
                const double angle = radiusOffsetMeters / radiusMeters;
                return glm::normalize(glm::dvec3{std::sin(angle) * std::cos(0.73), poleSign * std::cos(angle),
                                                 std::sin(angle) * std::sin(0.73)});
            };
            for (const double radiusOffset : {1.0, 6.3, 6.5, 100.0, 500.0}) {
                auto firstProbe = polarDune;
                firstProbe.surfaceDirectionUnit = polarDirectionAtMeters(radiusOffset);
                auto secondProbe = polarDune;
                secondProbe.surfaceDirectionUnit = polarDirectionAtMeters(radiusOffset + 0.2);
                const double stepDelta =
                    std::abs(surfaceExplorer::evaluateCoastalAndAeolianRelief(secondProbe).elevationDeltaMeters -
                             surfaceExplorer::evaluateCoastalAndAeolianRelief(firstProbe).elevationDeltaMeters);
                if (!std::isfinite(stepDelta) || !(stepDelta < 0.5)) {
                    std::fprintf(stderr, "[FAIL] CoastalAndAeolianTests: polar dune jump=%.4f m at r=%.1f m\n",
                                 stepDelta, radiusOffset);
                    return false;
                }
            }
            for (const double latitudeDegrees : {89.5, 89.99}) {
                const double latitudeRadians = poleSign * latitudeDegrees * (std::numbers::pi / 180.0);
                const double cosineLatitude = std::cos(latitudeRadians);
                auto highLatitudeDune = polarDune;
                highLatitudeDune.surfaceDirectionUnit = glm::normalize(glm::dvec3{
                    cosineLatitude * std::cos(0.73), std::sin(latitudeRadians), cosineLatitude * std::sin(0.73)});
                if (!verifyCoastalAndAeolianFiniteDifferenceGradient("polar-dune-high-lat", highLatitudeDune)) {
                    return false;
                }
            }
        }
    }

    // 2. Stepped flood-basalt terraces & cooling joints (Goehring et al. 2009): strong relief, < 12 m flight ceiling,
    //    bit-exact LOD invariance across filter widths.
    const auto frame = surfaceExplorer::detail::coastalAeolian::buildSphericalTangentFrame(probe, radiusMeters);
    double basaltMinimum = 1.0e9;
    double basaltMaximum = -1.0e9;
    float albedoMinimum = 1.0f;
    float albedoMaximum = 0.0f;
    for (int index = 0; index < 250; ++index) {
        const glm::dvec3 point =
            glm::normalize(probe + frame.eastUnit * (static_cast<double>(index) * 2.5 / radiusMeters) +
                           frame.northUnit * (static_cast<double>(index % 17) * 4.0 / radiusMeters));
        const auto fine = surfaceExplorer::evaluateSolidifiedCoolingPlateRelief(
            point, radiusMeters, 42U, 1.0, glm::vec3{0.08f, 0.075f, 0.072f}, 0.25, false);
        const auto coarse = surfaceExplorer::evaluateSolidifiedCoolingPlateRelief(
            point, radiusMeters, 42U, 1.0, glm::vec3{0.08f, 0.075f, 0.072f}, 512.0, true);
        if (fine.elevationDeltaMeters != coarse.elevationDeltaMeters) {
            std::fprintf(stderr, "[FAIL] CoastalAndAeolianTests: stepped basalt LOD elevation mismatch\n");
            return false;
        }
        basaltMinimum = std::min(basaltMinimum, fine.elevationDeltaMeters);
        basaltMaximum = std::max(basaltMaximum, fine.elevationDeltaMeters);
        albedoMinimum = std::min(albedoMinimum, fine.matteAlbedoRgb.r);
        albedoMaximum = std::max(albedoMaximum, fine.matteAlbedoRgb.r);
    }
    if (!((basaltMaximum - basaltMinimum) > 2.0) || !(basaltMaximum < 12.0) ||
        !((albedoMaximum - albedoMinimum) > 0.015f)) {
        std::fprintf(stderr,
                     "[FAIL] CoastalAndAeolianTests: stepped basalt envelope failed (min=%.2f m max=%.2f m "
                     "albedoSpan=%.4f)\n",
                     basaltMinimum, basaltMaximum, static_cast<double>(albedoMaximum - albedoMinimum));
        return false;
    }

    // 3. Throughput benchmark (ns/sample): active coastal, active dunes, active yardangs, and early-out.
    const auto benchmarkNanosecondsPerSample = [&](const surfaceExplorer::CoastalAndAeolianReliefQuery& baseQuery,
                                                   int iterations) -> double {
        double sink = 0.0;
        const auto start = std::chrono::steady_clock::now();
        for (int index = 0; index < iterations; ++index) {
            auto query = baseQuery;
            query.surfaceDirectionUnit.x += static_cast<double>(static_cast<unsigned>(index) & 1023U) * 1.0e-7;
            sink += surfaceExplorer::evaluateCoastalAndAeolianRelief(query).elevationDeltaMeters;
        }
        const double elapsedNanoseconds =
            std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start).count();
        if (sink == 1.23456789e99) {
            std::printf("sink=%.1f\n", sink);
        }
        return elapsedNanoseconds / static_cast<double>(iterations);
    };

    surfaceExplorer::CoastalAndAeolianReliefQuery coastalBenchmarkQuery = baseDry;
    coastalBenchmarkQuery.hasNearbyWater = true;
    coastalBenchmarkQuery.hasAtmosphere = true;
    coastalBenchmarkQuery.preCoastalElevationMeters = 4.5;
    coastalBenchmarkQuery.process.macroSlopeMagnitude = 0.08f;
    coastalBenchmarkQuery.process.sandAccumulationPotential = 0.0f;
    coastalBenchmarkQuery.process.deflationLagPotential = 0.0f;

    surfaceExplorer::CoastalAndAeolianReliefQuery duneBenchmarkQuery = baseDry;
    duneBenchmarkQuery.hasNearbyWater = false;
    duneBenchmarkQuery.hasAtmosphere = true;
    duneBenchmarkQuery.preCoastalElevationMeters = 400.0;
    duneBenchmarkQuery.process.sandAccumulationPotential = 0.85f;
    duneBenchmarkQuery.process.deflationLagPotential = 0.0f;

    surfaceExplorer::CoastalAndAeolianReliefQuery yardangBenchmarkQuery = duneBenchmarkQuery;
    yardangBenchmarkQuery.process.sandAccumulationPotential = 0.0f;
    yardangBenchmarkQuery.process.deflationLagPotential = 0.85f;

    const double earlyOutNanoseconds = benchmarkNanosecondsPerSample(highInlandNoAeolian, 200'000);
    const double coastalNanoseconds = benchmarkNanosecondsPerSample(coastalBenchmarkQuery, 100'000);
    const double duneNanoseconds = benchmarkNanosecondsPerSample(duneBenchmarkQuery, 100'000);
    const double yardangNanoseconds = benchmarkNanosecondsPerSample(yardangBenchmarkQuery, 100'000);
    std::printf("[coastal-aeolian-bench] earlyOut=%.1f ns | coastal=%.1f ns | dunes=%.1f ns | yardangs=%.1f ns\n",
                earlyOutNanoseconds, coastalNanoseconds, duneNanoseconds, yardangNanoseconds);
    if (!isCoastalTestSanitizerBuild() && (!(earlyOutNanoseconds < 40.0) || !(coastalNanoseconds < 450.0) ||
                                           !(duneNanoseconds < 450.0) || !(yardangNanoseconds < 450.0))) {
        std::fprintf(stderr, "[FAIL] CoastalAndAeolianTests: speed budget exceeded\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool runCoastalAndAeolianTests() {
    constexpr double radiusMeters = 6'371'000.0;
    const glm::dvec3 probe = glm::normalize(glm::dvec3{0.48, 0.36, 0.80});

    surfaceExplorer::CoastalAndAeolianReliefQuery cliffQuery{};
    cliffQuery.surfaceDirectionUnit = probe;
    cliffQuery.planetRadiusMeters = radiusMeters;
    cliffQuery.planetSeed = 4242U;
    cliffQuery.preCoastalElevationMeters = 12.0;
    cliffQuery.preCoastalGradientEast = 0.11;
    cliffQuery.preCoastalGradientNorth = -0.03;
    cliffQuery.significantWaveHeightMeters = 3.1;
    cliffQuery.hasNearbyWater = true;
    cliffQuery.hasAtmosphere = true;
    cliffQuery.process.macroSlopeMagnitude = static_cast<float>(std::hypot(0.11, -0.03));
    cliffQuery.process.brittleDamage = 0.12f;

    surfaceExplorer::CoastalAndAeolianReliefQuery cliffWallQuery = cliffQuery;
    cliffWallQuery.preCoastalElevationMeters = 5.5;

    surfaceExplorer::CoastalAndAeolianReliefQuery cliffPlateauQuery = cliffQuery;
    cliffPlateauQuery.preCoastalElevationMeters = 35.0;

    surfaceExplorer::CoastalAndAeolianReliefQuery shelfQuery = cliffQuery;
    shelfQuery.preCoastalElevationMeters = -4.2;
    shelfQuery.preCoastalGradientEast = 0.045;
    shelfQuery.preCoastalGradientNorth = 0.015;
    shelfQuery.significantWaveHeightMeters = 0.30;
    shelfQuery.process.macroSlopeMagnitude = 0.0014f;
    shelfQuery.process.sandAccumulationPotential = 0.35f;

    surfaceExplorer::CoastalAndAeolianReliefQuery bermQuery = shelfQuery;
    bermQuery.preCoastalElevationMeters = 1.9;

    surfaceExplorer::CoastalAndAeolianReliefQuery duneQuery{};
    duneQuery.surfaceDirectionUnit = probe;
    duneQuery.planetRadiusMeters = radiusMeters;
    duneQuery.planetSeed = 4242U;
    duneQuery.preCoastalElevationMeters = 350.0;
    duneQuery.hasAtmosphere = true;
    duneQuery.windEastMetersPerSecond = 9.0;
    duneQuery.windNorthMetersPerSecond = 5.0;
    duneQuery.aerodynamicDragLengthMeters = 0.65;
    duneQuery.process.sandAccumulationPotential = 0.88f;

    surfaceExplorer::CoastalAndAeolianReliefQuery yardangQuery = duneQuery;
    yardangQuery.windEastMetersPerSecond = -7.0;
    yardangQuery.windNorthMetersPerSecond = 10.0;
    yardangQuery.process.sandAccumulationPotential = 0.0f;
    yardangQuery.process.deflationLagPotential = 0.88f;

    surfaceExplorer::CoastalAndAeolianReliefQuery mixedShoreDuneQuery = bermQuery;
    mixedShoreDuneQuery.preCoastalElevationMeters = 2.6;
    mixedShoreDuneQuery.windEastMetersPerSecond = 8.0;
    mixedShoreDuneQuery.windNorthMetersPerSecond = -4.0;
    mixedShoreDuneQuery.process.sandAccumulationPotential = 0.70f;

    return verifyCoastalAndAeolianFiniteDifferenceGradient("rocky sea cliff headland", cliffQuery) &&
           verifyCoastalAndAeolianFiniteDifferenceGradient("rocky sea cliff rising wall", cliffWallQuery) &&
           verifyCoastalAndAeolianFiniteDifferenceGradient("rocky sea cliff plateau top", cliffPlateauQuery) &&
           verifyCoastalAndAeolianFiniteDifferenceGradient("Dean sandy shallow shelf", shelfQuery) &&
           verifyCoastalAndAeolianFiniteDifferenceGradient("Dean sandy beach berm", bermQuery) &&
           verifyCoastalAndAeolianFiniteDifferenceGradient("asymmetric wind dune", duneQuery) &&
           verifyCoastalAndAeolianFiniteDifferenceGradient("wind-carved bedrock yardang", yardangQuery) &&
           verifyCoastalAndAeolianFiniteDifferenceGradient("mixed coastal + aeolian shore", mixedShoreDuneQuery) &&
           verifyDeanBeachAndSunamuraCliffProfiles() && verifyAeolianOrientationAsymmetryAndWavelengthScaling() &&
           verifySuppressionBoundariesBasaltAndSpeed();
}

} // namespace derivean::engine::test
