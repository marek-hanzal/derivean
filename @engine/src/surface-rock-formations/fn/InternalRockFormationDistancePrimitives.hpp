#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceRockFormations::detail {

// C1 polynomial smooth minimum (Quilez) blending intersecting rock masses without sharp kinks or Lipschitz blowup.
[[nodiscard]] inline double smoothMinimumMeters(double firstDistanceMeters, double secondDistanceMeters,
                                                double blendRadiusMeters) noexcept {
    if (!(blendRadiusMeters > 1.0e-9)) {
        return std::min(firstDistanceMeters, secondDistanceMeters);
    }
    const double overlapFraction =
        std::max(blendRadiusMeters - std::abs(firstDistanceMeters - secondDistanceMeters), 0.0) / blendRadiusMeters;
    return std::min(firstDistanceMeters, secondDistanceMeters) -
           0.25 * overlapFraction * overlapFraction * blendRadiusMeters;
}

[[nodiscard]] inline double smoothMaximumMeters(double firstDistanceMeters, double secondDistanceMeters,
                                                double blendRadiusMeters) noexcept {
    return -smoothMinimumMeters(-firstDistanceMeters, -secondDistanceMeters, blendRadiusMeters);
}

[[nodiscard]] inline double evaluateRoundedBoxSignedDistanceMeters(glm::dvec3 localPointMeters,
                                                                   glm::dvec3 halfExtentsMeters,
                                                                   double cornerRadiusMeters) noexcept {
    const double clampedRadius =
        std::clamp(cornerRadiusMeters, 0.0,
                   std::max(0.0, std::min({halfExtentsMeters.x, halfExtentsMeters.y, halfExtentsMeters.z}) - 1.0e-4));
    const glm::dvec3 innerHalfExtents = glm::max(halfExtentsMeters - glm::dvec3{clampedRadius}, glm::dvec3{0.0});
    const glm::dvec3 offset = glm::abs(localPointMeters) - innerHalfExtents;
    const glm::dvec3 outside = glm::max(offset, glm::dvec3{0.0});
    const double inside = std::min(std::max({offset.x, offset.y, offset.z}), 0.0);
    return glm::length(outside) + inside - clampedRadius;
}

[[nodiscard]] inline std::uint64_t hashRockFormationLattice(std::int64_t coordinateEast, std::int64_t coordinateSouth,
                                                            std::uint64_t seedSalt) noexcept {
    std::uint64_t state = static_cast<std::uint64_t>(coordinateEast) * 0x9E3779B97F4A7C15ULL ^
                          static_cast<std::uint64_t>(coordinateSouth) * 0xBF58476D1CE4E5B9ULL ^ seedSalt;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline double hashBitsToUnitDouble(std::uint64_t hashBits) noexcept {
    return static_cast<double>(hashBits >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] inline double evaluateSmoothValueNoise(double coordinateEastMeters, double coordinateSouthMeters,
                                                     double wavelengthMeters, std::uint64_t seedSalt) noexcept {
    const double inverseWavelength = 1.0 / std::max(wavelengthMeters, 1.0);
    const double scaledEast = coordinateEastMeters * inverseWavelength;
    const double scaledSouth = coordinateSouthMeters * inverseWavelength;
    const auto cellEast = static_cast<std::int64_t>(std::floor(scaledEast));
    const auto cellSouth = static_cast<std::int64_t>(std::floor(scaledSouth));
    const double fractionEast = scaledEast - static_cast<double>(cellEast);
    const double fractionSouth = scaledSouth - static_cast<double>(cellSouth);
    const auto quinticFade = [](double fraction) noexcept {
        return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    };
    const double fadeEast = quinticFade(fractionEast);
    const double fadeSouth = quinticFade(fractionSouth);

    const auto cornerValue = [&](std::int64_t offsetEast, std::int64_t offsetSouth) noexcept {
        return 2.0 * hashBitsToUnitDouble(
                         hashRockFormationLattice(cellEast + offsetEast, cellSouth + offsetSouth, seedSalt)) -
               1.0;
    };
    const double lowerRow = cornerValue(0, 0) + fadeEast * (cornerValue(1, 0) - cornerValue(0, 0));
    const double upperRow = cornerValue(0, 1) + fadeEast * (cornerValue(1, 1) - cornerValue(0, 1));
    return lowerRow + fadeSouth * (upperRow - lowerRow);
}

[[nodiscard]] inline glm::dvec2 canonicalizeStrikeAxisChart(glm::dvec2 strikeAxisChart) noexcept {
    const double length = std::hypot(strikeAxisChart.x, strikeAxisChart.y);
    if (!std::isfinite(length) || length <= 1.0e-6) {
        return {1.0, 0.0};
    }
    glm::dvec2 unitAxis = strikeAxisChart / length;
    if (unitAxis.y < 0.0 || (unitAxis.y == 0.0 && unitAxis.x < 0.0)) {
        unitAxis = -unitAxis;
    }
    return unitAxis;
}

// Pure chart-space two-octave smooth domain warp. Keeping the warp strictly independent of strikeAxisChart eliminates
// global-origin |chartPositionMeters| * dTheta rotation shredding while each individual feature rotates locally around
// its own jittered center in a 180-degree-symmetric tectonic strike frame.
[[nodiscard]] inline glm::dvec2 warpRockFormationChartPositionMeters(glm::dvec2 chartPositionMeters,
                                                                     std::uint64_t planetSeed,
                                                                     double primaryAmplitudeMeters,
                                                                     double secondaryAmplitudeMeters) noexcept {
    const double primaryEast =
        primaryAmplitudeMeters * evaluateSmoothValueNoise(chartPositionMeters.x, chartPositionMeters.y, 26.0,
                                                          planetSeed ^ 0x517CC1B727220A95ULL);
    const double primarySouth =
        primaryAmplitudeMeters * evaluateSmoothValueNoise(chartPositionMeters.x + 13.7, chartPositionMeters.y - 9.3,
                                                          26.0, planetSeed ^ 0x94D049BB133111EBULL);
    const double secondaryEast =
        secondaryAmplitudeMeters * evaluateSmoothValueNoise(chartPositionMeters.x - 5.1, chartPositionMeters.y + 7.9,
                                                            10.5, planetSeed ^ 0x2545F4914F6CDD1DULL);
    const double secondarySouth =
        secondaryAmplitudeMeters * evaluateSmoothValueNoise(chartPositionMeters.x + 19.3, chartPositionMeters.y + 3.4,
                                                            10.5, planetSeed ^ 0xBF58476D1CE4E5B9ULL);
    return {chartPositionMeters.x + primaryEast + secondaryEast, chartPositionMeters.y + primarySouth + secondarySouth};
}

// Evaluates a single-ramped target height for one province without double-squaring maximumFormationHeightMeters.
[[nodiscard]] inline double resolveRelativeProvinceTargetHeightMeters(
    const RockFormationProvinceWeights& provinceWeights, double provinceWeight,
    double provinceMaximumHeightMeters) noexcept {
    const double dominantScale = simulation::math::evaluateSmoothStep(rockFormationMinimumActiveProvinceWeight, 0.45,
                                                                      provinceWeights.dominantWeight());
    const double provinceScale =
        simulation::math::evaluateSmoothStep(rockFormationMinimumActiveProvinceWeight, 0.45, provinceWeight);
    const double relativeScale = dominantScale > 1.0e-6 ? std::min(1.0, provinceScale / dominantScale) : 0.0;
    return std::min(provinceWeights.maximumFormationHeightMeters, provinceMaximumHeightMeters) * relativeScale;
}

// Anchors caprock roofs onto flat horizontal stratigraphic bedding benches in world elevation while smoothly tapering
// emerging province-margin formations down to -rockFormationBaseBurialMeters (zero vertical curb pop or sloped roofs).
[[nodiscard]] inline double evaluateHorizontalBeddingRoofElevationMeters(double basalFloorElevationMeters,
                                                                         double rawPillarHeightMeters,
                                                                         double phaseOffsetMeters,
                                                                         double beddingStepMeters) noexcept {
    const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.5, rawPillarHeightMeters);
    const double emergedHeightMeters =
        -rockFormationBaseBurialMeters + (rawPillarHeightMeters + rockFormationBaseBurialMeters) * emergenceFraction;
    const double rawRoofElevationMeters = basalFloorElevationMeters + emergedHeightMeters;
    const double terraceBlend = simulation::math::evaluateSmoothStep(5.0, 10.0, rawPillarHeightMeters);
    if (terraceBlend <= 1.0e-4 || !(beddingStepMeters > 1.0)) {
        return rawRoofElevationMeters;
    }
    const double scaledElevation = (rawRoofElevationMeters + phaseOffsetMeters) / beddingStepMeters;
    const double benchIndex = std::floor(scaledElevation);
    const double benchFraction = scaledElevation - benchIndex;
    const double steppedElevationMeters =
        (benchIndex + simulation::math::evaluateSmoothStep(0.68, 0.98, benchFraction)) * beddingStepMeters -
        phaseOffsetMeters;
    return rawRoofElevationMeters + terraceBlend * (steppedElevationMeters - rawRoofElevationMeters);
}

// Evaluates 180-degree-symmetric even angular harmonics (2*theta, 4*theta) without atan2/sin/cos so antipodal strike
// canonicalization flips (strike -> -strike) remain bit-identically invariant.
[[nodiscard]] inline double evaluateSymmetricAngularProfileMeters(double localStrikeMeters, double localCrossMeters,
                                                                  double amplitudeTwoMeters, double cosinePhaseTwo,
                                                                  double sinePhaseTwo, double amplitudeFourMeters,
                                                                  double cosinePhaseFour,
                                                                  double sinePhaseFour) noexcept {
    const double radialSquared = localStrikeMeters * localStrikeMeters + localCrossMeters * localCrossMeters + 1.0e-6;
    const double inverseRadialSquared = 1.0 / radialSquared;
    const double cosineTwo =
        (localStrikeMeters * localStrikeMeters - localCrossMeters * localCrossMeters) * inverseRadialSquared;
    const double sineTwo = (2.0 * localStrikeMeters * localCrossMeters) * inverseRadialSquared;
    const double cosineFour = cosineTwo * cosineTwo - sineTwo * sineTwo;
    const double sineFour = 2.0 * cosineTwo * sineTwo;
    return amplitudeTwoMeters * (cosineTwo * cosinePhaseTwo - sineTwo * sinePhaseTwo) +
           amplitudeFourMeters * (cosineFour * cosinePhaseFour - sineFour * sinePhaseFour);
}

} // namespace derivean::engine::surfaceRockFormations::detail
