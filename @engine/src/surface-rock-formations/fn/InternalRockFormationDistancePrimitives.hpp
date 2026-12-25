#pragma once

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

[[nodiscard]] inline std::uint64_t hashRockFormationLattice(std::int64_t coordinateStrike, std::int64_t coordinateCross,
                                                            std::uint64_t seedSalt) noexcept {
    std::uint64_t state = static_cast<std::uint64_t>(coordinateStrike) * 0x9E3779B97F4A7C15ULL ^
                          static_cast<std::uint64_t>(coordinateCross) * 0xBF58476D1CE4E5B9ULL ^ seedSalt;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline double hashBitsToUnitDouble(std::uint64_t hashBits) noexcept {
    return static_cast<double>(hashBits >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] inline double evaluateSmoothValueNoise(double coordinateStrikeMeters, double coordinateCrossMeters,
                                                     double wavelengthMeters, std::uint64_t seedSalt) noexcept {
    const double inverseWavelength = 1.0 / std::max(wavelengthMeters, 1.0);
    const double scaledStrike = coordinateStrikeMeters * inverseWavelength;
    const double scaledCross = coordinateCrossMeters * inverseWavelength;
    const auto cellStrike = static_cast<std::int64_t>(std::floor(scaledStrike));
    const auto cellCross = static_cast<std::int64_t>(std::floor(scaledCross));
    const double fractionStrike = scaledStrike - static_cast<double>(cellStrike);
    const double fractionCross = scaledCross - static_cast<double>(cellCross);
    const auto quinticFade = [](double fraction) noexcept {
        return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    };
    const double fadeStrike = quinticFade(fractionStrike);
    const double fadeCross = quinticFade(fractionCross);

    const auto cornerValue = [&](std::int64_t offsetStrike, std::int64_t offsetCross) noexcept {
        return 2.0 * hashBitsToUnitDouble(
                         hashRockFormationLattice(cellStrike + offsetStrike, cellCross + offsetCross, seedSalt)) -
               1.0;
    };
    const double lowerRow = cornerValue(0, 0) + fadeStrike * (cornerValue(1, 0) - cornerValue(0, 0));
    const double upperRow = cornerValue(0, 1) + fadeStrike * (cornerValue(1, 1) - cornerValue(0, 1));
    return lowerRow + fadeCross * (upperRow - lowerRow);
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

[[nodiscard]] inline glm::dvec2 projectChartToWarpedStrikeCoordinates(glm::dvec2 chartPositionMeters,
                                                                      glm::dvec2 strikeAxisChart,
                                                                      std::uint64_t planetSeed,
                                                                      double warpAmplitudeMeters) noexcept {
    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    const double strikeCoordinate = glm::dot(chartPositionMeters, strikeUnit);
    const double crossCoordinate = glm::dot(chartPositionMeters, crossUnit);
    const double warpStrike = warpAmplitudeMeters * evaluateSmoothValueNoise(strikeCoordinate, crossCoordinate, 28.0,
                                                                             planetSeed ^ 0x517CC1B727220A95ULL);
    const double warpCross =
        warpAmplitudeMeters * evaluateSmoothValueNoise(strikeCoordinate + 13.7, crossCoordinate - 9.3, 28.0,
                                                       planetSeed ^ 0x94D049BB133111EBULL);
    return {strikeCoordinate + warpStrike, crossCoordinate + warpCross};
}

} // namespace derivean::engine::surfaceRockFormations::detail
