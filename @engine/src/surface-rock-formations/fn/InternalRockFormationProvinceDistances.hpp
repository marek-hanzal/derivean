#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

inline constexpr double inactiveRockFormationDistanceMeters = 100.0;
inline constexpr double buriedRootPlinthTopOffsetMeters = -0.25;

// Humid karst towers and phreatic through-arch tunnels (Guilin / Tsingy / Ha Long; Ford and Williams 2007).
[[nodiscard]] inline double evaluateKarstTowerDistanceMeters(glm::dvec2 chartPositionMeters,
                                                             double heightAboveFloorMeters,
                                                             const RockFormationProvinceWeights& provinceWeights,
                                                             glm::dvec2 strikeAxisChart,
                                                             std::uint64_t planetSeed) noexcept {
    const double weight = provinceWeights.karstTowerWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveRockFormationDistanceMeters;
    }
    const double heightScale =
        simulation::math::evaluateSmoothStep(rockFormationMinimumActiveProvinceWeight, 0.45, weight);
    const double targetMaxHeight =
        std::min(provinceWeights.maximumFormationHeightMeters, karstMaximumTowerHeightMeters) * heightScale;
    if (!(targetMaxHeight > rockFormationMinimumActiveHeightMeters)) {
        return inactiveRockFormationDistanceMeters;
    }

    constexpr double towerSpacingMeters = 12.5;
    const glm::dvec2 warped =
        projectChartToWarpedStrikeCoordinates(chartPositionMeters, strikeAxisChart, planetSeed ^ 0x2468ACE0ULL, 0.78);
    const auto baseStrikeCell = static_cast<std::int64_t>(std::floor(warped.x / towerSpacingMeters - 0.5));
    const auto baseCrossCell = static_cast<std::int64_t>(std::floor(warped.y / towerSpacingMeters - 0.5));
    const double notchGate = simulation::math::evaluateSmoothStep(5.0, 9.0, targetMaxHeight);

    double minimumDistanceMeters = inactiveRockFormationDistanceMeters;
    for (std::int64_t offsetCross = 0; offsetCross <= 1; ++offsetCross) {
        for (std::int64_t offsetStrike = 0; offsetStrike <= 1; ++offsetStrike) {
            const std::int64_t cellStrike = baseStrikeCell + offsetStrike;
            const std::int64_t cellCross = baseCrossCell + offsetCross;
            const std::uint64_t cellHash = hashRockFormationLattice(cellStrike, cellCross, planetSeed ^ 0x55AA55AAULL);
            const double hashHeight = hashBitsToUnitDouble(cellHash);
            const double hashRadius = hashBitsToUnitDouble(cellHash * 0x9E3779B97F4A7C15ULL);
            const double hashPhase = hashBitsToUnitDouble(cellHash * 0xBF58476D1CE4E5B9ULL);

            const double localStrike = warped.x - (static_cast<double>(cellStrike) + 0.5) * towerSpacingMeters;
            const double localCross = warped.y - (static_cast<double>(cellCross) + 0.5) * towerSpacingMeters;
            const double radialDistance = std::hypot(localStrike, localCross);
            const double angleRadians = std::atan2(localCross, localStrike);

            const double towerHeight = targetMaxHeight * (0.75 + 0.25 * hashHeight);
            const double heightFraction = std::clamp(heightAboveFloorMeters / std::max(towerHeight, 1.0), 0.0, 1.0);
            const double baseRadius = 4.10 + 0.45 * hashRadius;
            const double taperedRadius = baseRadius * (1.0 - 0.52 * std::pow(heightFraction, 1.35)) +
                                         0.22 * std::cos(6.0 * angleRadians + 2.0 * std::numbers::pi * hashPhase);
            const double notchNormalized = (heightAboveFloorMeters - 1.35) / 1.45;
            const double notchRecess = (1.75 * notchGate) * std::exp(-notchNormalized * notchNormalized * 1.35) *
                                       simulation::math::evaluateSmoothStep(-0.35, 0.10, heightAboveFloorMeters);
            const double effectiveRadius = std::max(1.50, taperedRadius - notchRecess);

            const double horizontalDistance = radialDistance - effectiveRadius;
            const double topCapDistance = heightAboveFloorMeters - towerHeight;
            double towerDistance = smoothMaximumMeters(horizontalDistance, topCapDistance, 0.65);

            if (towerHeight >= 10.0 && (((cellStrike ^ cellCross) & 1LL) == 0LL)) {
                const double tunnelNormalizedY = (heightAboveFloorMeters - 1.75) / 1.95;
                const double tunnelNormalizedCross = localCross / 1.75;
                const double tunnelDistance = (std::hypot(tunnelNormalizedCross, tunnelNormalizedY) - 1.0) * 1.75;
                const double activeAboveFloor =
                    simulation::math::evaluateSmoothStep(buriedRootPlinthTopOffsetMeters, 0.05, heightAboveFloorMeters);
                const double carvedTunnelDistance = tunnelDistance + (1.0 - activeAboveFloor) * 6.0;
                towerDistance = smoothMaximumMeters(towerDistance, -carvedTunnelDistance, 0.35);
            }
            minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, towerDistance, 0.35);
        }
    }
    return minimumDistanceMeters;
}

// Wave-cut sea-cliff littoral notches and joint-guided sea arches (Etretat / Twelve Apostles; Sunamura 1992;
// Trenhaile 2015).
[[nodiscard]] inline double evaluateSeaCliffArchDistanceMeters(glm::dvec2 chartPositionMeters,
                                                               double heightAboveFloorMeters,
                                                               double waterAboveFloorMeters,
                                                               const RockFormationProvinceWeights& provinceWeights,
                                                               glm::dvec2 strikeAxisChart,
                                                               std::uint64_t planetSeed) noexcept {
    const double weight = provinceWeights.seaCliffArchWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveRockFormationDistanceMeters;
    }
    const double heightScale =
        simulation::math::evaluateSmoothStep(rockFormationMinimumActiveProvinceWeight, 0.45, weight);
    const double targetMaxHeight =
        std::min(provinceWeights.maximumFormationHeightMeters, seaCliffMaximumHeightMeters) * heightScale;
    if (!(targetMaxHeight > rockFormationMinimumActiveHeightMeters)) {
        return inactiveRockFormationDistanceMeters;
    }

    constexpr double strikeSpacingMeters = 13.0;
    constexpr double crossSpacingMeters = 14.0;
    const glm::dvec2 warped =
        projectChartToWarpedStrikeCoordinates(chartPositionMeters, strikeAxisChart, planetSeed ^ 0xF0E1D2C3ULL, 0.65);
    const auto baseStrikeCell = static_cast<std::int64_t>(std::floor(warped.x / strikeSpacingMeters - 0.5));
    const auto baseCrossCell = static_cast<std::int64_t>(std::floor(warped.y / crossSpacingMeters - 0.5));
    const double notchCenterHeight = std::clamp(waterAboveFloorMeters + 1.80, 1.50, 3.00);
    const double notchGate = simulation::math::evaluateSmoothStep(5.5, 9.5, targetMaxHeight);

    double minimumDistanceMeters = inactiveRockFormationDistanceMeters;
    for (std::int64_t offsetCross = 0; offsetCross <= 1; ++offsetCross) {
        for (std::int64_t offsetStrike = 0; offsetStrike <= 1; ++offsetStrike) {
            const std::int64_t cellStrike = baseStrikeCell + offsetStrike;
            const std::int64_t cellCross = baseCrossCell + offsetCross;
            const std::uint64_t cellHash = hashRockFormationLattice(cellStrike, cellCross, planetSeed ^ 0x336699CCULL);
            const double hashHeight = hashBitsToUnitDouble(cellHash);

            const double localStrike = warped.x - (static_cast<double>(cellStrike) + 0.5) * strikeSpacingMeters;
            const double localCross = warped.y - (static_cast<double>(cellCross) + 0.5) * crossSpacingMeters;
            const double cliffHeight = targetMaxHeight * (0.78 + 0.22 * hashHeight);
            const double centerY = 0.5 * (-rockFormationBaseBurialMeters + cliffHeight);
            const double halfY = 0.5 * (cliffHeight + rockFormationBaseBurialMeters);

            double buttressDistance = evaluateRoundedBoxSignedDistanceMeters(
                {localStrike, heightAboveFloorMeters - centerY, localCross}, {4.55, halfY, 4.65}, 0.55);

            const double notchRelativeY = (heightAboveFloorMeters - notchCenterHeight) / 1.55;
            const double notchCurve = std::max(0.0, 1.0 - notchRelativeY * notchRelativeY);
            const double notchDepth = 3.40 * notchGate * notchCurve;
            const double notchCavityDistance = std::max({
                -(localCross - (4.65 - notchDepth)),
                std::abs(heightAboveFloorMeters - notchCenterHeight) - 1.55,
                -(heightAboveFloorMeters - buriedRootPlinthTopOffsetMeters),
            });
            buttressDistance = smoothMaximumMeters(buttressDistance, -notchCavityDistance, 0.35);

            if (cliffHeight >= 9.0) {
                const double archNormalizedStrike = localStrike / 2.15;
                const double archNormalizedY = (heightAboveFloorMeters - 1.95) / 2.25;
                const double seaArchTunnelDistance =
                    std::max((std::hypot(archNormalizedStrike, archNormalizedY) - 1.0) * 2.15,
                             -(heightAboveFloorMeters - buriedRootPlinthTopOffsetMeters));
                buttressDistance = smoothMaximumMeters(buttressDistance, -seaArchTunnelDistance, 0.40);
            }
            minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, buttressDistance, 0.35);
        }
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
