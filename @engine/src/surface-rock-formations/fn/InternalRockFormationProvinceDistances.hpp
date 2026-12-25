#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalSeaCliffArchDistance.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

inline constexpr double inactiveRockFormationDistanceMeters = 100.0;
inline constexpr double buriedRootPlinthTopOffsetMeters = -0.35;

// Humid karst towers and phreatic through-arch tunnels (Guilin / Tsingy / Ha Long; Ford and Williams 2007).
[[nodiscard]] inline double evaluateKarstTowerDistanceMeters(glm::dvec2 chartPositionMeters, double elevationMeters,
                                                             double localFloorElevationMeters,
                                                             const RockFormationProvinceWeights& provinceWeights,
                                                             glm::dvec2 strikeAxisChart,
                                                             std::uint64_t planetSeed) noexcept {
    const double weight = provinceWeights.karstTowerWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveRockFormationDistanceMeters;
    }
    const double targetMaximumHeightMeters =
        resolveRelativeProvinceTargetHeightMeters(provinceWeights, weight, karstMaximumTowerHeightMeters);
    if (!(targetMaximumHeightMeters > rockFormationMinimumActiveHeightMeters)) {
        return inactiveRockFormationDistanceMeters;
    }

    constexpr double towerSpacingMeters = 18.5;
    const glm::dvec2 warpedChart =
        warpRockFormationChartPositionMeters(chartPositionMeters, planetSeed ^ 0x2468ACE0ULL, 2.75, 0.85);
    const auto centerCellEast = static_cast<std::int64_t>(std::floor(warpedChart.x / towerSpacingMeters));
    const auto centerCellSouth = static_cast<std::int64_t>(std::floor(warpedChart.y / towerSpacingMeters));
    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    const double heightAboveFloorMeters = elevationMeters - localFloorElevationMeters;

    double minimumDistanceMeters = inactiveRockFormationDistanceMeters;
    for (std::int64_t offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
        for (std::int64_t offsetEast = -1; offsetEast <= 1; ++offsetEast) {
            const std::int64_t cellEast = centerCellEast + offsetEast;
            const std::int64_t cellSouth = centerCellSouth + offsetSouth;
            const std::uint64_t cellHash = hashRockFormationLattice(cellEast, cellSouth, planetSeed ^ 0x55AA55AAULL);
            const double nominalEast = (static_cast<double>(cellEast) + 0.5) * towerSpacingMeters;
            const double nominalSouth = (static_cast<double>(cellSouth) + 0.5) * towerSpacingMeters;
            const double clusterSignal =
                0.5 + 0.5 * evaluateSmoothValueNoise(nominalEast, nominalSouth, 72.0, planetSeed ^ 0x5A5A0F0FULL);
            if (hashBitsToUnitDouble(cellHash * 0xD1B54A32D192ED03ULL) >= 0.24 + 0.44 * clusterSignal) {
                continue;
            }

            const double hashHeight = hashBitsToUnitDouble(cellHash);
            const double hashRadius = hashBitsToUnitDouble(cellHash * 0x9E3779B97F4A7C15ULL);
            const double hashPhaseTwo = hashBitsToUnitDouble(cellHash * 0xBF58476D1CE4E5B9ULL);
            const double hashPhaseFour = hashBitsToUnitDouble(cellHash * 0x94D049BB133111EBULL);
            const double hashAspect = hashBitsToUnitDouble(cellHash * 0x632BE59BD9B4E019ULL);
            const double hashJitterEast = hashBitsToUnitDouble(cellHash * 0x369DEA0F31A53F85ULL);
            const double hashJitterSouth = hashBitsToUnitDouble(cellHash * 0x2545F4914F6CDD1DULL);

            const glm::dvec2 cellCenter{nominalEast + (hashJitterEast - 0.5) * 0.56 * towerSpacingMeters,
                                        nominalSouth + (hashJitterSouth - 0.5) * 0.56 * towerSpacingMeters};
            const glm::dvec2 deltaChart = warpedChart - cellCenter;
            const double localStrike = glm::dot(deltaChart, strikeUnit);
            const double localCross = glm::dot(deltaChart, crossUnit);
            const double rawTowerHeight = targetMaximumHeightMeters * (0.42 + 0.58 * std::pow(hashHeight, 0.85));
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.5, rawTowerHeight);
            const double emergedTowerHeight =
                -rockFormationBaseBurialMeters + (rawTowerHeight + rockFormationBaseBurialMeters) * emergenceFraction;
            if (emergedTowerHeight <= -rockFormationBaseBurialMeters + 0.05) {
                continue;
            }

            const double baseRadius = (4.20 + 2.35 * hashRadius) * (0.35 + 0.65 * emergenceFraction);
            const double aspectRatio = 0.78 + 0.48 * hashAspect;
            const double ellipticalRadius = std::hypot(localStrike / aspectRatio, localCross * aspectRatio);
            if (ellipticalRadius - (baseRadius + 1.10) >= minimumDistanceMeters + 0.40) {
                continue;
            }

            const double heightFraction =
                std::clamp(heightAboveFloorMeters / std::max(emergedTowerHeight, 1.0), 0.0, 1.0);
            const double phaseTwoRadians = 2.0 * std::numbers::pi * hashPhaseTwo;
            const double phaseFourRadians = 2.0 * std::numbers::pi * hashPhaseFour;
            const double craggyFluting = evaluateSymmetricAngularProfileMeters(
                localStrike, localCross, 0.55, std::cos(phaseTwoRadians), std::sin(phaseTwoRadians), 0.34,
                std::cos(phaseFourRadians), std::sin(phaseFourRadians));
            const double limestoneBedding = 0.24 * std::sin(elevationMeters * 1.40 + phaseTwoRadians);
            const double taperedRadius =
                baseRadius * (1.0 - 0.58 * std::pow(heightFraction, 1.45)) + craggyFluting + limestoneBedding;
            const double notchGate = simulation::math::evaluateSmoothStep(5.0, 9.0, rawTowerHeight);
            const double notchNormalized = (heightAboveFloorMeters - 1.75) / 1.75;
            const double notchRecess = (2.15 * notchGate) * std::exp(-notchNormalized * notchNormalized * 1.15) *
                                       simulation::math::evaluateSmoothStep(-0.30, 0.05, heightAboveFloorMeters);
            const double effectiveRadius = std::max(1.25, taperedRadius - notchRecess);

            const double horizontalDistance = ellipticalRadius - effectiveRadius;
            const double topCapDistance = heightAboveFloorMeters - emergedTowerHeight;
            double towerDistance = smoothMaximumMeters(horizontalDistance, topCapDistance, 1.85);

            const double tunnelStrength = simulation::math::evaluateSmoothStep(9.0, 13.0, rawTowerHeight);
            if (tunnelStrength > 1.0e-4 && hashBitsToUnitDouble(cellHash * 0xCAFEBABEULL) < 0.55) {
                const double tunnelRadiusMeters = 1.90 * tunnelStrength;
                const double tunnelNormalizedY = (heightAboveFloorMeters - 1.90) / (2.25 * tunnelStrength);
                const double tunnelNormalizedCross = localCross / tunnelRadiusMeters;
                const double tunnelDistance =
                    (std::hypot(tunnelNormalizedCross, tunnelNormalizedY) - 1.0) * tunnelRadiusMeters;
                const double activeAboveFloor =
                    simulation::math::evaluateSmoothStep(buriedRootPlinthTopOffsetMeters, 0.05, heightAboveFloorMeters);
                const double carvedTunnelDistance = tunnelDistance + (1.0 - activeAboveFloor) * 6.0;
                towerDistance = smoothMaximumMeters(towerDistance, -carvedTunnelDistance, 0.38);
            }
            minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, towerDistance, 0.40);
        }
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
