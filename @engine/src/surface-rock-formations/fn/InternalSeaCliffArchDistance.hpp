#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

// Wave-cut sea-cliff littoral notches, horizontal headlands, and joint-guided sea arches (Etretat / Twelve Apostles;
// Sunamura 1992; Trenhaile 2015).
[[nodiscard]] inline double evaluateSeaCliffArchDistanceMeters(glm::dvec2 chartPositionMeters, double elevationMeters,
                                                               double localFloorElevationMeters,
                                                               const RockFormationProvinceWeights& provinceWeights,
                                                               glm::dvec2 strikeAxisChart,
                                                               std::uint64_t planetSeed) noexcept {
    constexpr double inactiveDistanceMeters = 100.0;
    constexpr double rootPlinthTopOffsetMeters = -0.25;
    const double weight = provinceWeights.seaCliffArchWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveDistanceMeters;
    }
    const double targetMaximumHeightMeters =
        resolveRelativeProvinceTargetHeightMeters(provinceWeights, weight, seaCliffMaximumHeightMeters);
    if (!(targetMaximumHeightMeters > rockFormationMinimumActiveHeightMeters)) {
        return inactiveDistanceMeters;
    }

    constexpr double spacingEastMeters = 20.0;
    constexpr double spacingSouthMeters = 21.0;
    const glm::dvec2 warpedChart =
        warpRockFormationChartPositionMeters(chartPositionMeters, planetSeed ^ 0xF0E1D2C3ULL, 2.30, 0.68);
    const auto centerCellEast = static_cast<std::int64_t>(std::floor(warpedChart.x / spacingEastMeters));
    const auto centerCellSouth = static_cast<std::int64_t>(std::floor(warpedChart.y / spacingSouthMeters));
    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    const double waterElevationMeters = provinceWeights.waterSurfaceElevationMeters;
    const double burialFloorElevationMeters = localFloorElevationMeters - rockFormationBaseBurialMeters;
    const double notchCenterElevationMeters =
        std::clamp(waterElevationMeters + 1.85, localFloorElevationMeters + 1.60, localFloorElevationMeters + 3.35);

    double minimumDistanceMeters = inactiveDistanceMeters;
    for (std::int64_t offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
        for (std::int64_t offsetEast = -1; offsetEast <= 1; ++offsetEast) {
            const std::int64_t cellEast = centerCellEast + offsetEast;
            const std::int64_t cellSouth = centerCellSouth + offsetSouth;
            const std::uint64_t cellHash = hashRockFormationLattice(cellEast, cellSouth, planetSeed ^ 0x336699CCULL);
            const double nominalEast = (static_cast<double>(cellEast) + 0.5) * spacingEastMeters;
            const double nominalSouth = (static_cast<double>(cellSouth) + 0.5) * spacingSouthMeters;
            const double clusterSignal =
                0.5 + 0.5 * evaluateSmoothValueNoise(nominalEast, nominalSouth, 68.0, planetSeed ^ 0x3C3CA5A5ULL);
            if (hashBitsToUnitDouble(cellHash * 0xD1B54A32D192ED03ULL) >= 0.24 + 0.36 * clusterSignal) {
                continue;
            }

            const double hashHeight = hashBitsToUnitDouble(cellHash);
            const double hashWidth = hashBitsToUnitDouble(cellHash * 0x9E3779B97F4A7C15ULL);
            const double hashCross = hashBitsToUnitDouble(cellHash * 0xBF58476D1CE4E5B9ULL);
            const double hashPhase = hashBitsToUnitDouble(cellHash * 0x94D049BB133111EBULL);
            const double hashJitterEast = hashBitsToUnitDouble(cellHash * 0x369DEA0F31A53F85ULL);
            const double hashJitterSouth = hashBitsToUnitDouble(cellHash * 0x2545F4914F6CDD1DULL);

            const glm::dvec2 cellCenter{nominalEast + (hashJitterEast - 0.5) * 0.52 * spacingEastMeters,
                                        nominalSouth + (hashJitterSouth - 0.5) * 0.52 * spacingSouthMeters};
            const glm::dvec2 deltaChart = warpedChart - cellCenter;
            const double localStrike = glm::dot(deltaChart, strikeUnit);
            const double localCross = glm::dot(deltaChart, crossUnit);

            const double rawCliffHeightMeters = targetMaximumHeightMeters * (0.55 + 0.45 * hashHeight);
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.5, rawCliffHeightMeters);
            const double halfStrike = (3.85 + 2.15 * hashWidth) * (0.35 + 0.65 * emergenceFraction);
            const double halfCross = (3.55 + 1.95 * hashCross) * (0.35 + 0.65 * emergenceFraction);
            if (std::max(std::abs(localStrike) - (halfStrike + 0.95), std::abs(localCross) - (halfCross + 0.95)) >=
                minimumDistanceMeters + 0.40) {
                continue;
            }

            // Anchor headland tabletop horizontally to sea level while merging smoothly into rising mainland uphill.
            const double waterReferencedRoofMeters = waterElevationMeters + std::max(rawCliffHeightMeters, 4.0);
            const double emergedFloorRoofMeters =
                localFloorElevationMeters - rockFormationBaseBurialMeters +
                (rawCliffHeightMeters + rockFormationBaseBurialMeters) * emergenceFraction;
            const double roofElevationMeters =
                std::min(emergedFloorRoofMeters,
                         std::max(waterReferencedRoofMeters, localFloorElevationMeters + 3.0) * emergenceFraction +
                             emergedFloorRoofMeters * (1.0 - emergenceFraction));
            if (roofElevationMeters <= burialFloorElevationMeters + 0.05) {
                continue;
            }

            const double phaseRadians = 2.0 * std::numbers::pi * hashPhase;
            const double craggyRelief =
                0.35 * std::sin(elevationMeters * 1.55 + phaseRadians) +
                evaluateSymmetricAngularProfileMeters(localStrike, localCross, 0.42, std::cos(phaseRadians),
                                                      std::sin(phaseRadians), 0.22, std::cos(2.0 * phaseRadians),
                                                      std::sin(2.0 * phaseRadians));
            const double centerY = 0.5 * (burialFloorElevationMeters + roofElevationMeters);
            const double halfY = 0.5 * (roofElevationMeters - burialFloorElevationMeters);
            double buttressDistance = evaluateRoundedBoxSignedDistanceMeters(
                {localStrike, elevationMeters - centerY, localCross},
                {std::max(1.0, halfStrike + craggyRelief), halfY, std::max(1.0, halfCross + craggyRelief)}, 0.72);

            const double notchGate = simulation::math::evaluateSmoothStep(5.0, 9.0, rawCliffHeightMeters);
            const double notchRelativeY = (elevationMeters - notchCenterElevationMeters) / 1.85;
            const double notchCurve = std::max(0.0, 1.0 - notchRelativeY * notchRelativeY);
            const double notchDepth = 3.25 * notchGate * notchCurve;
            const double notchCavityDistance = std::max({
                -(std::abs(localCross) - (halfCross - notchDepth)),
                std::abs(elevationMeters - notchCenterElevationMeters) - 1.85,
                -(elevationMeters - (localFloorElevationMeters + rootPlinthTopOffsetMeters)),
            });
            buttressDistance = smoothMaximumMeters(buttressDistance, -notchCavityDistance, 0.35);

            const double archStrength = simulation::math::evaluateSmoothStep(8.0, 12.0, rawCliffHeightMeters);
            if (archStrength > 1.0e-4 && hashBitsToUnitDouble(cellHash * 0xDEADBEEFULL) < 0.65) {
                const double archHalfStrike = 2.25 * archStrength;
                const double archHalfY = 2.55 * archStrength;
                const double archCenterElevationMeters = std::clamp(
                    waterElevationMeters + 2.15, localFloorElevationMeters + 1.95, localFloorElevationMeters + 3.65);
                const double archNormalizedStrike = localStrike / archHalfStrike;
                const double archNormalizedY = (elevationMeters - archCenterElevationMeters) / archHalfY;
                const double seaArchTunnelDistance =
                    std::max((std::hypot(archNormalizedStrike, archNormalizedY) - 1.0) * archHalfStrike,
                             -(elevationMeters - (localFloorElevationMeters + rootPlinthTopOffsetMeters)));
                buttressDistance = smoothMaximumMeters(buttressDistance, -seaArchTunnelDistance, 0.42);
            }
            minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, buttressDistance, 0.40);
        }
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
