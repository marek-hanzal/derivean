#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationCleavagePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

// Sharp faceted wave-cut sea-cliff headlands, horizontal strata benches, basal wave notches, and vaulted joint-guided
// sea arches (Etretat / Twelve Apostles; Sunamura 1992; Trenhaile 2015).
[[nodiscard]] inline double evaluateSeaCliffArchDistanceMeters(glm::dvec2 chartPositionMeters, double elevationMeters,
                                                               double localFloorElevationMeters,
                                                               const RockFormationProvinceWeights& provinceWeights,
                                                               glm::dvec2 strikeAxisChart,
                                                               std::uint64_t planetSeed) noexcept {
    constexpr double inactiveDistanceMeters = 100.0;
    constexpr double rootPlinthTopOffsetMeters = -0.30;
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
        warpRockFormationChartPositionMeters(chartPositionMeters, planetSeed ^ 0xF0E1D2C3ULL, 2.00, 0.58);
    const auto centerCellEast = static_cast<std::int64_t>(std::floor(warpedChart.x / spacingEastMeters));
    const auto centerCellSouth = static_cast<std::int64_t>(std::floor(warpedChart.y / spacingSouthMeters));
    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    const double waterElevationMeters = provinceWeights.waterSurfaceElevationMeters;
    const double burialFloorElevationMeters = localFloorElevationMeters - rockFormationBaseBurialMeters;
    const double heightAboveFloorMeters = elevationMeters - localFloorElevationMeters;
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

            const auto hashUnit = [cellHash](std::uint64_t multiplier) noexcept {
                return hashBitsToUnitDouble(cellHash * multiplier);
            };
            const double hashHeight = hashBitsToUnitDouble(cellHash);
            const glm::dvec2 cellCenter{
                nominalEast + (hashUnit(0x369DEA0F31A53F85ULL) - 0.5) * 0.52 * spacingEastMeters,
                nominalSouth + (hashUnit(0x2545F4914F6CDD1DULL) - 0.5) * 0.52 * spacingSouthMeters,
            };
            const glm::dvec2 deltaChart = warpedChart - cellCenter;
            const double localStrike = glm::dot(deltaChart, strikeUnit);
            const double localCross = glm::dot(deltaChart, crossUnit);

            const double rawCliffHeightMeters = targetMaximumHeightMeters * (0.55 + 0.45 * hashHeight);
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.5, rawCliffHeightMeters);
            const double emergenceScale = 0.38 + 0.62 * emergenceFraction;
            const double halfStrikeMeters = (4.10 + 2.20 * hashUnit(0x9E3779B97F4A7C15ULL)) * emergenceScale;
            const double halfCrossMeters = (3.85 + 2.00 * hashUnit(0xBF58476D1CE4E5B9ULL)) * emergenceScale;
            if (std::max(std::abs(localStrike) - (halfStrikeMeters + 1.65),
                         std::abs(localCross) - (halfCrossMeters + 1.65)) >= minimumDistanceMeters + 0.15) {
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

            const double aboveRootMask = simulation::math::evaluateSmoothStep(0.65, 1.55, heightAboveFloorMeters);
            const double strataStepMeters =
                aboveRootMask * evaluateSteppedStrataOffsetMeters(
                                    elevationMeters, 2.40, hashUnit(0x94D049BB133111EBULL) * 5.0, 0.18, cellHash);
            const double rootFlareMeters =
                evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 1.15 * emergenceScale, 1.50);
            const double firstAngleRadians = (0.16 + 0.16 * hashUnit(0x517CC1B727220A95ULL)) * std::numbers::pi;
            const double secondAngleRadians = (0.68 + 0.16 * hashUnit(0x100000001B3ULL)) * std::numbers::pi;
            const double horizontalDistance = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross, halfStrikeMeters + rootFlareMeters + strataStepMeters,
                halfCrossMeters + rootFlareMeters + strataStepMeters, std::cos(firstAngleRadians),
                std::sin(firstAngleRadians), 0.84 + 0.10 * hashUnit(0xC6A4A7935BD1E995ULL),
                std::cos(secondAngleRadians), std::sin(secondAngleRadians),
                0.84 + 0.10 * hashUnit(0x7F4A7C159E3779B9ULL), 0.08);
            const double verticalClip =
                std::max(elevationMeters - roofElevationMeters, burialFloorElevationMeters - elevationMeters);
            double buttressDistance = smoothMaximumMeters(horizontalDistance, verticalClip, 0.09);

            // Bounded wave-cut basal notch leaving thick grounded coastal core (never pinching into a hovering stem).
            const double notchGate = simulation::math::evaluateSmoothStep(5.0, 9.0, rawCliffHeightMeters);
            const double notchRelativeY = (elevationMeters - notchCenterElevationMeters) / 1.75;
            const double notchCurve = std::max(0.0, 1.0 - notchRelativeY * notchRelativeY);
            const double maximumSafeNotchDepth = std::max(0.0, halfCrossMeters - 2.10);
            const double notchDepth = std::min(2.35 * notchGate, maximumSafeNotchDepth) * notchCurve;
            if (notchDepth > 0.05) {
                const double notchCavityDistance = std::max({
                    -(std::abs(localCross) - (halfCrossMeters - notchDepth)),
                    std::abs(elevationMeters - notchCenterElevationMeters) - 1.75,
                    -(elevationMeters - (localFloorElevationMeters + rootPlinthTopOffsetMeters)),
                });
                buttressDistance = smoothMaximumMeters(buttressDistance, -notchCavityDistance, 0.10);
            }

            // Vaulted joint-guided sea arch leaving solid buried shore-platform plinth below rootPlinthTopOffsetMeters.
            const double archStrength = simulation::math::evaluateSmoothStep(8.0, 12.0, rawCliffHeightMeters);
            if (archStrength > 1.0e-4 && hashUnit(0xDEADBEEFULL) < 0.65) {
                const double archHalfStrikeMeters = std::min(2.25 * archStrength, 0.48 * halfStrikeMeters);
                const double archCrownElevationMeters = std::clamp(
                    waterElevationMeters + 4.10, localFloorElevationMeters + 3.65, localFloorElevationMeters + 4.85);
                const double archSideWalls = std::abs(localStrike) - archHalfStrikeMeters;
                const double archVaultCeiling =
                    0.46 * std::abs(localStrike) + 0.8879189152169245 * (elevationMeters - archCrownElevationMeters);
                const double seaArchTunnelDistance =
                    std::max(smoothMaximumMeters(archSideWalls, archVaultCeiling, 0.12),
                             -(elevationMeters - (localFloorElevationMeters + rootPlinthTopOffsetMeters)));
                buttressDistance = smoothMaximumMeters(buttressDistance, -seaArchTunnelDistance, 0.10);
            }

            minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, buttressDistance, 0.12);
        }
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
