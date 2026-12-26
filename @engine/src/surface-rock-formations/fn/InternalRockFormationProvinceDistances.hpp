#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationCleavagePrimitives.hpp"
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

// Broad, deeply-grounded, angular stepped limestone karst crag-buttresses and vaulted phreatic through-arches
// (Guilin / Tsingy / Ha Long; Ford and Williams 2007). Uses crisp strike-aligned cleavage half-spaces, discrete
// stepped strata ledges, and a wide flared bedrock apron with zero pinched hovering stems or sinusoidal waffle rings.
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

    constexpr double buttressSpacingMeters = 18.5;
    const glm::dvec2 warpedChart =
        warpRockFormationChartPositionMeters(chartPositionMeters, planetSeed ^ 0x2468ACE0ULL, 2.20, 0.65);
    const auto centerCellEast = static_cast<std::int64_t>(std::floor(warpedChart.x / buttressSpacingMeters));
    const auto centerCellSouth = static_cast<std::int64_t>(std::floor(warpedChart.y / buttressSpacingMeters));
    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    const double heightAboveFloorMeters = elevationMeters - localFloorElevationMeters;
    const double burialFloorElevationMeters = localFloorElevationMeters - rockFormationBaseBurialMeters;

    double minimumDistanceMeters = inactiveRockFormationDistanceMeters;
    for (std::int64_t offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
        for (std::int64_t offsetEast = -1; offsetEast <= 1; ++offsetEast) {
            const std::int64_t cellEast = centerCellEast + offsetEast;
            const std::int64_t cellSouth = centerCellSouth + offsetSouth;
            const std::uint64_t cellHash = hashRockFormationLattice(cellEast, cellSouth, planetSeed ^ 0x55AA55AAULL);
            const double nominalEast = (static_cast<double>(cellEast) + 0.5) * buttressSpacingMeters;
            const double nominalSouth = (static_cast<double>(cellSouth) + 0.5) * buttressSpacingMeters;
            const double clusterSignal =
                0.5 + 0.5 * evaluateSmoothValueNoise(nominalEast, nominalSouth, 72.0, planetSeed ^ 0x5A5A0F0FULL);
            if (hashBitsToUnitDouble(cellHash * 0xD1B54A32D192ED03ULL) >= 0.24 + 0.44 * clusterSignal) {
                continue;
            }

            const auto hashUnit = [cellHash](std::uint64_t multiplier) noexcept {
                return hashBitsToUnitDouble(cellHash * multiplier);
            };
            const double hashHeight = hashBitsToUnitDouble(cellHash);
            const glm::dvec2 cellCenter{
                nominalEast + (hashUnit(0x369DEA0F31A53F85ULL) - 0.5) * 0.52 * buttressSpacingMeters,
                nominalSouth + (hashUnit(0x2545F4914F6CDD1DULL) - 0.5) * 0.52 * buttressSpacingMeters,
            };
            const glm::dvec2 deltaChart = warpedChart - cellCenter;
            const double localStrike = glm::dot(deltaChart, strikeUnit);
            const double localCross = glm::dot(deltaChart, crossUnit);

            const double rawHeightMeters = targetMaximumHeightMeters * (0.44 + 0.56 * std::pow(hashHeight, 0.85));
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.5, rawHeightMeters);
            const double roofElevationMeters = evaluateHorizontalBeddingRoofElevationMeters(
                localFloorElevationMeters, rawHeightMeters, hashUnit(0x632BE59BD9B4E019ULL) * 5.0, 6.5);
            if (roofElevationMeters <= burialFloorElevationMeters + 0.05) {
                continue;
            }
            const double emergedHeightMeters = std::max(roofElevationMeters - localFloorElevationMeters, 1.0);

            const double emergenceScale = 0.40 + 0.60 * emergenceFraction;
            const double baseHalfStrikeMeters = (4.65 + 2.35 * hashUnit(0x9E3779B97F4A7C15ULL)) * emergenceScale;
            const double baseHalfCrossMeters = (4.05 + 2.05 * hashUnit(0xBF58476D1CE4E5B9ULL)) * emergenceScale;
            const double maximumPossibleExtent = std::max(baseHalfStrikeMeters, baseHalfCrossMeters) + 1.85;
            if (std::max(std::abs(localStrike), std::abs(localCross)) - maximumPossibleExtent >=
                minimumDistanceMeters + 0.15) {
                continue;
            }

            const double heightFraction = std::clamp(heightAboveFloorMeters / emergedHeightMeters, 0.0, 1.0);
            const double rootFlareMeters =
                evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 1.15 * emergenceScale, 1.55);
            const double aboveRootMask = simulation::math::evaluateSmoothStep(0.65, 1.60, heightAboveFloorMeters);
            const double strataStepMeters =
                aboveRootMask * evaluateSteppedStrataOffsetMeters(
                                    elevationMeters, 2.75, hashUnit(0x94D049BB133111EBULL) * 5.0, 0.18, cellHash);
            const double naturalTaperFactor = 1.0 - 0.28 * std::pow(heightFraction, 1.25);

            const double firstAngleRadians = (0.16 + 0.18 * hashUnit(0x517CC1B727220A95ULL)) * std::numbers::pi;
            const double secondAngleRadians = (0.66 + 0.18 * hashUnit(0x100000001B3ULL)) * std::numbers::pi;
            const double horizontalDistance = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross, baseHalfStrikeMeters * naturalTaperFactor + rootFlareMeters + strataStepMeters,
                baseHalfCrossMeters * naturalTaperFactor + rootFlareMeters + strataStepMeters,
                std::cos(firstAngleRadians), std::sin(firstAngleRadians), 0.80 + 0.12 * hashUnit(0xC6A4A7935BD1E995ULL),
                std::cos(secondAngleRadians), std::sin(secondAngleRadians),
                0.80 + 0.12 * hashUnit(0x7F4A7C159E3779B9ULL), 0.08);

            const double topCapDistance = elevationMeters - roofElevationMeters;
            const double summitBevelDistance = evaluatePitchedRidgeCleavageDistanceMeters(
                localStrike, localCross, heightAboveFloorMeters, emergedHeightMeters + 1.15,
                std::cos(firstAngleRadians), std::sin(firstAngleRadians), 0.34, 0.9404254356406996);
            const double verticalClip = std::max(topCapDistance, burialFloorElevationMeters - elevationMeters);
            double buttressDistance = smoothMaximumMeters(smoothMaximumMeters(horizontalDistance, verticalClip, 0.10),
                                                          summitBevelDistance, 0.10);

            // Genuine vaulted phreatic through-arch tunnel leaving thick grounded piers and solid buried plinth.
            const double archStrength = simulation::math::evaluateSmoothStep(7.5, 11.5, rawHeightMeters);
            if (archStrength > 1.0e-4 && hashUnit(0xCAFEBABEULL) < 0.62) {
                const double archHalfCrossMeters = std::min(2.10 * archStrength, 0.42 * baseHalfCrossMeters);
                const double archCrownHeightMeters = 3.85 * archStrength;
                const double archSideWalls = std::abs(localCross) - archHalfCrossMeters;
                const double archVaultCeiling =
                    0.50 * std::abs(localCross) + 0.8660254037844386 * (heightAboveFloorMeters - archCrownHeightMeters);
                const double archFloorGate = (buriedRootPlinthTopOffsetMeters + 0.05) - heightAboveFloorMeters;
                const double carvedArchDistance =
                    std::max(smoothMaximumMeters(archSideWalls, archVaultCeiling, 0.12), archFloorGate);
                buttressDistance = smoothMaximumMeters(buttressDistance, -carvedArchDistance, 0.10);
            }

            minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, buttressDistance, 0.12);
        }
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
