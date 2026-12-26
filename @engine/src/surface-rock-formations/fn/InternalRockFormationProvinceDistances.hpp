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

// Broad, deeply-rooted tapering limestone mogote crags, clustered stepped cliff buttresses, and rare vaulted phreatic
// through-arches (Guilin / Tsingy / Ha Long; Ford and Williams 2007). Uses wide conical taper, asymmetric pitched
// summit facets, stepped strata ledges, and a broad 1.70 m flared bedrock root anchored into steep slopes.
[[nodiscard]] inline RockFormationLatticeCellConfiguration makeKarstTowerLatticeConfiguration(
    std::uint64_t planetSeed) noexcept {
    return RockFormationLatticeCellConfiguration{23.0,
                                                 23.0,
                                                 planetSeed ^ 0x2468ACE0ULL,
                                                 2.80,
                                                 0.75,
                                                 planetSeed ^ 0x55AA55AAULL,
                                                 88.0,
                                                 planetSeed ^ 0x5A5A0F0FULL,
                                                 0.10,
                                                 0.48,
                                                 0.50};
}

[[nodiscard]] inline double evaluateKarstTowerDistanceMeters(
    glm::dvec2 chartPositionMeters, double elevationMeters, double localFloorElevationMeters,
    const RockFormationProvinceWeights& provinceWeights, glm::dvec2 strikeAxisChart, std::uint64_t planetSeed,
    const PreparedRockFormationLatticeCells* hoistedCells = nullptr) noexcept {
    const double weight = provinceWeights.karstTowerWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveRockFormationDistanceMeters;
    }
    const double targetMaximumHeightMeters =
        resolveRelativeProvinceTargetHeightMeters(provinceWeights, weight, karstMaximumTowerHeightMeters);
    if (!(targetMaximumHeightMeters > rockFormationMinimumActiveHeightMeters)) {
        return inactiveRockFormationDistanceMeters;
    }

    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    return evaluateRockFormationLatticeMinimumDistanceMeters(
        chartPositionMeters, elevationMeters, localFloorElevationMeters, strikeAxisChart,
        makeKarstTowerLatticeConfiguration(planetSeed), inactiveRockFormationDistanceMeters, 0.16,
        [&](const RockFormationLatticeCellSample& cell) noexcept -> double {
            const auto hashUnit = [&cell](std::uint64_t multiplier) noexcept {
                return rockFormationCellUnit(cell, multiplier);
            };
            const double hashHeight = hashBitsToUnitDouble(cell.cellHash);
            const double rawHeightMeters = targetMaximumHeightMeters * (0.44 + 0.56 * std::pow(hashHeight, 0.85));
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.5, rawHeightMeters);
            const double roofElevationMeters = evaluateHorizontalBeddingRoofElevationMeters(
                localFloorElevationMeters, rawHeightMeters, hashUnit(0x632BE59BD9B4E019ULL) * 5.0, 6.5);
            if (roofElevationMeters <= cell.burialFloorElevationMeters + 0.05) {
                return inactiveRockFormationDistanceMeters;
            }
            const double emergedHeightMeters = std::max(roofElevationMeters - localFloorElevationMeters, 1.0);

            const double emergenceScale = 0.40 + 0.60 * emergenceFraction;
            const double baseHalfStrikeMeters = (5.4 + 3.4 * hashUnit(0x9E3779B97F4A7C15ULL)) * emergenceScale;
            const double baseHalfCrossMeters = (4.4 + 2.8 * hashUnit(0xBF58476D1CE4E5B9ULL)) * emergenceScale;
            const double maximumPossibleExtent = std::max(baseHalfStrikeMeters, baseHalfCrossMeters) + 4.20;
            if (std::max(std::abs(cell.localStrikeMeters), std::abs(cell.localCrossMeters)) - maximumPossibleExtent >=
                cell.currentMinimumDistanceMeters + 0.18) {
                return inactiveRockFormationDistanceMeters;
            }

            const double heightAboveFloorMeters = cell.heightAboveFloorMeters;
            const double heightFraction = std::clamp(heightAboveFloorMeters / emergedHeightMeters, 0.0, 1.0);
            const double rootFlareMeters =
                evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 1.70 * emergenceScale, 2.05);
            const double aboveRootMask = simulation::math::evaluateSmoothStep(0.65, 1.65, heightAboveFloorMeters);
            const double strataStepMeters =
                aboveRootMask * evaluateSteppedStrataOffsetMeters(
                                    elevationMeters, 2.85, hashUnit(0x94D049BB133111EBULL) * 5.0, 0.22, cell.cellHash);
            const double naturalTaperFactor = 1.0 - 0.52 * std::pow(heightFraction, 1.15);

            const double firstAngleRadians = (0.14 + 0.20 * hashUnit(0x517CC1B727220A95ULL)) * std::numbers::pi;
            const double secondAngleRadians = (0.64 + 0.20 * hashUnit(0x100000001B3ULL)) * std::numbers::pi;
            const double firstCosine = std::cos(firstAngleRadians);
            const double firstSine = std::sin(firstAngleRadians);
            const double secondCosine = std::cos(secondAngleRadians);
            const double secondSine = std::sin(secondAngleRadians);
            const double firstFraction = 0.78 + 0.14 * hashUnit(0xC6A4A7935BD1E995ULL);
            const double secondFraction = 0.78 + 0.14 * hashUnit(0x7F4A7C159E3779B9ULL);
            const double horizontalDistance = evaluateFacetedCleavagePrismDistanceMeters(
                cell.localStrikeMeters, cell.localCrossMeters,
                baseHalfStrikeMeters * naturalTaperFactor + rootFlareMeters + strataStepMeters,
                baseHalfCrossMeters * naturalTaperFactor + rootFlareMeters + strataStepMeters, firstCosine, firstSine,
                firstFraction, secondCosine, secondSine, secondFraction, 0.10);

            // Asymmetric pitched summit facets in strike-flip-invariant chart space avoid flat apartment-block tops.
            const glm::dvec2 deltaChart = cell.localStrikeMeters * strikeUnit + cell.localCrossMeters * crossUnit;
            const double summitAzimuthRadians = 2.0 * std::numbers::pi * hashUnit(0xA5A5F00DULL);
            const double azimuthCosine = std::cos(summitAzimuthRadians);
            const double azimuthSine = std::sin(summitAzimuthRadians);
            const double summitProjectionMeters = deltaChart.x * azimuthCosine + deltaChart.y * azimuthSine;
            const double summitCrossProjectionMeters = -deltaChart.x * azimuthSine + deltaChart.y * azimuthCosine;
            const double primaryTiltRadians = (0.16 + 0.10 * hashUnit(0x3C3CA5A5ULL)) * std::numbers::pi;
            const double counterTiltRadians = (0.24 + 0.12 * hashUnit(0xDEADBEEFULL)) * std::numbers::pi;
            const double lateralTiltRadians = (0.14 + 0.08 * hashUnit(0x13579BDFULL)) * std::numbers::pi;
            const double primarySummitFacet =
                std::sin(primaryTiltRadians) * summitProjectionMeters +
                std::cos(primaryTiltRadians) * (heightAboveFloorMeters - emergedHeightMeters);
            const double counterSummitFacet =
                std::sin(counterTiltRadians) * (-summitProjectionMeters) +
                std::cos(counterTiltRadians) * (heightAboveFloorMeters - (emergedHeightMeters + 0.45));
            const double lateralSummitFacet =
                std::sin(lateralTiltRadians) * std::abs(summitCrossProjectionMeters) +
                std::cos(lateralTiltRadians) * (heightAboveFloorMeters - (emergedHeightMeters + 0.75));
            const double summitCleavage = smoothMaximumMeters(
                smoothMaximumMeters(primarySummitFacet, counterSummitFacet, 0.12), lateralSummitFacet, 0.12);
            const double verticalClip =
                std::max(elevationMeters - roofElevationMeters, cell.burialFloorElevationMeters - elevationMeters);
            double mogoteDistance =
                smoothMaximumMeters(smoothMaximumMeters(horizontalDistance, verticalClip, 0.10), summitCleavage, 0.12);

            // Clustered stepped lower limestone buttress shoulder fused organically into taller mogote massifs.
            const double shoulderBlend = simulation::math::evaluateSmoothStep(8.5, 11.5, rawHeightMeters);
            if (shoulderBlend > 0.0) {
                const double shoulderHeightMeters = emergedHeightMeters * (0.42 + 0.20 * hashUnit(0x24681357ULL));
                const double shoulderHeightFraction =
                    std::clamp(heightAboveFloorMeters / std::max(shoulderHeightMeters, 1.0), 0.0, 1.0);
                const double shoulderTaper = 1.0 - 0.36 * shoulderHeightFraction;
                const double shoulderOffsetMeters =
                    0.42 * (0.40 + 0.60 * shoulderBlend) * std::min(baseHalfStrikeMeters, baseHalfCrossMeters);
                const glm::dvec2 shoulderDeltaChart{deltaChart.x - shoulderOffsetMeters * azimuthCosine,
                                                    deltaChart.y - shoulderOffsetMeters * azimuthSine};
                const double shoulderPrism = evaluateFacetedCleavagePrismDistanceMeters(
                    glm::dot(shoulderDeltaChart, strikeUnit), glm::dot(shoulderDeltaChart, crossUnit),
                    baseHalfStrikeMeters * 0.68 * shoulderTaper + rootFlareMeters + strataStepMeters,
                    baseHalfCrossMeters * 0.68 * shoulderTaper + rootFlareMeters + strataStepMeters, secondCosine,
                    secondSine, secondFraction, firstCosine, firstSine, firstFraction, 0.10);
                const double shoulderVertical = std::max(heightAboveFloorMeters - shoulderHeightMeters,
                                                         cell.burialFloorElevationMeters - elevationMeters);
                const double shoulderBevel =
                    std::sin(primaryTiltRadians) *
                        (shoulderDeltaChart.x * azimuthCosine + shoulderDeltaChart.y * azimuthSine) +
                    std::cos(primaryTiltRadians) * (heightAboveFloorMeters - shoulderHeightMeters);
                const double shoulderDistance = smoothMaximumMeters(
                    smoothMaximumMeters(shoulderPrism, shoulderVertical, 0.10), shoulderBevel, 0.12);
                const double fusedMogoteDistance =
                    smoothMinimumMeters(mogoteDistance, shoulderDistance, 0.24 * shoulderBlend);
                mogoteDistance += shoulderBlend * (fusedMogoteDistance - mogoteDistance);
            }

            // Rare geological landmark vaulted phreatic through-arch (< 14% of taller mogotes only).
            const double archStrength = simulation::math::evaluateSmoothStep(11.0, 14.5, rawHeightMeters);
            if (archStrength > 1.0e-4 && rawHeightMeters > 11.0 && hashUnit(0xCAFEBABEULL) < 0.14) {
                const double archHalfSpanMeters = std::min(2.15 * archStrength, 0.38 * baseHalfStrikeMeters);
                const double archCrownHeightMeters = 3.95 * archStrength;
                const double absoluteStrikeMeters = std::abs(cell.localStrikeMeters);
                const double archSideWalls = absoluteStrikeMeters - archHalfSpanMeters;
                const double archVaultCeiling =
                    0.50 * absoluteStrikeMeters + 0.8660254037844386 * (heightAboveFloorMeters - archCrownHeightMeters);
                const double archFloorGate = (buriedRootPlinthTopOffsetMeters + 0.05) - heightAboveFloorMeters;
                const double carvedArchDistance =
                    std::max(smoothMaximumMeters(archSideWalls, archVaultCeiling, 0.12), archFloorGate);
                mogoteDistance = smoothMaximumMeters(mogoteDistance, -carvedArchDistance, 0.10);
            }

            return mogoteDistance;
        },
        hoistedCells);
}

} // namespace derivean::engine::surfaceRockFormations::detail
