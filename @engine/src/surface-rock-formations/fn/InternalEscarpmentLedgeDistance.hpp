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

// Stepped angular overhanging caprock shelves and blocky fractured cliff walls for canyon walls, volcanic calderas,
// and basalt/fault escarpments (Young, Wray and Young 2009; Selby 1993).
[[nodiscard]] inline double evaluateEscarpmentLedgeDistanceMeters(glm::dvec2 chartPositionMeters,
                                                                  double elevationMeters,
                                                                  double localFloorElevationMeters,
                                                                  const RockFormationProvinceWeights& provinceWeights,
                                                                  glm::dvec2 strikeAxisChart,
                                                                  std::uint64_t planetSeed) noexcept {
    constexpr double inactiveDistanceMeters = 100.0;
    const double weight = provinceWeights.escarpmentLedgeWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveDistanceMeters;
    }
    const double targetMaximumHeightMeters =
        resolveRelativeProvinceTargetHeightMeters(provinceWeights, weight, escarpmentMaximumHeightMeters);
    if (!(targetMaximumHeightMeters > rockFormationMinimumActiveHeightMeters)) {
        return inactiveDistanceMeters;
    }

    return evaluateRockFormationLatticeMinimumDistanceMeters(
        chartPositionMeters, elevationMeters, localFloorElevationMeters, strikeAxisChart,
        RockFormationLatticeCellConfiguration{15.5, 16.0, planetSeed ^ 0xBB67AE8584CAA73BULL, 1.80, 0.50,
                                              planetSeed ^ 0xA54FF53A5F1D36F1ULL, 60.0,
                                              planetSeed ^ 0x510E527FADE682D1ULL, 0.40, 0.44, 0.48},
        inactiveDistanceMeters, 0.10, [&](const RockFormationLatticeCellSample& cell) noexcept -> double {
            const double rawHeightMeters =
                targetMaximumHeightMeters * (0.45 + 0.55 * hashBitsToUnitDouble(cell.cellHash));
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.2, rawHeightMeters);
            const double roofElevationMeters = evaluateHorizontalBeddingRoofElevationMeters(
                localFloorElevationMeters, rawHeightMeters, rockFormationCellUnit(cell, 0x632BE59BD9B4E019ULL) * 5.0,
                5.5);
            if (roofElevationMeters <= cell.burialFloorElevationMeters + 0.05) {
                return inactiveDistanceMeters;
            }

            const double emergenceScale = 0.42 + 0.58 * emergenceFraction;
            const double capHalfStrikeMeters =
                (4.45 + 2.95 * rockFormationCellUnit(cell, 0x9E3779B97F4A7C15ULL)) * emergenceScale;
            const double capHalfCrossMeters =
                (3.15 + 2.05 * rockFormationCellUnit(cell, 0xBF58476D1CE4E5B9ULL)) * emergenceScale;
            if (std::max(std::abs(cell.localStrikeMeters) - (capHalfStrikeMeters + 1.65),
                         std::abs(cell.localCrossMeters) - (capHalfCrossMeters + 1.65)) >=
                cell.currentMinimumDistanceMeters + 0.14) {
                return inactiveDistanceMeters;
            }
            const auto hashUnit = [&cell](std::uint64_t multiplier) noexcept {
                return rockFormationCellUnit(cell, multiplier);
            };
            const std::uint64_t cellHash = cell.cellHash;
            const double localStrike = cell.localStrikeMeters;
            const double localCross = cell.localCrossMeters;
            const double heightAboveFloorMeters = cell.heightAboveFloorMeters;
            const double burialFloorElevationMeters = cell.burialFloorElevationMeters;

            const double firstAngleRadians = (0.16 + 0.14 * hashUnit(0x517CC1B727220A95ULL)) * std::numbers::pi;
            const double secondAngleRadians = (0.68 + 0.14 * hashUnit(0x100000001B3ULL)) * std::numbers::pi;
            const double firstCosine = std::cos(firstAngleRadians);
            const double firstSine = std::sin(firstAngleRadians);
            const double secondCosine = std::cos(secondAngleRadians);
            const double secondSine = std::sin(secondAngleRadians);
            const double firstFraction = 0.85 + 0.10 * hashUnit(0xC6A4A7935BD1E995ULL);
            const double secondFraction = 0.85 + 0.10 * hashUnit(0x7F4A7C159E3779B9ULL);

            const double aboveRootMask = simulation::math::evaluateSmoothStep(0.65, 1.60, heightAboveFloorMeters);
            const double strataStepMeters =
                aboveRootMask * evaluateSteppedStrataOffsetMeters(
                                    elevationMeters, 2.35, hashUnit(0x94D049BB133111EBULL) * 5.0, 0.16, cellHash);
            const double rootFlareMeters =
                evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 1.15 * emergenceScale, 1.55);
            const double shelfOverhangMeters = (0.55 + 0.60 * hashUnit(0x5A5A0F0FULL)) *
                                               simulation::math::evaluateSmoothStep(4.0, 7.5, rawHeightMeters);

            // Lower blocky fractured wall with broad flared bedrock base anchored deep into the slope.
            const double lowerTopElevation = std::min(roofElevationMeters, localFloorElevationMeters + 3.25);
            const double lowerHorizontal = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross,
                capHalfStrikeMeters - 0.45 * shelfOverhangMeters + rootFlareMeters + strataStepMeters,
                capHalfCrossMeters - shelfOverhangMeters + rootFlareMeters + strataStepMeters, firstCosine, firstSine,
                firstFraction, secondCosine, secondSine, secondFraction, 0.07);
            const double lowerVertical =
                std::max(elevationMeters - lowerTopElevation, burialFloorElevationMeters - elevationMeters);
            double blockDistance = smoothMaximumMeters(lowerHorizontal, lowerVertical, 0.07);

            // Projecting angular overhanging caprock shelf above the recessed shale/fracture tier.
            const double shelfBaseElevation = localFloorElevationMeters + 2.85;
            if (roofElevationMeters > shelfBaseElevation + 0.35) {
                const double shelfHorizontal = evaluateFacetedCleavagePrismDistanceMeters(
                    localStrike, localCross, capHalfStrikeMeters + strataStepMeters,
                    capHalfCrossMeters + strataStepMeters, firstCosine, firstSine, firstFraction, secondCosine,
                    secondSine, secondFraction, 0.07);
                const double shelfVertical =
                    std::max(elevationMeters - roofElevationMeters, shelfBaseElevation - elevationMeters);
                const double shelfDistance = smoothMaximumMeters(shelfHorizontal, shelfVertical, 0.07);
                blockDistance = smoothMinimumMeters(blockDistance, shelfDistance, 0.08);
            }

            // Vertical fracture joint cleft cutting across tall escarpment blocks above the root zone.
            if (rawHeightMeters > 5.5 && hashUnit(0xCAFEBABEULL) < 0.60) {
                const double crackDistance = evaluateDihedralJointCrackDistanceMeters(
                    localStrike, localCross, heightAboveFloorMeters, firstCosine, firstSine, 0.42 * capHalfStrikeMeters,
                    0.16, 1.25);
                blockDistance = smoothMaximumMeters(blockDistance, -crackDistance, 0.05);
            }

            return blockDistance;
        });
}

} // namespace derivean::engine::surfaceRockFormations::detail
