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

[[nodiscard]] inline RockFormationLatticeCellConfiguration makeAlpineCragLatticeConfiguration(
    std::uint64_t planetSeed) noexcept {
    return RockFormationLatticeCellConfiguration{22.0,
                                                 23.0,
                                                 planetSeed ^ 0x61C8864680B583EBULL,
                                                 2.40,
                                                 0.65,
                                                 planetSeed ^ 0x9E3779B97F4A7C15ULL,
                                                 95.0,
                                                 planetSeed ^ 0x3C6EF372FE94F82BULL,
                                                 0.06,
                                                 0.42,
                                                 0.46};
}

// Angular strike-aligned alpine crystalline crags, granite/gneiss cliff fins, dihedral shoulders, and deeply grounded
// ridge buttresses emerging from steep alpine slopes and glacial cirques (Selby 1993; Twidale 1982).
[[nodiscard]] inline double evaluateAlpineCragDistanceMeters(
    glm::dvec2 chartPositionMeters, double elevationMeters, double localFloorElevationMeters,
    const RockFormationProvinceWeights& provinceWeights, glm::dvec2 strikeAxisChart, std::uint64_t planetSeed,
    const PreparedRockFormationLatticeCells* hoistedCells = nullptr) noexcept {
    constexpr double inactiveDistanceMeters = 100.0;
    const double weight = provinceWeights.alpineCragWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveDistanceMeters;
    }
    const double targetMaximumHeightMeters =
        resolveRelativeProvinceTargetHeightMeters(provinceWeights, weight, alpineCragMaximumHeightMeters);
    if (!(targetMaximumHeightMeters > rockFormationMinimumActiveHeightMeters)) {
        return inactiveDistanceMeters;
    }

    return evaluateRockFormationLatticeMinimumDistanceMeters(
        chartPositionMeters, elevationMeters, localFloorElevationMeters, strikeAxisChart,
        makeAlpineCragLatticeConfiguration(planetSeed), inactiveDistanceMeters, 0.16,
        [&](const RockFormationLatticeCellSample& cell) noexcept -> double {
            const auto hashUnit = [&cell](std::uint64_t multiplier) noexcept {
                return rockFormationCellUnit(cell, multiplier);
            };
            const double rawCragHeightMeters =
                targetMaximumHeightMeters * (0.42 + 0.58 * std::pow(hashBitsToUnitDouble(cell.cellHash), 0.80));
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 2.2, rawCragHeightMeters);
            const double emergedHeightMeters =
                -rockFormationBaseBurialMeters +
                (rawCragHeightMeters + rockFormationBaseBurialMeters) * emergenceFraction;
            if (emergedHeightMeters <= -rockFormationBaseBurialMeters + 0.05) {
                return inactiveDistanceMeters;
            }

            const double emergenceScale = 0.42 + 0.58 * emergenceFraction;
            const double baseHalfStrikeMeters = (5.50 + 5.50 * hashUnit(0x9E3779B97F4A7C15ULL)) * emergenceScale;
            const double baseHalfCrossMeters = (2.00 + 1.80 * hashUnit(0xBF58476D1CE4E5B9ULL)) * emergenceScale;
            if (std::max(std::abs(cell.localStrikeMeters) - (baseHalfStrikeMeters + 1.85),
                         std::abs(cell.localCrossMeters) - (baseHalfCrossMeters * 1.22 + 1.85)) >=
                cell.currentMinimumDistanceMeters + 0.18) {
                return inactiveDistanceMeters;
            }
            const std::uint64_t cellHash = cell.cellHash;
            const double localStrike = cell.localStrikeMeters;
            const double localCross = cell.localCrossMeters;
            const double heightAboveFloorMeters = cell.heightAboveFloorMeters;
            const double burialFloorElevationMeters = cell.burialFloorElevationMeters;

            const double heightFraction =
                std::clamp(heightAboveFloorMeters / std::max(emergedHeightMeters, 1.0), 0.0, 1.0);
            const double rootFlareMeters =
                evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 1.15 * emergenceScale, 1.55);
            const double aboveRootMask = simulation::math::evaluateSmoothStep(0.65, 1.65, heightAboveFloorMeters);
            const double jointStepMeters =
                aboveRootMask * evaluateSteppedStrataOffsetMeters(
                                    elevationMeters, 3.20, hashUnit(0x94D049BB133111EBULL) * 6.0, 0.14, cellHash);

            const double firstAngleRadians = (0.12 + 0.14 * hashUnit(0x517CC1B727220A95ULL)) * std::numbers::pi;
            const double secondAngleRadians = (0.72 + 0.14 * hashUnit(0x100000001B3ULL)) * std::numbers::pi;
            const double finHalfStrikeMeters =
                baseHalfStrikeMeters * (1.0 - 0.22 * heightFraction) + rootFlareMeters + jointStepMeters;
            const double finHalfCrossMeters =
                baseHalfCrossMeters * (1.0 - 0.42 * heightFraction) + rootFlareMeters + jointStepMeters;
            const double prismDistance = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross, finHalfStrikeMeters, finHalfCrossMeters, std::cos(firstAngleRadians),
                std::sin(firstAngleRadians), 0.78 + 0.14 * hashUnit(0xC6A4A7935BD1E995ULL),
                std::cos(secondAngleRadians), std::sin(secondAngleRadians),
                0.78 + 0.14 * hashUnit(0x7F4A7C159E3779B9ULL), 0.06);

            // Steeply pitched intersecting cleavage planes sculpt knife-edge mountain horns and arête fins.
            const double ridgeTiltOneRadians = (0.18 + 0.16 * hashUnit(0x5A5A0F0FULL)) * std::numbers::pi;
            const double ridgeTiltTwoRadians = (0.18 + 0.14 * hashUnit(0x3C3CA5A5ULL)) * std::numbers::pi;
            const double primaryRidgeAngle = (0.44 + 0.12 * hashUnit(0xA5A5F00DULL)) * std::numbers::pi;
            const double secondaryRidgeAngle = (0.04 + 0.12 * hashUnit(0xDEADBEEFULL)) * std::numbers::pi;
            const double primaryRidgePlane = evaluatePitchedRidgeCleavageDistanceMeters(
                localStrike, localCross, heightAboveFloorMeters, emergedHeightMeters, std::cos(primaryRidgeAngle),
                std::sin(primaryRidgeAngle), std::sin(ridgeTiltOneRadians), std::cos(ridgeTiltOneRadians));
            const double secondaryRidgePlane = evaluatePitchedRidgeCleavageDistanceMeters(
                localStrike, localCross, heightAboveFloorMeters, emergedHeightMeters + 0.35,
                std::cos(secondaryRidgeAngle), std::sin(secondaryRidgeAngle), std::sin(ridgeTiltTwoRadians),
                std::cos(ridgeTiltTwoRadians));
            const double roofEnvelope = smoothMaximumMeters(
                std::max(heightAboveFloorMeters - emergedHeightMeters, burialFloorElevationMeters - elevationMeters),
                smoothMaximumMeters(primaryRidgePlane, secondaryRidgePlane, 0.06), 0.07);
            double cragDistance = smoothMaximumMeters(prismDistance, roofEnvelope, 0.07);

            // Stepped lower granite shoulder buttress broadens tall arête spurs cleanly into the steep cliff face.
            const double detailBlend = simulation::math::evaluateSmoothStep(5.5, 8.5, rawCragHeightMeters);
            if (detailBlend > 0.0) {
                const double shoulderHeightMeters = emergedHeightMeters * (0.44 + 0.14 * hashUnit(0xCAFEBABEULL));
                const double shoulderPrism = evaluateFacetedCleavagePrismDistanceMeters(
                    localStrike, localCross, baseHalfStrikeMeters * (0.55 + 0.23 * detailBlend) + rootFlareMeters,
                    baseHalfCrossMeters * (0.85 + 0.37 * detailBlend) + rootFlareMeters, std::cos(secondAngleRadians),
                    std::sin(secondAngleRadians), 0.80, std::cos(firstAngleRadians), std::sin(firstAngleRadians), 0.84,
                    0.07);
                const double shoulderRoof = evaluatePitchedRidgeCleavageDistanceMeters(
                    localStrike, localCross, heightAboveFloorMeters, shoulderHeightMeters,
                    std::cos(secondaryRidgeAngle), std::sin(secondaryRidgeAngle), 0.5877852522924731,
                    0.8090169943749475);
                const double shoulderVertical = std::max(heightAboveFloorMeters - shoulderHeightMeters,
                                                         burialFloorElevationMeters - elevationMeters);
                const double shoulderDistance =
                    smoothMaximumMeters(shoulderPrism, smoothMaximumMeters(shoulderVertical, shoulderRoof, 0.06), 0.07);
                const double fusedShoulderDistance =
                    smoothMinimumMeters(cragDistance, shoulderDistance, 0.12 * detailBlend);
                cragDistance += detailBlend * (fusedShoulderDistance - cragDistance);
            }

            // Crisp vertical dihedral joint crack on taller alpine fins (active strictly above the flared root).
            if (detailBlend > 0.0 && hashUnit(0x13579BDFULL) < 0.65) {
                const double crackAngle = firstAngleRadians + 0.5 * std::numbers::pi;
                const double crackDistance = evaluateDihedralJointCrackDistanceMeters(
                    localStrike, localCross, heightAboveFloorMeters, std::cos(crackAngle), std::sin(crackAngle),
                    0.38 * baseHalfStrikeMeters, 0.17 * detailBlend, 1.35);
                const double carvedDistance = smoothMaximumMeters(cragDistance, -crackDistance, 0.05 * detailBlend);
                cragDistance += detailBlend * (carvedDistance - cragDistance);
            }

            return cragDistance;
        },
        hoistedCells);
}

} // namespace derivean::engine::surfaceRockFormations::detail
