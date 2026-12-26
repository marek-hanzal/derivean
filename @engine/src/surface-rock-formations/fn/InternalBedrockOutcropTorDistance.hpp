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

// Low, wide, deeply-grounded angular bedrock outcrops and hillslope tors (1.5-6.0 m high, 5-14 m wide) emerging
// organically through thin rocky soils without hovering bases (Twidale 2002; Selby 1993).
[[nodiscard]] inline double evaluateBedrockOutcropTorDistanceMeters(glm::dvec2 chartPositionMeters,
                                                                    double elevationMeters,
                                                                    double localFloorElevationMeters,
                                                                    const RockFormationProvinceWeights& provinceWeights,
                                                                    glm::dvec2 strikeAxisChart,
                                                                    std::uint64_t planetSeed) noexcept {
    constexpr double inactiveDistanceMeters = 100.0;
    const double weight = provinceWeights.bedrockOutcropTorWeight;
    if (weight < rockFormationMinimumActiveProvinceWeight) {
        return inactiveDistanceMeters;
    }
    const double targetMaximumHeightMeters =
        resolveRelativeProvinceTargetHeightMeters(provinceWeights, weight, bedrockOutcropMaximumHeightMeters);
    if (!(targetMaximumHeightMeters > rockFormationMinimumActiveHeightMeters)) {
        return inactiveDistanceMeters;
    }

    return evaluateRockFormationLatticeMinimumDistanceMeters(
        chartPositionMeters, elevationMeters, localFloorElevationMeters, strikeAxisChart,
        RockFormationLatticeCellConfiguration{16.5, 17.0, planetSeed ^ 0x1F83D9ABFB41BD6BULL, 1.90, 0.55,
                                              planetSeed ^ 0x5BE0CD19137E2179ULL, 64.0,
                                              planetSeed ^ 0x9B05688C2B3E6C1FULL, 0.22, 0.36, 0.52},
        inactiveDistanceMeters, 0.10, [&](const RockFormationLatticeCellSample& cell) noexcept -> double {
            const double rawTorHeightMeters =
                targetMaximumHeightMeters * (0.42 + 0.58 * hashBitsToUnitDouble(cell.cellHash));
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 1.5, rawTorHeightMeters);
            const double emergedHeightMeters = -rockFormationBaseBurialMeters +
                                               (rawTorHeightMeters + rockFormationBaseBurialMeters) * emergenceFraction;
            if (emergedHeightMeters <= -rockFormationBaseBurialMeters + 0.05) {
                return inactiveDistanceMeters;
            }

            const double emergenceScale = 0.50 + 0.50 * emergenceFraction;
            const double halfStrikeMeters =
                (2.80 + 3.90 * rockFormationCellUnit(cell, 0x9E3779B97F4A7C15ULL)) * emergenceScale;
            const double halfCrossMeters =
                (2.40 + 2.90 * rockFormationCellUnit(cell, 0xBF58476D1CE4E5B9ULL)) * emergenceScale;
            if (std::max(std::abs(cell.localStrikeMeters) - (halfStrikeMeters + 1.85),
                         std::abs(cell.localCrossMeters) - (halfCrossMeters + 1.85)) >=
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

            const double rootFlareMeters =
                evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 1.15 * emergenceScale, 1.55);
            const double aboveRootMask = simulation::math::evaluateSmoothStep(0.60, 1.50, heightAboveFloorMeters);
            const double strataStepMeters =
                aboveRootMask * evaluateSteppedStrataOffsetMeters(
                                    elevationMeters, 1.95, hashUnit(0x94D049BB133111EBULL) * 4.0, 0.13, cellHash);
            const double firstAngleRadians = (0.14 + 0.20 * hashUnit(0x517CC1B727220A95ULL)) * std::numbers::pi;
            const double secondAngleRadians = (0.64 + 0.20 * hashUnit(0x100000001B3ULL)) * std::numbers::pi;
            const double prismDistance = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross, halfStrikeMeters + rootFlareMeters + strataStepMeters,
                halfCrossMeters + rootFlareMeters + strataStepMeters, std::cos(firstAngleRadians),
                std::sin(firstAngleRadians), 0.78 + 0.14 * hashUnit(0xC6A4A7935BD1E995ULL),
                std::cos(secondAngleRadians), std::sin(secondAngleRadians),
                0.78 + 0.14 * hashUnit(0x7F4A7C159E3779B9ULL), 0.06);

            // Low faceted table-rock top cleavage planes give tors an angular bedrock silhouette emerging from slopes.
            const double tiltAngleRadians = (0.08 + 0.07 * hashUnit(0x5A5A0F0FULL)) * std::numbers::pi;
            const double pitchedTopOne = evaluatePitchedRidgeCleavageDistanceMeters(
                localStrike, localCross, heightAboveFloorMeters, emergedHeightMeters + 0.55,
                std::cos(firstAngleRadians), std::sin(firstAngleRadians), std::sin(tiltAngleRadians),
                std::cos(tiltAngleRadians));
            const double pitchedTopTwo = evaluatePitchedRidgeCleavageDistanceMeters(
                localStrike, localCross, heightAboveFloorMeters, emergedHeightMeters + 0.70,
                std::cos(secondAngleRadians), std::sin(secondAngleRadians), std::sin(tiltAngleRadians * 0.85),
                std::cos(tiltAngleRadians * 0.85));
            const double verticalEnvelope = smoothMaximumMeters(
                std::max(heightAboveFloorMeters - emergedHeightMeters, burialFloorElevationMeters - elevationMeters),
                smoothMaximumMeters(pitchedTopOne, pitchedTopTwo, 0.06), 0.07);
            const double torDistance = smoothMaximumMeters(prismDistance, verticalEnvelope, 0.07);

            return torDistance;
        });
}

} // namespace derivean::engine::surfaceRockFormations::detail
