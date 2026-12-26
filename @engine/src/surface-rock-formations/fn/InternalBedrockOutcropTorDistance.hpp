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

[[nodiscard]] inline RockFormationLatticeCellConfiguration makeBedrockOutcropTorLatticeConfiguration(
    std::uint64_t planetSeed) noexcept {
    return RockFormationLatticeCellConfiguration{26.0,
                                                 27.0,
                                                 planetSeed ^ 0x1F83D9ABFB41BD6BULL,
                                                 2.60,
                                                 0.65,
                                                 planetSeed ^ 0x5BE0CD19137E2179ULL,
                                                 110.0,
                                                 planetSeed ^ 0x9B05688C2B3E6C1FULL,
                                                 0.02,
                                                 0.24,
                                                 0.52};
}

// Sparse, low, broad asymmetric slanted bedrock outcrops (1.0-3.2 m high, 8-16 m wide) dipping organically out of
// bare rocky hillslopes like exposed sedimentary/metamorphic strata rather than symmetric mounds (Twidale 1982;
// Selby 1993).
[[nodiscard]] inline double evaluateBedrockOutcropTorDistanceMeters(
    glm::dvec2 chartPositionMeters, double elevationMeters, double localFloorElevationMeters,
    const RockFormationProvinceWeights& provinceWeights, glm::dvec2 strikeAxisChart, std::uint64_t planetSeed,
    const PreparedRockFormationLatticeCells* hoistedCells = nullptr) noexcept {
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

    const glm::dvec2 strikeUnit = canonicalizeStrikeAxisChart(strikeAxisChart);
    const glm::dvec2 crossUnit{-strikeUnit.y, strikeUnit.x};
    return evaluateRockFormationLatticeMinimumDistanceMeters(
        chartPositionMeters, elevationMeters, localFloorElevationMeters, strikeAxisChart,
        makeBedrockOutcropTorLatticeConfiguration(planetSeed), inactiveDistanceMeters, 0.14,
        [&](const RockFormationLatticeCellSample& cell) noexcept -> double {
            const double rawTorHeightMeters =
                std::min(bedrockOutcropMaximumHeightMeters,
                         targetMaximumHeightMeters * (0.45 + 0.55 * hashBitsToUnitDouble(cell.cellHash)));
            const double emergenceFraction = simulation::math::evaluateSmoothStep(0.0, 1.35, rawTorHeightMeters);
            const double emergedHeightMeters = -rockFormationBaseBurialMeters +
                                               (rawTorHeightMeters + rockFormationBaseBurialMeters) * emergenceFraction;
            if (emergedHeightMeters <= -rockFormationBaseBurialMeters + 0.05) {
                return inactiveDistanceMeters;
            }

            const double emergenceScale = 0.52 + 0.48 * emergenceFraction;
            const double halfStrikeMeters =
                (4.20 + 4.00 * rockFormationCellUnit(cell, 0x9E3779B97F4A7C15ULL)) * emergenceScale;
            const double halfCrossMeters =
                (2.60 + 2.60 * rockFormationCellUnit(cell, 0xBF58476D1CE4E5B9ULL)) * emergenceScale;
            if (std::max(std::abs(cell.localStrikeMeters) - (halfStrikeMeters + 1.95),
                         std::abs(cell.localCrossMeters) - (halfCrossMeters + 1.95)) >=
                cell.currentMinimumDistanceMeters + 0.16) {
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
                evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 1.25 * emergenceScale, 1.45);
            const double aboveRootMask = simulation::math::evaluateSmoothStep(0.55, 1.35, heightAboveFloorMeters);
            const double strataStepMeters =
                aboveRootMask * evaluateSteppedStrataOffsetMeters(
                                    elevationMeters, 1.85, hashUnit(0x94D049BB133111EBULL) * 4.0, 0.13, cellHash);
            const double firstAngleRadians = (0.12 + 0.18 * hashUnit(0x517CC1B727220A95ULL)) * std::numbers::pi;
            const double secondAngleRadians = (0.64 + 0.18 * hashUnit(0x100000001B3ULL)) * std::numbers::pi;
            const double prismDistance = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross, halfStrikeMeters + rootFlareMeters + strataStepMeters,
                halfCrossMeters + rootFlareMeters + strataStepMeters, std::cos(firstAngleRadians),
                std::sin(firstAngleRadians), 0.72 + 0.16 * hashUnit(0xC6A4A7935BD1E995ULL),
                std::cos(secondAngleRadians), std::sin(secondAngleRadians),
                0.80 + 0.14 * hashUnit(0x7F4A7C159E3779B9ULL), 0.06);

            // Asymmetric dipping cuesta slab: a broad slanted bedding plane (0.12..0.22 * pi) paired with a steeper
            // fractured counter-scarp in strike-flip-invariant chart coordinates prevents symmetric pyramid mounds.
            const glm::dvec2 deltaChart = localStrike * strikeUnit + localCross * crossUnit;
            const double dipAzimuthRadians = 2.0 * std::numbers::pi * hashUnit(0xA5A5F00DULL);
            const glm::dvec2 dipDirectionChart{std::cos(dipAzimuthRadians), std::sin(dipAzimuthRadians)};
            const double dipProjectionMeters = glm::dot(deltaChart, dipDirectionChart);
            const double dipSupportMeters = halfStrikeMeters * std::abs(glm::dot(dipDirectionChart, strikeUnit)) +
                                            halfCrossMeters * std::abs(glm::dot(dipDirectionChart, crossUnit));
            const double crestOffsetMeters = (0.20 + 0.18 * hashUnit(0xCAFEBABEULL)) * std::min(dipSupportMeters, 4.5);
            const double shiftedDipMeters = dipProjectionMeters + crestOffsetMeters;
            const double dipTiltRadians = (0.12 + 0.10 * hashUnit(0x5A5A0F0FULL)) * std::numbers::pi;
            const double scarpTiltRadians = dipTiltRadians + (0.14 + 0.06 * hashUnit(0x3C3CA5A5ULL)) * std::numbers::pi;
            const double dipSlopePlane = std::sin(dipTiltRadians) * shiftedDipMeters +
                                         std::cos(dipTiltRadians) * (heightAboveFloorMeters - emergedHeightMeters);
            const double scarpFacePlane = std::sin(scarpTiltRadians) * (-shiftedDipMeters) +
                                          std::cos(scarpTiltRadians) * (heightAboveFloorMeters - emergedHeightMeters);
            const double lateralTiltRadians = (0.09 + 0.05 * hashUnit(0xDEADBEEFULL)) * std::numbers::pi;
            const double lateralBevelPlane = evaluatePitchedRidgeCleavageDistanceMeters(
                localStrike, localCross, heightAboveFloorMeters, emergedHeightMeters + 0.55,
                std::cos(secondAngleRadians), std::sin(secondAngleRadians), std::sin(lateralTiltRadians),
                std::cos(lateralTiltRadians));
            const double roofCleavage =
                smoothMaximumMeters(smoothMaximumMeters(dipSlopePlane, scarpFacePlane, 0.06), lateralBevelPlane, 0.06);
            const double verticalEnvelope = smoothMaximumMeters(
                std::max(heightAboveFloorMeters - emergedHeightMeters, burialFloorElevationMeters - elevationMeters),
                roofCleavage, 0.07);
            return smoothMaximumMeters(prismDistance, verticalEnvelope, 0.07);
        },
        hoistedCells);
}

} // namespace derivean::engine::surfaceRockFormations::detail
