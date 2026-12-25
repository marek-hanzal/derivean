#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationProvinceDistances.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

// Prepares the 2x2 nearest strike-aligned Adrspach / Teplicke skaly sandstone pillar cells and connecting natural
// rock bridges once per horizontal (chartEast, chartSouth) column (Bruthans et al. 2014; Young, Wray and Young 2009).
inline void populatePreparedSandstoneRockCityColumn(PreparedRockFormationColumn& column,
                                                    const RockFormationProvinceWeights& provinceWeights) noexcept {
    const double sandstoneWeight = provinceWeights.sandstoneRockCityWeight;
    if (sandstoneWeight < rockFormationMinimumActiveProvinceWeight) {
        return;
    }
    const double heightScale =
        simulation::math::evaluateSmoothStep(rockFormationMinimumActiveProvinceWeight, 0.45, sandstoneWeight);
    const double targetMaxHeight =
        std::min(provinceWeights.maximumFormationHeightMeters, sandstoneMaximumPillarHeightMeters) * heightScale;
    if (!(targetMaxHeight > rockFormationMinimumActiveHeightMeters)) {
        return;
    }

    column.sandstoneActive = true;
    column.sandstoneOverhangGate = simulation::math::evaluateSmoothStep(4.5, 8.0, targetMaxHeight);
    const double bridgeGate = simulation::math::evaluateSmoothStep(0.30, 0.55, sandstoneWeight) *
                              simulation::math::evaluateSmoothStep(8.5, 11.0, targetMaxHeight);
    constexpr double strikeSpacingMeters = 10.5;
    constexpr double crossSpacingMeters = 11.0;
    const glm::dvec2 warped = projectChartToWarpedStrikeCoordinates(column.chartPositionMeters, column.strikeAxisChart,
                                                                    column.planetSeed, 0.72);
    const auto baseStrikeCell = static_cast<std::int64_t>(std::floor(warped.x / strikeSpacingMeters - 0.5));
    const auto baseCrossCell = static_cast<std::int64_t>(std::floor(warped.y / crossSpacingMeters - 0.5));

    std::size_t slotIndex = 0U;
    for (std::int64_t offsetCross = 0; offsetCross <= 1; ++offsetCross) {
        for (std::int64_t offsetStrike = 0; offsetStrike <= 1; ++offsetStrike) {
            const std::int64_t cellStrike = baseStrikeCell + offsetStrike;
            const std::int64_t cellCross = baseCrossCell + offsetCross;
            const std::uint64_t cellHash =
                hashRockFormationLattice(cellStrike, cellCross, column.planetSeed ^ 0x13579BDFULL);
            const double hashHeight = hashBitsToUnitDouble(cellHash);
            const double hashWidth = hashBitsToUnitDouble(cellHash * 0x9E3779B97F4A7C15ULL);
            const double hashCross = hashBitsToUnitDouble(cellHash * 0xBF58476D1CE4E5B9ULL);
            const double hashRecess = hashBitsToUnitDouble(cellHash * 0x94D049BB133111EBULL);

            const double localStrike = warped.x - (static_cast<double>(cellStrike) + 0.5) * strikeSpacingMeters;
            const double localCross = warped.y - (static_cast<double>(cellCross) + 0.5) * crossSpacingMeters;
            const double capHalfStrike = 3.55 + 0.30 * hashWidth;
            const double capHalfCross = 3.45 + 0.30 * hashCross;
            const double undercutDepth = (2.05 + 0.30 * hashRecess) * column.sandstoneOverhangGate;
            const double bridgeLocalCross = warped.y - (static_cast<double>(cellCross) + 1.0) * crossSpacingMeters;
            const double phaseOne = 2.0 * std::numbers::pi * hashHeight;
            const double phaseTwo = 2.0 * std::numbers::pi * hashCross;
            column.sandstonePillars[slotIndex++] = PreparedSandstonePillarColumn{
                .localStrikeMeters = localStrike,
                .localCrossMeters = localCross,
                .pillarHeightMeters = targetMaxHeight * (0.74 + 0.26 * hashHeight),
                .capHalfStrikeMeters = capHalfStrike,
                .capHalfCrossMeters = capHalfCross,
                .waistHalfStrikeMeters = std::max(1.35, capHalfStrike - undercutDepth),
                .horizontalLowerBoundMeters = std::max(std::abs(localStrike) - (capHalfStrike + 0.30),
                                                       std::abs(localCross) - (capHalfCross + 0.30)),
                .sinBeddingPhaseOne = std::sin(phaseOne),
                .cosBeddingPhaseOne = std::cos(phaseOne),
                .sinBeddingPhaseTwo = std::sin(phaseTwo),
                .cosBeddingPhaseTwo = std::cos(phaseTwo),
                .bridgeLocalCrossMeters = bridgeLocalCross,
                .bridgeTopMeters = 6.80 * (0.75 + 0.25 * bridgeGate),
                .bridgeArchCrownMeters = 4.25 - 0.08 * std::min(bridgeLocalCross * bridgeLocalCross, 6.25),
                .hasBridge = bridgeGate > 0.05 && (((cellStrike + cellCross) & 1LL) == 0LL),
            };
        }
    }
    // Sort closest horizontal pillar first so far pillars immediately trigger the exact lower-bound skip.
    std::sort(column.sandstonePillars.begin(), column.sandstonePillars.end(),
              [](const PreparedSandstonePillarColumn& first, const PreparedSandstonePillarColumn& second) noexcept {
                  return first.horizontalLowerBoundMeters < second.horizontalLowerBoundMeters;
              });
}

[[nodiscard]] inline double evaluatePreparedSandstoneDistanceMeters(const PreparedRockFormationColumn& column,
                                                                    double heightAboveFloorMeters,
                                                                    double deltaStrikeMeters = 0.0,
                                                                    double deltaCrossMeters = 0.0) noexcept {
    constexpr double overhangUndersideHeightMeters = 2.80;
    constexpr double pillarSmoothRadiusMeters = 0.25;
    constexpr double bridgeSmoothRadiusMeters = 0.40;
    double minimumDistanceMeters = inactiveRockFormationDistanceMeters;
    const double rootCenterY = 0.5 * (-rockFormationBaseBurialMeters + buriedRootPlinthTopOffsetMeters);
    const double rootHalfY = 0.5 * (buriedRootPlinthTopOffsetMeters + rockFormationBaseBurialMeters);
    const double angleOne = heightAboveFloorMeters * 1.45;
    const double angleTwo = heightAboveFloorMeters * 3.10;
    const double sinAngleOne = std::sin(angleOne);
    const double cosAngleOne = std::cos(angleOne);
    const double sinAngleTwo = std::sin(angleTwo);
    const double cosAngleTwo = std::cos(angleTwo);

    for (const PreparedSandstonePillarColumn& pillar : column.sandstonePillars) {
        const double localStrike = pillar.localStrikeMeters + deltaStrikeMeters;
        const double localCross = pillar.localCrossMeters + deltaCrossMeters;
        const double horizontalLowerBound = std::max(std::abs(localStrike) - (pillar.capHalfStrikeMeters + 0.30),
                                                     std::abs(localCross) - (pillar.capHalfCrossMeters + 0.30));
        if (horizontalLowerBound < minimumDistanceMeters + pillarSmoothRadiusMeters) {
            const double beddingRipple =
                0.15 * (sinAngleOne * pillar.cosBeddingPhaseOne + cosAngleOne * pillar.sinBeddingPhaseOne) +
                0.07 * (sinAngleTwo * pillar.cosBeddingPhaseTwo + cosAngleTwo * pillar.sinBeddingPhaseTwo);
            const double pedestalTop = std::min(pillar.pillarHeightMeters, overhangUndersideHeightMeters + 0.35);
            const double pedestalCenterY = 0.5 * (-rockFormationBaseBurialMeters + pedestalTop);
            const double pedestalHalfY = 0.5 * (pedestalTop + rockFormationBaseBurialMeters);
            const double pedestalDistance = evaluateRoundedBoxSignedDistanceMeters(
                {localStrike, heightAboveFloorMeters - pedestalCenterY, localCross},
                {pillar.waistHalfStrikeMeters + 0.08 * beddingRipple, pedestalHalfY,
                 pillar.capHalfCrossMeters - 0.15 + 0.10 * beddingRipple},
                0.28);

            const double buriedRootDistance = evaluateRoundedBoxSignedDistanceMeters(
                {localStrike, heightAboveFloorMeters - rootCenterY, localCross},
                {pillar.capHalfStrikeMeters, rootHalfY, pillar.capHalfCrossMeters}, 0.22);

            double pillarDistance = smoothMinimumMeters(pedestalDistance, buriedRootDistance, 0.18);
            if (pillar.pillarHeightMeters > overhangUndersideHeightMeters + 0.40) {
                const double capCenterY = 0.5 * (overhangUndersideHeightMeters + pillar.pillarHeightMeters);
                const double capHalfY = 0.5 * (pillar.pillarHeightMeters - overhangUndersideHeightMeters);
                const double capHalfStrikeBlended =
                    pillar.waistHalfStrikeMeters +
                    column.sandstoneOverhangGate * (pillar.capHalfStrikeMeters - pillar.waistHalfStrikeMeters) +
                    beddingRipple;
                const double capDistance = evaluateRoundedBoxSignedDistanceMeters(
                    {localStrike, heightAboveFloorMeters - capCenterY, localCross},
                    {capHalfStrikeBlended, capHalfY, pillar.capHalfCrossMeters + beddingRipple}, 0.32);
                pillarDistance = smoothMinimumMeters(pillarDistance, capDistance, 0.28);
            }
            minimumDistanceMeters =
                smoothMinimumMeters(minimumDistanceMeters, pillarDistance, pillarSmoothRadiusMeters);
        }

        if (pillar.hasBridge) {
            const double bridgeLocalCross = pillar.bridgeLocalCrossMeters + deltaCrossMeters;
            const double bridgeLowerBound = std::max(std::abs(localStrike) - 2.00, std::abs(bridgeLocalCross) - 2.95);
            if (bridgeLowerBound < minimumDistanceMeters + bridgeSmoothRadiusMeters) {
                const double archCrown = 4.25 - 0.08 * std::min(bridgeLocalCross * bridgeLocalCross, 6.25);
                const double bridgeCenterY = 0.5 * (archCrown + pillar.bridgeTopMeters);
                const double bridgeHalfY = std::max(0.5, 0.5 * (pillar.bridgeTopMeters - archCrown));
                const double bridgeDistance = evaluateRoundedBoxSignedDistanceMeters(
                    {localStrike, heightAboveFloorMeters - bridgeCenterY, bridgeLocalCross}, {1.90, bridgeHalfY, 2.85},
                    0.30);
                minimumDistanceMeters =
                    smoothMinimumMeters(minimumDistanceMeters, bridgeDistance, bridgeSmoothRadiusMeters);
            }
        }
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
