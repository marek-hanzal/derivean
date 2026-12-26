#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationCleavagePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationProvinceDistances.hpp"
#include "surface-rock-formations/fn/InternalSandstoneRockCityColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceRockFormations::detail {

// Evaluates the sharp faceted 3D signed distance for joint-bounded Adrspach sandstone towers, flared basal bedrock
// roots, stepped horizontal strata caprock benches, and pillar-to-pillar natural stone bridges (Bruthans et al. 2014;
// Young, Wray and Young 2009).
[[nodiscard]] inline double evaluatePreparedSandstoneDistanceMeters(const PreparedRockFormationColumn& column,
                                                                    double elevationMeters,
                                                                    double localFloorElevationMeters,
                                                                    double deltaEastMeters = 0.0,
                                                                    double deltaSouthMeters = 0.0) noexcept {
    constexpr double overhangUndersideHeightMeters = 2.85;
    constexpr double pillarSmoothRadiusMeters = 0.10;
    constexpr double bridgeSmoothRadiusMeters = 0.12;
    const double deltaStrikeMeters =
        deltaEastMeters * column.strikeAxisChart.x + deltaSouthMeters * column.strikeAxisChart.y;
    const double deltaCrossMeters =
        -deltaEastMeters * column.strikeAxisChart.y + deltaSouthMeters * column.strikeAxisChart.x;
    const double burialFloorElevationMeters = localFloorElevationMeters - rockFormationBaseBurialMeters;
    const double heightAboveFloorMeters = elevationMeters - localFloorElevationMeters;

    double minimumDistanceMeters = inactiveRockFormationDistanceMeters;
    for (std::uint32_t pillarIndex = 0U; pillarIndex < column.sandstonePillarCount; ++pillarIndex) {
        const PreparedSandstonePillarColumn& pillar = column.sandstonePillars[pillarIndex];
        if (pillar.roofElevationMeters <= burialFloorElevationMeters + 0.05) {
            continue;
        }
        const double localStrike = pillar.localStrikeMeters + deltaStrikeMeters;
        const double localCross = pillar.localCrossMeters + deltaCrossMeters;
        const double horizontalLowerBound = std::max(std::abs(localStrike) - (pillar.capHalfStrikeMeters + 1.25),
                                                     std::abs(localCross) - (pillar.capHalfCrossMeters + 1.25));
        if (horizontalLowerBound >= minimumDistanceMeters + pillarSmoothRadiusMeters) {
            continue;
        }

        const double strataStepMeters =
            evaluateSteppedStrataOffsetMeters(elevationMeters, 2.55, pillar.beddingPhaseMeters, 0.20, pillar.cellSeed);
        const double trunkRootFlareMeters = evaluateFlaredBedrockRootMeters(heightAboveFloorMeters, 0.65, 0.78);
        const double bevelMeters = pillar.cornerRadiusMeters;

        const double pedestalTopElevation = std::min(pillar.roofElevationMeters, localFloorElevationMeters + 3.15);
        const double pedestalHorizontal = evaluateFacetedCleavagePrismDistanceMeters(
            localStrike, localCross, pillar.waistHalfStrikeMeters + trunkRootFlareMeters + 0.40 * strataStepMeters,
            pillar.capHalfCrossMeters - 0.12 + trunkRootFlareMeters + 0.50 * strataStepMeters,
            pillar.firstDiagonalCosine, pillar.firstDiagonalSine, pillar.firstDiagonalFraction,
            pillar.secondDiagonalCosine, pillar.secondDiagonalSine, pillar.secondDiagonalFraction, bevelMeters);
        const double pedestalVertical =
            std::max(elevationMeters - pedestalTopElevation, burialFloorElevationMeters - elevationMeters);
        double pillarDistance = smoothMaximumMeters(pedestalHorizontal, pedestalVertical, 0.08);

        // Full-footprint buried bedrock plinth guarantees solid rooting underneath overhangs across sloped terrain.
        const double rootTopElevation =
            std::min(pillar.roofElevationMeters, localFloorElevationMeters + buriedRootPlinthTopOffsetMeters);
        if (rootTopElevation > burialFloorElevationMeters + 0.05) {
            const double rootHorizontal = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross, pillar.capHalfStrikeMeters + 0.55, pillar.capHalfCrossMeters + 0.55,
                pillar.firstDiagonalCosine, pillar.firstDiagonalSine, pillar.firstDiagonalFraction,
                pillar.secondDiagonalCosine, pillar.secondDiagonalSine, pillar.secondDiagonalFraction, 0.10);
            const double rootVertical =
                std::max(elevationMeters - rootTopElevation, burialFloorElevationMeters - elevationMeters);
            const double buriedRootDistance = smoothMaximumMeters(rootHorizontal, rootVertical, 0.08);
            pillarDistance = smoothMinimumMeters(pillarDistance, buriedRootDistance, 0.10);
        }

        const double overhangBaseElevation = localFloorElevationMeters + overhangUndersideHeightMeters;
        const double capProtrusionBlend =
            simulation::math::evaluateSmoothStep(0.15, 0.85, pillar.roofElevationMeters - overhangBaseElevation);
        if (capProtrusionBlend > 0.0) {
            const double capHalfStrikeBlended = pillar.waistHalfStrikeMeters +
                                                pillar.overhangStrength * capProtrusionBlend *
                                                    (pillar.capHalfStrikeMeters - pillar.waistHalfStrikeMeters) +
                                                strataStepMeters;
            const double capHalfCrossBlended =
                (pillar.capHalfCrossMeters - 0.12 * (1.0 - capProtrusionBlend)) + strataStepMeters;
            const double capHorizontal = evaluateFacetedCleavagePrismDistanceMeters(
                localStrike, localCross, capHalfStrikeBlended, capHalfCrossBlended, pillar.firstDiagonalCosine,
                pillar.firstDiagonalSine, pillar.firstDiagonalFraction, pillar.secondDiagonalCosine,
                pillar.secondDiagonalSine, pillar.secondDiagonalFraction, bevelMeters);
            const double capVertical =
                std::max(elevationMeters - pillar.roofElevationMeters, overhangBaseElevation - elevationMeters);
            const double capDistance = smoothMaximumMeters(capHorizontal, capVertical, 0.08);
            const double fusedPillarDistance =
                smoothMinimumMeters(pillarDistance, capDistance, 0.09 * capProtrusionBlend);
            pillarDistance += capProtrusionBlend * (fusedPillarDistance - pillarDistance);
        }

        minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, pillarDistance, pillarSmoothRadiusMeters);
    }

    for (std::uint32_t bridgeIndex = 0U; bridgeIndex < column.sandstoneBridgeCount; ++bridgeIndex) {
        const PreparedSandstoneBridgeColumn& bridge = column.sandstoneBridges[bridgeIndex];
        const double deltaAlong = deltaEastMeters * bridge.spanAxisChart.x + deltaSouthMeters * bridge.spanAxisChart.y;
        const double deltaAcross =
            -deltaEastMeters * bridge.spanAxisChart.y + deltaSouthMeters * bridge.spanAxisChart.x;
        const double localAlong = bridge.localAlongMeters + deltaAlong;
        const double localAcross = bridge.localAcrossMeters + deltaAcross;
        const double bridgeLowerBound = std::max(std::abs(localAlong) - (bridge.halfLengthMeters + 0.40),
                                                 std::abs(localAcross) - (bridge.halfWidthMeters + 0.40));
        if (bridgeLowerBound >= minimumDistanceMeters + bridgeSmoothRadiusMeters) {
            continue;
        }
        const double archUndersideElevation =
            bridge.archBaseElevationMeters + 4.35 - 0.08 * std::min(localAlong * localAlong, 16.0);
        const double bridgeThicknessMeters = bridge.deckElevationMeters - archUndersideElevation;
        const double bridgeBlend = simulation::math::evaluateSmoothStep(0.10, 0.65, bridgeThicknessMeters);
        if (bridgeBlend <= 0.0) {
            continue;
        }
        const double bridgeCenterY = 0.5 * (archUndersideElevation + bridge.deckElevationMeters);
        const double bridgeHalfY = 0.5 * bridgeThicknessMeters;
        const double bridgeDistance = evaluateRoundedBoxSignedDistanceMeters(
            {localAlong, elevationMeters - bridgeCenterY, localAcross},
            {bridge.halfLengthMeters, bridgeHalfY, bridge.halfWidthMeters}, 0.10);
        const double fusedBridgeDistance =
            smoothMinimumMeters(minimumDistanceMeters, bridgeDistance, bridgeSmoothRadiusMeters * bridgeBlend);
        minimumDistanceMeters += bridgeBlend * (fusedBridgeDistance - minimumDistanceMeters);
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
