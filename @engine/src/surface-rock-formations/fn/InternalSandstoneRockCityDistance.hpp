#pragma once

#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationProvinceDistances.hpp"
#include "surface-rock-formations/fn/InternalSandstoneRockCityColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceRockFormations::detail {

// Evaluates the 3D vertical signed distance for pre-prepared organic Adrspach sandstone towers and pillar-to-pillar
// natural rock bridges with flat horizontal stratigraphic caprock roofs (Bruthans et al. 2014; Young et al. 2009).
[[nodiscard]] inline double evaluatePreparedSandstoneDistanceMeters(const PreparedRockFormationColumn& column,
                                                                    double elevationMeters,
                                                                    double localFloorElevationMeters,
                                                                    double deltaEastMeters = 0.0,
                                                                    double deltaSouthMeters = 0.0) noexcept {
    constexpr double overhangUndersideHeightMeters = 2.85;
    constexpr double pillarSmoothRadiusMeters = 0.35;
    constexpr double bridgeSmoothRadiusMeters = 0.45;
    const double deltaStrikeMeters =
        deltaEastMeters * column.strikeAxisChart.x + deltaSouthMeters * column.strikeAxisChart.y;
    const double deltaCrossMeters =
        -deltaEastMeters * column.strikeAxisChart.y + deltaSouthMeters * column.strikeAxisChart.x;
    const double burialFloorElevationMeters = localFloorElevationMeters - rockFormationBaseBurialMeters;
    const double angleOne = elevationMeters * 1.65;
    const double angleTwo = elevationMeters * 3.85;
    const double sineAngleOne = std::sin(angleOne);
    const double cosineAngleOne = std::cos(angleOne);
    const double sineAngleTwo = std::sin(angleTwo);
    const double cosineAngleTwo = std::cos(angleTwo);

    double minimumDistanceMeters = inactiveRockFormationDistanceMeters;
    for (std::uint32_t pillarIndex = 0U; pillarIndex < column.sandstonePillarCount; ++pillarIndex) {
        const PreparedSandstonePillarColumn& pillar = column.sandstonePillars[pillarIndex];
        if (pillar.roofElevationMeters <= burialFloorElevationMeters + 0.05) {
            continue;
        }
        const double localStrike = pillar.localStrikeMeters + deltaStrikeMeters;
        const double localCross = pillar.localCrossMeters + deltaCrossMeters;
        const double horizontalLowerBound = std::max(std::abs(localStrike) - (pillar.capHalfStrikeMeters + 1.35),
                                                     std::abs(localCross) - (pillar.capHalfCrossMeters + 1.35));
        if (horizontalLowerBound >= minimumDistanceMeters + pillarSmoothRadiusMeters) {
            continue;
        }
        const double beddingLedge =
            0.34 * (sineAngleOne * pillar.cosineBeddingPhaseOne + cosineAngleOne * pillar.sineBeddingPhaseOne) +
            0.14 * (sineAngleTwo * pillar.cosineBeddingPhaseTwo + cosineAngleTwo * pillar.sineBeddingPhaseTwo);
        const double angularProfile = evaluateSymmetricAngularProfileMeters(
            localStrike, localCross, pillar.lobeAmplitudeTwoMeters, pillar.cosineLobePhaseTwo, pillar.sineLobePhaseTwo,
            pillar.lobeAmplitudeFourMeters, pillar.cosineLobePhaseFour, pillar.sineLobePhaseFour);
        const double surfaceRelief = beddingLedge + angularProfile;

        const double pedestalTopElevation = std::min(pillar.roofElevationMeters, localFloorElevationMeters + 3.20);
        const double pedestalCenterY = 0.5 * (burialFloorElevationMeters + pedestalTopElevation);
        const double pedestalHalfY = std::max(0.05, 0.5 * (pedestalTopElevation - burialFloorElevationMeters));
        double pillarDistance = evaluateRoundedBoxSignedDistanceMeters(
            {localStrike, elevationMeters - pedestalCenterY, localCross},
            {std::max(0.85, pillar.waistHalfStrikeMeters + 0.35 * surfaceRelief), pedestalHalfY,
             std::max(0.85, pillar.capHalfCrossMeters - 0.15 + 0.45 * surfaceRelief)},
            0.42);

        const double rootTopElevation =
            std::min(pillar.roofElevationMeters, localFloorElevationMeters + buriedRootPlinthTopOffsetMeters);
        if (rootTopElevation > burialFloorElevationMeters + 0.05) {
            const double rootCenterY = 0.5 * (burialFloorElevationMeters + rootTopElevation);
            const double rootHalfY = 0.5 * (rootTopElevation - burialFloorElevationMeters);
            const double buriedRootDistance = evaluateRoundedBoxSignedDistanceMeters(
                {localStrike, elevationMeters - rootCenterY, localCross},
                {pillar.capHalfStrikeMeters, rootHalfY, pillar.capHalfCrossMeters}, 0.25);
            pillarDistance = smoothMinimumMeters(pillarDistance, buriedRootDistance, 0.20);
        }

        const double overhangBaseElevation = localFloorElevationMeters + overhangUndersideHeightMeters;
        if (pillar.roofElevationMeters > overhangBaseElevation + 0.35) {
            const double capCenterY = 0.5 * (overhangBaseElevation + pillar.roofElevationMeters);
            const double capHalfY = 0.5 * (pillar.roofElevationMeters - overhangBaseElevation);
            const double capHalfStrikeBlended =
                pillar.waistHalfStrikeMeters +
                pillar.overhangStrength * (pillar.capHalfStrikeMeters - pillar.waistHalfStrikeMeters) + surfaceRelief;
            const double capDistance =
                evaluateRoundedBoxSignedDistanceMeters({localStrike, elevationMeters - capCenterY, localCross},
                                                       {std::max(0.85, capHalfStrikeBlended), capHalfY,
                                                        std::max(0.85, pillar.capHalfCrossMeters + surfaceRelief)},
                                                       pillar.cornerRadiusMeters);
            pillarDistance = smoothMinimumMeters(pillarDistance, capDistance, 0.22);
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
        if (bridge.deckElevationMeters <= archUndersideElevation + 0.20) {
            continue;
        }
        const double bridgeCenterY = 0.5 * (archUndersideElevation + bridge.deckElevationMeters);
        const double bridgeHalfY = 0.5 * (bridge.deckElevationMeters - archUndersideElevation);
        const double bridgeDistance = evaluateRoundedBoxSignedDistanceMeters(
            {localAlong, elevationMeters - bridgeCenterY, localAcross},
            {bridge.halfLengthMeters, bridgeHalfY, bridge.halfWidthMeters}, 0.35);
        minimumDistanceMeters = smoothMinimumMeters(minimumDistanceMeters, bridgeDistance, bridgeSmoothRadiusMeters);
    }
    return minimumDistanceMeters;
}

} // namespace derivean::engine::surfaceRockFormations::detail
