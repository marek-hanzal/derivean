#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes::detail {

struct CarbonateCascadeFaceFluidState {
    double waterElevationOffsetMeters = 0.0;
    double fluidDepthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    double downhillFaceAcross = 0.0;
    double downhillFaceAlong = -1.0;
    bool hasChannelWater = false;
};

// Evaluates stepped rimstone pool water surface elevation, spillway curtain sheet thickness, free-fall chute velocity,
// plunge aeration (Chanson 1993; Chanson & Toombes 2002; docs/credits.md), and deterministic downhill face direction.
[[nodiscard]] inline CarbonateCascadeFaceFluidState evaluateCarbonateCascadeFaceFluidState(
    double baseFloorMeters, double tierFloor, double tierFraction, double stepHeightMeters,
    double continuousMacroElevationMeters, double detailedSteppedElevationMeters, double detailedStepWeight,
    double totalReliefMeters, double corridorInteriorMask, double nyquistScallops, double baySpillwayIntensity,
    double detailedWallMask, double detailedSpillwayMask, double detailedSplashMask, double clampedLateralRatio,
    double watershedPhase, double meanderSlopeAlong, double lateralMeters, double corridorHalfWidthMeters) noexcept {
    const double lowerPoolWaterOffsetMeters = baseFloorMeters + tierFloor * stepHeightMeters + 0.92;
    const double upperPoolWaterOffsetMeters = baseFloorMeters + (tierFloor + 1.0) * stepHeightMeters + 0.92;
    constexpr double spillwayCurtainThreshold = 0.42;
    const bool isActiveSpillwayCurtain = (baySpillwayIntensity >= spillwayCurtainThreshold);
    const double spillwaySheetWeight = evaluateHermiteSmoothStep(spillwayCurtainThreshold, 0.64, baySpillwayIntensity);
    const double spillwayActiveMask = evaluateHermiteSmoothStep(0.36, 0.64, baySpillwayIntensity);
    // Keep dry dam walls anchored strictly at the flat lower/upper pool waterline (never lerping elevation halfway up
    // an open vertical air gap!), so shoreline triangles tuck cleanly under dry overhanging travertine ledges.
    const double dryWallReferenceMeters =
        (tierFraction < 0.15) ? lowerPoolWaterOffsetMeters : upperPoolWaterOffsetMeters;
    // Project active free-falling waterfall curtains cleanly over the front tip of the projecting 3D lip into the pool.
    const double freeFallCurtainFraction = evaluateHermiteSmoothStep(0.015, 0.050, tierFraction);
    const double freeFallCurtainMeters =
        std::lerp(lowerPoolWaterOffsetMeters, upperPoolWaterOffsetMeters, freeFallCurtainFraction);
    const double spillwayCurtainMeters =
        std::clamp(std::max(detailedSteppedElevationMeters + 0.22, freeFallCurtainMeters), lowerPoolWaterOffsetMeters,
                   upperPoolWaterOffsetMeters);
    const double wallOrDryWaterOffsetMeters = isActiveSpillwayCurtain ? spillwayCurtainMeters : dryWallReferenceMeters;
    const double poolTransitionBlend = evaluateHermiteSmoothStep(0.15, 0.19, tierFraction);
    const double detailedWaterElevationOffsetMeters =
        std::lerp(wallOrDryWaterOffsetMeters, upperPoolWaterOffsetMeters, poolTransitionBlend);
    const double waterElevationOffsetMeters =
        std::lerp(continuousMacroElevationMeters + 0.45, detailedWaterElevationOffsetMeters, detailedStepWeight);

    const double rawFluidDepthMeters = waterElevationOffsetMeters - totalReliefMeters;
    // Taper lateral waterfall sheet thickness cleanly to zero at the active spillway margin while keeping pool basins
    // at full depth and excluding dry overhanging wall faces outside active spillways.
    const double curtainWallMask = 1.0 - evaluateHermiteSmoothStep(0.14, 0.18, tierFraction);
    const double lateralCurtainDepthScale =
        isActiveSpillwayCurtain ? std::lerp(1.0, spillwaySheetWeight, curtainWallMask) : 1.0;
    const double effectiveFluidDepthMeters = rawFluidDepthMeters * lateralCurtainDepthScale;
    const bool hasChannelWater =
        (corridorInteriorMask > 0.08) && (nyquistScallops > 0.25) && (effectiveFluidDepthMeters > 0.035);
    const double spillwayDropProgress = 1.0 - evaluateHermiteSmoothStep(0.005, 0.155, tierFraction);
    const double lipApproachMask = evaluateHermiteSmoothStep(0.14, 0.22, tierFraction) *
                                   (1.0 - evaluateHermiteSmoothStep(0.22, 0.32, tierFraction));
    const double lowerPlungeApronMask =
        spillwayActiveMask * (1.0 - evaluateHermiteSmoothStep(0.0, 0.065, tierFraction));
    const double curtainSpeedMetersPerSecond =
        (2.5 + 4.0 * spillwayDropProgress) * spillwayActiveMask * detailedWallMask;
    const double plungeSpeedMetersPerSecond = 2.25 * std::max(detailedSplashMask, lowerPlungeApronMask);
    const double lipSpeedMetersPerSecond = (0.65 + 1.85 * spillwayActiveMask) * lipApproachMask;
    const double poolDriftSpeedMetersPerSecond = 0.26 + 0.18 * (1.0 - clampedLateralRatio);
    const double flowVelocityMetersPerSecond = std::max({poolDriftSpeedMetersPerSecond, lipSpeedMetersPerSecond,
                                                         plungeSpeedMetersPerSecond, curtainSpeedMetersPerSecond});
    // Match whitewater aeration strictly to the active falling curtain boundary so falling water stays aerated to its
    // edge with zero transparent refracting sheet stripes across dry undercut grottos.
    const double activeCurtainAeration = (isActiveSpillwayCurtain ? (0.76 + 0.22 * spillwayDropProgress) : 0.0) *
                                         (1.0 - evaluateHermiteSmoothStep(0.16, 0.23, tierFraction));
    const double aerationFraction = std::clamp(
        std::max(
            {activeCurtainAeration, detailedSpillwayMask * spillwayActiveMask * (0.68 + 0.30 * spillwayDropProgress),
             std::max(detailedSplashMask, lowerPlungeApronMask) * 0.92, lipApproachMask * spillwayActiveMask * 0.34}),
        0.0, 1.0);
    const double downhillAlongSign = watershedPhase < 0.5 ? -1.0 : 1.0;
    const double lateralInwardBias =
        -0.32 * std::clamp(lateralMeters / std::max(corridorHalfWidthMeters, 1.0), -1.0, 1.0);
    const double rawDownhillAcross = downhillAlongSign * meanderSlopeAlong + lateralInwardBias;
    const double downhillLength = std::hypot(rawDownhillAcross, downhillAlongSign);

    return CarbonateCascadeFaceFluidState{
        .waterElevationOffsetMeters = waterElevationOffsetMeters,
        .fluidDepthMeters = hasChannelWater ? std::clamp(effectiveFluidDepthMeters, 0.035, 1.85) : 0.0,
        .flowVelocityMetersPerSecond = flowVelocityMetersPerSecond,
        .aerationFraction = aerationFraction,
        .downhillFaceAcross = downhillLength > 1.0e-6 ? (rawDownhillAcross / downhillLength) : 0.0,
        .downhillFaceAlong = downhillLength > 1.0e-6 ? (downhillAlongSign / downhillLength) : -1.0,
        .hasChannelWater = hasChannelWater,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
