#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDipoles.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct HumusCanopyFloorTributaryAndMicroState {
    double totalReliefMeters = 0.0;
    double tributaryBedMask = 0.0;
    double combinedCutBankMask = 0.0;
    double gullyBankZoneMask = 0.0;
    double moundKnollMask = 0.0;
    double cradlePitMask = 0.0;
    double moundSlumpMask = 0.0;
    double fluidSurfaceElevationOffsetMeters = 0.0;
    double fluidDepthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    double downhillFaceAcross = 0.0;
    double downhillFaceAlong = -1.0;
    bool hasChannelWater = false;
};

[[nodiscard]] inline HumusCanopyFloorTributaryAndMicroState evaluateHumusCanopyFloorTributaryAndFluidState(
    double faceAcrossMeters, double faceAlongMeters, double signedChannelLateralMeters,
    double absoluteChannelLateralMeters, double effectiveWaterHalfWidthMeters, double channelFloorElevationMeters,
    double mainIncisedElevationMeters, double unincisedLandformMeters, double mainStreamWaterMask,
    double mainStreamShallowFactor, double mainGravelBarMask, double mainCutBankWallMask, double mainBankZoneMask,
    double outerBendMask, double watershedPhase, double valleyCenterlineSlope, double channelMeanderSlope,
    const core::Vector3Double& rotatedMesoPosition, const core::Vector3Double& rotatedDetailPosition, double vigor,
    double safeFilterWidthMeters, std::uint64_t faceSeed, double minimumReliefMeters,
    double tributarySpacingMeters) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double sideSign = signedChannelLateralMeters >= 0.0 ? 1.0 : -1.0;
    const double junctionCurvatureFactor = evaluateHermiteSmoothStep(0.0, 105.0, absoluteChannelLateralMeters);
    const double tributaryWarpPhase = twoPi * (absoluteChannelLateralMeters / 290.0) + 0.85 * sideSign;
    const double tributaryAlongCoordinate =
        faceAlongMeters + (sideSign > 0.0 ? 0.0 : 0.5 * tributarySpacingMeters) -
        0.54 * absoluteChannelLateralMeters * junctionCurvatureFactor + 10.0 * std::sin(tributaryWarpPhase) +
        8.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 220.0, faceSeed ^ 0x5452494231ULL);
    const double absoluteTributaryLateralMeters =
        std::abs((wrapUnitIntervalPhase(tributaryAlongCoordinate / tributarySpacingMeters) - 0.5) *
                 tributarySpacingMeters) /
        std::hypot(1.0, -0.54 * junctionCurvatureFactor + 10.0 * (twoPi / 290.0) * std::cos(tributaryWarpPhase));
    const double tributaryEnvelope =
        evaluateHermiteSmoothStep(effectiveWaterHalfWidthMeters + 8.0, effectiveWaterHalfWidthMeters + 46.0,
                                  absoluteChannelLateralMeters) *
        (1.0 - evaluateHermiteSmoothStep(340.0, 560.0, absoluteChannelLateralMeters));
    const double effectiveTributaryHalfWidthMeters =
        std::hypot(2.4 + 1.0 * (1.0 - evaluateHermiteSmoothStep(28.0, 240.0, absoluteChannelLateralMeters)),
                   0.70 * safeFilterWidthMeters);
    const double effectiveTributaryBankRunMeters =
        std::hypot(20.0 + 10.0 * evaluateHermiteSmoothStep(60.0, 340.0, absoluteChannelLateralMeters),
                   1.55 * safeFilterWidthMeters);
    const double tributaryBankCoordinate =
        std::clamp((absoluteTributaryLateralMeters - effectiveTributaryHalfWidthMeters) /
                       std::max(effectiveTributaryBankRunMeters, 1.0),
                   0.0, 1.0);
    const double tributaryIncisedElevationMeters = std::max(
        channelFloorElevationMeters + 0.35 * evaluateHermiteSmoothStep(24.0, 110.0, absoluteChannelLateralMeters),
        unincisedLandformMeters -
            (4.4 + 2.2 * (1.0 - evaluateHermiteSmoothStep(32.0, 290.0, absoluteChannelLateralMeters))) * vigor *
                tributaryEnvelope * (1.0 - evaluateHermiteSmoothStep(0.0, 1.0, tributaryBankCoordinate)));

    // Asymmetric incised brook bed: deeper along outer cut-banks & pools, brisker over shallow pebble riffles.
    const double brookPoolRiffleWave =
        0.5 +
        0.5 * std::sin(twoPi * (faceAlongMeters / 68.0) + 1.4 +
                       0.7 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 95.0, faceSeed ^ 0x52494646ULL));
    const double brookLateralFraction =
        std::clamp(absoluteChannelLateralMeters / std::max(effectiveWaterHalfWidthMeters, 1.0), 0.0, 1.0);
    const double brookThalwegDepthMeters = std::lerp(0.36, 0.72, 0.52 * outerBendMask + 0.48 * brookPoolRiffleWave);
    const double nyquistBrookBed = evaluateWavelengthNyquistWeight(32.0, safeFilterWidthMeters);
    const double brookBedDepressionMeters =
        brookThalwegDepthMeters * nyquistBrookBed * (1.0 - evaluateHermiteSmoothStep(0.14, 1.02, brookLateralFraction));
    const double incisedChannelFloorMeters = channelFloorElevationMeters - brookBedDepressionMeters;
    const double drainageElevationMeters =
        std::lerp(evaluatePolynomialSmoothMinimum(mainIncisedElevationMeters, tributaryIncisedElevationMeters, 4.5),
                  incisedChannelFloorMeters, mainStreamWaterMask);
    const double tributaryWallMask =
        tributaryEnvelope * evaluateHermiteSmoothStep(0.08, 0.28, tributaryBankCoordinate) *
        (1.0 - evaluateHermiteSmoothStep(0.64, 0.86, tributaryBankCoordinate)) * (1.0 - mainStreamWaterMask) * 0.52;
    const double tributaryFloorMask =
        tributaryEnvelope * (1.0 - evaluateHermiteSmoothStep(0.0, 0.18, tributaryBankCoordinate)) *
        (1.0 - evaluateHermiteSmoothStep(110.0, 250.0, absoluteChannelLateralMeters)) * (1.0 - mainStreamWaterMask);

    const double combinedCutBankMask = std::clamp(std::max(mainCutBankWallMask, tributaryWallMask), 0.0, 1.0);
    const double pitAndMoundMask =
        (1.0 - evaluateHermiteSmoothStep(0.02, 0.28,
                                         std::max({mainStreamWaterMask, mainGravelBarMask, tributaryFloorMask}))) *
        (1.0 - evaluateHermiteSmoothStep(0.16, 0.62, combinedCutBankMask));
    const double nyquistPrimaryDipoles = evaluateWavelengthNyquistWeight(28.0, safeFilterWidthMeters);
    const double nyquistSecondaryDipoles = evaluateWavelengthNyquistWeight(13.0, safeFilterWidthMeters);
    const PitAndMoundDipoleSample primaryDipoles =
        nyquistPrimaryDipoles > 1.0e-4
            ? evaluatePairedPitAndMoundDipoleField(faceAcrossMeters, faceAlongMeters, 24.0, 0.62, 1.82, 1.06,
                                                   faceSeed ^ 0x5049544D31ULL)
            : PitAndMoundDipoleSample{};
    const PitAndMoundDipoleSample secondaryDipoles =
        nyquistSecondaryDipoles > 1.0e-4
            ? evaluatePairedPitAndMoundDipoleField(faceAcrossMeters + 5.7, faceAlongMeters - 4.1, 12.5, 1.08, 0.58,
                                                   0.36, faceSeed ^ 0x5049544D32ULL)
            : PitAndMoundDipoleSample{};
    const double organicMicroUndulationMeters =
        1.15 * evaluateWavelengthNyquistWeight(44.0, safeFilterWidthMeters) *
            evaluateSmoothLatticeNoiseSigned(rotatedDetailPosition, 42.0, faceSeed ^ 0x52454C4931ULL) +
        0.50 * evaluateWavelengthNyquistWeight(16.0, safeFilterWidthMeters) *
            evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 16.0, faceSeed ^ 0x52454C4932ULL) +
        0.28 * evaluateWavelengthNyquistWeight(7.8, safeFilterWidthMeters) *
            evaluateSmoothLatticeNoiseSigned(rotatedDetailPosition, 7.8, faceSeed ^ 0x52454C4933ULL);
    const double totalReliefMeters = std::max(
        minimumReliefMeters,
        drainageElevationMeters + pitAndMoundMask * (nyquistPrimaryDipoles * primaryDipoles.elevationDeltaMeters +
                                                     nyquistSecondaryDipoles * secondaryDipoles.elevationDeltaMeters +
                                                     organicMicroUndulationMeters));

    const double detailedMoundMask = std::clamp(
        primaryDipoles.moundKnollMask + 0.48 * nyquistSecondaryDipoles * secondaryDipoles.moundKnollMask, 0.0, 1.0);
    const double detailedPitMask = std::clamp(
        primaryDipoles.cradlePitMask + 0.48 * nyquistSecondaryDipoles * secondaryDipoles.cradlePitMask, 0.0, 1.0);
    const double macroPatchModulation =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 76.0, faceSeed ^ 0x4D4F535331ULL);
    const double brookWaterElevationOffsetMeters = channelFloorElevationMeters + 0.03;
    const double rawFluidDepthMeters = brookWaterElevationOffsetMeters - totalReliefMeters;
    const bool hasChannelWater =
        (mainStreamWaterMask > 0.08) && (nyquistBrookBed > 0.25) && (rawFluidDepthMeters > 0.03);
    const double riffleIntensity = (1.0 - brookPoolRiffleWave) * (1.0 - 0.35 * outerBendMask);
    const double brookFlowVelocityMetersPerSecond =
        (0.62 + 0.94 * riffleIntensity) * (0.62 + 0.38 * (1.0 - mainStreamShallowFactor));
    const double brookAerationFraction =
        std::clamp(evaluateHermiteSmoothStep(0.64, 0.97, riffleIntensity) * 0.16, 0.0, 0.20);
    const double downhillAlongSign = watershedPhase < 0.5 ? -1.0 : 1.0;
    const double rawDownhillAcross = downhillAlongSign * (valleyCenterlineSlope + channelMeanderSlope);
    const double downhillLength = std::hypot(rawDownhillAcross, downhillAlongSign);

    return HumusCanopyFloorTributaryAndMicroState{
        .totalReliefMeters = totalReliefMeters,
        .tributaryBedMask = std::clamp(tributaryFloorMask, 0.0, 1.0),
        .combinedCutBankMask = combinedCutBankMask,
        .gullyBankZoneMask = std::clamp(std::max(mainBankZoneMask, tributaryWallMask), 0.0, 1.0),
        .moundKnollMask = std::clamp(
            std::lerp(0.18 + 0.16 * macroPatchModulation, detailedMoundMask, nyquistPrimaryDipoles) * pitAndMoundMask,
            0.0, 1.0),
        .cradlePitMask =
            std::clamp(std::lerp(0.15 + 0.14 * (1.0 - macroPatchModulation), detailedPitMask, nyquistPrimaryDipoles) *
                           pitAndMoundMask,
                       0.0, 1.0),
        .moundSlumpMask = std::clamp(primaryDipoles.moundSlumpMask * nyquistPrimaryDipoles * pitAndMoundMask, 0.0, 1.0),
        .fluidSurfaceElevationOffsetMeters = brookWaterElevationOffsetMeters,
        .fluidDepthMeters = hasChannelWater ? std::clamp(rawFluidDepthMeters, 0.03, 0.85) : 0.0,
        .flowVelocityMetersPerSecond = brookFlowVelocityMetersPerSecond,
        .aerationFraction = brookAerationFraction,
        .downhillFaceAcross = downhillLength > 1.0e-6 ? (rawDownhillAcross / downhillLength) : 0.0,
        .downhillFaceAlong = downhillLength > 1.0e-6 ? (downhillAlongSign / downhillLength) : -1.0,
        .hasChannelWater = hasChannelWater,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
