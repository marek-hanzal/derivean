#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeFaceFluid.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr double carbonateCascadeBaseFloorMeters = 10.5;
inline constexpr double carbonateCascadeMinimumReliefMeters = 8.5;
inline constexpr double carbonateCascadeTierSpacingMeters = 38.0;
inline constexpr double carbonateCascadeTierStepHeightMeters = 5.8;
inline constexpr double carbonateCascadeBayWidthMeters = 74.0;
inline constexpr double carbonateCascadeValleySpacingMeters = 2'400.0;
inline constexpr double carbonateCascadeWatershedPeriodMeters = 2'800.0;
inline constexpr double carbonateCascadeActiveFlightMeters = 988.0;

struct CarbonateCascadeFaceSample {
    double reliefMeters = carbonateCascadeBaseFloorMeters;
    double cascadeFloorElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double corridorInteriorMask = 0.0;
    double poolWaterMask = 0.0;
    double poolShallowRimFactor = 0.0;
    double travertineRimMask = 0.0;
    double damCurtainWallMask = 0.0;
    double spillwayWaterfallMask = 0.0;
    double waterfallSplashMask = 0.0;
    double rimstoneLipElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double flutePhase = 0.5;
    double poolToneSeed = 0.5;
    double effectiveUpslopeMeters = 0.0;
    double lateralNormalizedDistance = 0.0;
    double fluidSurfaceElevationOffsetMeters = carbonateCascadeBaseFloorMeters;
    double fluidDepthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    double downhillFaceAcross = 0.0;
    double downhillFaceAlong = -1.0;
    bool hasChannelWater = false;
};

[[nodiscard]] inline double computeCarbonateCascadeVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double carbonateThicknessMeters = sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double carbonateFraction = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double poreMoistureFraction = sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
    const double runoffDischarge = sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond);
    const double carbonateSignal = std::max(evaluateHermiteSmoothStep(12.0, 95.0, carbonateThicknessMeters),
                                            evaluateHermiteSmoothStep(0.25, 0.85, carbonateFraction));
    const double hydroSignal = std::max(evaluateHermiteSmoothStep(0.12, 0.65, poreMoistureFraction),
                                        evaluateHermiteSmoothStep(8.0, 90.0, runoffDischarge));
    return std::clamp(0.84 + 0.24 * (0.55 * carbonateSignal + 0.45 * hydroSignal), 0.80, 1.08);
}

// Smooth C-infinity convex-downhill scalloped crescent bay arch in [0, 1]: broad rounded semicircular belly at integer
// bay centers (+1) meeting neighboring bays at crisp smooth rounded cusps (0) with zero derivative creases.
[[nodiscard]] inline double evaluateSmoothScallopBayArch(double bayCycleCoordinate) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double cuspSoftening = 0.12;
    const double baseTerm = std::sqrt(cuspSoftening);
    const double scaleTerm = 1.0 / (std::sqrt(1.0 + cuspSoftening) - baseTerm);
    const double cosineBell = 0.5 * (1.0 + std::cos(twoPi * bayCycleCoordinate));
    return std::clamp((std::sqrt(cosineBell + cuspSoftening) - baseTerm) * scaleTerm, 0.0, 1.0);
}

[[nodiscard]] inline CarbonateCascadeFaceSample evaluateCarbonateCascadeFace(
    double faceAcrossMeters, double faceAlongMeters, const core::Vector3Double& rotatedMacroPosition,
    const core::Vector3Double& rotatedMesoPosition, double vigor, double safeFilterWidthMeters,
    std::uint64_t faceSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double macroWarpMeters =
        175.0 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 1'450.0, faceSeed ^ 0x5741525031ULL);
    const double meanderPrimaryPhase = twoPi * (faceAlongMeters / 2'200.0) + 0.65;
    const double meanderSecondaryPhase = twoPi * (faceAlongMeters / 1'050.0) + 2.10;
    const double meanderMeters =
        265.0 * std::sin(meanderPrimaryPhase) + 115.0 * std::sin(meanderSecondaryPhase) + macroWarpMeters;
    const double meanderSlopeAlong = 265.0 * (twoPi / 2'200.0) * std::cos(meanderPrimaryPhase) +
                                     115.0 * (twoPi / 1'050.0) * std::cos(meanderSecondaryPhase);
    const double acrossCycle =
        wrapUnitIntervalPhase((faceAcrossMeters - meanderMeters) / carbonateCascadeValleySpacingMeters);
    const double lateralMeters = (acrossCycle - 0.5) * carbonateCascadeValleySpacingMeters;

    const double corridorHalfWidthMeters = 265.0 + 48.0 * std::sin(twoPi * (faceAlongMeters / 1'420.0) + 1.25);
    const double normalizedLateral = std::abs(lateralMeters) / corridorHalfWidthMeters;
    const double corridorInteriorMask = 1.0 - evaluateHermiteSmoothStep(0.68, 0.96, normalizedLateral);

    // Monotonic smooth watershed descent: flat lower turquoise lagoon -> 26-tier cascade flight -> upper spring basin.
    const double watershedPhase =
        wrapUnitIntervalPhase((faceAlongMeters + 340.0) / carbonateCascadeWatershedPeriodMeters);
    const double rawTriangle = 1.0 - 2.0 * std::abs(watershedPhase - 0.5);
    const double smoothedTriangle =
        evaluatePolynomialSmoothMinimum(evaluatePolynomialSmoothMaximum(rawTriangle, 0.08, 0.08), 0.92, 0.08);
    const double normalizedUpslope = std::clamp((smoothedTriangle - 0.08) / 0.84, 0.0, 1.0);
    const double clampedLateralRatio = std::min(normalizedLateral, 1.0);
    const double bowlCupMeters = 84.0 * clampedLateralRatio * clampedLateralRatio;
    const double effectiveUpslopeMeters = normalizedUpslope * carbonateCascadeActiveFlightMeters + bowlCupMeters;

    // Continuous staggered semicircular scalloped crescent rimstone phase (zero overlap shelves, zero straight
    // dividers!).
    const double rawTierCoordinate = effectiveUpslopeMeters / carbonateCascadeTierSpacingMeters;
    const double bayWarpEven =
        0.24 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 240.0, faceSeed ^ 0x4241595731ULL);
    const double bayWarpOdd =
        0.24 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 240.0, faceSeed ^ 0x4241595732ULL);
    const double bayCoordinateEven = lateralMeters / carbonateCascadeBayWidthMeters + bayWarpEven;
    const double bayCoordinateOdd =
        (lateralMeters + 0.5 * carbonateCascadeBayWidthMeters) / carbonateCascadeBayWidthMeters + bayWarpOdd;
    const double archEven = evaluateSmoothScallopBayArch(bayCoordinateEven);
    const double archOdd = evaluateSmoothScallopBayArch(bayCoordinateOdd);
    const double oddTierBlend = 0.5 - 0.5 * std::cos(std::numbers::pi * rawTierCoordinate);
    const double scallopedArch = std::lerp(archEven, archOdd, oddTierBlend);

    const double organicBayVariation =
        0.24 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 180.0, faceSeed ^ 0x4241595631ULL) +
        0.09 * evaluateWavelengthNyquistWeight(48.0, safeFilterWidthMeters) *
            evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 48.0, faceSeed ^ 0x4241595632ULL);
    const double scallopedTierCoordinate =
        std::max(0.0, rawTierCoordinate + 0.38 * scallopedArch + organicBayVariation);
    const double tierFloor = std::floor(scallopedTierCoordinate);
    const double tierFraction = scallopedTierCoordinate - tierFloor;

    // Aerated waterfall spillway ribbons concentrating over the convex downhill belly of each semicircular crescent
    // bay.
    const double spillwayHarmonic =
        0.55 * (0.5 + 0.5 * std::sin(twoPi * (2.0 * bayCoordinateEven) + 0.8 + 1.7 * oddTierBlend)) +
        0.45 * (0.5 + 0.5 * std::cos(twoPi * (3.0 * bayCoordinateOdd) + 2.1));
    const double baySpillwayIntensity =
        evaluateHermiteSmoothStep(0.32, 0.82, scallopedArch) * evaluateHermiteSmoothStep(0.38, 0.74, spillwayHarmonic);

    // Exact 1D travertine gour profile: steep C1 fluted waterfall dam [0.00..0.12], raised rounded chalky-ivory rim
    // [0.10..0.24] notched cleanly at spillways (+0.72 m vs +1.18 m dry rim), and gently dished flat rimstone pool
    // basin [0.22..0.99] holding 0.25..1.60 m stepped pools cleanly behind each dam crest.
    const double stepHeightMeters = carbonateCascadeTierStepHeightMeters * vigor;
    const double wallRiseFraction = evaluateHermiteSmoothStep(0.0, 0.12, tierFraction);
    const double rimRise = evaluateHermiteSmoothStep(0.09, 0.16, tierFraction);
    const double rimFall = 1.0 - evaluateHermiteSmoothStep(0.16, 0.24, tierFraction);
    const double rimBell = rimRise * rimFall;
    const double rimBumpMeters = (1.18 - 0.46 * baySpillwayIntensity) * rimBell;
    const double poolBasinDishMeters =
        (0.54 +
         0.10 * (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 52.0, faceSeed ^ 0x4449534831ULL))) *
        evaluateHermiteSmoothStep(0.22, 0.46, tierFraction) *
        (1.0 - evaluateHermiteSmoothStep(0.84, 0.99, tierFraction));

    const double continuousMacroElevationMeters =
        carbonateCascadeBaseFloorMeters + (scallopedTierCoordinate + 0.44) * stepHeightMeters;
    const double detailedSteppedElevationMeters = carbonateCascadeBaseFloorMeters +
                                                  (tierFloor + wallRiseFraction) * stepHeightMeters + rimBumpMeters -
                                                  poolBasinDishMeters;
    const double rimCrestElevationOffsetMeters =
        carbonateCascadeBaseFloorMeters + (tierFloor + 1.0) * stepHeightMeters + 1.18;

    const double nyquistScallops = evaluateWavelengthNyquistWeight(160.0, safeFilterWidthMeters);
    const double nyquistMacroBands = evaluateWavelengthNyquistWeight(68.0, safeFilterWidthMeters);
    const double detailedStepWeight = nyquistScallops * corridorInteriorMask;

    // Strictly gate ALL stepped rimstone modulation by corridorInteriorMask -> ZERO sawtooth spikes on flanking hills!
    const double cascadeElevationMeters =
        continuousMacroElevationMeters +
        (detailedSteppedElevationMeters - continuousMacroElevationMeters) * detailedStepWeight;

    const double detailedWallMask = evaluateHermiteSmoothStep(0.0, 0.03, tierFraction) *
                                    (1.0 - evaluateHermiteSmoothStep(0.10, 0.145, tierFraction));
    const double detailedPoolMask = evaluateHermiteSmoothStep(0.22, 0.27, tierFraction) *
                                    (1.0 - evaluateHermiteSmoothStep(0.975, 1.0, tierFraction));
    const double detailedSpillwayMask =
        baySpillwayIntensity * (1.0 - evaluateHermiteSmoothStep(0.16, 0.23, tierFraction));
    const double detailedSplashMask = baySpillwayIntensity * evaluateHermiteSmoothStep(0.88, 0.97, tierFraction);
    const double detailedShallowFactor =
        std::clamp(std::max({1.0 - evaluateHermiteSmoothStep(0.24, 0.46, tierFraction),
                             evaluateHermiteSmoothStep(0.82, 0.98, tierFraction) * 0.85, detailedSplashMask}),
                   0.0, 1.0);

    // Exact area-weighted Band B/C macro optical parity (zero Band A/B brightness or hue step!).
    const double macroRimBand = nyquistMacroBands * rimBell;
    const double macroWallBand = nyquistMacroBands * detailedWallMask;
    const double macroPoolBand = std::clamp(0.84 - 0.62 * std::max(macroRimBand, macroWallBand), 0.22, 0.88);
    const double macroSpillwayBand = nyquistMacroBands * detailedSpillwayMask;

    // Broad, smooth, organically undulating forested Plitvice karst hills framing both flanks of the valley.
    const double valleyWallRamp = evaluateHermiteSmoothStep(0.76, 2.20, normalizedLateral);
    const double hillRidgeNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 740.0, faceSeed ^ 0x48494C4C31ULL);
    const double hillDomeNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 340.0, faceSeed ^ 0x48494C4C32ULL);
    const double karstHillReliefMeters =
        valleyWallRamp * (105.0 + 96.0 * hillRidgeNoise + 44.0 * hillDomeNoise) * vigor;
    const double totalReliefMeters =
        std::max(carbonateCascadeMinimumReliefMeters, cascadeElevationMeters + karstHillReliefMeters);

    const double poolToneSeed =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 115.0, faceSeed ^ 0x544F4E4531ULL);
    const double flutePhase = 0.5 + 0.5 * std::sin(twoPi * 6.0 * bayCoordinateEven);
    const CarbonateCascadeFaceFluidState fluidState = evaluateCarbonateCascadeFaceFluidState(
        carbonateCascadeBaseFloorMeters, tierFloor, tierFraction, stepHeightMeters, continuousMacroElevationMeters,
        detailedSteppedElevationMeters, detailedStepWeight, totalReliefMeters, corridorInteriorMask, nyquistScallops,
        baySpillwayIntensity, detailedWallMask, detailedSpillwayMask, detailedSplashMask, clampedLateralRatio,
        watershedPhase, meanderSlopeAlong, lateralMeters, corridorHalfWidthMeters);

    return CarbonateCascadeFaceSample{
        .reliefMeters = totalReliefMeters,
        .cascadeFloorElevationOffsetMeters = std::max(carbonateCascadeMinimumReliefMeters, cascadeElevationMeters),
        .corridorInteriorMask = corridorInteriorMask,
        .poolWaterMask =
            std::clamp(std::lerp(macroPoolBand, detailedPoolMask, nyquistScallops) * corridorInteriorMask, 0.0, 1.0),
        .poolShallowRimFactor = std::clamp(std::lerp(0.26, detailedShallowFactor, nyquistScallops), 0.0, 1.0),
        .travertineRimMask =
            std::clamp(std::lerp(macroRimBand, rimBell, nyquistScallops) * corridorInteriorMask, 0.0, 1.0),
        .damCurtainWallMask =
            std::clamp(std::lerp(macroWallBand, detailedWallMask, nyquistScallops) * corridorInteriorMask, 0.0, 1.0),
        .spillwayWaterfallMask = std::clamp(
            std::lerp(macroSpillwayBand, detailedSpillwayMask, nyquistScallops) * corridorInteriorMask, 0.0, 1.0),
        .waterfallSplashMask = std::clamp(detailedSplashMask * detailedStepWeight, 0.0, 1.0),
        .rimstoneLipElevationOffsetMeters =
            std::lerp(continuousMacroElevationMeters, rimCrestElevationOffsetMeters, detailedStepWeight),
        .flutePhase = std::clamp(flutePhase, 0.0, 1.0),
        .poolToneSeed = std::clamp(poolToneSeed, 0.0, 1.0),
        .effectiveUpslopeMeters = effectiveUpslopeMeters,
        .lateralNormalizedDistance = normalizedLateral,
        .fluidSurfaceElevationOffsetMeters = fluidState.waterElevationOffsetMeters,
        .fluidDepthMeters = fluidState.fluidDepthMeters,
        .flowVelocityMetersPerSecond = fluidState.flowVelocityMetersPerSecond,
        .aerationFraction = fluidState.aerationFraction,
        .downhillFaceAcross = fluidState.downhillFaceAcross,
        .downhillFaceAlong = fluidState.downhillFaceAlong,
        .hasChannelWater = fluidState.hasChannelWater,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
