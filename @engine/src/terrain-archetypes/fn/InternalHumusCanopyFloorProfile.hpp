#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDipoles.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr double humusCanopyFloorMinimumReliefMeters = 6.8;
inline constexpr double humusCanopyFloorChannelFloorBaseMeters = 8.8;
inline constexpr double humusCanopyFloorCatchmentSpacingMeters = 1'680.0;
inline constexpr double humusCanopyFloorWatershedPeriodMeters = 2'600.0;
inline constexpr double humusCanopyFloorTributarySpacingMeters = 380.0;

struct HumusCanopyFloorFaceSample {
    double reliefMeters = humusCanopyFloorChannelFloorBaseMeters;
    double channelFloorElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters;
    double gullyRimElevationOffsetMeters = humusCanopyFloorChannelFloorBaseMeters + 11.5;
    double streamWaterMask = 0.0;
    double streamShallowFactor = 0.0;
    double gravelBarMask = 0.0;
    double tributaryBedMask = 0.0;
    double cutBankWallMask = 0.0;
    double gullyBankZoneMask = 0.0;
    double outerBendMask = 0.0;
    double moundKnollMask = 0.0;
    double cradlePitMask = 0.0;
    double moundSlumpMask = 0.0;
    double ridgeHeightFactor = 0.0;
    double swaleMoistureMask = 0.0;
    double aspectCoolnessMask = 0.5;
    double lateralDistanceFromChannelMeters = 0.0;
};

[[nodiscard]] inline double computeHumusCanopyFloorVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double vegetationSignal = evaluateHermiteSmoothStep(
        0.30, 1.40, sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter));
    const double soilSignal =
        evaluateHermiteSmoothStep(0.15, 0.85, sanitizeNonNegativeDouble(worldContext.soilThicknessMeters));
    const double moistureSignal =
        1.0 - evaluateHermiteSmoothStep(1.10, 1.85, sanitizeFiniteDouble(worldContext.budykoAridityIndex, 0.9));
    return std::clamp(0.84 + 0.22 * (0.45 * vegetationSignal + 0.35 * soilSignal + 0.20 * moistureSignal), 0.80, 1.08);
}

[[nodiscard]] inline HumusCanopyFloorFaceSample evaluateHumusCanopyFloorFace(
    double faceAcrossMeters, double faceAlongMeters, const core::Vector3Double& rotatedMacroPosition,
    const core::Vector3Double& rotatedMesoPosition, const core::Vector3Double& rotatedDetailPosition, double vigor,
    double safeFilterWidthMeters, std::uint64_t faceSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double macroValleyWarpMeters =
        92.0 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 1'180.0, faceSeed ^ 0x56414C5731ULL);
    const double valleyPhasePrimary = twoPi * (faceAlongMeters / 1'680.0) + 0.55;
    const double valleyPhaseSecondary = twoPi * (faceAlongMeters / 820.0) + 1.95;
    const double valleyCenterlineMeters =
        142.0 * std::sin(valleyPhasePrimary) + 48.0 * std::sin(valleyPhaseSecondary) + macroValleyWarpMeters;
    const double valleyCenterlineSlope = 142.0 * (twoPi / 1'680.0) * std::cos(valleyPhasePrimary) +
                                         48.0 * (twoPi / 820.0) * std::cos(valleyPhaseSecondary);
    const double valleyLateralMeters =
        (wrapUnitIntervalPhase((faceAcrossMeters - valleyCenterlineMeters) / humusCanopyFloorCatchmentSpacingMeters) -
         0.5) *
        humusCanopyFloorCatchmentSpacingMeters;

    const double rawTriangle =
        1.0 -
        2.0 * std::abs(wrapUnitIntervalPhase((faceAlongMeters + 220.0) / humusCanopyFloorWatershedPeriodMeters) - 0.5);
    const double normalizedUpslope = std::clamp(
        (evaluatePolynomialSmoothMinimum(evaluatePolynomialSmoothMaximum(rawTriangle, 0.08, 0.08), 0.92, 0.08) - 0.08) /
            0.84,
        0.0, 1.0);
    const double channelFloorElevationMeters = humusCanopyFloorChannelFloorBaseMeters + 22.0 * normalizedUpslope;

    // 1. Sculptural rolling woodland hills & broad valley spurs (+92..+188 m, smooth foothills — never sharp alpine).
    const double mainIncisionDepthMeters =
        (9.5 +
         2.7 * (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 260.0, faceSeed ^ 0x494E434931ULL))) *
        vigor;
    const double macroHillWave =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 740.0, faceSeed ^ 0x48494C4C31ULL);
    const double mesoSpurWave =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 340.0, faceSeed ^ 0x48494C4C32ULL);
    const double minorKnollWave =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedDetailPosition, 145.0, faceSeed ^ 0x48494C4C33ULL);
    const double convexRidgeFactor =
        std::clamp(0.56 * macroHillWave + 0.32 * mesoSpurWave +
                       0.12 * evaluateWavelengthNyquistWeight(145.0, safeFilterWidthMeters) * minorKnollWave,
                   0.0, 1.0);
    const double absoluteValleyLateralMeters = std::abs(valleyLateralMeters);
    const double hillReliefMeters = (20.0 * evaluateHermiteSmoothStep(34.0, 195.0, absoluteValleyLateralMeters) +
                                     evaluateHermiteSmoothStep(86.0, 560.0, absoluteValleyLateralMeters) *
                                         (68.0 + 104.0 * std::pow(convexRidgeFactor, 0.88))) *
                                    vigor;
    const double unincisedLandformMeters =
        channelFloorElevationMeters + mainIncisionDepthMeters +
        2.6 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 185.0, faceSeed ^ 0x42454E4331ULL) +
        hillReliefMeters;
    const double aspectCoolnessMask =
        std::clamp(0.50 + 0.32 * std::tanh(valleyLateralMeters / 160.0) +
                       0.22 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 420.0, faceSeed ^ 0x4153504331ULL),
                   0.0, 1.0);

    // 2. Gradient-normalized sinuous main drainage channel with smooth rolled rims & damp gravel point bars.
    const double meanderPhasePrimary = twoPi * (faceAlongMeters / 270.0) + 0.45;
    const double meanderPhaseSecondary = twoPi * (faceAlongMeters / 135.0) + 2.25;
    const double channelMeanderMeters = 28.0 * std::sin(meanderPhasePrimary) + 9.5 * std::sin(meanderPhaseSecondary);
    const double channelMeanderSlope = 28.0 * (twoPi / 270.0) * std::cos(meanderPhasePrimary) +
                                       9.5 * (twoPi / 135.0) * std::cos(meanderPhaseSecondary);
    const double meanderCurvatureSigned = -std::sin(meanderPhasePrimary) - 0.55 * std::sin(meanderPhaseSecondary);
    const double perpendicularScale = 1.0 / std::hypot(1.0, valleyCenterlineSlope + channelMeanderSlope);
    const double nyquistBankScallop = evaluateWavelengthNyquistWeight(40.0, safeFilterWidthMeters);
    const double bankEdgeScallopMeters =
        nyquistBankScallop *
        (2.4 * evaluateSmoothLatticeNoiseSigned(rotatedDetailPosition, 40.0, faceSeed ^ 0x5343414C31ULL) +
         0.8 * evaluateWavelengthNyquistWeight(22.0, safeFilterWidthMeters) *
             evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 22.0, faceSeed ^ 0x5343414C32ULL));
    const double signedChannelLateralMeters =
        (valleyLateralMeters - channelMeanderMeters) * perpendicularScale + bankEdgeScallopMeters;
    const double absoluteChannelLateralMeters = std::abs(signedChannelLateralMeters);
    const double baseWaterHalfWidthMeters =
        8.8 + 2.4 * (0.5 + 0.5 * std::sin(twoPi * (faceAlongMeters / 230.0) + 1.15)) + 0.35 * bankEdgeScallopMeters;
    const double effectiveWaterHalfWidthMeters =
        std::hypot(std::max(7.2, baseWaterHalfWidthMeters), 0.85 * safeFilterWidthMeters);
    const double outerBendMask = evaluateHermiteSmoothStep(
        -0.30, 0.48,
        (signedChannelLateralMeters / std::max(absoluteChannelLateralMeters, 1.0)) * meanderCurvatureSigned);
    const double innerBarMask = 1.0 - outerBendMask;
    const double effectiveBankRunMeters =
        std::hypot(std::max(15.0, std::lerp(29.0, 20.5, outerBendMask) + 0.55 * bankEdgeScallopMeters),
                   1.50 * safeFilterWidthMeters);
    const double bankCoordinate = std::clamp((absoluteChannelLateralMeters - effectiveWaterHalfWidthMeters) /
                                                 std::max(effectiveBankRunMeters, 1.0),
                                             0.0, 1.0);
    const double outerBankRise = evaluateHermiteSmoothStep(0.0, 1.0, bankCoordinate);
    const double innerBankRise = 0.14 * evaluateHermiteSmoothStep(0.0, 0.36, bankCoordinate) +
                                 0.86 * evaluateHermiteSmoothStep(0.32, 1.0, bankCoordinate);
    const double bankSlumpReliefMeters =
        nyquistBankScallop * evaluateHermiteSmoothStep(0.12, 0.34, bankCoordinate) *
        (1.0 - evaluateHermiteSmoothStep(0.62, 0.86, bankCoordinate)) *
        (0.85 * evaluateSmoothLatticeNoiseSigned(rotatedDetailPosition, 28.0, faceSeed ^ 0x534C4D5031ULL));
    const double mainIncisedElevationMeters =
        std::max(channelFloorElevationMeters, std::lerp(channelFloorElevationMeters, unincisedLandformMeters,
                                                        std::lerp(innerBankRise, outerBankRise, outerBendMask)) +
                                                  bankSlumpReliefMeters);
    const double mainStreamWaterMask =
        1.0 - evaluateHermiteSmoothStep(effectiveWaterHalfWidthMeters - 0.75, effectiveWaterHalfWidthMeters + 0.85,
                                        absoluteChannelLateralMeters);
    const double mainStreamShallowFactor = evaluateHermiteSmoothStep(
        0.34 * effectiveWaterHalfWidthMeters, effectiveWaterHalfWidthMeters, absoluteChannelLateralMeters);
    const double mainGravelBarMask =
        std::clamp(innerBarMask * evaluateHermiteSmoothStep(0.01, 0.08, bankCoordinate) *
                           (1.0 - evaluateHermiteSmoothStep(0.30, 0.44, bankCoordinate)) +
                       0.50 * outerBendMask * evaluateHermiteSmoothStep(0.0, 0.04, bankCoordinate) *
                           (1.0 - evaluateHermiteSmoothStep(0.06, 0.13, bankCoordinate)),
                   0.0, 1.0);
    const double mainCutBankWallMask = evaluateHermiteSmoothStep(0.05, 0.18, bankCoordinate) *
                                       (1.0 - evaluateHermiteSmoothStep(0.64, 0.84, bankCoordinate)) *
                                       (0.45 + 0.55 * outerBendMask);
    const double mainBankZoneMask = evaluateHermiteSmoothStep(0.01, 0.08, bankCoordinate) *
                                    (1.0 - evaluateHermiteSmoothStep(0.76, 0.94, bankCoordinate));

    // 3. Smooth curving dendritic tributary swale-gullies with headwater seepage channels emerging downslope.
    const double sideSign = signedChannelLateralMeters >= 0.0 ? 1.0 : -1.0;
    const double junctionCurvatureFactor = evaluateHermiteSmoothStep(0.0, 105.0, absoluteChannelLateralMeters);
    const double tributaryWarpPhase = twoPi * (absoluteChannelLateralMeters / 290.0) + 0.85 * sideSign;
    const double tributaryAlongCoordinate =
        faceAlongMeters + (sideSign > 0.0 ? 0.0 : 0.5 * humusCanopyFloorTributarySpacingMeters) -
        0.54 * absoluteChannelLateralMeters * junctionCurvatureFactor + 10.0 * std::sin(tributaryWarpPhase) +
        8.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 220.0, faceSeed ^ 0x5452494231ULL);
    const double absoluteTributaryLateralMeters =
        std::abs((wrapUnitIntervalPhase(tributaryAlongCoordinate / humusCanopyFloorTributarySpacingMeters) - 0.5) *
                 humusCanopyFloorTributarySpacingMeters) /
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
    const double drainageElevationMeters =
        std::lerp(evaluatePolynomialSmoothMinimum(mainIncisedElevationMeters, tributaryIncisedElevationMeters, 4.5),
                  channelFloorElevationMeters, mainStreamWaterMask);
    const double tributaryWallMask =
        tributaryEnvelope * evaluateHermiteSmoothStep(0.08, 0.28, tributaryBankCoordinate) *
        (1.0 - evaluateHermiteSmoothStep(0.64, 0.86, tributaryBankCoordinate)) * (1.0 - mainStreamWaterMask) * 0.52;
    const double tributaryFloorMask =
        tributaryEnvelope * (1.0 - evaluateHermiteSmoothStep(0.0, 0.18, tributaryBankCoordinate)) *
        (1.0 - evaluateHermiteSmoothStep(110.0, 250.0, absoluteChannelLateralMeters)) * (1.0 - mainStreamWaterMask);

    // 4. Asymmetric pit-and-mound dipoles + fine 6-16 m organic ground undulations (zero Play-Doh smoothness!).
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
        humusCanopyFloorMinimumReliefMeters,
        drainageElevationMeters + pitAndMoundMask * (nyquistPrimaryDipoles * primaryDipoles.elevationDeltaMeters +
                                                     nyquistSecondaryDipoles * secondaryDipoles.elevationDeltaMeters +
                                                     organicMicroUndulationMeters));

    const double detailedMoundMask = std::clamp(
        primaryDipoles.moundKnollMask + 0.48 * nyquistSecondaryDipoles * secondaryDipoles.moundKnollMask, 0.0, 1.0);
    const double detailedPitMask = std::clamp(
        primaryDipoles.cradlePitMask + 0.48 * nyquistSecondaryDipoles * secondaryDipoles.cradlePitMask, 0.0, 1.0);
    const double macroPatchModulation =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 76.0, faceSeed ^ 0x4D4F535331ULL);
    return HumusCanopyFloorFaceSample{
        .reliefMeters = totalReliefMeters,
        .channelFloorElevationOffsetMeters = channelFloorElevationMeters,
        .gullyRimElevationOffsetMeters = std::max(channelFloorElevationMeters + 2.0, unincisedLandformMeters),
        .streamWaterMask = std::clamp(mainStreamWaterMask, 0.0, 1.0),
        .streamShallowFactor = std::clamp(mainStreamShallowFactor, 0.0, 1.0),
        .gravelBarMask = std::clamp(mainGravelBarMask, 0.0, 1.0),
        .tributaryBedMask = std::clamp(tributaryFloorMask, 0.0, 1.0),
        .cutBankWallMask = combinedCutBankMask,
        .gullyBankZoneMask = std::clamp(std::max(mainBankZoneMask, tributaryWallMask), 0.0, 1.0),
        .outerBendMask = outerBendMask,
        .moundKnollMask = std::clamp(
            std::lerp(0.18 + 0.16 * macroPatchModulation, detailedMoundMask, nyquistPrimaryDipoles) * pitAndMoundMask,
            0.0, 1.0),
        .cradlePitMask =
            std::clamp(std::lerp(0.15 + 0.14 * (1.0 - macroPatchModulation), detailedPitMask, nyquistPrimaryDipoles) *
                           pitAndMoundMask,
                       0.0, 1.0),
        .moundSlumpMask = std::clamp(primaryDipoles.moundSlumpMask * nyquistPrimaryDipoles * pitAndMoundMask, 0.0, 1.0),
        .ridgeHeightFactor = evaluateHermiteSmoothStep(28.0, 145.0, totalReliefMeters - channelFloorElevationMeters),
        .swaleMoistureMask = std::clamp(
            std::max(tributaryFloorMask, 1.0 - evaluateHermiteSmoothStep(18.0, 95.0, absoluteChannelLateralMeters)),
            0.0, 1.0),
        .aspectCoolnessMask = aspectCoolnessMask,
        .lateralDistanceFromChannelMeters = absoluteChannelLateralMeters,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
