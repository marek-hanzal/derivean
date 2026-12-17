// Cohesive Stage A (256 m) conservative tectonic flux evaluator (~325 lines): combines Nyquist-band-limited
// escarpment shock-sharpening, Buck (1991) stepped rift horst/graben arrays, and Davis, Suppe & Dahlen (1983) /
// Dahlen (1984) critical-taper fold-and-thrust belts modulated by input crustal rock-strength heterogeneity.
#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateBeltCrossStrikeFrame.hpp"
#include "regional-crust-cascade/fn/EvaluateCrustalFabricHeterogeneity.hpp"
#include "regional-crust-cascade/fn/EvaluateFieldConduitAffinity.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::regionalCrustCascade {

inline constexpr double minimumStageABandLimitedHalfWidthMeters = 840.0; // >= 3.28 * 256 m -> zero 256 m aliasing

inline void accumulateStageAEscarpmentFlux2D(const SmoothVoronoiBrittleFieldEvaluation& evaluation,
                                             const CrustalFabricHeterogeneitySample& /*fabric*/,
                                             double maximumScarpSlope, double cellSpacingMeters,
                                             TangentFluxVector2D& totalFluxInOut) noexcept {
    const double elevationSlopeMagnitude =
        std::hypot(evaluation.elevation.gradientAxisA, evaluation.elevation.gradientAxisB);
    const double localElevationJumpMeters = elevationSlopeMagnitude * cellSpacingMeters;
    const double activeBeltDrive =
        std::max(std::max(evaluation.riftThrowActivity, 0.0), std::max(evaluation.compressionThrowActivity, 0.0));
    const double beltSuppression = 1.0 - 0.96 * std::clamp(2.5 * activeBeltDrive, 0.0, 1.0);
    const double effectiveEscarpmentActivity =
        beltSuppression * evaluateStructuralEscarpmentActivity(evaluation, localElevationJumpMeters, cellSpacingMeters);
    if (!(localElevationJumpMeters > 1.0e-2) || !(effectiveEscarpmentActivity > 1.0e-8)) {
        return;
    }

    double locatorUnitA = evaluation.elevation.gradientAxisA / elevationSlopeMagnitude;
    double locatorUnitB = evaluation.elevation.gradientAxisB / elevationSlopeMagnitude;
    double locatorCurvature = evaluateDirectionalCurvature2D(locatorUnitA, locatorUnitB, evaluation.elevation);
    const double airyGradientA = 0.18 * evaluation.crustalThickness.gradientAxisA;
    const double airyGradientB = 0.18 * evaluation.crustalThickness.gradientAxisB;
    const double airySlopeMagnitude = std::hypot(airyGradientA, airyGradientB);
    if (airySlopeMagnitude > 1.0e-12) {
        const double alignment =
            std::max(0.0, (airyGradientA * locatorUnitA + airyGradientB * locatorUnitB) / airySlopeMagnitude);
        const double slopeFloor = 20.0 / cellSpacingMeters;
        const double anchorWeight =
            (alignment * alignment) * (airySlopeMagnitude * airySlopeMagnitude) /
            (airySlopeMagnitude * airySlopeMagnitude + 0.20 * elevationSlopeMagnitude * elevationSlopeMagnitude +
             slopeFloor * slopeFloor);
        const double airyUnitA = airyGradientA / airySlopeMagnitude;
        const double airyUnitB = airyGradientB / airySlopeMagnitude;
        const double airyCurvature =
            0.18 * evaluateDirectionalCurvature2D(airyUnitA, airyUnitB, evaluation.crustalThickness);
        locatorCurvature = (1.0 - anchorWeight) * locatorCurvature +
                           anchorWeight * airyCurvature * (elevationSlopeMagnitude / airySlopeMagnitude);
        const double blendedA = (1.0 - anchorWeight) * locatorUnitA + anchorWeight * airyUnitA;
        const double blendedB = (1.0 - anchorWeight) * locatorUnitB + anchorWeight * airyUnitB;
        const double blendedLength = std::hypot(blendedA, blendedB);
        if (blendedLength > 1.0e-12) {
            locatorUnitA = blendedA / blendedLength;
            locatorUnitB = blendedB / blendedLength;
        }
    }

    const double scarpHalfWidthMeters =
        std::clamp(0.16 * evaluation.flexuralSpacingMeters, minimumStageABandLimitedHalfWidthMeters, 1'040.0);
    const double focusScaleMeters = (1.10 * cellSpacingMeters * cellSpacingMeters) / scarpHalfWidthMeters;
    const double regularizedSlopeDenominator = std::hypot(elevationSlopeMagnitude, 70.0 / cellSpacingMeters);
    const double inflectionRatio = (focusScaleMeters * locatorCurvature) / regularizedSlopeDenominator;
    // Exponential flexural fault-block escarpment envelope (Turcotte & Schubert 2014): crisp band-limited scarp core
    // (~0.84-1.04 km) transitioning smoothly into exponentially decaying footwall/hangingwall backslopes so regional
    // ramps sharpen into a single escarpment (<= 2 cross-section extrema) without long-range Voronoi tail leakage.
    constexpr double flexuralDecayRate = 0.255;
    constexpr double peakDerivativeNormalization = 0.172908;
    constexpr double peakSlopeToAmplitudeRatio = 1.474773; // flexuralDecayRate / peakDerivativeNormalization
    const double radialShift = std::hypot(1.0, inflectionRatio) - 1.0;
    const double decayArgument = flexuralDecayRate * radialShift;
    if (!(decayArgument < 18.0)) {
        return;
    }

    const double inflectionEnvelope = std::exp(-decayArgument);
    const double jumpRatio = localElevationJumpMeters / 85.0;
    const double reliefActivation = (jumpRatio * jumpRatio) / (1.0 + jumpRatio * jumpRatio);
    const double rawHalfStepMeters = 1.12 * localElevationJumpMeters * effectiveEscarpmentActivity * reliefActivation;
    const double cappedHalfStepMeters =
        std::min({rawHalfStepMeters, 0.72 * evaluation.throwCapacityMeters * effectiveEscarpmentActivity,
                  (0.68 * maximumScarpSlope / peakSlopeToAmplitudeRatio) * scarpHalfWidthMeters});
    const double fluxMagnitude =
        (cappedHalfStepMeters * scarpHalfWidthMeters / peakDerivativeNormalization) * inflectionEnvelope;
    totalFluxInOut.fluxSquareMetersA += fluxMagnitude * locatorUnitA;
    totalFluxInOut.fluxSquareMetersB += fluxMagnitude * locatorUnitB;
}

inline void accumulateStageASteppedRiftFlux2D(const SmoothVoronoiBrittleFieldEvaluation& evaluation,
                                              const CrustalFabricHeterogeneitySample& fabric,
                                              double macroFabricGradientA, double macroFabricGradientB,
                                              double relayFabricGradientA, double relayFabricGradientB,
                                              double maximumScarpSlope, double planetRadiusMeters,
                                              TangentFluxVector2D& totalFluxInOut) noexcept {
    const auto riftFrame = evaluateBeltCrossStrikeFrame2D(evaluation.riftActivity, planetRadiusMeters);
    if (!riftFrame.active || !(evaluation.riftThrowActivity > 1.0e-5)) {
        return;
    }
    const double locatorRamp = std::clamp((evaluation.riftActivity.value - 1.0e-4) / 2.0e-3, 0.0, 1.0);
    const double smoothLocatorGate = locatorRamp * locatorRamp * (3.0 - 2.0 * locatorRamp);

    double macroBendA = 0.0;
    double macroBendB = 0.0;
    double relayBendA = 0.0;
    double relayBendB = 0.0;
    projectSignInvariantFabricBend2D(macroFabricGradientA, macroFabricGradientB, riftFrame, macroBendA, macroBendB);
    projectSignInvariantFabricBend2D(relayFabricGradientA, relayFabricGradientB, riftFrame, relayBendA, relayBendB);

    const double blockSpacingMeters = std::clamp(
        1.18 * evaluation.flexuralSpacingMeters * (0.92 + 0.08 * fabric.cohesionStrengthMultiplier), 4'000.0, 8'400.0);
    const double riftHalfWidthMeters = std::clamp(
        2.30 * blockSpacingMeters *
            (0.78 + 0.42 * evaluation.plasticDamage + 0.16 * std::clamp(evaluation.riftThrowActivity, 0.0, 1.0)),
        8'000.0, 23'000.0);
    const double baseRiftThrowMeters = (evaluation.throwCapacityMeters * evaluation.riftThrowActivity *
                                        smoothLocatorGate * riftFrame.crestActivation) /
                                       riftFrame.dimensionNormalization;
    const double competenceThrowScale = 0.84 + 0.24 * fabric.cohesionStrengthMultiplier;

    // B1. Wide flat-floored central axial rift graben pushing mass outward onto flanking border-fault shoulders.
    const double sharedBendA = 0.30 * blockSpacingMeters * macroBendA;
    const double sharedBendB = 0.30 * blockSpacingMeters * macroBendB;
    const double axialOffsetA = riftFrame.offsetFromCrestAxisA + sharedBendA;
    const double axialOffsetB = riftFrame.offsetFromCrestAxisB + sharedBendB;
    const double axialHalfWidthMeters = std::max(0.95 * blockSpacingMeters, 3'600.0);
    const double axialDistanceSquared = axialOffsetA * axialOffsetA + axialOffsetB * axialOffsetB;
    const double axialNormalizedSquared = axialDistanceSquared / (axialHalfWidthMeters * axialHalfWidthMeters);
    if (axialNormalizedSquared < 16.0) {
        const double axialEnvelope =
            std::exp(-0.22 * axialNormalizedSquared - 0.26 * axialNormalizedSquared * axialNormalizedSquared);
        const double rawAxialMeters = 0.54 * baseRiftThrowMeters * (0.88 + 0.16 * fabric.macroFabricValue);
        const double axialAmplitudeMeters =
            std::min(rawAxialMeters, (0.46 * maximumScarpSlope / 2.15) * axialHalfWidthMeters);
        totalFluxInOut.fluxSquareMetersA += axialAmplitudeMeters * axialEnvelope * axialOffsetA;
        totalFluxInOut.fluxSquareMetersB += axialAmplitudeMeters * axialEnvelope * axialOffsetB;
    }

    // B2. Stepped flanking normal-fault domino horsts & en-echelon outer rift terraces (steep inward-facing Anderson
    //     fault scarps >= 1,020 m half-width paired with gentler outward-tilted block back-slopes).
    for (int tierIndex = 0; tierIndex < 2; ++tierIndex) {
        const double scarpHalfWidthMeters = tierIndex == 0 ? std::clamp(0.22 * blockSpacingMeters, 1'020.0, 1'450.0)
                                                           : std::clamp(0.26 * blockSpacingMeters, 1'250.0, 1'680.0);
        const double backTiltHalfWidthMeters = 1.50 * scarpHalfWidthMeters;
        const double halfWidthSum = 0.5 * (backTiltHalfWidthMeters + scarpHalfWidthMeters);
        const double halfWidthDifference = 0.5 * (backTiltHalfWidthMeters - scarpHalfWidthMeters);

        const double targetRadiusMeters = (tierIndex == 0 ? 1.72 : 2.85) * blockSpacingMeters;
        const double tierRelayWeight = (tierIndex == 0 ? +0.12 : -0.14) * blockSpacingMeters;
        const double tierOffsetA = axialOffsetA + tierRelayWeight * relayBendA;
        const double tierOffsetB = axialOffsetB + tierRelayWeight * relayBendB;
        const double radialMeters = std::hypot(tierOffsetA, tierOffsetB);
        if (!(radialMeters > 1.0)) {
            continue;
        }
        const double signedShiftMeters = radialMeters - targetRadiusMeters;
        const double effectiveWidthMeters =
            halfWidthSum +
            halfWidthDifference * (signedShiftMeters / std::hypot(signedShiftMeters, 2.0 * scarpHalfWidthMeters));
        const double normalizedSquared =
            (signedShiftMeters * signedShiftMeters) / (effectiveWidthMeters * effectiveWidthMeters);
        if (!(normalizedSquared < 64.0)) {
            continue;
        }
        const double originGateRadius = 0.45 * targetRadiusMeters;
        const double originGate =
            (radialMeters * radialMeters) / (radialMeters * radialMeters + originGateRadius * originGateRadius);
        const double beltDecay =
            std::exp(-0.5 * (targetRadiusMeters * targetRadiusMeters) / (riftHalfWidthMeters * riftHalfWidthMeters));
        const double rawOuterRamp = std::clamp((-fabric.relayFabricValue - 0.15) / 0.70, 0.0, 1.0);
        const double outerEnEchelonRamp = rawOuterRamp * rawOuterRamp * (3.0 - 2.0 * rawOuterRamp);
        const double relaySegmentation =
            tierIndex == 0 ? (0.64 + 0.36 * (0.5 + 0.5 * fabric.mesoFabricValue)) : outerEnEchelonRamp;
        if (!(relaySegmentation > 0.0)) {
            continue;
        }
        const double rawTierMeters =
            (tierIndex == 0 ? 0.44 : 0.22) * baseRiftThrowMeters * beltDecay * relaySegmentation * competenceThrowScale;
        const double slopeFraction = tierIndex == 0 ? 0.42 : 0.22;
        const double tierAmplitudeMeters =
            std::min(rawTierMeters, (slopeFraction * maximumScarpSlope / 1.70) * scarpHalfWidthMeters);
        const double fluxScalar =
            -tierAmplitudeMeters * signedShiftMeters * std::exp(-0.5 * normalizedSquared) * originGate / radialMeters;
        totalFluxInOut.fluxSquareMetersA += fluxScalar * tierOffsetA;
        totalFluxInOut.fluxSquareMetersB += fluxScalar * tierOffsetB;
    }
}

inline void accumulateStageACriticalTaperThrustBeltFlux2D(const SmoothVoronoiBrittleFieldEvaluation& evaluation,
                                                          const CrustalFabricHeterogeneitySample& fabric,
                                                          double macroFabricGradientA, double macroFabricGradientB,
                                                          double relayFabricGradientA, double relayFabricGradientB,
                                                          double maximumScarpSlope, double planetRadiusMeters,
                                                          TangentFluxVector2D& totalFluxInOut) noexcept {
    const auto compressionFrame = evaluateBeltCrossStrikeFrame2D(evaluation.compressionActivity, planetRadiusMeters);
    if (!compressionFrame.active || !(evaluation.compressionThrowActivity > 1.0e-5)) {
        return;
    }
    const double locatorRamp = std::clamp((evaluation.compressionActivity.value - 1.0e-4) / 2.0e-3, 0.0, 1.0);
    const double smoothLocatorGate = locatorRamp * locatorRamp * (3.0 - 2.0 * locatorRamp);

    double macroBendA = 0.0;
    double macroBendB = 0.0;
    double relayBendA = 0.0;
    double relayBendB = 0.0;
    projectSignInvariantFabricBend2D(macroFabricGradientA, macroFabricGradientB, compressionFrame, macroBendA,
                                     macroBendB);
    projectSignInvariantFabricBend2D(relayFabricGradientA, relayFabricGradientB, compressionFrame, relayBendA,
                                     relayBendB);

    const double imbricateSpacingMeters = std::clamp(
        1.32 * evaluation.flexuralSpacingMeters * (0.92 + 0.08 * fabric.cohesionStrengthMultiplier), 4'600.0, 10'200.0);
    const double beltHalfWidthMeters = std::clamp(
        2.45 * imbricateSpacingMeters *
            (0.78 + 0.42 * evaluation.plasticDamage + 0.16 * std::clamp(evaluation.compressionThrowActivity, 0.0, 1.0)),
        9'500.0, 28'500.0);
    const double baseCompressionThrowMeters = (evaluation.throwCapacityMeters * evaluation.compressionThrowActivity *
                                               smoothLocatorGate * compressionFrame.crestActivation) /
                                              compressionFrame.dimensionNormalization;
    const double competenceThrowScale = 0.84 + 0.24 * fabric.cohesionStrengthMultiplier;

    // C-infinity slope-regularized regional polarity (zero step jump when regional slope crosses zero at belt crest).
    const double polarityA = evaluation.elevation.gradientAxisA + 0.15 * evaluation.crustalThicknessGradientAxisA;
    const double polarityB = evaluation.elevation.gradientAxisB + 0.15 * evaluation.crustalThicknessGradientAxisB;
    const double regularizedPolarityMagnitude = std::hypot(std::hypot(polarityA, polarityB), 2.5e-3);
    const double polarityUnitA = polarityA / regularizedPolarityMagnitude;
    const double polarityUnitB = polarityB / regularizedPolarityMagnitude;

    // C1. Broad critical-taper orogenic wedge elevating the 20-55 km belt above flanking foreland flexural basins.
    const double sharedBendA = 0.32 * imbricateSpacingMeters * macroBendA;
    const double sharedBendB = 0.32 * imbricateSpacingMeters * macroBendB;
    const double axialOffsetA = compressionFrame.offsetFromCrestAxisA + sharedBendA;
    const double axialOffsetB = compressionFrame.offsetFromCrestAxisB + sharedBendB;
    const double axialDistanceSquared = axialOffsetA * axialOffsetA + axialOffsetB * axialOffsetB;
    const double axialDistanceMeters = std::sqrt(axialDistanceSquared);

    const double signedSide =
        (axialOffsetA * polarityUnitA + axialOffsetB * polarityUnitB) / (axialDistanceMeters + imbricateSpacingMeters);
    const double axialAsymmetryScale = 1.0 + 0.22 * signedSide;

    const double wedgeHalfWidthMeters = 0.86 * beltHalfWidthMeters * axialAsymmetryScale;
    const double wedgeNormalizedSquared = axialDistanceSquared / (wedgeHalfWidthMeters * wedgeHalfWidthMeters);
    if (wedgeNormalizedSquared < 64.0) {
        const double rawWedgeMeters = 0.38 * baseCompressionThrowMeters * (0.88 + 0.16 * fabric.macroFabricValue);
        const double wedgeAmplitudeMeters =
            std::min(rawWedgeMeters, (0.36 * maximumScarpSlope / 1.40) * wedgeHalfWidthMeters);
        const double wedgeScalar = -wedgeAmplitudeMeters * std::exp(-0.5 * wedgeNormalizedSquared);
        totalFluxInOut.fluxSquareMetersA += wedgeScalar * axialOffsetA;
        totalFluxInOut.fluxSquareMetersB += wedgeScalar * axialOffsetB;
    }

    // C2. Primary axial thrust range along the bent orogenic crest (band-limited >= 1,900 m half-width = 7.4 cells).
    const double primaryRidgeHalfWidthMeters =
        std::clamp(0.38 * imbricateSpacingMeters, 1'900.0, 3'000.0) * axialAsymmetryScale;
    const double primaryNormalizedSquared =
        axialDistanceSquared / (primaryRidgeHalfWidthMeters * primaryRidgeHalfWidthMeters);
    if (primaryNormalizedSquared < 64.0) {
        const double rawPrimaryMeters = 0.56 * baseCompressionThrowMeters * competenceThrowScale;
        const double primaryAmplitudeMeters =
            std::min(rawPrimaryMeters, (0.44 * maximumScarpSlope / 1.40) * primaryRidgeHalfWidthMeters);
        const double primaryScalar = -primaryAmplitudeMeters * std::exp(-0.5 * primaryNormalizedSquared);
        totalFluxInOut.fluxSquareMetersA += primaryScalar * axialOffsetA;
        totalFluxInOut.fluxSquareMetersB += primaryScalar * axialOffsetB;
    }

    // C3. Asymmetric flanking imbricate thrust & back-thrust ranges spaced at 1.42 * flexural wavelength so their inner
    //     back-slope troughs coalesce smoothly with the axial-range flank into single broad intermontane piggyback
    //     valleys, with smooth band-limited foreland scarps (>= 1,080 m = 4.2 Stage A cells) and relay-ramp branching.
    const double forelandScarpHalfWidthMeters = std::clamp(0.22 * imbricateSpacingMeters, 1'080.0, 1'520.0);
    const double backSlopeHalfWidthMeters = 1.65 * forelandScarpHalfWidthMeters;
    const double halfWidthSum = 0.5 * (backSlopeHalfWidthMeters + forelandScarpHalfWidthMeters);
    const double halfWidthDifference = 0.5 * (backSlopeHalfWidthMeters - forelandScarpHalfWidthMeters);

    const double targetRadiusMeters = 1.42 * imbricateSpacingMeters;
    const double sheetRelayWeight = 0.14 * imbricateSpacingMeters;
    const double sheetOffsetA = axialOffsetA + sheetRelayWeight * relayBendA;
    const double sheetOffsetB = axialOffsetB + sheetRelayWeight * relayBendB;
    const double radialMeters = std::hypot(sheetOffsetA, sheetOffsetB);
    if (radialMeters > 1.0) {
        const double signedShiftMeters = radialMeters - targetRadiusMeters;
        const double effectiveWidthMeters =
            halfWidthSum - halfWidthDifference *
                               (signedShiftMeters / std::hypot(signedShiftMeters, 2.0 * forelandScarpHalfWidthMeters));
        const double normalizedSquared =
            (signedShiftMeters * signedShiftMeters) / (effectiveWidthMeters * effectiveWidthMeters);
        if (normalizedSquared < 64.0) {
            const double originGateRadius = 0.45 * targetRadiusMeters;
            const double originGate =
                (radialMeters * radialMeters) / (radialMeters * radialMeters + originGateRadius * originGateRadius);
            const double beltDecay = std::exp(-0.5 * (targetRadiusMeters * targetRadiusMeters) /
                                              (beltHalfWidthMeters * beltHalfWidthMeters));

            const double hinterlandDot = (sheetOffsetA * polarityUnitA + sheetOffsetB * polarityUnitB) /
                                         (radialMeters + forelandScarpHalfWidthMeters);
            const double vergenceFactor = 1.0 - 0.16 * hinterlandDot;
            const double relaySegmentation = 0.62 + 0.38 * (0.5 + 0.5 * fabric.mesoFabricValue);
            const double rawSheetMeters = 0.46 * baseCompressionThrowMeters * beltDecay * vergenceFactor *
                                          relaySegmentation * competenceThrowScale;
            const double sheetAmplitudeMeters =
                std::min(rawSheetMeters, (0.40 * maximumScarpSlope / 1.60) * forelandScarpHalfWidthMeters);
            const double fluxScalar = -sheetAmplitudeMeters * signedShiftMeters * std::exp(-0.5 * normalizedSquared) *
                                      originGate / radialMeters;
            totalFluxInOut.fluxSquareMetersA += fluxScalar * sheetOffsetA;
            totalFluxInOut.fluxSquareMetersB += fluxScalar * sheetOffsetB;
        }
    }
}

[[nodiscard]] inline TangentFluxVector2D evaluateStageABrittleTectonicFlux2D(
    const SmoothVoronoiBrittleFieldEvaluation& evaluation, const CrustalFabricHeterogeneitySample& fabric,
    double macroFabricGradientA, double macroFabricGradientB, double relayFabricGradientA, double relayFabricGradientB,
    double cellSpacingMeters, double planetRadiusMeters) noexcept {
    TangentFluxVector2D totalFlux{};
    const double maximumScarpSlope = dryCoulombReposeSlope * (0.95 + 0.45 * evaluation.caprockCompetence);
    accumulateStageAEscarpmentFlux2D(evaluation, fabric, maximumScarpSlope, cellSpacingMeters, totalFlux);
    accumulateStageASteppedRiftFlux2D(evaluation, fabric, macroFabricGradientA, macroFabricGradientB,
                                      relayFabricGradientA, relayFabricGradientB, maximumScarpSlope, planetRadiusMeters,
                                      totalFlux);
    accumulateStageACriticalTaperThrustBeltFlux2D(evaluation, fabric, macroFabricGradientA, macroFabricGradientB,
                                                  relayFabricGradientA, relayFabricGradientB, maximumScarpSlope,
                                                  planetRadiusMeters, totalFlux);
    return totalFlux;
}

} // namespace derivean::engine::regionalCrustCascade
