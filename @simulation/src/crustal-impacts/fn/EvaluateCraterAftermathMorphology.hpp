// Cohesive crater aftermath morphology evaluator (658 lines): applies an exact area-linear polygonal rim
// diffeomorphism u^2 = v^2 (1 + 2 W(v) P(theta)) preserving flat complex floors and exact 2D displaced volume
// (Eppler et al. 1983), Melosh (1989) Ch. 6 wall/floor/ejecta/ray morphology, Bart & Melosh (2007, 2010) strewn
// angular boulders, physically consistent 2-stage compact smooth-max basin flooding across the complete rough crater
// topography, and exact central-difference tangent slopes.
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/EvaluatePolarAftermathFeatures.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/PolarAftermathLayerRequest.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace detail {

// Disjoint-window evaluation of W(v) = innerSmoothstep(0.05, 0.65, v) * outerTaper((v - 1.15) / span) with zero
// divisions: [0.05, 0.65] and [1.15, warpOuterLimit] never overlap, and W(v) == 1 on [0.65, 1.15].
inline void evaluatePolygonalWarpWindow(double warpedRadius, double warpOuterLimit, double inverseWarpOuterSpan,
                                        double& windowOut, double& derivativeOut) noexcept {
    if (warpedRadius <= 0.05 || warpedRadius >= warpOuterLimit) {
        windowOut = 0.0;
        derivativeOut = 0.0;
        return;
    }
    if (warpedRadius < 0.65) {
        constexpr double inverseInnerSpan = 1.0 / 0.60;
        const double fraction = (warpedRadius - 0.05) * inverseInnerSpan;
        double taperDerivative = 0.0;
        const double taperValue = evaluateQuinticTaper(fraction, &taperDerivative);
        windowOut = 1.0 - taperValue;
        derivativeOut = -taperDerivative * inverseInnerSpan;
        return;
    }
    if (warpedRadius <= 1.15) {
        windowOut = 1.0;
        derivativeOut = 0.0;
        return;
    }
    const double outerFraction = (warpedRadius - 1.15) * inverseWarpOuterSpan;
    double outerTaperDerivative = 0.0;
    windowOut = evaluateQuinticTaper(outerFraction, &outerTaperDerivative);
    derivativeOut = outerTaperDerivative * inverseWarpOuterSpan;
}

// Inverts the exact area-linear forward radial map u^2 = v^2 * (1 + 2 * W(v) * P(theta)) for v >= 0 and returns
// its exact 2D polar Jacobian J(u, theta) = (v/u) * (dv/du) = 1 / (1 + (2 * W(v) + v * W'(v)) * P(theta)).
// Because u du = (1 + (2 W + v W') P(theta)) v dv is strictly linear in P(theta) (modes 3..7, orthogonal to oblique
// modes 0..2), evaluating unmultiplied base crater height h(v, theta) preserves exact flat complex floors AND exact
// 2D displaced bowl/rim volumes to machine precision without amplifying crater depth.
inline void invertAreaLinearPolygonalWarp(double ellipticalNormalizedRadius, double warpOuterLimit,
                                          double inverseWarpOuterSpan, double scaledPolygonal, double& warpedRadiusOut,
                                          double& radialPullbackJacobianOut) noexcept {
    if (!(ellipticalNormalizedRadius > 0.05) || ellipticalNormalizedRadius >= warpOuterLimit ||
        scaledPolygonal == 0.0) {
        warpedRadiusOut = ellipticalNormalizedRadius;
        radialPullbackJacobianOut = 1.0;
        return;
    }
    // Exact analytical closed form on the rim plateau [0.65, 1.15] where W(v) == 1 and W'(v) == 0 identically.
    if (ellipticalNormalizedRadius >= 0.65 && ellipticalNormalizedRadius <= 1.15) {
        const double plateauDenominator = std::max(1.0 + 2.0 * scaledPolygonal, 0.25);
        const double candidateRadius = ellipticalNormalizedRadius / std::sqrt(plateauDenominator);
        if (candidateRadius >= 0.65 && candidateRadius <= 1.15) {
            warpedRadiusOut = candidateRadius;
            radialPullbackJacobianOut = 1.0 / plateauDenominator;
            return;
        }
    }

    double initialWindow = 0.0;
    double initialDerivative = 0.0;
    evaluatePolygonalWarpWindow(ellipticalNormalizedRadius, warpOuterLimit, inverseWarpOuterSpan, initialWindow,
                                initialDerivative);
    double warpedRadius =
        ellipticalNormalizedRadius / std::sqrt(std::max(1.0 + 2.0 * initialWindow * scaledPolygonal, 0.25));
    const double radiusSquared = ellipticalNormalizedRadius * ellipticalNormalizedRadius;
    double lastAreaDenominator = 1.0;
    bool converged = false;
    for (int iteration = 0; iteration < 4; ++iteration) {
        double window = 0.0;
        double windowDerivative = 0.0;
        evaluatePolygonalWarpWindow(warpedRadius, warpOuterLimit, inverseWarpOuterSpan, window, windowDerivative);
        const double residual = warpedRadius * warpedRadius * (1.0 + 2.0 * window * scaledPolygonal) - radiusSquared;
        lastAreaDenominator = std::max(1.0 + (2.0 * window + warpedRadius * windowDerivative) * scaledPolygonal, 0.25);
        const double derivative = 2.0 * std::max(warpedRadius, 1.0e-12) * lastAreaDenominator;
        const double step = residual / derivative;
        warpedRadius = std::max(0.0, warpedRadius - step);
        if (std::abs(step) <= 1.0e-15 * std::max(warpedRadius, 1.0)) {
            converged = true;
            break;
        }
    }
    if (!converged) {
        double finalWindow = 0.0;
        double finalWindowDerivative = 0.0;
        evaluatePolygonalWarpWindow(warpedRadius, warpOuterLimit, inverseWarpOuterSpan, finalWindow,
                                    finalWindowDerivative);
        lastAreaDenominator =
            std::max(1.0 + (2.0 * finalWindow + warpedRadius * finalWindowDerivative) * scaledPolygonal, 0.25);
    }
    warpedRadiusOut = warpedRadius;
    radialPullbackJacobianOut = 1.0 / lastAreaDenominator;
}

[[nodiscard]] inline CraterProfileEvaluation evaluateCraterAftermathCoreAtPolar(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double ellipticalNormalizedRadius,
    double cosineAngle, double sineAngle, double surfaceGravityMetersPerSecondSquared, double positiveEjectaVolumeScale,
    bool elevationOnly) noexcept {
    if (!(geometry.rimRadiusMeters > 0.0) || ellipticalNormalizedRadius >= geometry.outerMultiple) {
        return {};
    }

    double degradation = 0.0;
    double freshness = 0.0;
    double effectiveExcavation = 0.0;
    double effectiveRim = 0.0;
    double effectiveUplift = 0.0;
    double complexity = 0.0;
    double peakRingBlend = 0.0;
    double burialFill = 0.0;
    double totalRelief = 0.0;
    double burialExposure = 0.0;
    double topCapFade = 0.0;
    double reliefExposure = 0.0;
    double opticalFreshness = 0.0;
    std::uint64_t craterSeed = 0U;
    std::uint64_t seedSecondary = 0U;
    std::uint64_t seedTertiary = 0U;
    const bool matchesPreparedAftermath =
        geometry.hasPrecomputedAftermath && geometry.preparedBurialFillMeters == crater.burialFillMeters &&
        geometry.preparedDegradationFraction == crater.degradationFraction &&
        geometry.preparedExcavationDepthMeters == crater.excavationDepthMeters &&
        geometry.preparedRimHeightMeters == crater.rimHeightMeters &&
        geometry.preparedCentralUpliftHeightMeters == crater.centralUpliftHeightMeters &&
        geometry.preparedComplexityBlend == crater.complexityBlend &&
        geometry.preparedMorphologySeed == crater.morphologySeed &&
        geometry.preparedGravityMetersPerSecondSquared == surfaceGravityMetersPerSecondSquared;
    if (matchesPreparedAftermath) {
        freshness = geometry.freshness;
        degradation = 1.0 - freshness;
        effectiveExcavation = geometry.effectiveExcavationMeters;
        effectiveRim = geometry.effectiveRimMeters;
        effectiveUplift = geometry.effectiveUpliftMeters;
        complexity = geometry.complexityBlend;
        peakRingBlend = geometry.peakRingBlend;
        burialFill = geometry.burialFillMeters;
        totalRelief = geometry.totalReliefMeters;
        if (!(totalRelief > 0.0) || burialFill >= totalRelief) {
            return {};
        }
        burialExposure = geometry.burialExposure;
        topCapFade = geometry.topCapFade;
        reliefExposure = geometry.reliefExposure;
        opticalFreshness = elevationOnly ? 0.0 : geometry.opticalFreshness;
        craterSeed = geometry.craterAftermathSeed;
        seedSecondary = geometry.secondaryAftermathSeed;
        seedTertiary = geometry.tertiaryAftermathSeed;
    } else {
        degradation = std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0);
        freshness = std::max(1.0 - degradation, 0.0);
        const double obliqueDepthScale =
            geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0;
        effectiveExcavation = static_cast<double>(crater.excavationDepthMeters) * freshness * obliqueDepthScale;
        effectiveRim = static_cast<double>(crater.rimHeightMeters) * freshness * obliqueDepthScale;
        effectiveUplift = static_cast<double>(crater.centralUpliftHeightMeters) * freshness * obliqueDepthScale;
        complexity = std::clamp(static_cast<double>(crater.complexityBlend), 0.0, 1.0);
        peakRingBlend = computePeakRingBlend(2.0 * geometry.rimRadiusMeters, surfaceGravityMetersPerSecondSquared);
        burialFill = std::max(static_cast<double>(crater.burialFillMeters), 0.0);
        totalRelief = effectiveExcavation + effectiveRim;
        if (!(totalRelief > 0.0) || burialFill >= totalRelief) {
            return {};
        }
        burialExposure = std::clamp(1.0 - burialFill / totalRelief, 0.0, 1.0);
        // Unburied relief & boulders scale strictly with tectonic freshness (smoothly vanishing as freshness -> 0) and
        // are flooded physically below by the 2-stage compact smooth-max basin burial law; topCapFade extinguishes any
        // residual >effectiveRim rim peaks smoothly over the final 25% of Stage-2 submergence so burialFill ==
        // totalRelief vanishes with zero jump.
        topCapFade = burialFill > 0.0 ? evaluateQuinticSmoothstep(0.0, std::max(0.25 * effectiveRim, 1.0e-6),
                                                                  totalRelief - burialFill)
                                      : 1.0;
        reliefExposure = freshness * topCapFade;
        opticalFreshness = (elevationOnly || !(freshness > 0.0))
                               ? 0.0
                               : (burialExposure * (freshness >= 1.0 ? 1.0 : std::pow(freshness, 0.65)));
        craterSeed = computeCraterAftermathSeed(crater);
        seedSecondary = advanceDeterministicImpactHash(craterSeed ^ 0x6A09E667F3BCC909ULL);
        seedTertiary = advanceDeterministicImpactHash(seedSecondary ^ 0xBB67AE8584CAA73BULL);
    }

    const double safePositiveScale = std::max(positiveEjectaVolumeScale, 0.0);
    const double scaledEffectiveRim = effectiveRim * safePositiveScale;

    auto harmonics = buildAzimuthalHarmonicBasisUpToSeven(cosineAngle, sineAngle);
    bool harmonicsExtended = false;
    const auto ensureExtendedHarmonics = [&]() noexcept {
        if (!harmonicsExtended) {
            extendAzimuthalHarmonicBasisToThirteen(harmonics);
            harmonicsExtended = true;
        }
    };
    const auto mode = [&](std::size_t order, std::uint64_t bits) noexcept {
        return evaluatePhaseShiftedHarmonic(harmonics.cosines[order], harmonics.sines[order], bits);
    };

    // 1. Area-linear polygonal/scalloped rim planform diffeomorphism (Eppler et al. 1983 modes 3..7, DeRivean
    //    amplitudes). Strictly orthogonal to oblique modes 0..2 so unmultiplied base crater volume stays exact.
    const double warpOuterLimit =
        geometry.warpOuterLimit > 0.0 ? geometry.warpOuterLimit : (0.94 * geometry.outerMultiple);
    const double inverseWarpOuterSpan = geometry.inverseWarpOuterSpan > 0.0
                                            ? geometry.inverseWarpOuterSpan
                                            : (1.0 / std::max(warpOuterLimit - 1.15, 0.45));
    double warpedRadius = ellipticalNormalizedRadius;
    double radialPullbackJacobian = 1.0;
    if (ellipticalNormalizedRadius > 0.05 && ellipticalNormalizedRadius < warpOuterLimit) {
        const double polygonalSum = 0.036 * mode(3U, craterSeed) + 0.042 * mode(4U, craterSeed >> 5U) +
                                    0.030 * mode(5U, craterSeed >> 10U) + 0.020 * mode(6U, craterSeed >> 15U) +
                                    0.014 * mode(7U, craterSeed >> 20U);
        const double warpScale = 0.70 + 0.30 * freshness;
        invertAreaLinearPolygonalWarp(ellipticalNormalizedRadius, warpOuterLimit, inverseWarpOuterSpan,
                                      warpScale * polygonalSum, warpedRadius, radialPullbackJacobian);
        if (warpedRadius >= geometry.outerMultiple) {
            return {};
        }
    }

    // Evaluate unburied base crater directly at (warpedRadius, cosineAngle, sineAngle) without redundant sqrt/divisions
    // or unused radial/angular derivatives.
    const double inverseEjectaSpan = geometry.inverseEjectaSpan > 0.0
                                         ? geometry.inverseEjectaSpan
                                         : (1.0 / std::max(geometry.outerMultiple - 1.0, 1.0e-6));
    const double rawFreshHeight =
        evaluateFreshCraterRawHeightOnly(warpedRadius, effectiveExcavation, effectiveRim, effectiveUplift, complexity,
                                         peakRingBlend, geometry.outerMultiple, inverseEjectaSpan);
    double effectiveEjectaModulation = 1.0;
    if (geometry.isOblique && warpedRadius > obliqueEjectaModulationBlendStart) {
        const double harmonicDelta = geometry.harmonics.dipoleCoefficient * cosineAngle -
                                     geometry.harmonics.quadrupoleCoefficient * harmonics.cosines[2U];
        const double blendWeight =
            evaluateQuinticSmoothstep(obliqueEjectaModulationBlendStart, obliqueEjectaModulationBlendEnd, warpedRadius);
        effectiveEjectaModulation = 1.0 + blendWeight * harmonicDelta;
    }

    CraterProfileEvaluation profile{};
    const double rawBaseHeight = rawFreshHeight * effectiveEjectaModulation;
    const double baseHeight = rawBaseHeight > 0.0 ? (rawBaseHeight * safePositiveScale) : rawBaseHeight;
    if (!elevationOnly) {
        if (rawBaseHeight > 0.0) {
            const double ejectaRamp = evaluateCubicSmoothstep(ejectaThicknessRampStartNormalizedRadius,
                                                              ejectaThicknessRampEndNormalizedRadius, warpedRadius);
            profile.ejectaThicknessMeters = rawBaseHeight * ejectaRamp * freshness * safePositiveScale * burialExposure;
        }
        const double outerFade = evaluateQuinticTaper(std::clamp((warpedRadius - 1.0) * inverseEjectaSpan, 0.0, 1.0));
        const double rimAndEjectaFocus =
            warpedRadius >= 0.78
                ? (evaluateCubicSmoothstep(0.78, 1.0, warpedRadius) * outerFade * effectiveEjectaModulation)
                : 0.0;
        const double upliftFocus =
            effectiveUplift > 0.0 ? (0.55 * (1.0 - evaluateCubicSmoothstep(0.0, 0.45, warpedRadius))) : 0.0;
        profile.brecciaDamageBoost =
            std::clamp(freshness * (0.88 * rimAndEjectaFocus + upliftFocus), 0.0, 0.95) * burialExposure;
        if (warpedRadius < 0.98 && freshness > 0.0) {
            const double innerBand = evaluateCubicSmoothstep(0.35, 0.65, warpedRadius) *
                                     (1.0 - evaluateCubicSmoothstep(0.88, 0.98, warpedRadius));
            const double talusMaturity = freshness * (0.55 + 0.85 * degradation);
            profile.wallTalusFraction = std::clamp(innerBand * talusMaturity, 0.0, 1.0);
            if (profile.wallTalusFraction > 0.0 && burialFill > 0.0) {
                profile.wallTalusFraction *= evaluateCubicSmoothstep(0.05, 0.25, burialExposure);
            }
        }
    }

    // 2. Zero-net-volume perturbations on the unburied crater in (v, theta) space, weighted by radialPullbackJacobian
    //    so their physical (u, theta) area integral vanishes identically while flat complex floors stay undistorted.
    double aftermathPerturbationMeters = 0.0;
    if (warpedRadius > 0.74 && warpedRadius < 1.36 && reliefExposure > 0.0) {
        const double rimBell = warpedRadius < 1.0 ? evaluateQuinticSmoothstep(0.74, 1.0, warpedRadius)
                                                  : evaluateQuinticTaper((warpedRadius - 1.0) * (1.0 / 0.36));
        const double rimCrestHarmonic = 0.075 * mode(2U, seedSecondary) + 0.068 * mode(3U, seedSecondary >> 5U) +
                                        0.064 * mode(4U, seedSecondary >> 10U) +
                                        0.052 * mode(5U, seedSecondary >> 15U) +
                                        0.040 * mode(6U, seedSecondary >> 20U) + 0.028 * mode(7U, seedSecondary >> 25U);
        aftermathPerturbationMeters += scaledEffectiveRim * rimBell * reliefExposure * rimCrestHarmonic;
    }

    if (warpedRadius > 0.05 && warpedRadius < 0.98 && reliefExposure > 0.0) {
        // Place wall slump chutes strictly on the sloped inner wall (shifting outward past Pike's flat complex floor).
        const double wallStart = 0.20 + 0.34 * complexity;
        const double wallPeak = wallStart + 0.24;
        const double wallBell = evaluateQuinticSmoothstep(wallStart, wallPeak, warpedRadius) *
                                (1.0 - evaluateQuinticSmoothstep(0.84, 0.98, warpedRadius));
        if (wallBell > 0.0) {
            ensureExtendedHarmonics();
            const double chuteHarmonic = 0.35 * mode(5U, seedSecondary >> 30U) + 0.28 * mode(7U, seedSecondary >> 35U) +
                                         0.20 * mode(9U, seedSecondary >> 40U) +
                                         0.12 * mode(11U, seedSecondary >> 45U) +
                                         0.08 * mode(13U, seedSecondary >> 48U);
            aftermathPerturbationMeters += 0.072 * totalRelief * wallBell * reliefExposure * chuteHarmonic;
        }
        if (warpedRadius < 0.58) {
            const double floorBell =
                evaluateQuinticSmoothstep(0.05, 0.20, warpedRadius) * evaluateQuinticTaper(warpedRadius * (1.0 / 0.58));
            // Exact arithmetic progression 9, 13, 17 (step 4): replaces 3 libm sin calls with 2 sine/cosine pairs.
            const double angleFour = 4.0 * warpedRadius;
            const double angleNine = 9.0 * warpedRadius;
            const double sineFour = std::sin(angleFour);
            const double cosineFour = std::cos(angleFour);
            const double sineNine = std::sin(angleNine);
            const double cosineNine = std::cos(angleNine);
            const double sineThirteen = sineNine * cosineFour + cosineNine * sineFour;
            const double cosineThirteen = cosineNine * cosineFour - sineNine * sineFour;
            const double sineSeventeen = sineThirteen * cosineFour + cosineThirteen * sineFour;
            const double floorWave = 0.50 * sineNine * mode(2U, seedSecondary >> 50U) +
                                     0.32 * sineThirteen * mode(3U, seedSecondary >> 55U) +
                                     0.18 * sineSeventeen * mode(5U, seedTertiary >> 5U);
            aftermathPerturbationMeters += 0.045 * effectiveExcavation * floorBell * reliefExposure * floorWave;
        }
    }

    // 3. Melosh (1989) Ch. 6 zero-mean radial ejecta ridges, bright pulverized rays, and proximal ejecta hummocks.
    if (warpedRadius > 0.88) {
        ensureExtendedHarmonics();
        const double rayHarmonic = evaluateEjectaRayHarmonicFromBasis(harmonics, seedTertiary);
        const double basePositiveEjecta = std::max(0.0, rawBaseHeight) * safePositiveScale;
        const double apronOuterLimit = warpOuterLimit;
        const double apronEnvelope =
            evaluateQuinticSmoothstep(0.96, 1.14, warpedRadius) *
            evaluateQuinticTaper(std::clamp((warpedRadius - 1.14) / std::max(apronOuterLimit - 1.14, 0.25), 0.0, 1.0));
        if (apronEnvelope > 0.0 && reliefExposure > 0.0) {
            const double ejectaRidgeFactor = apronEnvelope * 0.96 * reliefExposure * rayHarmonic;
            // Exact arithmetic progression 15, 24, 33 (step 9 from 3*v): replaces 3 libm sin calls with 1 sine/cosine.
            const double angleThree = 3.0 * warpedRadius;
            const double sineThree = std::sin(angleThree);
            const double cosineThree = std::cos(angleThree);
            const double sineSix = 2.0 * sineThree * cosineThree;
            const double cosineSix = cosineThree * cosineThree - sineThree * sineThree;
            const double sineNine = sineSix * cosineThree + cosineSix * sineThree;
            const double cosineNine = cosineSix * cosineThree - sineSix * sineThree;
            const double sineFifteen = sineNine * cosineSix + cosineNine * sineSix;
            const double cosineFifteen = cosineNine * cosineSix - sineNine * sineSix;
            const double sineTwentyFour = sineFifteen * cosineNine + cosineFifteen * sineNine;
            const double cosineTwentyFour = cosineFifteen * cosineNine - sineFifteen * sineNine;
            const double sineThirtyThree = sineTwentyFour * cosineNine + cosineTwentyFour * sineNine;
            const double cosineThirtyThree = cosineTwentyFour * cosineNine - sineTwentyFour * sineNine;
            constexpr double cosinePhaseFirst = 0.4535961214255773;   // cos(1.1)
            constexpr double sinePhaseFirst = 0.8912073600614354;     // sin(1.1)
            constexpr double cosinePhaseSecond = -0.7373937155412454; // cos(2.4)
            constexpr double sinePhaseSecond = 0.6754631805511510;    // sin(2.4)
            constexpr double cosinePhaseThird = 0.7648421872844885;   // cos(0.7)
            constexpr double sinePhaseThird = 0.6442176872376910;     // sin(0.7)
            const double sineHummockFirst = sineFifteen * cosinePhaseFirst + cosineFifteen * sinePhaseFirst;
            const double sineHummockSecond = sineTwentyFour * cosinePhaseSecond + cosineTwentyFour * sinePhaseSecond;
            const double sineHummockThird = sineThirtyThree * cosinePhaseThird + cosineThirtyThree * sinePhaseThird;
            const double hummockWave = 0.48 * sineHummockFirst * mode(4U, seedTertiary >> 35U) +
                                       0.32 * sineHummockSecond * mode(7U, seedTertiary >> 40U) +
                                       0.20 * sineHummockThird * mode(10U, seedTertiary >> 45U);
            const double debrisHummockScale =
                0.55 * basePositiveEjecta +
                0.11 * scaledEffectiveRim * std::exp(-1.15 * std::max(warpedRadius - 1.0, 0.0));
            aftermathPerturbationMeters += basePositiveEjecta * ejectaRidgeFactor +
                                           debrisHummockScale * reliefExposure * apronEnvelope * hummockWave;
            if (!elevationOnly) {
                profile.ejectaThicknessMeters =
                    std::max(0.0, profile.ejectaThicknessMeters * (1.0 + ejectaRidgeFactor));
            }
        }

        if (!elevationOnly && opticalFreshness > 0.0) {
            const double positiveRayStrength = std::clamp((rayHarmonic + 0.14) * (1.0 / 0.72), 0.0, 1.0);
            const double rayOuterEnd = 0.96 * geometry.outerMultiple;
            const double rayEnvelope =
                evaluateQuinticSmoothstep(0.88, 1.04, warpedRadius) *
                evaluateQuinticTaper(std::clamp((warpedRadius - 1.04) / std::max(rayOuterEnd - 1.04, 0.25), 0.0, 1.0));
            double obliqueRayModulation = 1.0;
            if (geometry.isOblique) {
                obliqueRayModulation = std::clamp(1.0 + geometry.harmonics.dipoleCoefficient * cosineAngle -
                                                      geometry.harmonics.quadrupoleCoefficient * harmonics.cosines[2U],
                                                  0.05, 1.85);
            }
            const double squareRootRay = std::sqrt(positiveRayStrength);
            const double fourthRootRay = std::sqrt(squareRootRay);
            const double rayPower = positiveRayStrength * squareRootRay * fourthRootRay;
            profile.ejectaRayIntensity =
                std::clamp(opticalFreshness * rayEnvelope * obliqueRayModulation * (0.22 + 0.78 * rayPower), 0.0, 1.0);
        }
    }

    // 4. Bart & Melosh (2007, 2010) strewn angular boulders + Melosh (1989) Ch. 6 cell-constant outer secondary pits.
    const double secondaryOuterLimit = 0.95 * geometry.outerMultiple;
    const double maximumPolarRadius = std::max(2.58, secondaryOuterLimit);
    if (reliefExposure > 0.0 && ((warpedRadius >= 0.16 && warpedRadius < 0.72) ||
                                 (warpedRadius >= 0.88 && warpedRadius < maximumPolarRadius))) {
        constexpr double twoPi = 2.0 * std::numbers::pi;
        constexpr double inverseTwoPi = 1.0 / twoPi;
        const double azimuthRadians = std::atan2(sineAngle, cosineAngle);
        const double wrappedAzimuth = azimuthRadians < 0.0 ? (azimuthRadians + twoPi) : azimuthRadians;
        const double normalizedAzimuthUnit = wrappedAzimuth * inverseTwoPi;
        const double maximumBoulderDiameterMeters =
            geometry.maximumBoulderDiameterMeters > 0.0
                ? geometry.maximumBoulderDiameterMeters
                : std::min(ejectedBoulderMaximumDiameterCoefficient *
                               std::pow(2.0 * geometry.rimRadiusMeters, 2.0 / 3.0),
                           ejectedBoulderMaximumRimRadiusFraction * geometry.rimRadiusMeters);

        PolarAftermathLayerRequest layerRequest{
            .craterSeed = craterSeed,
            .raySeed = seedTertiary,
            .normalizedRadius = warpedRadius,
            .azimuthRadians = azimuthRadians,
            .normalizedAzimuthUnit = normalizedAzimuthUnit,
            .rimRadiusMeters = geometry.rimRadiusMeters,
            .inverseRimRadiusMeters = geometry.inverseRimRadiusMeters > 0.0 ? geometry.inverseRimRadiusMeters
                                                                            : (1.0 / geometry.rimRadiusMeters),
            .effectiveRimMeters = scaledEffectiveRim > 0.0 ? scaledEffectiveRim : effectiveRim,
            .reliefExposure = reliefExposure,
            .maximumBoulderDiameterMeters = maximumBoulderDiameterMeters,
        };
        const auto accumulateLayer = [&](const PolarAftermathLayerContribution& layer) noexcept {
            aftermathPerturbationMeters += layer.elevationDeltaMeters;
            if (!elevationOnly) {
                profile.boulderCoverage = std::max(profile.boulderCoverage, layer.boulderCoverage);
                profile.brecciaDamageBoost = std::max(profile.brecciaDamageBoost, layer.brecciaBoost);
            }
        };

        if (warpedRadius >= 0.16 && warpedRadius < 0.72) {
            static const auto floorBoulderTable = buildPolarAftermathLayerTable<3U>(0.16, 0.72, 0.52, 0.42);
            layerRequest.layerSalt = 0x243F6A8885A308D3ULL;
            layerRequest.minimumNormalizedRadius = 0.16;
            layerRequest.maximumNormalizedRadius = 0.72;
            layerRequest.sizeScale = 0.68;
            layerRequest.isSecondaryPit = false;
            accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, floorBoulderTable));
        }
        if (warpedRadius >= 0.90 && warpedRadius < 2.58) {
            static const auto coarseBoulderTable = buildPolarAftermathLayerTable<6U>(0.90, 2.58, 0.78, 0.26);
            layerRequest.layerSalt = 0x13198A2E03707344ULL;
            layerRequest.minimumNormalizedRadius = 0.90;
            layerRequest.maximumNormalizedRadius = 2.58;
            layerRequest.sizeScale = 1.0;
            layerRequest.isSecondaryPit = false;
            accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, coarseBoulderTable));
        }
        if (warpedRadius >= 0.88 && warpedRadius < 2.24) {
            static const auto mediumBoulderTable = buildPolarAftermathLayerTable<10U>(0.88, 2.24, 0.68, 0.24);
            layerRequest.layerSalt = 0xA4093822299F31D0ULL;
            layerRequest.minimumNormalizedRadius = 0.88;
            layerRequest.maximumNormalizedRadius = 2.24;
            layerRequest.sizeScale = 0.62;
            layerRequest.isSecondaryPit = false;
            accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, mediumBoulderTable));
        }
        if (warpedRadius >= 1.32 && warpedRadius < secondaryOuterLimit) {
            layerRequest.layerSalt = 0x082EFA98EC4E6C89ULL;
            layerRequest.minimumNormalizedRadius = 1.32;
            layerRequest.maximumNormalizedRadius = secondaryOuterLimit;
            layerRequest.radialRingCount = 5U;
            layerRequest.innerOccupancy = 0.58;
            layerRequest.outerOccupancy = 0.30;
            layerRequest.sizeScale = 1.0;
            layerRequest.isSecondaryPit = true;
            if (geometry.outerMultiple == simpleEjectaOuterRadiusMultiple) {
                static const auto simpleSecondaryPitTable =
                    buildPolarAftermathLayerTable<5U>(1.32, 0.95 * simpleEjectaOuterRadiusMultiple, 0.58, 0.30);
                accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, simpleSecondaryPitTable));
            } else {
                accumulateLayer(evaluatePolarAftermathLayer(layerRequest));
            }
        }
    }

    // 5. Physically consistent 2-stage compact smooth-max basin flooding over the complete rough crater morphology:
    //    Stage 1 fills interior depressions below floodedFloorElevation without dipping below the flood surface;
    //    Stage 2 submerges the rim and ejecta cleanly below excessSheetAboveDatum. Tiny [0, min(0.005*H, 0.25 m)]
    //    release ramps keep negative troughs/secondary pits C^2 continuous across burialFill = 0+ and
    //    burialFill = effectiveExcavation+ while locking exact flooding for all burialFill >= 0.25 m.
    const double unburiedHeight = baseHeight + aftermathPerturbationMeters * radialPullbackJacobian;
    double finalHeight = unburiedHeight;
    double combinedOpticalMask = 1.0;
    if (burialFill > 0.0) {
        const double baseFilletScale = 0.025 * totalRelief;
        const double floodedFloorElevation = std::min(0.0, -effectiveExcavation + burialFill);
        const double excessSheetAboveDatum = std::max(0.0, burialFill - effectiveExcavation);

        double filledHeight = unburiedHeight;
        double stageOneOpticalMask = 1.0;
        double stageOneRelease = 0.0;
        double activeFloorFillet = 0.0;
        if (warpedRadius < 1.0) {
            activeFloorFillet =
                std::min({baseFilletScale, 0.35 * burialFill, std::max(0.25 * scaledEffectiveRim, 0.0)});
            double rawFilledHeight = unburiedHeight;
            double unusedDerivative = 1.0;
            evaluateCompactSmoothMaximum(unburiedHeight, 1.0, floodedFloorElevation, activeFloorFillet, rawFilledHeight,
                                         unusedDerivative);
            stageOneRelease = evaluateQuinticSmoothstep(
                0.0, std::max(std::min(0.005 * effectiveExcavation, 0.25), 1.0e-6), burialFill);
            filledHeight = unburiedHeight + stageOneRelease * (rawFilledHeight - unburiedHeight);
            stageOneOpticalMask =
                1.0 - stageOneRelease * (1.0 - evaluateQuinticSmoothstep(0.0, std::max(activeFloorFillet, 1.0e-6),
                                                                         unburiedHeight - floodedFloorElevation));
        }

        double stageTwoOpticalMask = 1.0;
        double stageTwoRelease = 0.0;
        double activeSubmergenceFillet = activeFloorFillet;
        if (excessSheetAboveDatum > 0.0) {
            const double remainingProtrusion = std::max(0.0, effectiveRim - excessSheetAboveDatum);
            activeSubmergenceFillet =
                std::min({baseFilletScale, 0.35 * excessSheetAboveDatum, 0.45 * remainingProtrusion});
            double rawStageTwoHeight = 0.0;
            double unusedDerivative = 1.0;
            evaluateCompactSmoothMaximum(filledHeight - excessSheetAboveDatum, 1.0, 0.0, activeSubmergenceFillet,
                                         rawStageTwoHeight, unusedDerivative);
            stageTwoRelease = evaluateQuinticSmoothstep(0.0, std::max(std::min(0.005 * effectiveRim, 0.25), 1.0e-6),
                                                        excessSheetAboveDatum);
            const double continuousPreSubmergence =
                std::max(filledHeight - excessSheetAboveDatum, std::min(filledHeight, 0.0));
            finalHeight = continuousPreSubmergence + stageTwoRelease * (rawStageTwoHeight - continuousPreSubmergence);
            stageTwoOpticalMask =
                1.0 - stageTwoRelease * (1.0 - evaluateQuinticSmoothstep(0.0, std::max(activeSubmergenceFillet, 1.0e-6),
                                                                         finalHeight));
        } else {
            finalHeight = filledHeight;
        }

        if (warpedRadius < 1.0) {
            const double interiorContainment = evaluateQuinticTaper((warpedRadius - 0.94) / (0.998 - 0.94));
            const double floodSurfaceElevation = -effectiveExcavation + burialFill;
            const double activeShorelineFillet =
                activeFloorFillet + stageTwoRelease * (activeSubmergenceFillet - activeFloorFillet);
            profile.interiorFlood = InteriorCraterFloodConstraint{
                .interiorFloodWeight = stageOneRelease * interiorContainment * topCapFade,
                .floodHeadAboveUnburiedMeters = floodSurfaceElevation - unburiedHeight,
                .shorelineFilletMeters = activeShorelineFillet,
                .craterBurialDepthMeters = burialFill,
            };
        }

        combinedOpticalMask = stageOneOpticalMask * stageTwoOpticalMask;
        if (!elevationOnly) {
            profile.boulderCoverage *= combinedOpticalMask;
            profile.brecciaDamageBoost *= combinedOpticalMask;
            profile.wallTalusFraction *= combinedOpticalMask;
            profile.ejectaRayIntensity *= combinedOpticalMask;
            profile.ejectaThicknessMeters *= combinedOpticalMask;
        }
    }

    profile.elevationDeltaMeters = finalHeight;
    profile.excavationDepthMeters = std::max(0.0, -finalHeight);
    profile.exposedOpticalExcavationDepthMeters = profile.excavationDepthMeters * combinedOpticalMask;
    return profile;
}

[[nodiscard]] inline CraterProfileEvaluation evaluateCraterAftermathCore(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters, double surfaceGravityMetersPerSecondSquared, double positiveEjectaVolumeScale,
    bool elevationOnly) noexcept {
    if (!(geometry.rimRadiusMeters > 0.0) || !(geometry.semiMajorAxisMeters > 0.0) ||
        !(geometry.semiMinorAxisMeters > 0.0)) {
        return {};
    }

    const double inverseSemiMajor = geometry.inverseSemiMajorAxisMeters > 0.0 ? geometry.inverseSemiMajorAxisMeters
                                                                              : (1.0 / geometry.semiMajorAxisMeters);
    const double inverseSemiMinor = geometry.inverseSemiMinorAxisMeters > 0.0 ? geometry.inverseSemiMinorAxisMeters
                                                                              : (1.0 / geometry.semiMinorAxisMeters);
    const double normalizedAlong = downrangeMeters * inverseSemiMajor;
    const double normalizedCross = crossrangeMeters * inverseSemiMinor;
    const double ellipticalNormalizedRadius =
        std::sqrt(normalizedAlong * normalizedAlong + normalizedCross * normalizedCross);
    if (ellipticalNormalizedRadius >= geometry.outerMultiple) {
        return {};
    }

    double cosineAngle = 1.0;
    double sineAngle = 0.0;
    if (ellipticalNormalizedRadius > 1.0e-12) {
        const double inverseRadius = 1.0 / ellipticalNormalizedRadius;
        cosineAngle = normalizedAlong * inverseRadius;
        sineAngle = normalizedCross * inverseRadius;
    }
    return evaluateCraterAftermathCoreAtPolar(crater, geometry, ellipticalNormalizedRadius, cosineAngle, sineAngle,
                                              surfaceGravityMetersPerSecondSquared, positiveEjectaVolumeScale,
                                              elevationOnly);
}

} // namespace detail

// Evaluates volume-conserving physical crater aftermath morphology on top of the smooth analytical profile.
// Unmultiplied base crater height on the area-linear map u^2 = v^2 (1 + 2 W(v) P(theta)) preserves flat complex floors
// and exact 2D displaced volumes; zero-net-volume aftermath perturbations carry pullback-Jacobian weighting, 2-stage
// smooth-max flooding submerges the rough crater consistently, and central-difference slopes match the full surface.
[[nodiscard]] inline CraterProfileEvaluation evaluateCraterAftermathProfileWithGeometry(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    double positiveEjectaVolumeScale = 1.0, bool computeTangentSlopes = true, bool elevationOnly = false) noexcept {
    CraterProfileEvaluation profile = detail::evaluateCraterAftermathCore(
        crater, geometry, downrangeMeters, crossrangeMeters, surfaceGravityMetersPerSecondSquared,
        positiveEjectaVolumeScale, elevationOnly);
    if (!computeTangentSlopes ||
        (!elevationOnly && profile.elevationDeltaMeters == 0.0 && profile.brecciaDamageBoost == 0.0 &&
         profile.wallTalusFraction == 0.0 && profile.ejectaThicknessMeters == 0.0 &&
         profile.ejectaRayIntensity == 0.0 && profile.boulderCoverage == 0.0)) {
        profile.downrangeSlopeMetersPerMeter = 0.0;
        profile.crossrangeSlopeMetersPerMeter = 0.0;
        profile.radialSlopeMetersPerMeter = 0.0;
        return profile;
    }

    const double finiteDifferenceStepMeters = std::clamp(1.0e-4 * geometry.rimRadiusMeters, 1.0e-3, 0.05);
    const double inverseTwoSteps = 0.5 / finiteDifferenceStepMeters;
    const double elevationPlusAlong =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters + finiteDifferenceStepMeters,
                                            crossrangeMeters, surfaceGravityMetersPerSecondSquared,
                                            positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;
    const double elevationMinusAlong =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters - finiteDifferenceStepMeters,
                                            crossrangeMeters, surfaceGravityMetersPerSecondSquared,
                                            positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;
    const double elevationPlusCross =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters,
                                            crossrangeMeters + finiteDifferenceStepMeters,
                                            surfaceGravityMetersPerSecondSquared, positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;
    const double elevationMinusCross =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters,
                                            crossrangeMeters - finiteDifferenceStepMeters,
                                            surfaceGravityMetersPerSecondSquared, positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;

    profile.downrangeSlopeMetersPerMeter = (elevationPlusAlong - elevationMinusAlong) * inverseTwoSteps;
    profile.crossrangeSlopeMetersPerMeter = (elevationPlusCross - elevationMinusCross) * inverseTwoSteps;
    const double physicalRadialDistance = std::hypot(downrangeMeters, crossrangeMeters);
    if (physicalRadialDistance > 1.0e-12) {
        profile.radialSlopeMetersPerMeter = (downrangeMeters * profile.downrangeSlopeMetersPerMeter +
                                             crossrangeMeters * profile.crossrangeSlopeMetersPerMeter) /
                                            physicalRadialDistance;
    } else {
        profile.radialSlopeMetersPerMeter = 0.0;
    }
    return profile;
}

} // namespace derivean::simulation::crustalImpacts
