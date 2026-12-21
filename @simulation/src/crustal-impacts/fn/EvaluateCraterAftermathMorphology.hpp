// Cohesive crater aftermath morphology evaluator (~440 lines): applies an exact area-linear polygonal rim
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

namespace derivean::simulation::crustalImpacts {
namespace detail {

inline void evaluatePolygonalWarpWindow(double warpedRadius, double outerMultiple, double& windowOut,
                                        double& derivativeOut) noexcept {
    const double warpOuterLimit = 0.94 * outerMultiple;
    const double warpOuterSpan = std::max(warpOuterLimit - 1.15, 0.45);
    double innerDerivative = 0.0;
    double outerTaperDerivative = 0.0;
    const double innerWindow = evaluateQuinticSmoothstep(0.05, 0.65, warpedRadius, &innerDerivative);
    const double outerFraction = (warpedRadius - 1.15) / warpOuterSpan;
    const double outerWindow = evaluateQuinticTaper(outerFraction, &outerTaperDerivative);
    const double outerDerivative = outerTaperDerivative / warpOuterSpan;
    windowOut = innerWindow * outerWindow;
    derivativeOut = innerDerivative * outerWindow + innerWindow * outerDerivative;
}

// Inverts the exact area-linear forward radial map u^2 = v^2 * (1 + 2 * W(v) * P(theta)) for v >= 0 and returns
// its exact 2D polar Jacobian J(u, theta) = (v/u) * (dv/du) = 1 / (1 + (2 * W(v) + v * W'(v)) * P(theta)).
// Because u du = (1 + (2 W + v W') P(theta)) v dv is strictly linear in P(theta) (modes 3..7, orthogonal to oblique
// modes 0..2), evaluating unmultiplied base crater height h(v, theta) preserves exact flat complex floors AND exact
// 2D displaced bowl/rim volumes to machine precision without amplifying crater depth.
inline void invertAreaLinearPolygonalWarp(double ellipticalNormalizedRadius, double outerMultiple,
                                          double scaledPolygonal, double& warpedRadiusOut,
                                          double& radialPullbackJacobianOut) noexcept {
    if (!(ellipticalNormalizedRadius > 1.0e-12) || scaledPolygonal == 0.0) {
        warpedRadiusOut = ellipticalNormalizedRadius;
        radialPullbackJacobianOut = 1.0;
        return;
    }
    double initialWindow = 0.0;
    double initialDerivative = 0.0;
    evaluatePolygonalWarpWindow(ellipticalNormalizedRadius, outerMultiple, initialWindow, initialDerivative);
    double warpedRadius =
        ellipticalNormalizedRadius / std::sqrt(std::max(1.0 + 2.0 * initialWindow * scaledPolygonal, 0.25));
    const double radiusSquared = ellipticalNormalizedRadius * ellipticalNormalizedRadius;
    for (int iteration = 0; iteration < 4; ++iteration) {
        double window = 0.0;
        double windowDerivative = 0.0;
        evaluatePolygonalWarpWindow(warpedRadius, outerMultiple, window, windowDerivative);
        const double residual = warpedRadius * warpedRadius * (1.0 + 2.0 * window * scaledPolygonal) - radiusSquared;
        const double areaDenominator =
            std::max(1.0 + (2.0 * window + warpedRadius * windowDerivative) * scaledPolygonal, 0.25);
        const double derivative = 2.0 * std::max(warpedRadius, 1.0e-12) * areaDenominator;
        warpedRadius = std::max(0.0, warpedRadius - residual / derivative);
    }
    double finalWindow = 0.0;
    double finalWindowDerivative = 0.0;
    evaluatePolygonalWarpWindow(warpedRadius, outerMultiple, finalWindow, finalWindowDerivative);
    const double finalDenominator =
        std::max(1.0 + (2.0 * finalWindow + warpedRadius * finalWindowDerivative) * scaledPolygonal, 0.25);
    warpedRadiusOut = warpedRadius;
    radialPullbackJacobianOut = 1.0 / finalDenominator;
}

[[nodiscard]] inline CraterProfileEvaluation evaluateCraterAftermathCore(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters, double surfaceGravityMetersPerSecondSquared, double positiveEjectaVolumeScale,
    bool elevationOnly) noexcept {
    if (!(geometry.rimRadiusMeters > 0.0) || !(geometry.semiMajorAxisMeters > 0.0) ||
        !(geometry.semiMinorAxisMeters > 0.0)) {
        return {};
    }

    const double normalizedAlong = downrangeMeters / geometry.semiMajorAxisMeters;
    const double normalizedCross = crossrangeMeters / geometry.semiMinorAxisMeters;
    const double ellipticalNormalizedRadius = std::hypot(normalizedAlong, normalizedCross);
    if (ellipticalNormalizedRadius >= geometry.outerMultiple) {
        return {};
    }

    const double degradation = std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0);
    const double freshness = std::max(1.0 - degradation, 0.0);
    const double obliqueDepthScale =
        geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0;
    const double effectiveExcavation =
        static_cast<double>(crater.excavationDepthMeters) * freshness * obliqueDepthScale;
    const double effectiveRim = static_cast<double>(crater.rimHeightMeters) * freshness * obliqueDepthScale;
    const double burialFill = std::max(static_cast<double>(crater.burialFillMeters), 0.0);
    const double totalRelief = effectiveExcavation + effectiveRim;
    if (!(totalRelief > 0.0) || burialFill >= totalRelief) {
        return {};
    }

    const double safePositiveScale = std::max(positiveEjectaVolumeScale, 0.0);
    const double scaledEffectiveRim = effectiveRim * safePositiveScale;
    const double burialExposure = std::clamp(1.0 - burialFill / totalRelief, 0.0, 1.0);
    // Unburied relief & boulders scale strictly with tectonic freshness (smoothly vanishing as freshness -> 0) and
    // are flooded physically below by the 2-stage compact smooth-max basin burial law; topCapFade extinguishes any
    // residual >effectiveRim rim peaks smoothly over the final 25% of Stage-2 submergence so burialFill == totalRelief
    // vanishes with zero jump.
    const double topCapFade = burialFill > 0.0 ? evaluateQuinticSmoothstep(0.0, std::max(0.25 * effectiveRim, 1.0e-6),
                                                                           totalRelief - burialFill)
                                               : 1.0;
    const double reliefExposure = freshness * topCapFade;
    const double opticalFreshness = elevationOnly ? 0.0 : (burialExposure * std::pow(freshness, 0.65));
    const std::uint64_t craterSeed = computeCraterAftermathSeed(crater);
    const std::uint64_t seedSecondary = advanceDeterministicImpactHash(craterSeed ^ 0x6A09E667F3BCC909ULL);
    const std::uint64_t seedTertiary = advanceDeterministicImpactHash(seedSecondary ^ 0xBB67AE8584CAA73BULL);

    double cosineAngle = 1.0;
    double sineAngle = 0.0;
    if (ellipticalNormalizedRadius > 1.0e-12) {
        const double inverseRadius = 1.0 / ellipticalNormalizedRadius;
        cosineAngle = normalizedAlong * inverseRadius;
        sineAngle = normalizedCross * inverseRadius;
    }
    const auto harmonics = buildAzimuthalHarmonicBasis(cosineAngle, sineAngle);
    const auto mode = [&](std::size_t order, std::uint64_t bits) noexcept {
        return evaluatePhaseShiftedHarmonic(harmonics.cosines[order], harmonics.sines[order], bits);
    };

    // 1. Area-linear polygonal/scalloped rim planform diffeomorphism (Eppler et al. 1983 modes 3..7, DeRivean
    //    amplitudes). Strictly orthogonal to oblique modes 0..2 so unmultiplied base crater volume stays exact.
    const double polygonalSum = 0.036 * mode(3U, craterSeed) + 0.042 * mode(4U, craterSeed >> 5U) +
                                0.030 * mode(5U, craterSeed >> 10U) + 0.020 * mode(6U, craterSeed >> 15U) +
                                0.014 * mode(7U, craterSeed >> 20U);
    const double warpScale = 0.70 + 0.30 * freshness;
    const double scaledPolygonal = warpScale * polygonalSum;
    double warpedRadius = ellipticalNormalizedRadius;
    double radialPullbackJacobian = 1.0;
    invertAreaLinearPolygonalWarp(ellipticalNormalizedRadius, geometry.outerMultiple, scaledPolygonal, warpedRadius,
                                  radialPullbackJacobian);
    if (warpedRadius >= geometry.outerMultiple) {
        return {};
    }

    const double radialScaleRatio =
        ellipticalNormalizedRadius > 1.0e-12 ? (warpedRadius / ellipticalNormalizedRadius) : 1.0;
    ImpactCraterRecord unburiedCrater = crater;
    unburiedCrater.burialFillMeters = 0.0F;
    CraterProfileEvaluation profile = evaluateObliqueImpactCraterProfileWithGeometry(
        unburiedCrater, geometry, downrangeMeters * radialScaleRatio, crossrangeMeters * radialScaleRatio,
        surfaceGravityMetersPerSecondSquared);

    // Apply live positive-ejecta scaling unconditionally to BOTH analytical rim height and ejecta thickness BEFORE
    // adding zero-net-volume aftermath perturbations (zero 0.96 R optical cliff; exact -V_bowl + s*V_rim conservation).
    const double rawBaseHeight = profile.elevationDeltaMeters;
    const double baseHeight = rawBaseHeight > 0.0 ? (rawBaseHeight * safePositiveScale) : rawBaseHeight;
    profile.ejectaThicknessMeters *= safePositiveScale * burialExposure;
    profile.brecciaDamageBoost *= burialExposure;
    if (!elevationOnly && profile.wallTalusFraction > 0.0 && burialFill > 0.0) {
        profile.wallTalusFraction *= evaluateCubicSmoothstep(0.05, 0.25, burialExposure);
    }

    // 2. Zero-net-volume perturbations on the unburied crater in (v, theta) space, weighted by radialPullbackJacobian
    //    so their physical (u, theta) area integral vanishes identically while flat complex floors stay undistorted.
    double aftermathPerturbationMeters = 0.0;
    if (warpedRadius > 0.74 && warpedRadius < 1.36 && reliefExposure > 0.0) {
        const double rimBell = warpedRadius < 1.0 ? evaluateQuinticSmoothstep(0.74, 1.0, warpedRadius)
                                                  : evaluateQuinticTaper((warpedRadius - 1.0) / 0.36);
        const double rimCrestHarmonic = 0.075 * mode(2U, seedSecondary) + 0.068 * mode(3U, seedSecondary >> 5U) +
                                        0.064 * mode(4U, seedSecondary >> 10U) +
                                        0.052 * mode(5U, seedSecondary >> 15U) +
                                        0.040 * mode(6U, seedSecondary >> 20U) + 0.028 * mode(7U, seedSecondary >> 25U);
        aftermathPerturbationMeters += scaledEffectiveRim * rimBell * reliefExposure * rimCrestHarmonic;
    }

    if (warpedRadius > 0.05 && warpedRadius < 0.98 && reliefExposure > 0.0) {
        // Place wall slump chutes strictly on the sloped inner wall (shifting outward past Pike's flat complex floor).
        const double complexity = std::clamp(static_cast<double>(crater.complexityBlend), 0.0, 1.0);
        const double wallStart = 0.20 + 0.34 * complexity;
        const double wallPeak = wallStart + 0.24;
        const double wallBell = evaluateQuinticSmoothstep(wallStart, wallPeak, warpedRadius) *
                                (1.0 - evaluateQuinticSmoothstep(0.84, 0.98, warpedRadius));
        if (wallBell > 0.0) {
            const double chuteHarmonic = 0.35 * mode(5U, seedSecondary >> 30U) + 0.28 * mode(7U, seedSecondary >> 35U) +
                                         0.20 * mode(9U, seedSecondary >> 40U) +
                                         0.12 * mode(11U, seedSecondary >> 45U) +
                                         0.08 * mode(13U, seedSecondary >> 48U);
            aftermathPerturbationMeters += 0.072 * totalRelief * wallBell * reliefExposure * chuteHarmonic;
        }
        if (warpedRadius < 0.58) {
            const double floorBell =
                evaluateQuinticSmoothstep(0.05, 0.20, warpedRadius) * evaluateQuinticTaper(warpedRadius / 0.58);
            const double floorWave = 0.50 * std::sin(9.0 * warpedRadius) * mode(2U, seedSecondary >> 50U) +
                                     0.32 * std::sin(13.0 * warpedRadius) * mode(3U, seedSecondary >> 55U) +
                                     0.18 * std::sin(17.0 * warpedRadius) * mode(5U, seedTertiary >> 5U);
            aftermathPerturbationMeters += 0.045 * effectiveExcavation * floorBell * reliefExposure * floorWave;
        }
    }

    // 3. Melosh (1989) Ch. 6 zero-mean radial ejecta ridges, bright pulverized rays, and proximal ejecta hummocks.
    if (warpedRadius > 0.88) {
        const double rayHarmonic = evaluateEjectaRayHarmonicFromBasis(harmonics, seedTertiary);
        const double basePositiveEjecta = std::max(0.0, rawBaseHeight) * safePositiveScale;
        const double apronOuterLimit = 0.94 * geometry.outerMultiple;
        const double apronEnvelope =
            evaluateQuinticSmoothstep(0.96, 1.14, warpedRadius) *
            evaluateQuinticTaper(std::clamp((warpedRadius - 1.14) / std::max(apronOuterLimit - 1.14, 0.25), 0.0, 1.0));
        if (apronEnvelope > 0.0 && reliefExposure > 0.0) {
            const double ejectaRidgeFactor = apronEnvelope * 0.96 * reliefExposure * rayHarmonic;
            const double hummockWave = 0.48 * std::sin(15.0 * warpedRadius + 1.1) * mode(4U, seedTertiary >> 35U) +
                                       0.32 * std::sin(24.0 * warpedRadius + 2.4) * mode(7U, seedTertiary >> 40U) +
                                       0.20 * std::sin(33.0 * warpedRadius + 0.7) * mode(10U, seedTertiary >> 45U);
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
            const double positiveRayStrength = std::clamp((rayHarmonic + 0.14) / 0.72, 0.0, 1.0);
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
            profile.ejectaRayIntensity = std::clamp(opticalFreshness * rayEnvelope * obliqueRayModulation *
                                                        (0.22 + 0.78 * std::pow(positiveRayStrength, 1.75)),
                                                    0.0, 1.0);
        }
    }

    // 4. Bart & Melosh (2007, 2010) strewn angular boulders + Melosh (1989) Ch. 6 cell-constant outer secondary pits.
    if (reliefExposure > 0.0 && ((warpedRadius >= 0.16 && warpedRadius < 0.72) || warpedRadius >= 0.88)) {
        const double azimuthRadians = std::atan2(sineAngle, cosineAngle);
        const double maximumBoulderDiameterMeters =
            std::min(ejectedBoulderMaximumDiameterCoefficient * std::pow(2.0 * geometry.rimRadiusMeters, 2.0 / 3.0),
                     ejectedBoulderMaximumRimRadiusFraction * geometry.rimRadiusMeters);

        PolarAftermathLayerRequest layerRequest{
            .craterSeed = craterSeed,
            .raySeed = seedTertiary,
            .normalizedRadius = warpedRadius,
            .azimuthRadians = azimuthRadians,
            .rimRadiusMeters = geometry.rimRadiusMeters,
            .effectiveRimMeters = scaledEffectiveRim > 0.0 ? scaledEffectiveRim : effectiveRim,
            .reliefExposure = reliefExposure,
            .maximumBoulderDiameterMeters = maximumBoulderDiameterMeters,
        };
        const auto runLayer = [&](std::uint64_t salt, double minimumRadius, double maximumRadius, std::uint32_t rings,
                                  double innerOccupancy, double outerOccupancy, double sizeScale,
                                  bool secondaryPit) noexcept {
            layerRequest.layerSalt = salt;
            layerRequest.minimumNormalizedRadius = minimumRadius;
            layerRequest.maximumNormalizedRadius = maximumRadius;
            layerRequest.radialRingCount = rings;
            layerRequest.innerOccupancy = innerOccupancy;
            layerRequest.outerOccupancy = outerOccupancy;
            layerRequest.sizeScale = sizeScale;
            layerRequest.isSecondaryPit = secondaryPit;
            const auto layer = evaluatePolarAftermathLayer(layerRequest);
            aftermathPerturbationMeters += layer.elevationDeltaMeters;
            if (!elevationOnly) {
                profile.boulderCoverage = std::max(profile.boulderCoverage, layer.boulderCoverage);
                profile.brecciaDamageBoost = std::max(profile.brecciaDamageBoost, layer.brecciaBoost);
            }
        };

        if (warpedRadius >= 0.16 && warpedRadius < 0.72) {
            runLayer(0x243F6A8885A308D3ULL, 0.16, 0.72, 3U, 0.52, 0.42, 0.68, false);
        }
        if (warpedRadius >= 0.90 && warpedRadius < 2.58) {
            runLayer(0x13198A2E03707344ULL, 0.90, 2.58, 6U, 0.78, 0.26, 1.0, false);
        }
        if (warpedRadius >= 0.88 && warpedRadius < 2.24) {
            runLayer(0xA4093822299F31D0ULL, 0.88, 2.24, 10U, 0.68, 0.24, 0.62, false);
        }
        const double secondaryOuterLimit = 0.95 * geometry.outerMultiple;
        if (warpedRadius >= 1.32 && warpedRadius < secondaryOuterLimit) {
            runLayer(0x082EFA98EC4E6C89ULL, 1.32, secondaryOuterLimit, 5U, 0.58, 0.30, 1.0, true);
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

} // namespace detail

// Evaluates volume-conserving physical crater aftermath morphology on top of the smooth analytical profile.
// Unmultiplied base crater height on the area-linear map u^2 = v^2 (1 + 2 W(v) P(theta)) preserves flat complex floors
// and exact 2D displaced volumes; zero-net-volume aftermath perturbations carry pullback-Jacobian weighting, 2-stage
// smooth-max flooding submerges the rough crater consistently, and central-difference slopes match the full surface.
[[nodiscard]] inline CraterProfileEvaluation evaluateCraterAftermathProfileWithGeometry(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    double positiveEjectaVolumeScale = 1.0, bool computeTangentSlopes = true) noexcept {
    CraterProfileEvaluation profile =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters, crossrangeMeters,
                                            surfaceGravityMetersPerSecondSquared, positiveEjectaVolumeScale, false);
    if (!computeTangentSlopes ||
        (profile.elevationDeltaMeters == 0.0 && profile.brecciaDamageBoost == 0.0 && profile.wallTalusFraction == 0.0 &&
         profile.ejectaThicknessMeters == 0.0 && profile.ejectaRayIntensity == 0.0 && profile.boulderCoverage == 0.0)) {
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
