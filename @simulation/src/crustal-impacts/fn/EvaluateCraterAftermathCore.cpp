#include "crustal-impacts/fn/CraterAftermathInternal.hpp"
#include "crustal-impacts/fn/EvaluateCraterAftermathMorphology.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts::detail {

CraterAftermathState resolveCraterAftermathState(const ImpactCraterRecord& crater,
                                                 const PreparedObliqueCraterGeometry& geometry,
                                                 double surfaceGravityMetersPerSecondSquared,
                                                 bool elevationOnly) noexcept {
    CraterAftermathState state{};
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
        state.freshnessFraction = geometry.freshness;
        state.degradationFraction = 1.0 - state.freshnessFraction;
        state.effectiveExcavationMeters = geometry.effectiveExcavationMeters;
        state.effectiveRimMeters = geometry.effectiveRimMeters;
        state.effectiveUpliftMeters = geometry.effectiveUpliftMeters;
        state.complexityBlendFraction = geometry.complexityBlend;
        state.peakRingBlendFraction = geometry.peakRingBlend;
        state.burialFillMeters = geometry.burialFillMeters;
        state.totalReliefMeters = geometry.totalReliefMeters;
        if (!(state.totalReliefMeters > 0.0) || state.burialFillMeters >= state.totalReliefMeters) {
            return state;
        }
        state.burialExposureFraction = geometry.burialExposure;
        state.topCapFadeFraction = geometry.topCapFade;
        state.reliefExposureFraction = geometry.reliefExposure;
        state.opticalFreshnessFraction = elevationOnly ? 0.0 : geometry.opticalFreshness;
        state.craterAftermathSeed = geometry.craterAftermathSeed;
        state.secondaryAftermathSeed = geometry.secondaryAftermathSeed;
        state.tertiaryAftermathSeed = geometry.tertiaryAftermathSeed;
        state.active = true;
        return state;
    }

    state.degradationFraction = std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0);
    state.freshnessFraction = std::max(1.0 - state.degradationFraction, 0.0);
    const double obliqueDepthScale =
        geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0;
    state.effectiveExcavationMeters =
        static_cast<double>(crater.excavationDepthMeters) * state.freshnessFraction * obliqueDepthScale;
    state.effectiveRimMeters =
        static_cast<double>(crater.rimHeightMeters) * state.freshnessFraction * obliqueDepthScale;
    state.effectiveUpliftMeters =
        static_cast<double>(crater.centralUpliftHeightMeters) * state.freshnessFraction * obliqueDepthScale;
    state.complexityBlendFraction = std::clamp(static_cast<double>(crater.complexityBlend), 0.0, 1.0);
    state.peakRingBlendFraction =
        computePeakRingBlend(2.0 * geometry.rimRadiusMeters, surfaceGravityMetersPerSecondSquared);
    state.burialFillMeters = std::max(static_cast<double>(crater.burialFillMeters), 0.0);
    state.totalReliefMeters = state.effectiveExcavationMeters + state.effectiveRimMeters;
    if (!(state.totalReliefMeters > 0.0) || state.burialFillMeters >= state.totalReliefMeters) {
        return state;
    }
    state.burialExposureFraction = std::clamp(1.0 - state.burialFillMeters / state.totalReliefMeters, 0.0, 1.0);
    // Unburied relief & boulders scale strictly with tectonic freshness (smoothly vanishing as freshness -> 0) and
    // are flooded physically below by the 2-stage compact smooth-max basin burial law; topCapFade extinguishes any
    // residual >effectiveRim rim peaks smoothly over the final 25% of Stage-2 submergence so burialFill ==
    // totalRelief vanishes with zero jump.
    state.topCapFadeFraction = state.burialFillMeters > 0.0
                                   ? evaluateQuinticSmoothstep(0.0, std::max(0.25 * state.effectiveRimMeters, 1.0e-6),
                                                               state.totalReliefMeters - state.burialFillMeters)
                                   : 1.0;
    state.reliefExposureFraction = state.freshnessFraction * state.topCapFadeFraction;
    state.opticalFreshnessFraction =
        (elevationOnly || !(state.freshnessFraction > 0.0))
            ? 0.0
            : (state.burialExposureFraction *
               (state.freshnessFraction >= 1.0 ? 1.0 : std::pow(state.freshnessFraction, 0.65)));
    state.craterAftermathSeed = computeCraterAftermathSeed(crater);
    state.secondaryAftermathSeed = advanceDeterministicImpactHash(state.craterAftermathSeed ^ 0x6A09E667F3BCC909ULL);
    state.tertiaryAftermathSeed = advanceDeterministicImpactHash(state.secondaryAftermathSeed ^ 0xBB67AE8584CAA73BULL);
    state.active = true;
    return state;
}

CraterProfileEvaluation evaluateCraterAftermathCoreAtPolar(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double ellipticalNormalizedRadius,
    double cosineAngle, double sineAngle, double surfaceGravityMetersPerSecondSquared, double positiveEjectaVolumeScale,
    bool elevationOnly) noexcept {
    if (!(geometry.rimRadiusMeters > 0.0) || ellipticalNormalizedRadius >= geometry.outerMultiple) {
        return {};
    }

    const CraterAftermathState state =
        resolveCraterAftermathState(crater, geometry, surfaceGravityMetersPerSecondSquared, elevationOnly);
    if (!state.active) {
        return {};
    }

    const double safePositiveScale = std::max(positiveEjectaVolumeScale, 0.0);
    const double scaledEffectiveRim = state.effectiveRimMeters * safePositiveScale;

    auto harmonics = buildAzimuthalHarmonicBasisUpToSeven(cosineAngle, sineAngle);
    bool harmonicsExtended = false;

    const double warpOuterLimit =
        geometry.warpOuterLimit > 0.0 ? geometry.warpOuterLimit : (0.94 * geometry.outerMultiple);
    const double inverseWarpOuterSpan = geometry.inverseWarpOuterSpan > 0.0
                                            ? geometry.inverseWarpOuterSpan
                                            : (1.0 / std::max(warpOuterLimit - 1.15, 0.45));
    double warpedRadius = ellipticalNormalizedRadius;
    double radialPullbackJacobian = 1.0;
    if (!applyPolygonalCraterRimWarp(geometry, harmonics, state, ellipticalNormalizedRadius, warpOuterLimit,
                                     inverseWarpOuterSpan, warpedRadius, radialPullbackJacobian)) {
        return {};
    }

    // Evaluate unburied base crater directly at (warpedRadius, cosineAngle, sineAngle) without redundant sqrt/divisions
    // or unused radial/angular derivatives.
    const double inverseEjectaSpan = geometry.inverseEjectaSpan > 0.0
                                         ? geometry.inverseEjectaSpan
                                         : (1.0 / std::max(geometry.outerMultiple - 1.0, 1.0e-6));
    const double rawFreshHeight = evaluateFreshCraterRawHeightOnly(
        warpedRadius, state.effectiveExcavationMeters, state.effectiveRimMeters, state.effectiveUpliftMeters,
        state.complexityBlendFraction, state.peakRingBlendFraction, geometry.outerMultiple, inverseEjectaSpan);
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
            profile.ejectaThicknessMeters =
                rawBaseHeight * ejectaRamp * state.freshnessFraction * safePositiveScale * state.burialExposureFraction;
        }
        const double outerFade = evaluateQuinticTaper(std::clamp((warpedRadius - 1.0) * inverseEjectaSpan, 0.0, 1.0));
        const double rimAndEjectaFocus =
            warpedRadius >= 0.78
                ? (evaluateCubicSmoothstep(0.78, 1.0, warpedRadius) * outerFade * effectiveEjectaModulation)
                : 0.0;
        const double upliftFocus =
            state.effectiveUpliftMeters > 0.0 ? (0.55 * (1.0 - evaluateCubicSmoothstep(0.0, 0.45, warpedRadius))) : 0.0;
        profile.brecciaDamageBoost =
            std::clamp(state.freshnessFraction * (0.88 * rimAndEjectaFocus + upliftFocus), 0.0, 0.95) *
            state.burialExposureFraction;
        if (warpedRadius < 0.98 && state.freshnessFraction > 0.0) {
            const double innerBand = evaluateCubicSmoothstep(0.35, 0.65, warpedRadius) *
                                     (1.0 - evaluateCubicSmoothstep(0.88, 0.98, warpedRadius));
            const double talusMaturity = state.freshnessFraction * (0.55 + 0.85 * state.degradationFraction);
            profile.wallTalusFraction = std::clamp(innerBand * talusMaturity, 0.0, 1.0);
            if (profile.wallTalusFraction > 0.0 && state.burialFillMeters > 0.0) {
                profile.wallTalusFraction *= evaluateCubicSmoothstep(0.05, 0.25, state.burialExposureFraction);
            }
        }
    }

    double aftermathPerturbationMeters = 0.0;
    accumulateCraterAftermathPerturbations(geometry, state, warpedRadius, cosineAngle, sineAngle, rawBaseHeight,
                                           safePositiveScale, scaledEffectiveRim, warpOuterLimit, elevationOnly,
                                           harmonics, harmonicsExtended, aftermathPerturbationMeters, profile);

    const double unburiedHeight = baseHeight + aftermathPerturbationMeters * radialPullbackJacobian;
    applyTwoStageCraterBasinFlooding(state, warpedRadius, scaledEffectiveRim, unburiedHeight, elevationOnly, profile);
    return profile;
}

} // namespace derivean::simulation::crustalImpacts::detail
