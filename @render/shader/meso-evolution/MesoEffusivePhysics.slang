// Physical-geometric helpers for Operator 8 (EffusiveFlowAndTephraPass):
// Bingham-plastic cellular flow routing with temperature-dependent static yield barrier, marginal levees, steep convex
// snouts, notched fissure vent spatter cones, and downwind elliptical exponential tephra fallout blanket (Hulme 1974;
// Ishihara et al. 1990; Pyle 1989; Bonadonna & Houghton 2005). Zero named geological entities, zero abbreviations, <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

void evaluateFissureSourceInjection(float2 domainHorizontalMeters, MesoExtendedOperatorUniforms uniforms,
                                    out float injectedDepthMetersOut, out float rampartElevationMetersOut) {
    const float2 sourceCenterMeters = uniforms.effusiveSourceAndFissure.xy;
    const float fissureLengthMeters = uniforms.effusiveSourceAndFissure.z;
    const float fissureAzimuthRadians = uniforms.effusiveSourceAndFissure.w;
    const float effusionVolumeRate = uniforms.effusiveRheologyAndCooling.x;
    const float iterationProgress = uniforms.effusiveRheologyAndCooling.w;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    const float2 fissureTangentUnit = float2(cos(fissureAzimuthRadians), sin(fissureAzimuthRadians));
    const float2 fissureNormalUnit = float2(-fissureTangentUnit.y, fissureTangentUnit.x);
    const float2 relativeMeters = domainHorizontalMeters - sourceCenterMeters;
    const float halfLengthMeters = max(fissureLengthMeters * 0.5, 180.0);
    const float alongMeters = dot(relativeMeters, fissureTangentUnit);
    const float acrossMeters = dot(relativeMeters, fissureNormalUnit);

    // 4 stepped en-echelon breached spatter cones & jagged curved ramparts along the rift fracture (ZERO straight
    // ruler zipper line!), opening downslope so viscous flows spill naturally into the twin valleys below.
    const float segmentAlongFractions[4] = {-0.76, -0.18, 0.34, 0.84};
    const float segmentAcrossOffsets[4] = {-115.0, 82.0, -68.0, 108.0};
    const float segmentHalfLengths[4] = {135.0, 125.0, 165.0, 90.0};
    const float segmentConeRadii[4] = {215.0, 265.0, 225.0, 180.0};
    const float segmentRimHeights[4] = {48.0, 66.0, 52.0, 40.0};
    const float segmentRotations[4] = {-0.22, 0.18, -0.15, 0.26};
    const float segmentFluxWeights[4] = {0.92, 1.18, 0.98, 0.72};

    const float activeEruptionGate = 1.0 - smoothstep(0.72, 0.82, iterationProgress);
    const float rockyWarpMeters =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0028 + float2(1.4, -2.1), 3u, seedSalt ^ 0x7A21u) *
        52.0;
    const float cragModulation =
        0.82 + 0.18 * evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0046 + float2(-2.7, 1.9), 2u,
                                                    seedSalt ^ 0x41D3u);

    float maximumVentFlux = 0.0;
    float maximumRampartMeters = 0.0;
    [unroll]
    for (uint segmentIndex = 0u; segmentIndex < 4u; ++segmentIndex) {
        const float localAlong = alongMeters - segmentAlongFractions[segmentIndex] * halfLengthMeters;
        const float localAcross = acrossMeters - segmentAcrossOffsets[segmentIndex];
        const float rotationAngle = segmentRotations[segmentIndex];
        const float cosineRotation = cos(rotationAngle);
        const float sineRotation = sin(rotationAngle);
        const float rotatedAlong = localAlong * cosineRotation + localAcross * sineRotation;
        const float rotatedAcross = -localAlong * sineRotation + localAcross * cosineRotation;

        const float segmentHalfSpan = segmentHalfLengths[segmentIndex];
        const float clampedAlong = clamp(rotatedAlong, -segmentHalfSpan, segmentHalfSpan);
        const float rawDistance = length(float2(rotatedAlong - clampedAlong, rotatedAcross));
        const float warpedDistance = max(rawDistance + rockyWarpMeters, 0.0);
        const float coneRadius = segmentConeRadii[segmentIndex];

        const float ventFlux =
            (1.0 - smoothstep(coneRadius * 0.18, coneRadius * 0.62, warpedDistance)) * segmentFluxWeights[segmentIndex];
        maximumVentFlux = max(maximumVentFlux, ventFlux);

        // Broad breached horseshoe spatter cone with smooth natural crater bowl (zero stitched cleft!).
        const float outerFlank =
            pow(1.0 - smoothstep(coneRadius * 0.14, coneRadius * 1.38, warpedDistance), 1.32);
        const float craterBowl = 1.0 - smoothstep(coneRadius * 0.14, coneRadius * 0.54, warpedDistance);
        const float downslopeBreach =
            smoothstep(coneRadius * 0.04, coneRadius * 0.44, rotatedAcross) *
            (1.0 - smoothstep(coneRadius * 0.24, coneRadius * 0.78, abs(rotatedAlong)));
        const float coneMeters =
            max(outerFlank * (1.0 - downslopeBreach * 0.64) - craterBowl * 0.68, 0.0) *
            segmentRimHeights[segmentIndex] * cragModulation;
        maximumRampartMeters = max(maximumRampartMeters, coneMeters);
    }

    injectedDepthMetersOut = maximumVentFlux * effusionVolumeRate * activeEruptionGate;
    rampartElevationMetersOut = maximumRampartMeters;
}

float evaluateBinghamYieldBarrierMeters(float flowTemperature, float yieldStrengthMeters, float neighborDistanceMeters,
                                        float cellSpacingMeters) {
    const float safeTemperature = saturate(flowTemperature);
    // Hot core flows freely down valley thalwegs; cooled margins/snouts lock into thick steep viscous walls!
    const float effectiveYieldMeters = yieldStrengthMeters * lerp(3.10, 0.14, safeTemperature * safeTemperature);
    return effectiveYieldMeters * (neighborDistanceMeters / max(cellSpacingMeters * 6.8, 1.0));
}

float evaluateTephraFalloutBlanketMeters(float2 domainHorizontalMeters, MesoExtendedOperatorUniforms uniforms) {
    const float tephraFalloutDepthMeters = uniforms.tephraDepthWindAndDispersion.x;
    if (tephraFalloutDepthMeters <= 0.01) {
        return 0.0;
    }
    const float2 sourceCenterMeters = uniforms.effusiveSourceAndFissure.xy;
    const float2 rawWindDirection = uniforms.tephraDepthWindAndDispersion.yz;
    const float2 windUnit = rawWindDirection / max(length(rawWindDirection), 1.0e-4);
    const float2 crossWindUnit = float2(-windUnit.y, windUnit.x);
    const float dispersionLengthMeters = max(uniforms.tephraDepthWindAndDispersion.w, 120.0);
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    const float2 offsetMeters = domainHorizontalMeters - sourceCenterMeters;
    const float alongWindMeters = dot(offsetMeters, windUnit);
    const float crossWindMeters = dot(offsetMeters, crossWindUnit);
    const float alongScaleMeters =
        (alongWindMeters >= 0.0) ? (dispersionLengthMeters * 1.28) : (dispersionLengthMeters * 0.24);
    const float crossScaleMeters =
        dispersionLengthMeters *
        (0.42 + 0.24 * smoothstep(0.0, dispersionLengthMeters * 1.5, max(alongWindMeters, 0.0)));
    const float ellipticRadius =
        length(float2(alongWindMeters / max(alongScaleMeters, 40.0), crossWindMeters / max(crossScaleMeters, 40.0)));
    const float naturalIrregularity =
        0.90 + 0.10 * evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00055 + float2(2.1, -1.3), 2u,
                                                    seedSalt ^ 0x6A19u);
    return tephraFalloutDepthMeters * exp(-ellipticRadius * 1.32) * naturalIrregularity;
}

void evaluateFineEffusiveAndTephraProjection(float2 domainHorizontalMeters, float baseFineElevationMeters,
                                             float smoothedFineElevationMeters, float solidifiedDepthMeters,
                                             float2 solidifiedGradient, float channelCoreSignal, float edgeGuard,
                                             MesoExtendedOperatorUniforms uniforms, out float finalElevationMetersOut,
                                             out float finalEffusiveMetersOut, out float finalTephraMetersOut) {
    const float operatorWeight = uniforms.cellSpacingDomainWeightAndFlags.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    float unusedInjection = 0.0;
    float rampartMeters = 0.0;
    evaluateFissureSourceInjection(domainHorizontalMeters, uniforms, unusedInjection, rampartMeters);

    // 1. Natural C2-beveled Bingham-plastic viscous flow profile (ZERO constant step jumps -> ZERO 1-pixel cutout edges!):
    // Thickness rises strictly proportionally from 0 with a classic Hulme (1974) convex power-law snout (~30..42 deg
    // beveled basaltic flow wall), broad raised marginal levees, recessed active channel, and subtle ogive wrinkles.
    const float safeSolidified = max(solidifiedDepthMeters, 0.0);
    const float smoothMarginRamp = smoothstep(0.35, 6.5, safeSolidified);
    const float binghamConvexProfile = pow(safeSolidified / 28.0, 0.78) * 46.0;
    const float bodyThicknessMeters = min(binghamConvexProfile, 72.0) * smoothMarginRamp;

    const float boundaryGradient = length(solidifiedGradient);
    const float broadMarginBand =
        smoothstep(1.8, 8.5, safeSolidified) * (1.0 - smoothstep(12.0, 32.0, safeSolidified));
    const float leveeRidgeMeters =
        (broadMarginBand * 0.85 +
         saturate(boundaryGradient * 2.2) * smoothMarginRamp * (1.0 - saturate(channelCoreSignal) * 0.80) * 0.55) *
        min(safeSolidified * 0.42, 13.5);
    const float centralChannelDip =
        smoothstep(8.0, 26.0, safeSolidified) * saturate(channelCoreSignal) * min(safeSolidified * 0.16, 6.5);

    const float2 flowWarp = domainHorizontalMeters * 0.0058 + solidifiedGradient * 24.0;
    const float ogiveWave =
        evaluateSimplexFractalNoise2D(flowWarp, 3u, seedSalt ^ 0x8F23u) * 3.8 * smoothstep(3.5, 16.0, safeSolidified);
    const float totalEffusiveMeters =
        max((bodyThicknessMeters + leveeRidgeMeters - centralChannelDip + ogiveWave + rampartMeters) * operatorWeight *
                edgeGuard,
            0.0);

    // 2. Smooth downwind exponential pyroclastic tephra drape softening pre-existing leeward terrain sharpness.
    const float rawTephraMeters =
        evaluateTephraFalloutBlanketMeters(domainHorizontalMeters, uniforms) * operatorWeight * edgeGuard;
    const float tephraNormalizeMeters = max(uniforms.tephraDepthWindAndDispersion.x, 1.0);
    const float tephraCoverFraction =
        saturate(rawTephraMeters / tephraNormalizeMeters) * (1.0 - smoothMarginRamp * 0.88);
    const float drapedBaseElevation =
        lerp(baseFineElevationMeters, smoothedFineElevationMeters, tephraCoverFraction * 0.72);
    const float addedTephraMeters = rawTephraMeters * (1.0 - smoothMarginRamp * 0.78);

    finalElevationMetersOut = max(drapedBaseElevation + addedTephraMeters + totalEffusiveMeters, 16.0);
    finalEffusiveMetersOut = totalEffusiveMeters;
    finalTephraMetersOut = addedTephraMeters;
}
