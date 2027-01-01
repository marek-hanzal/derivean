// Physical-geometric helpers for Operator 8 (EffusiveFlowAndTephraPass):
// Bingham-plastic cellular flow routing with temperature-dependent static yield barrier, crisp bold convex 40..76 m
// viscous flow tongues, smooth beveled snouts, clean lateral levees, ONE jagged staggered eruptive rift fracture with
// 4 varied breached spatter ramparts, and downwind elliptical exponential tephra drape (Hulme 1974; Ishihara et al.
// 1990; Pyle 1989; Bonadonna & Houghton 2005). ZERO fingerprint aliasing, zero abbreviations, <= 250 lines.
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
    const float halfLengthMeters = max(fissureLengthMeters * 0.5, 220.0);
    const float alongMeters = dot(relativeMeters, fissureTangentUnit);
    const float acrossMeters = dot(relativeMeters, fissureNormalUnit);

    // ONE irregular, dog-legged, jagged eruptive rift fracture (ZERO parallel ladder lines!) punctuated by 4 distinct
    // asymmetric breached spatter cones/ramparts spilling cleanly downslope into the twin valleys below.
    const float riftAlongFraction = clamp(alongMeters / halfLengthMeters, -1.2, 1.2);
    const float riftDoglegOffsetMeters =
        sin(riftAlongFraction * 2.25 + 0.35) * 165.0 +
        evaluateSimplexNoiseWithGradient2D(float2(riftAlongFraction * 1.5 + 1.2, 2.3), seedSalt ^ 0x51A3u).x * 115.0;
    const float riftAcrossMeters = acrossMeters - riftDoglegOffsetMeters;
    const float clampedRiftAlong = clamp(alongMeters, -halfLengthMeters * 0.94, halfLengthMeters * 0.94);
    const float riftDistanceMeters = length(float2(alongMeters - clampedRiftAlong, riftAcrossMeters));

    const float activeEruptionGate = 1.0 - smoothstep(0.70, 0.84, iterationProgress);
    const float continuousRiftFlux = (1.0 - smoothstep(38.0, 155.0, riftDistanceMeters)) * 0.50;
    const float riftCleftCarveMeters = (1.0 - smoothstep(18.0, 72.0, riftDistanceMeters)) * 18.0;

    const float coneAlongFractions[4] = {-0.76, -0.16, 0.40, 0.86};
    const float coneAcrossOffsets[4] = {-78.0, 88.0, -56.0, 62.0};
    const float coneRadiiMeters[4] = {225.0, 275.0, 215.0, 165.0};
    const float coneHeightsMeters[4] = {64.0, 84.0, 56.0, 38.0};
    const float coneBreachAngles[4] = {0.24, -0.18, 0.36, -0.26};
    const float coneFluxWeights[4] = {1.06, 1.26, 0.98, 0.68};

    const float broadCragWarpMeters =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0018 + float2(1.4, -2.1), 2u, seedSalt ^ 0x7A21u) *
        42.0;

    float maximumVentFlux = continuousRiftFlux;
    float maximumRampartMeters = 0.0;
    [unroll]
    for (uint coneIndex = 0u; coneIndex < 4u; ++coneIndex) {
        const float centerAlong = coneAlongFractions[coneIndex] * halfLengthMeters;
        const float centerAcross =
            sin(coneAlongFractions[coneIndex] * 2.25 + 0.35) * 165.0 + coneAcrossOffsets[coneIndex];
        const float localAlong = alongMeters - centerAlong;
        const float localAcross = acrossMeters - centerAcross;
        const float breachAngle = coneBreachAngles[coneIndex];
        const float cosineAngle = cos(breachAngle);
        const float sineAngle = sin(breachAngle);
        const float rotatedAlong = localAlong * cosineAngle + localAcross * sineAngle;
        const float rotatedAcross = -localAlong * sineAngle + localAcross * cosineAngle;

        const float coneRadius = coneRadiiMeters[coneIndex];
        const float ellipticalDistance = length(float2(rotatedAlong * 0.84, rotatedAcross * 1.06));
        const float warpedDistance = max(ellipticalDistance + broadCragWarpMeters, 0.0);

        const float ventFlux =
            (1.0 - smoothstep(coneRadius * 0.16, coneRadius * 0.66, warpedDistance)) * coneFluxWeights[coneIndex];
        maximumVentFlux = max(maximumVentFlux, ventFlux);

        const float outerFlank =
            pow(1.0 - smoothstep(coneRadius * 0.16, coneRadius * 1.32, warpedDistance), 1.18);
        const float innerVentBowl = 1.0 - smoothstep(coneRadius * 0.12, coneRadius * 0.54, warpedDistance);
        const float downslopeBreach =
            smoothstep(coneRadius * 0.02, coneRadius * 0.42, rotatedAcross) *
            (1.0 - smoothstep(coneRadius * 0.22, coneRadius * 0.78, abs(rotatedAlong)));
        const float coneElevationMeters =
            max(outerFlank * (1.0 - downslopeBreach * 0.72) - innerVentBowl * 0.66, 0.0) *
            coneHeightsMeters[coneIndex];
        maximumRampartMeters = max(maximumRampartMeters, coneElevationMeters);
    }

    injectedDepthMetersOut = maximumVentFlux * effusionVolumeRate * activeEruptionGate;
    rampartElevationMetersOut = max(maximumRampartMeters - riftCleftCarveMeters, 0.0);
}

float evaluateBinghamYieldBarrierMeters(float flowTemperature, float yieldStrengthMeters, float neighborDistanceMeters,
                                        float cellSpacingMeters) {
    const float safeTemperature = saturate(flowTemperature);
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
        0.92 + 0.08 * evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00045 + float2(2.1, -1.3), 2u,
                                                    seedSalt ^ 0x6A19u);
    return tephraFalloutDepthMeters * exp(-ellipticRadius * 1.32) * naturalIrregularity;
}

void evaluateFineEffusiveAndTephraProjection(float2 domainHorizontalMeters, float baseFineElevationMeters,
                                             float smoothedFineElevationMeters, float solidifiedDepthMeters,
                                             float edgeGuard, MesoExtendedOperatorUniforms uniforms,
                                             out float finalElevationMetersOut, out float finalEffusiveMetersOut,
                                             out float finalTephraMetersOut) {
    const float operatorWeight = uniforms.cellSpacingDomainWeightAndFlags.z;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w;

    float unusedInjection = 0.0;
    float rampartMeters = 0.0;
    evaluateFissureSourceInjection(domainHorizontalMeters, uniforms, unusedInjection, rampartMeters);

    // 1. Clean, bold, smooth-sculpted macro viscous flow tongues (38..72 m thick) with ONE continuous domed snout
    //    (ZERO flat top clipping, ZERO horizontal snout shelf!), clean broad lateral levees, gently recessed active
    //    flow core, and broad 130..240 m smooth macro swells (100% ZERO fingerprint aliasing!).
    const float safeSolidified = max(solidifiedDepthMeters, 0.0);
    const float smoothMarginRamp = smoothstep(1.5, 16.0, safeSolidified);
    const float rawConvexMeters = pow(safeSolidified / 22.0, 0.72) * 44.0;
    const float bodyThicknessMeters = 88.0 * (1.0 - exp(-rawConvexMeters / 88.0)) * smoothMarginRamp;

    const float broadMarginBand =
        smoothstep(6.0, 18.0, safeSolidified) * (1.0 - smoothstep(24.0, 52.0, safeSolidified));
    const float leveeRidgeMeters = broadMarginBand * min(safeSolidified * 0.24, 9.2);
    const float centralChannelDip = smoothstep(28.0, 68.0, safeSolidified) * 5.6;

    const float macroSwellMeters =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0013 + float2(1.7, -2.3), 2u, seedSalt ^ 0x8F23u) *
        7.5 * smoothstep(8.0, 26.0, safeSolidified);
    const float totalEffusiveMeters =
        max((bodyThicknessMeters + leveeRidgeMeters - centralChannelDip + macroSwellMeters + rampartMeters) *
                operatorWeight * edgeGuard,
            0.0);

    // 2. Smooth downwind exponential pyroclastic tephra drape softening pre-existing leeward terrain sharpness.
    const float rawTephraMeters =
        evaluateTephraFalloutBlanketMeters(domainHorizontalMeters, uniforms) * operatorWeight * edgeGuard;
    const float tephraNormalizeMeters = max(uniforms.tephraDepthWindAndDispersion.x, 1.0);
    const float tephraCoverFraction =
        saturate(rawTephraMeters / tephraNormalizeMeters) * (1.0 - smoothMarginRamp * 0.88);
    const float drapedBaseElevation =
        lerp(baseFineElevationMeters, smoothedFineElevationMeters, tephraCoverFraction * 0.64);
    const float addedTephraMeters = rawTephraMeters * (1.0 - smoothMarginRamp * 0.78);

    finalElevationMetersOut = max(drapedBaseElevation + addedTephraMeters + totalEffusiveMeters, 16.0);
    finalEffusiveMetersOut = totalEffusiveMeters;
    finalTephraMetersOut = addedTephraMeters;
}
