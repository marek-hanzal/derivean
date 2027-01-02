// Cohesion note (269 lines): cohesive multi-ring clipmap sampling, algebraic horizon shadow raymarching, and coastal
// wave shelter evaluation shared by terrain, fluid, and instance fragment shaders.
#pragma once

#include "planet-surface/SurfaceClipmapSampling.slang"
#include "world/OctahedralNormalEncoding.slang"

// Multi-ring authoritative terrain heightfield, pre-integrated world-space ambient occlusion,
// and unified 1-bounce diffuse global-illumination clipmaps (Losasso & Hoppe 2004; Max 1988;
// Snyder & Nowrouzezahrai 2008; Jimenez et al. 2016; see docs/credits.md).
//   surfaceLightingClipmap:           r = relative elevation [meters], gba = Planck emission radiance
//   surfaceIndirectIrradianceClipmap: rgb = horizon-occluded unified bounce irradiance, a = horizontal sky visibility
//   surfaceLightingDirectionClipmap:  rgb = flux-weighted local bounce direction (east, up, south), a = vertical sky visibility
[[vk::binding(0, 2)]] Sampler2DArray surfaceLightingClipmap : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2DArray surfaceIndirectIrradianceClipmap : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2DArray surfaceLightingDirectionClipmap : register(t2, space2) : register(s2, space2);

// Long-range heightfield horizon shadow march (Max 1988) across concentric clipmap rings with
// spherical planet drop (-distance^2 / (2 * radius)), early occlusion exit, and algebraic angular-disc penumbra.
float evaluateSurfaceHorizonShadow(SurfaceClipmapUniforms clipmap, float2 chartMeters, float surfaceElevationMeters,
                                   float3 radialUp, float3 lightDirection, float planetRadiusMeters,
                                   float lightAngularRadiusRadians, float outerFadeWeight, int baseRingIndex,
                                   int maximumHorizonSteps = 18, float minimumStartDistanceMeters = 0.0,
                                   float maximumPlanetaryReliefMeters = 32000.0) {
    if (outerFadeWeight <= 0.0 || baseRingIndex >= 4 || maximumHorizonSteps <= 0) {
        return 1.0;
    }
    const float lightSineElevation = clamp(dot(radialUp, lightDirection), -1.0, 1.0);
    const float3 tangentRaw = lightDirection - radialUp * lightSineElevation;
    const float tangentLengthSquared = dot(tangentRaw, tangentRaw);
    if (tangentLengthSquared < 1.0e-10 || lightSineElevation >= 0.99978) {
        return 1.0;
    }
    const float inverseTangentLength = rsqrt(tangentLengthSquared);
    const float lightCosineElevation = tangentLengthSquared * inverseTangentLength;
    const float effectiveAngularRadiusRadians =
        clamp(lightAngularRadiusRadians > 1.0e-4 ? lightAngularRadiusRadians : 0.00465, 1.0e-4, 0.25);
    const float inversePlanetRadius = 1.0 / planetRadiusMeters;
    const float clampedReliefCeilingMeters = clamp(maximumPlanetaryReliefMeters, 1000.0, 32000.0);

    // Exact algebraic tangent bounds tan(theta +- delta) from (sin theta, cos theta) and small-angle (sin delta, cos delta)
    // eliminating asin(), 2x tan(), and atan() per fragment.
    const float deltaSquared = effectiveAngularRadiusRadians * effectiveAngularRadiusRadians;
    const float deltaSine = effectiveAngularRadiusRadians * (1.0 - deltaSquared * (1.0 / 6.0));
    const float deltaCosine = 1.0 - 0.5 * deltaSquared;
    const float lowerLimbSine = lightSineElevation * deltaCosine - lightCosineElevation * deltaSine;
    const float lowerLimbCosine = max(lightCosineElevation * deltaCosine + lightSineElevation * deltaSine, 1.0e-4);
    const float lowerLimbTangent = lowerLimbSine / lowerLimbCosine;
    const float minimumShadowTangent = max(lowerLimbTangent, 0.0);
    const float upperLimbSine = lightSineElevation * deltaCosine + lightCosineElevation * deltaSine;
    const float upperLimbCosine = lightCosineElevation * deltaCosine - lightSineElevation * deltaSine;
    const float fullOcclusionCutoffTangent =
        upperLimbCosine > 0.02 ? (upperLimbSine / upperLimbCosine) : 48.0;

    // Promote pixels outside the inscribed circle (crossFadeWeight >= 1.0) into the coarser ring so square ring
    // boundaries never appear on terrain, and glide starting step distance continuously across the circular fade band
    // (6 m -> 24 m -> 384 m -> 6144 m) instead of jumping 16x or dropping near hill steps at ring borders.
    int effectiveBaseRingIndex = baseRingIndex;
    float ringCrossFadeWeight = computeClipmapRingCrossFadeWeight(clipmap, chartMeters, effectiveBaseRingIndex);
    if (effectiveBaseRingIndex < 3 && ringCrossFadeWeight >= 0.999) {
        effectiveBaseRingIndex += 1;
        ringCrossFadeWeight = 0.0;
    }
    const float fineStartDistanceMeters =
        effectiveBaseRingIndex == 0 ? 6.0
            : (effectiveBaseRingIndex == 1 ? 24.0 : (effectiveBaseRingIndex == 2 ? 384.0 : 6144.0));
    const float startStepOctaves = effectiveBaseRingIndex == 0 ? 2.0 : 4.0;
    float stepDistanceMeters = (effectiveBaseRingIndex < 3 && ringCrossFadeWeight > 1.0e-4)
        ? (fineStartDistanceMeters * exp2(startStepOctaves * ringCrossFadeWeight))
        : fineStartDistanceMeters;
    stepDistanceMeters = max(stepDistanceMeters, minimumStartDistanceMeters);
    if (minimumShadowTangent > 0.0 &&
        stepDistanceMeters * minimumShadowTangent +
            0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius >= clampedReliefCeilingMeters) {
        return 1.0;
    }

    const float3 lightAzimuthTangent = tangentRaw * inverseTangentLength;
    const float safeRadialUpY = max(radialUp.y, 0.05);
    const float2 lightChartStepPerMeter =
        (lightAzimuthTangent.xz - (chartMeters * inversePlanetRadius) * lightAzimuthTangent.y) / safeRadialUpY;
    const float ringZeroMaximumDistanceMeters =
        effectiveBaseRingIndex == 0 ? lerp(90.0, 23.0, ringCrossFadeWeight) : 23.0;
    const float penumbraUpperTangent = max(fullOcclusionCutoffTangent, lowerLimbTangent + 1.0e-4);

    float maximumHorizonTangent = -1.0e5;
    float nearRockLightVisibility = 1.0;
    const float nearRockShadowWeight = 1.0 - smoothstep(0.65, 0.98, ringCrossFadeWeight);
    if (effectiveBaseRingIndex == 0 && minimumStartDistanceMeters < 3.0 && nearRockShadowWeight > 1.0e-4) {
        bool nearValid = false; float nearSpacingMeters = 0.0;
        const float4 nearSample = sampleHeightAndEmissionClipmap(surfaceLightingClipmap, clipmap, chartMeters + lightChartStepPerMeter * 3.0, 0, nearValid, nearSpacingMeters);
        if (nearValid) {
            const float nearTangent = (nearSample.r - surfaceElevationMeters - 1.65) * (1.0 / 3.0);
            const float rawNearVisibility = nearTangent <= lowerLimbTangent
                ? 1.0
                : (1.0 - smoothstep(lowerLimbTangent, penumbraUpperTangent, nearTangent));
            nearRockLightVisibility = lerp(1.0, rawNearVisibility, nearRockShadowWeight);
            if (nearRockLightVisibility <= 1.0e-4) return 1.0 - outerFadeWeight;
        }
    }
    for (int stepIndex = 0; stepIndex < maximumHorizonSteps; ++stepIndex) {
        if (stepDistanceMeters > 280000.0) {
            break;
        }
        const float sphericalDropMeters = 0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius;
        if (minimumShadowTangent > 0.0 &&
            stepDistanceMeters * minimumShadowTangent + sphericalDropMeters >= clampedReliefCeilingMeters) {
            break;
        }
        const int stepMinimumRing =
            stepDistanceMeters < ringZeroMaximumDistanceMeters ? 0
                : (stepDistanceMeters < 380.0 ? 1 : (stepDistanceMeters < 6100.0 ? 2 : 3));
        const float2 sampleChartMeters = chartMeters + lightChartStepPerMeter * stepDistanceMeters;

        bool sampleValid = false;
        float sampledSpacingMeters = 0.0;
        const float4 sampleValue = sampleHeightAndEmissionClipmap(
            surfaceLightingClipmap, clipmap, sampleChartMeters, max(effectiveBaseRingIndex, stepMinimumRing),
            sampleValid, sampledSpacingMeters);
        if (!sampleValid) {
            break;
        }
        const float spacingBiasMeters = min(0.12 * sampledSpacingMeters, 0.08 * stepDistanceMeters);
        const float selfShadowBiasMeters = 0.35 + 0.002 * stepDistanceMeters + spacingBiasMeters;
        const float horizonTangent = (sampleValue.r - surfaceElevationMeters - sphericalDropMeters - selfShadowBiasMeters) / stepDistanceMeters;
        maximumHorizonTangent = max(maximumHorizonTangent, horizonTangent);
        if (maximumHorizonTangent >= fullOcclusionCutoffTangent) return 1.0 - outerFadeWeight;
        stepDistanceMeters *= 1.5874011;
    }

    const float farLightVisibility = maximumHorizonTangent <= lowerLimbTangent
        ? 1.0
        : (1.0 - smoothstep(lowerLimbTangent, penumbraUpperTangent, maximumHorizonTangent));
    return lerp(1.0, min(nearRockLightVisibility, farLightVisibility), outerFadeWeight);
}
void evaluateClipmapRingOcclusionAndBounce(float2 chartMeters, float selectedLayer, float4 selectedMetrics,
                                           float3 radialUp, float3 surfaceNormal, float normalUpAlignment,
                                           out float skyVisibilityOut, out float3 bounceIrradianceOut) {
    const float3 sampleCoordinates = float3(chartMeters * selectedMetrics.x, selectedLayer);
    const float4 indirectIrradiance = surfaceIndirectIrradianceClipmap.SampleLevel(sampleCoordinates, 0.0);
    const float4 lightingDirection = surfaceLightingDirectionClipmap.SampleLevel(sampleCoordinates, 0.0);

    skyVisibilityOut = saturate(lerp(lightingDirection.a, indirectIrradiance.a, normalUpAlignment));
    bounceIrradianceOut = float3(0.0, 0.0, 0.0);

    const float3 incomingBounceIrradiance = max(indirectIrradiance.rgb, float3(0.0));
    if (incomingBounceIrradiance.r + incomingBounceIrradiance.g + incomingBounceIrradiance.b > 1.0e-5) {
        float3 eastTangent;
        float3 southTangent;
        buildSafeChartCurvedTangentBasis(radialUp, eastTangent, southTangent);
        const float3 meanBounceDirectionLocal = lightingDirection.rgb;
        const float directionality = saturate(length(meanBounceDirectionLocal));
        const float3 worldBounceDirection = eastTangent * meanBounceDirectionLocal.x +
                                            radialUp * meanBounceDirectionLocal.y +
                                            southTangent * meanBounceDirectionLocal.z;
        const float directionalCosine =
            directionality > 1.0e-4 ? saturate(dot(surfaceNormal, worldBounceDirection / directionality)) : 0.0;
        const float isotropicElevationFactor = smoothstep(0.02, 0.35, meanBounceDirectionLocal.y);
        const float isotropicFactor =
            (1.0 - directionality) * lerp(0.48, 0.38 * isotropicElevationFactor, normalUpAlignment);
        const float shorelineRimCatch =
            0.04 * normalUpAlignment * smoothstep(-0.02, 0.22, meanBounceDirectionLocal.y);
        const float transferFactor = saturate(directionality * directionalCosine + isotropicFactor + shorelineRimCatch);
        bounceIrradianceOut = incomingBounceIrradiance * transferFactor;
    }
}

// Reads pre-integrated world-space horizon terrain ambient occlusion and first-order directional unified
// 1-bounce diffuse global illumination (sunlit rock + moonlit rock + incandescent lava) from the toroidal clipmap,
// smoothly cross-fading over the outer circular 28 percent span of rings 0..2 into the next coarser ring.
void samplePreintegratedTerrainOcclusionAndBounce(SurfaceClipmapUniforms clipmap, float2 chartMeters,
                                                  float3 radialUp, float3 surfaceNormal, float outerFadeWeight,
                                                  int baseRingIndex, out float terrainSkyVisibilityOut,
                                                  out float3 unifiedBounceIrradianceOut) {
    terrainSkyVisibilityOut = 1.0;
    unifiedBounceIrradianceOut = float3(0.0, 0.0, 0.0);
    if (outerFadeWeight <= 0.0 || baseRingIndex >= 4) {
        return;
    }

    int effectiveBaseRingIndex = baseRingIndex;
    if (effectiveBaseRingIndex < 3 &&
        computeClipmapRingCrossFadeWeight(clipmap, chartMeters, effectiveBaseRingIndex) >= 0.999) {
        effectiveBaseRingIndex += 1;
    }

    float selectedLayer = -1.0;
    float4 selectedMetrics = float4(0.0);
    if (!selectSurfaceClipmapRing(clipmap, chartMeters, effectiveBaseRingIndex, selectedLayer, selectedMetrics)) {
        return;
    }

    const float normalUpAlignment = saturate(dot(surfaceNormal, radialUp));
    float primarySkyVisibility = 1.0;
    float3 primaryBounceIrradiance = float3(0.0, 0.0, 0.0);
    evaluateClipmapRingOcclusionAndBounce(chartMeters, selectedLayer, selectedMetrics, radialUp, surfaceNormal,
                                          normalUpAlignment, primarySkyVisibility, primaryBounceIrradiance);

    const int primaryRingIndex = int(selectedLayer + 0.5);
    const float ringCrossFadeWeight = computeClipmapRingCrossFadeWeight(clipmap, chartMeters, primaryRingIndex);
    if (ringCrossFadeWeight > 1.0e-4) {
        float coarseLayer = -1.0;
        float4 coarseMetrics = float4(0.0);
        if (selectSurfaceClipmapRing(clipmap, chartMeters, primaryRingIndex + 1, coarseLayer, coarseMetrics)) {
            float coarseSkyVisibility = 1.0;
            float3 coarseBounceIrradiance = float3(0.0, 0.0, 0.0);
            evaluateClipmapRingOcclusionAndBounce(chartMeters, coarseLayer, coarseMetrics, radialUp, surfaceNormal,
                                                  normalUpAlignment, coarseSkyVisibility, coarseBounceIrradiance);
            primarySkyVisibility = lerp(primarySkyVisibility, coarseSkyVisibility, ringCrossFadeWeight);
            primaryBounceIrradiance = lerp(primaryBounceIrradiance, coarseBounceIrradiance, ringCrossFadeWeight);
        }
    }

    terrainSkyVisibilityOut = lerp(1.0, primarySkyVisibility, outerFadeWeight);
    unifiedBounceIrradianceOut = primaryBounceIrradiance * outerFadeWeight;
}

float evaluateSingleClipmapWaveShelterRay(SurfaceClipmapUniforms clipmap, float2 chartMeters,
                                          float obstacleThresholdElevationMeters, float2 rayDirectionUnit) {
    static const float stepDistancesMeters[6] = { 12.0, 26.0, 55.0, 115.0, 240.0, 480.0 };
    float rayExposure = 1.0;
    [unroll]
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        const float stepDistanceMeters = stepDistancesMeters[stepIndex];
        const int minimumRingIndex = stepDistanceMeters < 90.0 ? 0 : (stepDistanceMeters < 380.0 ? 1 : 2);
        bool sampleValid = false;
        float unusedSpacingMeters = 0.0;
        const float4 sampledCell = sampleHeightAndEmissionClipmap(
            surfaceLightingClipmap, clipmap, chartMeters + rayDirectionUnit * stepDistanceMeters, minimumRingIndex,
            sampleValid, unusedSpacingMeters);
        if (!sampleValid) {
            break;
        }
        const float obstacleHeightMeters = sampledCell.r - obstacleThresholdElevationMeters;
        if (obstacleHeightMeters > 0.0) {
            rayExposure = min(rayExposure, 1.0 - smoothstep(0.0, 0.65, obstacleHeightMeters));
            if (rayExposure <= 1.0e-3) {
                return 0.0;
            }
        }
    }
    return rayExposure;
}

// Far-field upwind terrain wave sheltering via 3-ray (0 deg, +-22 deg) 6-step geometric march (12..480 m)
// across surfaceLightingClipmap (Booij, Ris & Holthuijsen 1999; Holthuijsen 2007 Ch. 7; docs/credits.md).
float evaluateClipmapWaveShelterFactor(SurfaceClipmapUniforms clipmap, float2 chartMeters,
                                       float waterElevationMeters, float significantWaveHeightMeters,
                                       float2 upwindDirectionChartUnit) {
    const float outerFadeWeight = computeClipmapOuterFadeWeight(clipmap, chartMeters);
    const float upwindLength = length(upwindDirectionChartUnit);
    if (outerFadeWeight <= 1.0e-4 || upwindLength <= 1.0e-5) {
        return 1.0;
    }
    const float2 centerRayUnit = upwindDirectionChartUnit / upwindLength;
    const float2 leftRayUnit = float2(0.92718385 * centerRayUnit.x - 0.37460659 * centerRayUnit.y,
                                      0.37460659 * centerRayUnit.x + 0.92718385 * centerRayUnit.y);
    const float2 rightRayUnit = float2(0.92718385 * centerRayUnit.x + 0.37460659 * centerRayUnit.y,
                                       -0.37460659 * centerRayUnit.x + 0.92718385 * centerRayUnit.y);
    const float obstacleThresholdElevationMeters =
        waterElevationMeters + max(0.35, 0.75 * max(significantWaveHeightMeters, 0.0));
    const float centerExposure =
        evaluateSingleClipmapWaveShelterRay(clipmap, chartMeters, obstacleThresholdElevationMeters, centerRayUnit);
    const float leftExposure =
        evaluateSingleClipmapWaveShelterRay(clipmap, chartMeters, obstacleThresholdElevationMeters, leftRayUnit);
    const float rightExposure =
        evaluateSingleClipmapWaveShelterRay(clipmap, chartMeters, obstacleThresholdElevationMeters, rightRayUnit);
    return lerp(1.0, 0.50 * centerExposure + 0.25 * leftExposure + 0.25 * rightExposure, outerFadeWeight);
}
