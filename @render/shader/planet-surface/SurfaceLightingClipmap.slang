#pragma once

#include "planet-surface/SurfaceClipmapSampling.slang"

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
// spherical planet drop (-distance^2 / (2 * radius)), early occlusion exit, and angular-disc soft penumbra.
float evaluateSurfaceHorizonShadow(SurfaceClipmapUniforms clipmap, float2 chartMeters, float surfaceElevationMeters,
                                   float3 radialUp, float3 lightDirection, float planetRadiusMeters,
                                   float lightAngularRadiusRadians, float outerFadeWeight, int baseRingIndex) {
    if (outerFadeWeight <= 0.0 || baseRingIndex >= 4) {
        return 1.0;
    }
    const float lightSineElevation = clamp(dot(radialUp, lightDirection), -1.0, 1.0);
    const float lightElevationRadians = asin(lightSineElevation);
    const float3 tangentRaw = lightDirection - radialUp * lightSineElevation;
    const float tangentLength = length(tangentRaw);
    if (tangentLength < 1.0e-5 || lightElevationRadians >= 1.55) {
        return 1.0;
    }
    const float effectiveAngularRadiusRadians =
        lightAngularRadiusRadians > 1.0e-4 ? lightAngularRadiusRadians : 0.00465;
    const float inversePlanetRadius = 1.0 / planetRadiusMeters;
    // Conservative planetary relief ceiling (~32 km): any step where even a 32 km vertical rise plus spherical drop
    // sits strictly below the lower solar/lunar limb cannot cast a shadow, allowing an exact march early-out.
    static const float maximumPlanetaryReliefMeters = 32000.0;
    const float minimumShadowElevationRadians = lightElevationRadians - effectiveAngularRadiusRadians;
    const float minimumShadowTangent =
        minimumShadowElevationRadians > 0.0 ? tan(min(minimumShadowElevationRadians, 1.55)) : 0.0;
    float stepDistanceMeters =
        baseRingIndex == 0 ? 6.0 : (baseRingIndex == 1 ? 96.0 : (baseRingIndex == 2 ? 1536.0 : 24576.0));
    if (minimumShadowTangent > 0.0 &&
        stepDistanceMeters * minimumShadowTangent +
            0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius >= maximumPlanetaryReliefMeters) {
        return 1.0;
    }

    const float3 lightAzimuthTangent = tangentRaw / tangentLength;
    const float safeRadialUpY = max(radialUp.y, 0.05);
    const float2 lightChartStepPerMeter =
        (lightAzimuthTangent.xz - (chartMeters * inversePlanetRadius) * lightAzimuthTangent.y) / safeRadialUpY;
    const float fullOcclusionCutoffTangent = tan(min(lightElevationRadians + effectiveAngularRadiusRadians, 1.55));

    // Shared cube-root-of-16 ladder (6, 15.1, 38.1, 96, 242, 610, 1536, 3871, 9753, 24576, 61928, 156048 m)
    // lets the outer 18 percent margin of ring k blend into ring k + 1 at step 3 with zero extra texture fetches.
    const float ringCrossFadeWeight = computeClipmapRingCrossFadeWeight(clipmap, chartMeters, baseRingIndex);
    const bool blendWithCoarserRing = ringCrossFadeWeight > 1.0e-4;
    float maximumHorizonTangent = -1.0e5;
    float coarseMaximumHorizonTangent = -1.0e5;

    for (int stepIndex = 0; stepIndex < 12; ++stepIndex) {
        if (stepDistanceMeters > 280000.0) {
            break;
        }
        const float sphericalDropMeters = 0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius;
        if (minimumShadowTangent > 0.0 &&
            stepDistanceMeters * minimumShadowTangent + sphericalDropMeters >= maximumPlanetaryReliefMeters) {
            break;
        }
        const int stepMinimumRing =
            stepDistanceMeters < 90.0 ? 0 : (stepDistanceMeters < 1500.0 ? 1 : (stepDistanceMeters < 24000.0 ? 2 : 3));
        const float2 sampleChartMeters = chartMeters + lightChartStepPerMeter * stepDistanceMeters;

        bool sampleValid = false;
        float sampledSpacingMeters = 0.0;
        const float4 sampleValue = sampleHeightAndEmissionClipmap(
            surfaceLightingClipmap, clipmap, sampleChartMeters, max(baseRingIndex, stepMinimumRing),
            sampleValid, sampledSpacingMeters);
        if (!sampleValid) {
            break;
        }
        const float selfShadowBiasMeters = 0.35 + 0.002 * stepDistanceMeters + 0.12 * sampledSpacingMeters;
        const float horizonTangent =
            (sampleValue.r - surfaceElevationMeters - sphericalDropMeters - selfShadowBiasMeters) /
            stepDistanceMeters;
        maximumHorizonTangent = max(maximumHorizonTangent, horizonTangent);
        if (blendWithCoarserRing && stepIndex >= 3) {
            coarseMaximumHorizonTangent = max(coarseMaximumHorizonTangent, horizonTangent);
        }
        if (maximumHorizonTangent >= fullOcclusionCutoffTangent &&
            (!blendWithCoarserRing || coarseMaximumHorizonTangent >= fullOcclusionCutoffTangent)) {
            return 1.0 - outerFadeWeight;
        }
        stepDistanceMeters *= 2.5198421;
    }

    const float fineLightVisibility = (maximumHorizonTangent <= -1.0e4 ||
                                       (minimumShadowTangent > 0.0 && maximumHorizonTangent <= minimumShadowTangent))
        ? 1.0
        : smoothstep(atan(maximumHorizonTangent) - effectiveAngularRadiusRadians,
                     atan(maximumHorizonTangent) + effectiveAngularRadiusRadians, lightElevationRadians);
    float lightVisibility = fineLightVisibility;
    if (blendWithCoarserRing) {
        const float coarseLightVisibility =
            (coarseMaximumHorizonTangent <= -1.0e4 ||
             (minimumShadowTangent > 0.0 && coarseMaximumHorizonTangent <= minimumShadowTangent))
                ? 1.0
                : smoothstep(atan(coarseMaximumHorizonTangent) - effectiveAngularRadiusRadians,
                             atan(coarseMaximumHorizonTangent) + effectiveAngularRadiusRadians, lightElevationRadians);
        lightVisibility = lerp(fineLightVisibility, coarseLightVisibility, ringCrossFadeWeight);
    }
    return lerp(1.0, lightVisibility, outerFadeWeight);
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
        const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - radialUp * radialUp.x);
        const float3 southTangent = normalize(cross(eastTangent, radialUp));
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
// smoothly cross-fading over the outer 18 percent of rings 0..2 into the next coarser ring.
void samplePreintegratedTerrainOcclusionAndBounce(SurfaceClipmapUniforms clipmap, float2 chartMeters,
                                                  float3 radialUp, float3 surfaceNormal, float outerFadeWeight,
                                                  int baseRingIndex, out float terrainSkyVisibilityOut,
                                                  out float3 unifiedBounceIrradianceOut) {
    terrainSkyVisibilityOut = 1.0;
    unifiedBounceIrradianceOut = float3(0.0, 0.0, 0.0);
    if (outerFadeWeight <= 0.0 || baseRingIndex >= 4) {
        return;
    }

    float selectedLayer = -1.0;
    float4 selectedMetrics = float4(0.0);
    if (!selectSurfaceClipmapRing(clipmap, chartMeters, baseRingIndex, selectedLayer, selectedMetrics)) {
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
