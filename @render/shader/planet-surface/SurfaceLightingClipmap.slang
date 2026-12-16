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
    if (tangentLength < 1.0e-5) {
        return 1.0;
    }
    const float3 lightAzimuthTangent = tangentRaw / tangentLength;
    const float inversePlanetRadius = 1.0 / planetRadiusMeters;
    const float safeRadialUpY = max(radialUp.y, 0.05);
    const float2 lightChartStepPerMeter =
        (lightAzimuthTangent.xz - (chartMeters * inversePlanetRadius) * lightAzimuthTangent.y) / safeRadialUpY;
    const float effectiveAngularRadiusRadians =
        lightAngularRadiusRadians > 1.0e-4 ? lightAngularRadiusRadians : 0.00465;
    const float fullOcclusionCutoffTangent = tan(min(lightElevationRadians + effectiveAngularRadiusRadians, 1.55));

    float stepDistanceMeters =
        baseRingIndex == 0 ? 8.0 : (baseRingIndex == 1 ? 96.0 : (baseRingIndex == 2 ? 1536.0 : 24576.0));
    float maximumHorizonTangent = -1.0e5;

    for (int stepIndex = 0; stepIndex < 14; ++stepIndex) {
        if (stepDistanceMeters > 280000.0) {
            break;
        }
        const int stepMinimumRing =
            stepDistanceMeters < 180.0 ? 0 : (stepDistanceMeters < 3000.0 ? 1 : (stepDistanceMeters < 48000.0 ? 2 : 3));
        const float2 sampleChartMeters = chartMeters + lightChartStepPerMeter * stepDistanceMeters;

        bool sampleValid = false;
        float sampledSpacingMeters = 0.0;
        const float4 sampleValue = sampleHeightAndEmissionClipmap(
            surfaceLightingClipmap, clipmap, sampleChartMeters, max(baseRingIndex, stepMinimumRing),
            sampleValid, sampledSpacingMeters);
        if (sampleValid) {
            const float sphericalDropMeters = 0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius;
            const float selfShadowBiasMeters = 0.35 + 0.002 * stepDistanceMeters + 0.12 * sampledSpacingMeters;
            const float horizonTangent =
                (sampleValue.r - surfaceElevationMeters - sphericalDropMeters - selfShadowBiasMeters) /
                stepDistanceMeters;
            maximumHorizonTangent = max(maximumHorizonTangent, horizonTangent);
            if (maximumHorizonTangent >= fullOcclusionCutoffTangent) {
                return 1.0 - outerFadeWeight;
            }
        }
        stepDistanceMeters *= 2.25;
    }

    if (maximumHorizonTangent <= -1.0e4) {
        return 1.0;
    }
    const float maximumHorizonRadians = atan(maximumHorizonTangent);
    const float lightVisibility = smoothstep(
        maximumHorizonRadians - effectiveAngularRadiusRadians,
        maximumHorizonRadians + effectiveAngularRadiusRadians,
        lightElevationRadians
    );
    return lerp(1.0, lightVisibility, outerFadeWeight);
}

// Reads pre-integrated world-space horizon terrain ambient occlusion and first-order directional unified
// 1-bounce diffuse global illumination (sunlit rock + moonlit rock + incandescent lava) from the toroidal clipmap.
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

    const float3 sampleCoordinates = float3(chartMeters * selectedMetrics.x, selectedLayer);
    const float4 indirectIrradiance = surfaceIndirectIrradianceClipmap.SampleLevel(sampleCoordinates, 0.0);
    const float4 lightingDirection = surfaceLightingDirectionClipmap.SampleLevel(sampleCoordinates, 0.0);

    const float normalUpAlignment = saturate(dot(surfaceNormal, radialUp));
    const float rawSkyVisibility = lerp(lightingDirection.a, indirectIrradiance.a, normalUpAlignment);
    terrainSkyVisibilityOut = lerp(1.0, saturate(rawSkyVisibility), outerFadeWeight);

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
            0.08 * normalUpAlignment * smoothstep(-0.35, 0.20, meanBounceDirectionLocal.y);
        const float transferFactor = directionality * directionalCosine + isotropicFactor + shorelineRimCatch;
        unifiedBounceIrradianceOut = incomingBounceIrradiance * (transferFactor * outerFadeWeight);
    }
}
