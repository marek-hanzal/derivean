// Authoritative volumetric 3D shadow visibility helpers for Yusov (SIGGRAPH 2013) Epipolar Sampling God Rays:
// single-tap Clipmap Virtual Shadow Map (VSM) lookup and compact 6-step SurfaceLightingClipmap horizon shadow march
// for mid-air scattering points (strictly <= 250 lines).
// References: Yusov (2013); Epic Games / Wright, Karis & Wihlidal (2021-2022); Losasso & Hoppe (2004); Max (1988)
// (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceClipmapSampling.slang"
#include "virtual-shadow-maps/SampleVirtualShadowMap.slang"

// Fast single-tap volumetric Virtual Shadow Map lookup along a mid-air raymarch point (no surface normal-offset needed).
float sampleVolumetricVirtualShadowVisibility(Sampler2D virtualShadowPhysicalAtlasTexture,
                                              VirtualShadowMapUniforms virtualShadowMapUniforms,
                                              VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer,
                                              float3 anchorPointMeters, float eyeDistanceMeters,
                                              out bool sampledValidOut) {
    sampledValidOut = false;
    const float sunElevationFade = virtualShadowMapUniforms.sunElevationFadeAndFadeEndMeters.x;
    const float farFadeEndMeters = virtualShadowMapUniforms.sunElevationFadeAndFadeEndMeters.w;
    if (abs(virtualShadowMapUniforms.lightDirectionAndActiveSelector.w - 1.0) > 0.25 ||
        sunElevationFade <= 1.0e-4 || eyeDistanceMeters >= farFadeEndMeters) {
        return 1.0;
    }

    const float3 lightSpacePointMeters =
        projectAnchorPointToVirtualShadowLightSpace(virtualShadowMapUniforms, anchorPointMeters);
    int2 initialGlobalPage = int2(0, 0);
    const int optimalLevel = resolveVirtualShadowClipmapLevel(
        virtualShadowMapUniforms, lightSpacePointMeters.xy, eyeDistanceMeters, 0, initialGlobalPage);
    if (optimalLevel < 0) {
        return 1.0;
    }

    [loop]
    for (int candidateLevel = optimalLevel; candidateLevel < int(virtualShadowClipmapLevelCount); ++candidateLevel) {
        const float4 levelMetrics = virtualShadowMapUniforms.clipmapLevelMetrics[candidateLevel];
        const float pageWorldSizeMeters = levelMetrics.x;
        const float texelWorldSizeMeters = levelMetrics.y;
        const float receiverDepthNormalized =
            (lightSpacePointMeters.z - texelWorldSizeMeters * 0.85 - levelMetrics.z) * levelMetrics.w;
        if (receiverDepthNormalized <= 0.0 || receiverDepthNormalized >= 1.0) {
            continue;
        }
        const int2 globalPageCoordinate = int2(floor(lightSpacePointMeters.xy / pageWorldSizeMeters));
        uint2 physicalTileCoordinate = uint2(0u, 0u);
        if (tryLookupVirtualShadowPhysicalTile(virtualShadowMapUniforms, virtualShadowPageTableBuffer, candidateLevel,
                                               globalPageCoordinate, physicalTileCoordinate)) {
            sampledValidOut = true;
            const float rawVisibility = sampleVirtualShadowSingleTap(
                virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer,
                candidateLevel, globalPageCoordinate, physicalTileCoordinate, pageWorldSizeMeters,
                lightSpacePointMeters.xy, receiverDepthNormalized);
            const float farFadeStartMeters = virtualShadowMapUniforms.observerAnchorAndFadeStartMeters.w;
            const float farFade = smoothstep(farFadeStartMeters, farFadeEndMeters, eyeDistanceMeters);
            return lerp(1.0, rawVisibility, sunElevationFade * (1.0 - farFade));
        }
    }
    return 1.0;
}

// Compact 6-step toroidal SurfaceLightingClipmap horizon shadow check for mid-air volumetric scattering so tall
// off-screen and far-field alpine ridges cast coherent mountain light shafts across valleys.
float evaluateVolumetricClipmapHorizonShadow(Sampler2DArray surfaceLightingClipmapHeightTexture,
                                             SurfaceClipmapUniforms surfaceClipmap, float2 chartMeters,
                                             float sampleElevationMeters, float3 radialUpUnit, float3 sunDirectionUnit,
                                             float planetRadiusMeters, float solarAngularRadiusRadians,
                                             float maximumPlanetaryReliefMeters) {
    const float outerFadeWeight = computeClipmapOuterFadeWeight(surfaceClipmap, chartMeters);
    if (outerFadeWeight <= 1.0e-4) {
        return 1.0;
    }
    const float sunSineElevation = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    if (sunSineElevation <= -0.02) {
        return 0.0;
    }
    const float3 tangentRaw = sunDirectionUnit - radialUpUnit * sunSineElevation;
    const float tangentLengthSquared = dot(tangentRaw, tangentRaw);
    if (tangentLengthSquared < 1.0e-10 || sunSineElevation >= 0.999) {
        return 1.0;
    }
    const float inverseTangentLength = rsqrt(tangentLengthSquared);
    const float sunCosineElevation = tangentLengthSquared * inverseTangentLength;
    const float sunTangent = sunSineElevation / max(sunCosineElevation, 1.0e-4);
    const float angularRadius = clamp(solarAngularRadiusRadians, 0.002, 0.05);
    const float lowerLimbTangent = sunTangent - angularRadius * (1.0 + sunTangent * sunTangent);
    const float upperLimbTangent = sunTangent + angularRadius * (1.0 + sunTangent * sunTangent);

    const float3 azimuthTangent = tangentRaw * inverseTangentLength;
    const float inversePlanetRadius = 1.0 / max(planetRadiusMeters, 1.0);
    const float2 lightChartStepPerMeter =
        (azimuthTangent.xz - (chartMeters * inversePlanetRadius) * azimuthTangent.y) / max(radialUpUnit.y, 0.05);

    const int baseRingIndex = resolveBaseClipmapRing(surfaceClipmap, chartMeters);
    if (baseRingIndex >= 4) {
        return 1.0;
    }

    static const float marchStepDistancesMeters[6] = {28.0, 72.0, 185.0, 480.0, 1250.0, 3200.0};
    float maximumHorizonTangent = -1.0e5;
    [unroll]
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        const float stepDistanceMeters = marchStepDistancesMeters[stepIndex];
        const float sphericalDropMeters = 0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius;
        if (lowerLimbTangent > 0.0 &&
            (stepDistanceMeters * lowerLimbTangent + sphericalDropMeters) > maximumPlanetaryReliefMeters) {
            break;
        }
        const int minimumRing = stepDistanceMeters < 90.0 ? 0 : (stepDistanceMeters < 380.0 ? 1 : 2);
        bool sampleValid = false;
        float sampledSpacingMeters = 0.0;
        const float4 sampledClipmap = sampleHeightAndEmissionClipmap(
            surfaceLightingClipmapHeightTexture, surfaceClipmap,
            chartMeters + lightChartStepPerMeter * stepDistanceMeters, max(baseRingIndex, minimumRing), sampleValid,
            sampledSpacingMeters);
        if (!sampleValid) {
            break;
        }
        const float biasMeters = 0.5 + 0.08 * sampledSpacingMeters;
        const float horizonTangent =
            (sampledClipmap.r - sampleElevationMeters - sphericalDropMeters - biasMeters) / stepDistanceMeters;
        maximumHorizonTangent = max(maximumHorizonTangent, horizonTangent);
        if (maximumHorizonTangent >= upperLimbTangent) {
            return 1.0 - outerFadeWeight;
        }
    }
    const float visibility =
        (maximumHorizonTangent <= lowerLimbTangent)
            ? 1.0
            : (1.0 - smoothstep(lowerLimbTangent, max(upperLimbTangent, lowerLimbTangent + 1.0e-4),
                                maximumHorizonTangent));
    return lerp(1.0, visibility, outerFadeWeight);
}
