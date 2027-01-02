// Pixel-sharp Clipmap Virtual Shadow Map sampling with normal-offset + slope-scaled depth bias, page-boundary-safe
// virtual-space neighbor resolution, rotated Vogel-disk PCF (Jimenez 2014; Reeves et al. 1987; Fernando 2005;
// Epic Games / Wright, Karis & Wihlidal 2021-2022; see docs/credits.md), smooth inter-level cross-fading, and
// seamless far-field handoff into SurfaceLightingClipmap horizon shadows.
#pragma once

#include "virtual-shadow-maps/VirtualShadowMapShared.slang"

float evaluateVirtualShadowGradientNoise(float2 screenPositionPixels) {
    return frac(52.9829189 * frac(dot(screenPositionPixels, float2(0.06711056, 0.00583715))));
}

bool tryLookupVirtualShadowPhysicalTile(VirtualShadowMapUniforms virtualShadowUniforms,
                                        VirtualShadowPageTableReadBuffer pageTableBuffer, int clipmapLevel,
                                        int2 globalPageCoordinate, out uint2 physicalTileCoordinateOut) {
    const int2 minimumPageCoordinate = virtualShadowUniforms.clipmapMinimumPageAndReserved[clipmapLevel].xy;
    if (!isGlobalPageInsideClipmapWindow(globalPageCoordinate, minimumPageCoordinate, 0)) {
        physicalTileCoordinateOut = uint2(0u, 0u);
        return false;
    }
    const uint virtualSlotIndex = computeVirtualShadowPageSlotIndex(uint(clipmapLevel), globalPageCoordinate);
    const uint entry = loadVirtualShadowPageTableEntry(pageTableBuffer, virtualSlotIndex);
    if ((entry & (virtualShadowFlagAllocated | virtualShadowFlagValidDepth)) !=
        (virtualShadowFlagAllocated | virtualShadowFlagValidDepth)) {
        physicalTileCoordinateOut = uint2(0u, 0u);
        return false;
    }
    const uint physicalPageIndex = entry & virtualShadowPhysicalPageIndexMask;
    physicalTileCoordinateOut = uint2(physicalPageIndex % virtualShadowPhysicalAtlasSidePages,
                                      physicalPageIndex / virtualShadowPhysicalAtlasSidePages);
    return true;
}

float sampleVirtualShadowSingleTap(Sampler2D physicalAtlasTexture, VirtualShadowMapUniforms virtualShadowUniforms,
                                   VirtualShadowPageTableReadBuffer pageTableBuffer, int clipmapLevel,
                                   int2 centerGlobalPage, uint2 centerPhysicalTile, float pageWorldSizeMeters,
                                   float2 tapLightPlaneMeters, float receiverDepthNormalized) {
    const int2 tapGlobalPage = int2(floor(tapLightPlaneMeters / pageWorldSizeMeters));
    uint2 tapPhysicalTile = centerPhysicalTile;
    int2 resolvedGlobalPage = centerGlobalPage;
    if (tapGlobalPage.x != centerGlobalPage.x || tapGlobalPage.y != centerGlobalPage.y) {
        uint2 neighborPhysicalTile = uint2(0u, 0u);
        if (tryLookupVirtualShadowPhysicalTile(virtualShadowUniforms, pageTableBuffer, clipmapLevel, tapGlobalPage,
                                               neighborPhysicalTile)) {
            tapPhysicalTile = neighborPhysicalTile;
            resolvedGlobalPage = tapGlobalPage;
        }
    }
    const float halfTexelInset = 0.5 / float(virtualShadowPageResolutionTexels);
    const float2 rawLocalCoordinate =
        (tapLightPlaneMeters - float2(resolvedGlobalPage) * pageWorldSizeMeters) / pageWorldSizeMeters;
    const float localNormalizedX = clamp(rawLocalCoordinate.x, halfTexelInset, 1.0 - halfTexelInset);
    const float localNormalizedY = clamp(1.0 - rawLocalCoordinate.y, halfTexelInset, 1.0 - halfTexelInset);
    const float inverseAtlasSidePages = 1.0 / float(virtualShadowPhysicalAtlasSidePages);
    const float2 atlasTextureCoordinate =
        float2(float(tapPhysicalTile.x) + localNormalizedX, float(tapPhysicalTile.y) + localNormalizedY) *
        inverseAtlasSidePages;
    const float blockerDepthNormalized = physicalAtlasTexture.SampleLevel(atlasTextureCoordinate, 0.0).r;
    return (receiverDepthNormalized <= blockerDepthNormalized) ? 1.0 : 0.0;
}

float sampleVirtualShadowClipmapLevel(Sampler2D physicalAtlasTexture, VirtualShadowMapUniforms virtualShadowUniforms,
                                      VirtualShadowPageTableReadBuffer pageTableBuffer, int clipmapLevel,
                                      float3 anchorPointMeters, float3 surfaceNormalUnit, float3 lightDirectionUnit,
                                      float2 screenPositionPixels, out bool sampledValidOut) {
    const float4 levelMetrics = virtualShadowUniforms.clipmapLevelMetrics[clipmapLevel];
    const float pageWorldSizeMeters = levelMetrics.x;
    const float texelWorldSizeMeters = levelMetrics.y;
    const float minimumLightDepthMeters = levelMetrics.z;
    const float inverseDepthSpanMeters = levelMetrics.w;

    const float normalDotLight = clamp(dot(surfaceNormalUnit, lightDirectionUnit), 0.0, 1.0);
    const float sineOfLightAngle = sqrt(max(1.0 - normalDotLight * normalDotLight, 0.0));

    // Normal-offset + slope-scaled depth bias prevents grazing-angle shadow acne without detaching contact bases.
    const float normalOffsetMeters = texelWorldSizeMeters * (0.75 + 1.65 * sineOfLightAngle);
    const float depthBiasMeters =
        texelWorldSizeMeters * min(0.45 + 0.90 * sineOfLightAngle / max(normalDotLight, 0.22), 3.2);
    const float3 biasedAnchorPointMeters = anchorPointMeters + surfaceNormalUnit * normalOffsetMeters;
    const float3 lightSpacePointMeters =
        projectAnchorPointToVirtualShadowLightSpace(virtualShadowUniforms, biasedAnchorPointMeters);
    const float receiverDepthNormalized =
        (lightSpacePointMeters.z - depthBiasMeters - minimumLightDepthMeters) * inverseDepthSpanMeters;
    if (receiverDepthNormalized <= 0.0 || receiverDepthNormalized >= 1.0) {
        sampledValidOut = false;
        return 1.0;
    }

    const int2 centerGlobalPage = int2(floor(lightSpacePointMeters.xy / pageWorldSizeMeters));
    uint2 centerPhysicalTile = uint2(0u, 0u);
    if (!tryLookupVirtualShadowPhysicalTile(virtualShadowUniforms, pageTableBuffer, clipmapLevel, centerGlobalPage,
                                            centerPhysicalTile)) {
        sampledValidOut = false;
        return 1.0;
    }
    sampledValidOut = true;

    const float rotationAngleRadians = evaluateVirtualShadowGradientNoise(screenPositionPixels) * 6.2831853;
    float sineRotation = 0.0;
    float cosineRotation = 1.0;
    sincos(rotationAngleRadians, sineRotation, cosineRotation);
    const float filterRadiusMeters = texelWorldSizeMeters * 1.45;
    const float2 rotatedAxisX = float2(cosineRotation, sineRotation) * filterRadiusMeters;
    const float2 rotatedAxisY = float2(-sineRotation, cosineRotation) * filterRadiusMeters;

    float visibleTapSum = 0.0;
    if (clipmapLevel <= 3) {
        // Near & mid clipmap levels (0.125 m .. 1.0 m texels): 8-tap rotated Vogel-disk PCF for crisp penumbras.
        static const float2 vogelDiskEightOffsets[8] = {
            float2(0.25000000, 0.00000000),
            float2(-0.31936647, 0.29241248),
            float2(0.04877796, -0.55688483),
            float2(0.42209876, 0.50924713),
            float2(-0.71869195, -0.21443393),
            float2(0.73308879, -0.38740266),
            float2(-0.37121941, 0.82139890),
            float2(-0.32049689, -0.91439056),
        };
        [unroll]
        for (int tapIndex = 0; tapIndex < 8; ++tapIndex) {
            const float2 baseOffset = vogelDiskEightOffsets[tapIndex];
            const float2 tapLightPlane =
                lightSpacePointMeters.xy + rotatedAxisX * baseOffset.x + rotatedAxisY * baseOffset.y;
            visibleTapSum += sampleVirtualShadowSingleTap(
                physicalAtlasTexture, virtualShadowUniforms, pageTableBuffer, clipmapLevel, centerGlobalPage,
                centerPhysicalTile, pageWorldSizeMeters, tapLightPlane, receiverDepthNormalized);
        }
        return visibleTapSum * 0.125;
    }

    // Far clipmap levels (2.0 m .. 64.0 m texels): compact 4-tap rotated Vogel-disk PCF.
    static const float2 vogelDiskFourOffsets[4] = {
        float2(0.35355339, 0.00000000),
        float2(-0.45165239, 0.41353370),
        float2(0.06898245, -0.78755409),
        float2(0.59693780, 0.72018419),
    };
    [unroll]
    for (int tapIndex = 0; tapIndex < 4; ++tapIndex) {
        const float2 baseOffset = vogelDiskFourOffsets[tapIndex];
        const float2 tapLightPlane =
            lightSpacePointMeters.xy + rotatedAxisX * baseOffset.x + rotatedAxisY * baseOffset.y;
        visibleTapSum += sampleVirtualShadowSingleTap(
            physicalAtlasTexture, virtualShadowUniforms, pageTableBuffer, clipmapLevel, centerGlobalPage,
            centerPhysicalTile, pageWorldSizeMeters, tapLightPlane, receiverDepthNormalized);
    }
    return visibleTapSum * 0.25;
}

float evaluateVirtualShadowMapVisibility(Sampler2D physicalAtlasTexture, VirtualShadowMapUniforms virtualShadowUniforms,
                                         VirtualShadowPageTableReadBuffer pageTableBuffer, float targetLightSelector,
                                         float3 anchorPointMeters, float3 surfaceNormalUnit, float3 lightDirectionUnit,
                                         float2 screenPositionPixels, float eyeDistanceMeters) {
    const float activeSelector = virtualShadowUniforms.lightDirectionAndActiveSelector.w;
    const float sunElevationFade = virtualShadowUniforms.sunElevationFadeAndFadeEndMeters.x;
    const float farFadeStartMeters = virtualShadowUniforms.observerAnchorAndFadeStartMeters.w;
    const float farFadeEndMeters = virtualShadowUniforms.sunElevationFadeAndFadeEndMeters.w;
    if (abs(activeSelector - targetLightSelector) > 0.25 || sunElevationFade <= 1.0e-4 ||
        eyeDistanceMeters >= farFadeEndMeters) {
        return 1.0;
    }

    const float3 lightSpacePointMeters =
        projectAnchorPointToVirtualShadowLightSpace(virtualShadowUniforms, anchorPointMeters);
    int2 unusedGlobalPage = int2(0, 0);
    const int optimalLevel = resolveVirtualShadowClipmapLevel(
        virtualShadowUniforms, lightSpacePointMeters.xy, eyeDistanceMeters, 1, unusedGlobalPage);
    if (optimalLevel < 0) {
        return 1.0;
    }

    // Walk upward from optimalLevel so any page still deferred under progressive streaming smoothly falls back to
    // the finest resident coarser clipmap level with zero popping or uninitialized shadow glitches.
    int resolvedLevel = -1;
    float resolvedVisibility = 1.0;
    [loop]
    for (int candidateLevel = optimalLevel; candidateLevel < int(virtualShadowClipmapLevelCount); ++candidateLevel) {
        bool sampledValid = false;
        const float levelVisibility = sampleVirtualShadowClipmapLevel(
            physicalAtlasTexture, virtualShadowUniforms, pageTableBuffer, candidateLevel, anchorPointMeters,
            surfaceNormalUnit, lightDirectionUnit, screenPositionPixels, sampledValid);
        if (sampledValid) {
            resolvedLevel = candidateLevel;
            resolvedVisibility = levelVisibility;
            break;
        }
    }
    if (resolvedLevel < 0) {
        return 1.0;
    }

    // Smoothly cross-fade across the outer 15% of the resolved clipmap level into the next coarser resident level.
    if (resolvedLevel + 1 < int(virtualShadowClipmapLevelCount)) {
        const float levelZeroTexelMeters = max(virtualShadowUniforms.lightRightAndLevelZeroTexelMeters.w, 1.0e-3);
        const float levelUpperDistanceMeters = 512.0 * levelZeroTexelMeters * exp2(float(resolvedLevel + 1));
        const float crossFadeWeight =
            smoothstep(levelUpperDistanceMeters * 0.85, levelUpperDistanceMeters, eyeDistanceMeters);
        if (crossFadeWeight > 1.0e-3) {
            bool coarseValid = false;
            const float coarseVisibility = sampleVirtualShadowClipmapLevel(
                physicalAtlasTexture, virtualShadowUniforms, pageTableBuffer, resolvedLevel + 1, anchorPointMeters,
                surfaceNormalUnit, lightDirectionUnit, screenPositionPixels, coarseValid);
            if (coarseValid) {
                resolvedVisibility = lerp(resolvedVisibility, coarseVisibility, crossFadeWeight);
            }
        }
    }

    const float farHorizonFade = smoothstep(farFadeStartMeters, farFadeEndMeters, eyeDistanceMeters);
    const float effectiveWeight = sunElevationFade * (1.0 - farHorizonFade);
    return lerp(1.0, resolvedVisibility, effectiveWeight);
}
