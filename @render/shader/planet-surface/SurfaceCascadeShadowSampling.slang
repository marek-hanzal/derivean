// 4-cascade parallel-split directional shadow map sampling reaching 4,800 m (Zhang, Sun, Xu & Lun 2006) with
// normal-offset plus slope-scaled depth bias, 8-tap interleaved-gradient-noise rotated Vogel-disk percentage-closer
// filtering (Jimenez 2014), smooth inter-cascade transitions, and seamless far-field handoff into
// SurfaceLightingClipmap.
#pragma once

struct CascadeShadowShaderUniforms {
    // Eye-relative chart-space (pointMeters - eyeMeters) to standard [0, 1] orthographic light clip-space matrices.
    float4x4 lightViewProjectionMatrices[4];
    // Per cascade: x = splitFarMeters, y = worldUnitsPerTexel, z = depthRangeMeters, w = normalOffsetScale.
    float4 cascadeMetrics[4];
    // x = shadowActiveFlag (> 0.5), y = activeLightSelector (0 = none, 1 = sun, 2 = moon),
    // z = horizonBlendStartMeters (3800 m), w = horizonBlendEndMeters (4800 m).
    float4 activeAndBlendParameters;
    // xyz = camera forward unit vector in chart axes, w = inverseShadowMapResolution (1 / 2048).
    float4 cameraForwardAndInverseResolution;
    // x = inverseDoubleHalfWidth, y = inverseDoubleHalfHeight, z = screenOcclusionActiveFlag (> 0.5), w = 0.0.
    float4 screenOcclusionCoordinateScaleAndActive;
};

float evaluateCascadeShadowGradientNoise(float2 screenPixelPosition) {
    return frac(52.9829189 * frac(dot(screenPixelPosition, float2(0.06711056, 0.00583715))));
}

float sampleSingleCascadeVisibility(Sampler2DArray cascadeShadowDepthArray,
                                    CascadeShadowShaderUniforms shadowUniforms, int cascadeIndex,
                                    float3 surfaceOffsetFromEyeMeters, float3 surfaceNormalUnit,
                                    float3 lightDirectionUnit, float2 screenPixelPosition, out bool insideBoundsOut) {
    const float4 metrics = shadowUniforms.cascadeMetrics[cascadeIndex];
    const float worldUnitsPerTexel = metrics.y;
    const float depthRangeMeters = max(metrics.z, 1.0);
    const float normalDotLight = clamp(dot(surfaceNormalUnit, lightDirectionUnit), 0.0, 1.0);
    const float sineOfLightAngle = sqrt(max(1.0 - normalDotLight * normalDotLight, 0.0));

    // Normal-offset plus slope-scaled depth bias prevents grazing-slope shadow acne across 0..4.8 km cascades
    // while keeping close-up boulder and overhang contact bases grounded without peter-panning.
    const float normalOffsetMeters = worldUnitsPerTexel * (0.65 + 1.55 * sineOfLightAngle) * metrics.w;
    const float depthBiasMeters =
        worldUnitsPerTexel * min(0.45 + 0.85 * sineOfLightAngle / max(normalDotLight, 0.22), 3.4);
    const float3 biasedEyeRelativePosition = surfaceOffsetFromEyeMeters + surfaceNormalUnit * normalOffsetMeters;
    const float4 lightClip =
        mul(shadowUniforms.lightViewProjectionMatrices[cascadeIndex], float4(biasedEyeRelativePosition, 1.0));
    const float2 shadowTextureCoordinate = float2(0.5 * lightClip.x + 0.5, 0.5 - 0.5 * lightClip.y);
    const float receiverDepth = lightClip.z - (depthBiasMeters / depthRangeMeters);

    const float inverseResolution = shadowUniforms.cameraForwardAndInverseResolution.w;
    const float edgeMargin = 2.75 * inverseResolution;
    if (shadowTextureCoordinate.x < edgeMargin || shadowTextureCoordinate.x > 1.0 - edgeMargin ||
        shadowTextureCoordinate.y < edgeMargin || shadowTextureCoordinate.y > 1.0 - edgeMargin ||
        receiverDepth <= 0.0 || receiverDepth >= 1.0) {
        insideBoundsOut = false;
        return 1.0;
    }
    insideBoundsOut = true;

    // Pre-baked 8-tap Vogel spiral offsets (sqrt((i + 0.5) / 8) * (cos(i * goldenAngle), sin(i * goldenAngle)))
    // rotated per pixel by a single sincos pair instead of 16 trig + 8 sqrt calls per cascade sample.
    static const float2 vogelDiskOffsets[8] = {
        float2(0.25000000, 0.00000000),
        float2(-0.31936647, 0.29241248),
        float2(0.04877796, -0.55688483),
        float2(0.42209876, 0.50924713),
        float2(-0.71869195, -0.21443393),
        float2(0.73308879, -0.38740266),
        float2(-0.37121941, 0.82139890),
        float2(-0.27386299, -0.92870828),
    };
    const float rotationAngleRadians = evaluateCascadeShadowGradientNoise(screenPixelPosition) * 6.2831853;
    float rotationSine;
    float rotationCosine;
    sincos(rotationAngleRadians, rotationSine, rotationCosine);
    const float cascadeDistanceFraction = float(cascadeIndex) * (1.0 / 3.0);
    const float filterRadiusTextureSpace = lerp(1.65, 2.05, cascadeDistanceFraction) * inverseResolution;
    const float2 rotatedAxisX = float2(rotationCosine, rotationSine) * filterRadiusTextureSpace;
    const float2 rotatedAxisY = float2(-rotationSine, rotationCosine) * filterRadiusTextureSpace;
    const float cascadeLayer = float(cascadeIndex);
    float visibleTapSum = 0.0;
    if (cascadeIndex < 2) {
        [unroll]
        for (int tapIndex = 0; tapIndex < 8; ++tapIndex) {
            const float2 baseOffset = vogelDiskOffsets[tapIndex];
            const float2 tapOffset = rotatedAxisX * baseOffset.x + rotatedAxisY * baseOffset.y;
            const float blockerDepth =
                cascadeShadowDepthArray.SampleLevel(float3(shadowTextureCoordinate + tapOffset, cascadeLayer), 0.0).r;
            visibleTapSum += (receiverDepth <= blockerDepth) ? 1.0 : 0.0;
        }
        return visibleTapSum * 0.125;
    }
    // Distant cascades (180..4800 m): 4-tap interleaved-gradient-rotated Vogel disk halves shadow fetches across ~90%
    // of high-DPI pixels while TAA + smooth cascade penumbra keep mountain shadows crisp and noise-free.
    static const float2 vogelDiskOffsetsFour[4] = {
        float2(0.35355339, 0.00000000),
        float2(-0.45165239, 0.41353370),
        float2(0.06898245, -0.78755409),
        float2(0.59693780, 0.72018419),
    };
    [unroll]
    for (int tapIndex = 0; tapIndex < 4; ++tapIndex) {
        const float2 baseOffset = vogelDiskOffsetsFour[tapIndex];
        const float2 tapOffset = rotatedAxisX * baseOffset.x + rotatedAxisY * baseOffset.y;
        const float blockerDepth =
            cascadeShadowDepthArray.SampleLevel(float3(shadowTextureCoordinate + tapOffset, cascadeLayer), 0.0).r;
        visibleTapSum += (receiverDepth <= blockerDepth) ? 1.0 : 0.0;
    }
    return visibleTapSum * 0.25;
}

float evaluateCascadeShadowVisibility(Sampler2DArray cascadeShadowDepthArray,
                                      CascadeShadowShaderUniforms shadowUniforms, float targetLightSelector,
                                      float3 surfaceOffsetFromEyeMeters, float3 surfaceNormalUnit,
                                      float3 lightDirectionUnit, float2 screenPixelPosition) {
    if (shadowUniforms.activeAndBlendParameters.x <= 0.5 ||
        abs(shadowUniforms.activeAndBlendParameters.y - targetLightSelector) > 0.25) {
        return 1.0;
    }
    const float viewDepthMeters =
        dot(surfaceOffsetFromEyeMeters, shadowUniforms.cameraForwardAndInverseResolution.xyz);
    const float horizonBlendStartMeters = shadowUniforms.activeAndBlendParameters.z;
    const float horizonBlendEndMeters = shadowUniforms.activeAndBlendParameters.w;
    if (viewDepthMeters <= 0.0 || viewDepthMeters >= horizonBlendEndMeters) {
        return 1.0;
    }

    const float splitZeroFarMeters = shadowUniforms.cascadeMetrics[0].x;
    const float splitOneFarMeters = shadowUniforms.cascadeMetrics[1].x;
    const float splitTwoFarMeters = shadowUniforms.cascadeMetrics[2].x;
    int primaryCascadeIndex = 3;
    if (viewDepthMeters < splitZeroFarMeters) {
        primaryCascadeIndex = 0;
    } else if (viewDepthMeters < splitOneFarMeters) {
        primaryCascadeIndex = 1;
    } else if (viewDepthMeters < splitTwoFarMeters) {
        primaryCascadeIndex = 2;
    }

    bool primaryInside = false;
    float resolvedVisibility = sampleSingleCascadeVisibility(
        cascadeShadowDepthArray, shadowUniforms, primaryCascadeIndex, surfaceOffsetFromEyeMeters, surfaceNormalUnit,
        lightDirectionUnit, screenPixelPosition, primaryInside);
    if (!primaryInside) {
        if (primaryCascadeIndex < 3) {
            bool fallbackInside = false;
            resolvedVisibility = sampleSingleCascadeVisibility(
                cascadeShadowDepthArray, shadowUniforms, primaryCascadeIndex + 1, surfaceOffsetFromEyeMeters,
                surfaceNormalUnit, lightDirectionUnit, screenPixelPosition, fallbackInside);
            if (!fallbackInside) {
                return 1.0;
            }
        } else {
            return 1.0;
        }
    } else if (primaryCascadeIndex < 3) {
        const float primarySplitFarMeters = shadowUniforms.cascadeMetrics[primaryCascadeIndex].x;
        const float cascadeTransitionFactor =
            smoothstep(0.85 * primarySplitFarMeters, primarySplitFarMeters, viewDepthMeters);
        if (cascadeTransitionFactor > 1.0e-3) {
            bool nextInside = false;
            const float nextCascadeVisibility = sampleSingleCascadeVisibility(
                cascadeShadowDepthArray, shadowUniforms, primaryCascadeIndex + 1, surfaceOffsetFromEyeMeters,
                surfaceNormalUnit, lightDirectionUnit, screenPixelPosition, nextInside);
            if (nextInside) {
                resolvedVisibility = lerp(resolvedVisibility, nextCascadeVisibility, cascadeTransitionFactor);
            }
        }
    }

    const float farHorizonFade = smoothstep(horizonBlendStartMeters, horizonBlendEndMeters, viewDepthMeters);
    return lerp(resolvedVisibility, 1.0, farHorizonFade);
}

float sampleScreenSpaceAmbientOcclusion(Sampler2D screenSpaceAmbientOcclusionTexture,
                                        CascadeShadowShaderUniforms shadowUniforms, float2 screenPixelPosition) {
    if (shadowUniforms.screenOcclusionCoordinateScaleAndActive.z <= 0.5) {
        return 1.0;
    }
    const float2 sampleTextureCoordinate =
        (screenPixelPosition + float2(0.5, 0.5)) * shadowUniforms.screenOcclusionCoordinateScaleAndActive.xy;
    return saturate(screenSpaceAmbientOcclusionTexture.SampleLevel(sampleTextureCoordinate, 0.0).r);
}
