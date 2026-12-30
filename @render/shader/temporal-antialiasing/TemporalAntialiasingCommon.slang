// Shared Temporal Antialiasing std140 frame uniforms, reversed-Z linear depth conversion, exact unjittered
// motion-vector & depth-disocclusion evaluation, Karis perceptual HDR tone-weighting, YCoCg variance clipping,
// and 5-tap Catmull-Rom bicubic history resampling (Karis 2014; Salvi 2016; Jimenez et al. 2016; docs/credits.md).
#pragma once

struct TemporalAntialiasingFrameUniforms {
    // Maps current eye-relative chart coordinates (w=1 for finite surface, w=0 for sky direction at infinity)
    // into previous frame unjittered clip space, preserving continuity across local tangent chart re-anchoring.
    float4x4 previousUnjitteredViewProjectionInCurrentChart;
    // xyz: current unit camera look direction in chart frame, w: nearPlaneMeters.
    float4 viewLookAndNearPlaneMeters;
    // xyz: current camera right vector scaled by tan(0.5 * verticalFieldOfView) * aspectRatio, w: farPlaneMeters.
    float4 viewRightScaledAndFarPlaneMeters;
    // xyz: current camera orthonormal up vector scaled by tan(0.5 * verticalFieldOfView), w: reserved.
    float4 viewUpScaledAndReserved;
    // xy: active viewport origin in full-resolution target pixels, zw: inverse active viewport width and height.
    float4 viewportOriginAndInverseSize;
    // xy: sub-pixel jitter in normalized device coordinates, zw: inverse full-target width and height.
    float4 subPixelJitterNormalizedDeviceAndInverseTargetSize;
    // x: targetWidthPixels, y: targetHeightPixels, z: viewportOriginX, w: viewportOriginY.
    uint4 targetAndViewportDimensions;
    // x: viewportWidthPixels, y: viewportHeightPixels, z: halfResolutionWidthPixels, w: halfResolutionHeightPixels.
    uint4 viewportAndHalfResolutionDimensions;
    // x: historyResetFlag, y: frameSequenceIndex, z: depthSourceFlags (bit0=visibility, bit1=postOpaque), w: historyCount.
    uint4 temporalFlagsAndCounters;
    // x: varianceClipGammaStatic, y: varianceClipGammaMoving, z: minBlendWeight, w: maxBlendWeight.
    float4 resolveTuningParameters;
};

static const float temporalMaximumSafeLinearRadiance = 64000.0;
static const float temporalMaximumHalfFloatLinearDepthMeters = 65000.0;
static const uint temporalDepthSourceVisibilityBufferBit = 1u;
static const uint temporalDepthSourcePostOpaqueTextureBit = 2u;

struct TemporalMotionEvaluation {
    float2 velocityTargetSpace;
    float2 previousTargetCoordinate;
    float previousExpectedLinearDepthMeters;
    bool previousInViewportBounds;
    bool isSkyPixel;
};

float3 sanitizeTemporalLinearRadiance(float3 radiance) {
    const float3 finiteRadiance = select(isfinite(radiance), radiance, float3(0.0, 0.0, 0.0));
    return clamp(finiteRadiance, float3(0.0, 0.0, 0.0),
                 float3(temporalMaximumSafeLinearRadiance, temporalMaximumSafeLinearRadiance,
                        temporalMaximumSafeLinearRadiance));
}

float evaluateTemporalLuminance(float3 linearRadiance) {
    return max(dot(linearRadiance, float3(0.2126, 0.7152, 0.0722)), 0.0);
}

// Reversible Karis (2014) luminance tone-weighting suppresses HDR fireflies during clipping & temporal integration.
float3 compressLinearRadianceKaris(float3 linearRadiance) {
    const float3 sanitized = sanitizeTemporalLinearRadiance(linearRadiance);
    return sanitized / (1.0 + evaluateTemporalLuminance(sanitized));
}

float3 expandLinearRadianceKaris(float3 compressedRadiance) {
    const float3 clamped = max(compressedRadiance, float3(0.0, 0.0, 0.0));
    const float compressedLuminance = evaluateTemporalLuminance(clamped);
    const float denominator = max(1.0 - compressedLuminance, 1.0e-4);
    return sanitizeTemporalLinearRadiance(clamped / denominator);
}

float3 convertRgbToYCoCg(float3 colorRgb) {
    const float luminanceY = 0.25 * colorRgb.r + 0.5 * colorRgb.g + 0.25 * colorRgb.b;
    const float chrominanceOrange = 0.5 * colorRgb.r - 0.5 * colorRgb.b;
    const float chrominanceGreen = -0.25 * colorRgb.r + 0.5 * colorRgb.g - 0.25 * colorRgb.b;
    return float3(luminanceY, chrominanceOrange, chrominanceGreen);
}

float3 convertYCoCgToRgb(float3 colorYCoCg) {
    const float temporary = colorYCoCg.x - colorYCoCg.z;
    return float3(temporary + colorYCoCg.y, colorYCoCg.x + colorYCoCg.z, temporary - colorYCoCg.y);
}

float convertTemporalReversedZToLinearDepthMeters(float deviceDepth, float nearPlaneMeters, float farPlaneMeters) {
    return (nearPlaneMeters * farPlaneMeters) /
           max(nearPlaneMeters + deviceDepth * (farPlaneMeters - nearPlaneMeters), 1.0e-7);
}

// Computes exact unjittered screen-space velocity in full-target texture coordinates from current visibility depth
// (or direction at infinity for sky pixels) and previousUnjitteredViewProjectionInCurrentChart.
TemporalMotionEvaluation evaluateTemporalPixelMotion(uint2 fullPixelCoordinate, float deviceDepth,
                                                     TemporalAntialiasingFrameUniforms frameUniforms) {
    TemporalMotionEvaluation evaluation;
    evaluation.velocityTargetSpace = float2(0.0, 0.0);
    evaluation.previousTargetCoordinate =
        (float2(fullPixelCoordinate) + float2(0.5, 0.5)) *
        frameUniforms.subPixelJitterNormalizedDeviceAndInverseTargetSize.zw;
    evaluation.previousExpectedLinearDepthMeters = 0.0;
    evaluation.previousInViewportBounds = false;
    evaluation.isSkyPixel = deviceDepth <= 1.0e-7;

    const float2 viewportFraction =
        (float2(fullPixelCoordinate) + float2(0.5, 0.5) - frameUniforms.viewportOriginAndInverseSize.xy) *
        frameUniforms.viewportOriginAndInverseSize.zw;
    const float2 screenNormalizedDevice = float2(viewportFraction.x * 2.0 - 1.0, 1.0 - viewportFraction.y * 2.0);
    const float2 unjitteredNormalizedDevice =
        screenNormalizedDevice - frameUniforms.subPixelJitterNormalizedDeviceAndInverseTargetSize.xy;

    const float3 eyeRelativeRay =
        frameUniforms.viewLookAndNearPlaneMeters.xyz +
        frameUniforms.viewRightScaledAndFarPlaneMeters.xyz * unjitteredNormalizedDevice.x +
        frameUniforms.viewUpScaledAndReserved.xyz * unjitteredNormalizedDevice.y;

    float4 previousClipPosition;
    if (!evaluation.isSkyPixel) {
        const float nearPlaneMeters = max(frameUniforms.viewLookAndNearPlaneMeters.w, 0.05);
        const float farPlaneMeters = max(frameUniforms.viewRightScaledAndFarPlaneMeters.w, 100.0);
        const float currentLinearDepthMeters =
            convertTemporalReversedZToLinearDepthMeters(deviceDepth, nearPlaneMeters, farPlaneMeters);
        const float3 eyeRelativePositionMeters = eyeRelativeRay * currentLinearDepthMeters;
        previousClipPosition =
            mul(frameUniforms.previousUnjitteredViewProjectionInCurrentChart, float4(eyeRelativePositionMeters, 1.0));
        if (previousClipPosition.w <= nearPlaneMeters * 0.5) {
            return evaluation;
        }
        evaluation.previousExpectedLinearDepthMeters = previousClipPosition.w;
    } else {
        previousClipPosition =
            mul(frameUniforms.previousUnjitteredViewProjectionInCurrentChart, float4(eyeRelativeRay, 0.0));
        if (previousClipPosition.w <= 1.0e-5) {
            return evaluation;
        }
        evaluation.previousExpectedLinearDepthMeters = 0.0;
    }

    const float2 previousNormalizedDevice = previousClipPosition.xy / previousClipPosition.w;
    const float2 deltaNormalizedDevice = previousNormalizedDevice - unjitteredNormalizedDevice;
    const float2 deltaViewportFraction = float2(0.5 * deltaNormalizedDevice.x, -0.5 * deltaNormalizedDevice.y);
    const float2 previousViewportFraction = viewportFraction + deltaViewportFraction;
    const float2 viewportScaleToTarget =
        float2(frameUniforms.viewportAndHalfResolutionDimensions.xy) *
        frameUniforms.subPixelJitterNormalizedDeviceAndInverseTargetSize.zw;

    evaluation.velocityTargetSpace = deltaViewportFraction * viewportScaleToTarget;
    evaluation.previousTargetCoordinate =
        (float2(fullPixelCoordinate) + float2(0.5, 0.5)) *
            frameUniforms.subPixelJitterNormalizedDeviceAndInverseTargetSize.zw +
        evaluation.velocityTargetSpace;
    evaluation.previousInViewportBounds =
        all(previousViewportFraction >= float2(0.0, 0.0)) && all(previousViewportFraction <= float2(1.0, 1.0));
    return evaluation;
}

// 4-tap closest-match depth disocclusion test against the previous frame's half-resolution linear depth buffer.
// Avoids false self-disocclusion along thin sub-pixel rock silhouettes while immediately rejecting newly uncovered
// background pixels and moving dynamic voxels.
float evaluateDepthDisocclusionConfidence(Sampler2D previousHalfResolutionLinearDepthTexture,
                                          TemporalMotionEvaluation motionEvaluation,
                                          TemporalAntialiasingFrameUniforms frameUniforms) {
    if (frameUniforms.temporalFlagsAndCounters.x != 0u || !motionEvaluation.previousInViewportBounds) {
        return 0.0;
    }
    const float2 halfDimensions = float2(max(frameUniforms.viewportAndHalfResolutionDimensions.zw, uint2(1u, 1u)));
    const float2 inverseHalfDimensions = float2(1.0, 1.0) / halfDimensions;
    const float2 minimumHalfCoordinate = float2(0.5, 0.5) * inverseHalfDimensions;
    const float2 maximumHalfCoordinate = (halfDimensions - float2(0.5, 0.5)) * inverseHalfDimensions;

    const float2 continuousHalfTexel = motionEvaluation.previousTargetCoordinate * halfDimensions - float2(0.5, 0.5);
    const float2 baseHalfTexel = floor(continuousHalfTexel);
    const float depth00 = previousHalfResolutionLinearDepthTexture.SampleLevel(
        clamp((baseHalfTexel + float2(0.5, 0.5)) * inverseHalfDimensions, minimumHalfCoordinate, maximumHalfCoordinate), 0.0).r;
    const float depth10 = previousHalfResolutionLinearDepthTexture.SampleLevel(
        clamp((baseHalfTexel + float2(1.5, 0.5)) * inverseHalfDimensions, minimumHalfCoordinate, maximumHalfCoordinate), 0.0).r;
    const float depth01 = previousHalfResolutionLinearDepthTexture.SampleLevel(
        clamp((baseHalfTexel + float2(0.5, 1.5)) * inverseHalfDimensions, minimumHalfCoordinate, maximumHalfCoordinate), 0.0).r;
    const float depth11 = previousHalfResolutionLinearDepthTexture.SampleLevel(
        clamp((baseHalfTexel + float2(1.5, 1.5)) * inverseHalfDimensions, minimumHalfCoordinate, maximumHalfCoordinate), 0.0).r;

    if (motionEvaluation.isSkyPixel) {
        const float minimumDepth = min(min(depth00, depth10), min(depth01, depth11));
        return minimumDepth <= 1.0e-4 ? 1.0 : 0.0;
    }

    const float expectedDepth =
        min(motionEvaluation.previousExpectedLinearDepthMeters, temporalMaximumHalfFloatLinearDepthMeters);
    const float error00 = depth00 > 1.0e-4 ? abs(depth00 - expectedDepth) : 1.0e9;
    const float error10 = depth10 > 1.0e-4 ? abs(depth10 - expectedDepth) : 1.0e9;
    const float error01 = depth01 > 1.0e-4 ? abs(depth01 - expectedDepth) : 1.0e9;
    const float error11 = depth11 > 1.0e-4 ? abs(depth11 - expectedDepth) : 1.0e9;
    const float minimumDepthError = min(min(error00, error10), min(error01, error11));
    const float depthToleranceMeters = max(0.06 * expectedDepth, 0.25);
    return 1.0 - smoothstep(depthToleranceMeters, depthToleranceMeters * 2.5, minimumDepthError);
}

// Karis (2014) ray-AABB clip pulling out-of-bounds history toward neighborhood center without corner hue shifts.
float3 clipHistoryYCoCgToVarianceBox(float3 historyYCoCg, float3 minimumBounds, float3 maximumBounds) {
    const float3 boxCenter = 0.5 * (maximumBounds + minimumBounds);
    const float3 boxHalfExtent = max(0.5 * (maximumBounds - minimumBounds), float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 displacement = historyYCoCg - boxCenter;
    const float3 normalizedDisplacement = abs(displacement / boxHalfExtent);
    const float maximumRatio =
        max(normalizedDisplacement.x, max(normalizedDisplacement.y, normalizedDisplacement.z));
    if (maximumRatio > 1.0) {
        return boxCenter + displacement / maximumRatio;
    }
    return historyYCoCg;
}

// 5-tap Catmull-Rom bicubic history filter (Jimenez et al. 2016 / Karis 2014) preventing bilinear history blur.
float3 sampleHistoryCatmullRom5Tap(Sampler2D historyTexture, float2 targetCoordinate, float2 targetDimensions,
                                   float2 inverseTargetDimensions, float2 minimumViewportCoordinate,
                                   float2 maximumViewportCoordinate) {
    const float2 samplePosition = targetCoordinate * targetDimensions;
    const float2 texelCenter = floor(samplePosition - float2(0.5, 0.5)) + float2(0.5, 0.5);
    const float2 fraction = samplePosition - texelCenter;
    const float2 fractionSquared = fraction * fraction;

    const float2 weight0 = fraction * (-0.5 + fraction * (1.0 - 0.5 * fraction));
    const float2 weight1 = 1.0 + fractionSquared * (-2.5 + 1.5 * fraction);
    const float2 weight2 = fraction * (0.5 + fraction * (2.0 - 1.5 * fraction));
    const float2 weight3 = fractionSquared * (-0.5 + 0.5 * fraction);
    const float2 weight12 = weight1 + weight2;
    const float2 offset12 = weight2 / max(weight12, float2(1.0e-5, 1.0e-5));

    const float2 coordinate0 = clamp((texelCenter - float2(1.0, 1.0)) * inverseTargetDimensions,
                                     minimumViewportCoordinate, maximumViewportCoordinate);
    const float2 coordinate3 = clamp((texelCenter + float2(2.0, 2.0)) * inverseTargetDimensions,
                                     minimumViewportCoordinate, maximumViewportCoordinate);
    const float2 coordinate12 = clamp((texelCenter + offset12) * inverseTargetDimensions, minimumViewportCoordinate,
                                      maximumViewportCoordinate);

    const float3 sampleTop =
        sanitizeTemporalLinearRadiance(historyTexture.SampleLevel(float2(coordinate12.x, coordinate0.y), 0.0).rgb);
    const float3 sampleLeft =
        sanitizeTemporalLinearRadiance(historyTexture.SampleLevel(float2(coordinate0.x, coordinate12.y), 0.0).rgb);
    const float3 sampleCenter =
        sanitizeTemporalLinearRadiance(historyTexture.SampleLevel(float2(coordinate12.x, coordinate12.y), 0.0).rgb);
    const float3 sampleRight =
        sanitizeTemporalLinearRadiance(historyTexture.SampleLevel(float2(coordinate3.x, coordinate12.y), 0.0).rgb);
    const float3 sampleBottom =
        sanitizeTemporalLinearRadiance(historyTexture.SampleLevel(float2(coordinate12.x, coordinate3.y), 0.0).rgb);

    const float weightTop = weight12.x * weight0.y;
    const float weightLeft = weight0.x * weight12.y;
    const float weightCenter = weight12.x * weight12.y;
    const float weightRight = weight3.x * weight12.y;
    const float weightBottom = weight12.x * weight3.y;
    const float totalWeight = max(weightTop + weightLeft + weightCenter + weightRight + weightBottom, 1.0e-5);

    const float3 filtered = (sampleTop * weightTop + sampleLeft * weightLeft + sampleCenter * weightCenter +
                             sampleRight * weightRight + sampleBottom * weightBottom) /
                            totalWeight;
    return sanitizeTemporalLinearRadiance(filtered);
}
