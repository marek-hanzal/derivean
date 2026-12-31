// Shared half-resolution Ground-Truth Ambient Occlusion compute body (Jimenez, Wu, Pesce & Jarabo 2016, Eqs. 1-6;
// interleaved gradient noise slice rotation from Jimenez 2014; see docs/credits.md).
// Instantiated cleanly for both unified Visibility Buffer depth (StructuredBuffer<uint>) and standalone D32_FLOAT
// depth textures with zero code duplication.
#pragma once

#include "screen-space-occlusion/ScreenSpaceOcclusionUniforms.slang"

#ifdef DERIVEAN_OCCLUSION_VISIBILITY_DEPTH_BUFFER
#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
WTexture2D<float2> rawOcclusionAndDepthOutput : register(u0, space1);
ConstantBuffer<ScreenSpaceOcclusionComputeUniforms> uniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms first, then read-only storage buffers; writable storage textures separately.
ConstantBuffer<ScreenSpaceOcclusionComputeUniforms> uniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
WTexture2D<float2> rawOcclusionAndDepthOutput;
#endif
#else
#ifdef DERIVEAN_DXIL
Sampler2D sceneDepthTexture : register(t0, space0) : register(s0, space0);
WTexture2D<float2> rawOcclusionAndDepthOutput : register(u0, space1);
ConstantBuffer<ScreenSpaceOcclusionComputeUniforms> uniforms : register(b0, space2);
#else
ConstantBuffer<ScreenSpaceOcclusionComputeUniforms> uniforms;
Sampler2D sceneDepthTexture;
WTexture2D<float2> rawOcclusionAndDepthOutput;
#endif
#endif

float evaluateScreenOcclusionGradientNoise(float2 pixelCoordinate) {
    return frac(52.9829189 * frac(dot(pixelCoordinate, float2(0.06711056, 0.00583715))));
}

float convertReversedZToLinearDepthMeters(float deviceDepth) {
    const float nearPlaneMeters = uniforms.projectionTangentsAndPlanes.z;
    const float farPlaneMeters = uniforms.projectionTangentsAndPlanes.w;
    return (nearPlaneMeters * farPlaneMeters) /
           max(nearPlaneMeters + deviceDepth * (farPlaneMeters - nearPlaneMeters), 1.0e-7);
}

float3 reconstructViewPositionFromPixel(float2 fullPixelCoordinate, float linearDepthMeters) {
    const float2 viewportFraction =
        (fullPixelCoordinate - uniforms.viewportOriginAndInverseSize.xy) * uniforms.viewportOriginAndInverseSize.zw;
    const float normalizedDeviceX = viewportFraction.x * 2.0 - 1.0;
    const float normalizedDeviceY = 1.0 - viewportFraction.y * 2.0;
    return float3(normalizedDeviceX * uniforms.projectionTangentsAndPlanes.x * linearDepthMeters,
                  normalizedDeviceY * uniforms.projectionTangentsAndPlanes.y * linearDepthMeters,
                  -linearDepthMeters);
}

float sampleDepthAtFullPixel(float2 fullPixelCoordinate) {
#ifdef DERIVEAN_OCCLUSION_VISIBILITY_DEPTH_BUFFER
    const uint targetWidth = max(uint(uniforms.depthTargetSizeAndInverseSize.x + 0.5), 1u);
    const uint targetHeight = max(uint(uniforms.depthTargetSizeAndInverseSize.y + 0.5), 1u);
    const int2 clampedPixel = clamp(int2(floor(fullPixelCoordinate)), int2(0, 0),
                                    int2(int(targetWidth) - 1, int(targetHeight) - 1));
    const uint pixelLinearIndex = uint(clampedPixel.y) * targetWidth + uint(clampedPixel.x);
#ifdef DERIVEAN_DXIL
    const uint depthBits = visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    const uint depthBits = visibilityDepthBuffer[pixelLinearIndex];
#endif
    return asfloat(depthBits);
#else
    const float2 clampedPixel =
        clamp(fullPixelCoordinate, float2(0.5, 0.5), uniforms.depthTargetSizeAndInverseSize.xy - float2(0.5, 0.5));
    return sceneDepthTexture.SampleLevel(clampedPixel * uniforms.depthTargetSizeAndInverseSize.zw, 0.0).r;
#endif
}

float3 reconstructEdgePreservingViewNormal(float2 centerPixel, float centerLinearDepthMeters,
                                           float3 centerViewPosition, float3 viewDirectionToCamera) {
    const float leftDepth = sampleDepthAtFullPixel(centerPixel + float2(-1.0, 0.0));
    const float rightDepth = sampleDepthAtFullPixel(centerPixel + float2(1.0, 0.0));
    const float upDepth = sampleDepthAtFullPixel(centerPixel + float2(0.0, -1.0));
    const float downDepth = sampleDepthAtFullPixel(centerPixel + float2(0.0, 1.0));

    const float leftLinear = leftDepth > 1.0e-7 ? convertReversedZToLinearDepthMeters(leftDepth) : 1.0e9;
    const float rightLinear = rightDepth > 1.0e-7 ? convertReversedZToLinearDepthMeters(rightDepth) : 1.0e9;
    const float upLinear = upDepth > 1.0e-7 ? convertReversedZToLinearDepthMeters(upDepth) : 1.0e9;
    const float downLinear = downDepth > 1.0e-7 ? convertReversedZToLinearDepthMeters(downDepth) : 1.0e9;

    const float3 tangentRight =
        (abs(rightLinear - centerLinearDepthMeters) <= abs(leftLinear - centerLinearDepthMeters) && rightLinear < 1.0e8)
            ? (reconstructViewPositionFromPixel(centerPixel + float2(1.0, 0.0), rightLinear) - centerViewPosition)
            : (leftLinear < 1.0e8
                   ? (centerViewPosition - reconstructViewPositionFromPixel(centerPixel + float2(-1.0, 0.0), leftLinear))
                   : float3(1.0, 0.0, 0.0));

    const float3 tangentUp =
        (abs(upLinear - centerLinearDepthMeters) <= abs(downLinear - centerLinearDepthMeters) && upLinear < 1.0e8)
            ? (reconstructViewPositionFromPixel(centerPixel + float2(0.0, -1.0), upLinear) - centerViewPosition)
            : (downLinear < 1.0e8
                   ? (centerViewPosition - reconstructViewPositionFromPixel(centerPixel + float2(0.0, 1.0), downLinear))
                   : float3(0.0, 1.0, 0.0));

    const float3 rawNormal = cross(tangentRight, tangentUp);
    const float normalLengthSquared = dot(rawNormal, rawNormal);
    if (normalLengthSquared <= 1.0e-12) {
        return viewDirectionToCamera;
    }
    float3 normalUnit = rawNormal * rsqrt(normalLengthSquared);
    if (dot(normalUnit, viewDirectionToCamera) < 0.0) {
        normalUnit = -normalUnit;
    }
    return normalUnit;
}

// Fast polynomial acos approximation from Jimenez et al. (2016) / Eberly (2014) (max error ~0.0005 rad).
float evaluateFastInverseCosineRadians(float cosineValue) {
    const float absoluteCosine = abs(clamp(cosineValue, -1.0, 1.0));
    float angleRadians = -0.1565827 * absoluteCosine + 1.57079633;
    angleRadians *= sqrt(max(1.0 - absoluteCosine, 0.0));
    return cosineValue >= 0.0 ? angleRadians : (3.14159265 - angleRadians);
}

float evaluateSliceHorizonArcIntegral(float horizonAngleRadians, float normalAngleRadians,
                                      float sineNormalAngle, float cosineNormalAngle) {
    return 0.25 * (-cos(2.0 * horizonAngleRadians - normalAngleRadians) + cosineNormalAngle +
                   2.0 * horizonAngleRadians * sineNormalAngle);
}

void accumulateHorizonSample(float2 samplePixelCoordinate, float3 biasedOriginViewPosition,
                             float3 viewDirectionToCamera, float falloffStartMeters, float falloffInverseWidth,
                             inout float maximumHorizonCosineInOut) {
    const float sampleDeviceDepth = sampleDepthAtFullPixel(samplePixelCoordinate);
    if (sampleDeviceDepth <= 1.0e-7) {
        return;
    }
    const float sampleLinearDepth = convertReversedZToLinearDepthMeters(sampleDeviceDepth);
    const float3 sampleViewPosition = reconstructViewPositionFromPixel(samplePixelCoordinate, sampleLinearDepth);
    const float3 horizonVector = sampleViewPosition - biasedOriginViewPosition;
    const float distanceSquared = dot(horizonVector, horizonVector);
    if (distanceSquared <= 1.0e-8) {
        return;
    }
    const float distanceMeters = sqrt(distanceSquared);
    const float falloffFraction = saturate((distanceMeters - falloffStartMeters) * falloffInverseWidth);
    if (falloffFraction >= 1.0) {
        return;
    }
    const float rawCosine = dot(horizonVector, viewDirectionToCamera) / distanceMeters;
    const float weightedCosine = lerp(rawCosine, -1.0, falloffFraction * falloffFraction);
    maximumHorizonCosineInOut = max(maximumHorizonCosineInOut, weightedCosine);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= uniforms.halfResolutionDimensions.x ||
        threadIdentifier.y >= uniforms.halfResolutionDimensions.y) {
        return;
    }
    const float2 centerPixel = min(float2(threadIdentifier.xy * 2u) + float2(0.5, 0.5),
                                   uniforms.depthTargetSizeAndInverseSize.xy - float2(0.5, 0.5));
    const float centerDeviceDepth = sampleDepthAtFullPixel(centerPixel);
    if (centerDeviceDepth <= 1.0e-7) {
        rawOcclusionAndDepthOutput.Store(threadIdentifier.xy, float2(1.0, 0.0));
        return;
    }

    const float centerLinearDepthMeters = convertReversedZToLinearDepthMeters(centerDeviceDepth);
    const float fadeStartMeters = uniforms.distanceFadeBoundsAndReserved.x;
    const float fadeEndMeters = uniforms.distanceFadeBoundsAndReserved.y;
    if (centerLinearDepthMeters >= fadeEndMeters) {
        rawOcclusionAndDepthOutput.Store(threadIdentifier.xy, float2(1.0, min(centerLinearDepthMeters, 65000.0)));
        return;
    }

    const float3 centerViewPosition = reconstructViewPositionFromPixel(centerPixel, centerLinearDepthMeters);
    const float3 viewDirectionToCamera = normalize(-centerViewPosition);
    const float3 viewNormalUnit = reconstructEdgePreservingViewNormal(
        centerPixel, centerLinearDepthMeters, centerViewPosition, viewDirectionToCamera);

    const float worldRadiusMeters = uniforms.radiusAndScreenLimits.x;
    const float falloffStartMeters = 0.8 * worldRadiusMeters;
    const float falloffInverseWidth = 1.0 / max(1.2 * worldRadiusMeters, 1.0e-4);
    const float projectedScreenRadiusPixels =
        (worldRadiusMeters * 0.5 * uniforms.radiusAndScreenLimits.w) /
        max(centerLinearDepthMeters * uniforms.projectionTangentsAndPlanes.y, 1.0e-4);
    const float screenRadiusPixels = clamp(projectedScreenRadiusPixels, uniforms.radiusAndScreenLimits.y,
                                           uniforms.radiusAndScreenLimits.z);
    const float3 biasedOriginViewPosition =
        centerViewPosition + viewNormalUnit * (0.012 + 0.0015 * centerLinearDepthMeters);

    const float sliceNoise = evaluateScreenOcclusionGradientNoise(float2(threadIdentifier.xy));
    const float stepJitter = evaluateScreenOcclusionGradientNoise(float2(threadIdentifier.xy) + float2(17.0, 31.0));
    const float halfPi = 1.57079633;
    float baseSliceSine;
    float baseSliceCosine;
    sincos(halfPi * sliceNoise, baseSliceSine, baseSliceCosine);

    float visibilityAccumulator = 0.0;
    float weightAccumulator = 0.0;
    [unroll]
    for (int sliceIndex = 0; sliceIndex < 2; ++sliceIndex) {
        const float2 screenSliceDirection = sliceIndex == 0
            ? float2(baseSliceCosine, baseSliceSine)
            : float2(-baseSliceSine, baseSliceCosine);
        const float3 viewSliceDirection = float3(screenSliceDirection.x, -screenSliceDirection.y, 0.0);
        const float3 orthogonalSliceDirection =
            viewSliceDirection - viewDirectionToCamera * dot(viewSliceDirection, viewDirectionToCamera);
        const float3 slicePlaneNormal = normalize(cross(viewSliceDirection, viewDirectionToCamera));
        const float3 projectedNormal = viewNormalUnit - slicePlaneNormal * dot(viewNormalUnit, slicePlaneNormal);
        const float projectedNormalLength = length(projectedNormal);
        if (projectedNormalLength <= 1.0e-4) {
            continue;
        }
        const float cosineProjectedNormal =
            clamp(dot(projectedNormal, viewDirectionToCamera) / projectedNormalLength, -1.0, 1.0);
        const float signProjectedNormal = dot(projectedNormal, orthogonalSliceDirection) >= 0.0 ? 1.0 : -1.0;
        const float normalAngleRadians = signProjectedNormal * evaluateFastInverseCosineRadians(cosineProjectedNormal);

        float maximumCosinePositive = -1.0;
        float maximumCosineNegative = -1.0;
        [unroll]
        for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
            const float stepFraction = (float(stepIndex) + 0.25 + 0.70 * stepJitter) * 0.25;
            const float stepOffsetPixels = max(1.5, (stepFraction * sqrt(stepFraction)) * screenRadiusPixels);
            const float2 pixelOffset = screenSliceDirection * stepOffsetPixels;
            accumulateHorizonSample(centerPixel + pixelOffset, biasedOriginViewPosition, viewDirectionToCamera,
                                    falloffStartMeters, falloffInverseWidth, maximumCosinePositive);
            accumulateHorizonSample(centerPixel - pixelOffset, biasedOriginViewPosition, viewDirectionToCamera,
                                    falloffStartMeters, falloffInverseWidth, maximumCosineNegative);
        }

        const float horizonAngleNegative =
            normalAngleRadians +
            max(-evaluateFastInverseCosineRadians(maximumCosineNegative) - normalAngleRadians, -halfPi);
        const float horizonAnglePositive =
            normalAngleRadians +
            min(evaluateFastInverseCosineRadians(maximumCosinePositive) - normalAngleRadians, halfPi);
        float sineNormalAngle;
        float cosineNormalAngle;
        sincos(normalAngleRadians, sineNormalAngle, cosineNormalAngle);
        const float sliceVisibility =
            evaluateSliceHorizonArcIntegral(horizonAngleNegative, normalAngleRadians, sineNormalAngle, cosineNormalAngle) +
            evaluateSliceHorizonArcIntegral(horizonAnglePositive, normalAngleRadians, sineNormalAngle, cosineNormalAngle);
        const float unoccludedSliceIntegral = max(cosineNormalAngle + normalAngleRadians * sineNormalAngle, 1.0e-4);
        visibilityAccumulator += projectedNormalLength * sliceVisibility;
        weightAccumulator += projectedNormalLength * unoccludedSliceIntegral;
    }

    const float rawVisibility = weightAccumulator > 1.0e-4 ? saturate(visibilityAccumulator / weightAccumulator) : 1.0;
    const float distanceFadeWeight = 1.0 - smoothstep(fadeStartMeters, fadeEndMeters, centerLinearDepthMeters);
    const float resolvedOcclusion = lerp(1.0, lerp(0.05, 1.0, rawVisibility), distanceFadeWeight);
    rawOcclusionAndDepthOutput.Store(threadIdentifier.xy, float2(resolvedOcclusion, min(centerLinearDepthMeters, 65000.0)));
}
