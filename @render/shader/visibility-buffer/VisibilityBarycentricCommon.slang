// Analytical 3D eye-relative ray-triangle barycentric interpolation and exact screen-space ray-differential
// evaluation for Visibility Buffer resolve compute shaders (Burns & Hunt 2013; Schied & Dachsbacher 2015).
// Immune to near-plane vertex clipping (clip.w <= 0) and grazing silhouette quad bleeding (ZERO ddx/ddy).
#pragma once

#include "visibility-buffer/VisibilityBufferCommon.slang"

struct AnalyticalTriangleDifferentials {
    float3 barycentricWeights;
    float3 barycentricDerivativeX;
    float3 barycentricDerivativeY;
    float3 hitPositionEyeRelativeMeters;
    float3 positionDerivativeX;
    float3 positionDerivativeY;
    bool isFrontFacing;
};

struct VisibilityPixelRayFrame {
    float3 centerRay;
    float3 rayDerivativeX;
    float3 rayDerivativeY;
};

VisibilityPixelRayFrame computeVisibilityPixelRayFrame(uint2 pixelCoordinate, VisibilityCameraFrameUniforms cameraFrame) {
    const float2 viewportFraction =
        (float2(pixelCoordinate) + float2(0.5, 0.5) - cameraFrame.viewportOriginAndInverseSize.xy) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float normalizedDeviceX =
        viewportFraction.x * 2.0 - 1.0 - cameraFrame.subPixelJitterNormalizedDeviceAndPixels.x;
    const float normalizedDeviceY =
        1.0 - viewportFraction.y * 2.0 - cameraFrame.subPixelJitterNormalizedDeviceAndPixels.y;

    VisibilityPixelRayFrame rayFrame;
    rayFrame.centerRay = cameraFrame.viewLookAndNearPlaneMeters.xyz +
                         cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDeviceX +
                         cameraFrame.viewUpScaledAndReserved.xyz * normalizedDeviceY;
    rayFrame.rayDerivativeX =
        cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * (2.0 * cameraFrame.viewportOriginAndInverseSize.z);
    rayFrame.rayDerivativeY =
        cameraFrame.viewUpScaledAndReserved.xyz * (-2.0 * cameraFrame.viewportOriginAndInverseSize.w);
    return rayFrame;
}

void computeBandAChartRayOriginAndDirection(VisibilityPixelRayFrame rayFrame, float4 eyeMetersAndRadius,
                                            out float3 rayOriginChartMetersOut, out float3 rayDirectionChartUnitOut) {
    rayOriginChartMetersOut =
        reconstructChartCoordinatesFromEyeRelative(float3(0.0, 0.0, 0.0), eyeMetersAndRadius);
    const float3 farSampleChartMeters =
        reconstructChartCoordinatesFromEyeRelative(rayFrame.centerRay * 100.0, eyeMetersAndRadius);
    const float3 chartRayDelta = farSampleChartMeters - rayOriginChartMetersOut;
    const float chartRayScale = max(length(chartRayDelta), 1.0e-5);
    rayDirectionChartUnitOut = chartRayDelta / chartRayScale;
}

AnalyticalTriangleDifferentials evaluateAnalyticalTriangleBarycentrics(
    float3 vertexZeroEyeRelative, float3 vertexOneEyeRelative, float3 vertexTwoEyeRelative,
    VisibilityPixelRayFrame rayFrame, float linearViewDepthMeters
) {
    const float3 edgeOne = vertexOneEyeRelative - vertexZeroEyeRelative;
    const float3 edgeTwo = vertexTwoEyeRelative - vertexZeroEyeRelative;
    const float3 geometricNormal = cross(edgeOne, edgeTwo);
    const float normalLengthSquared = dot(geometricNormal, geometricNormal);
    const float rayLength = max(length(rayFrame.centerRay), 1.0e-5);
    const float rayDotNormal = dot(rayFrame.centerRay, geometricNormal);
    const float signedVolume = dot(vertexZeroEyeRelative, geometricNormal);

    AnalyticalTriangleDifferentials result;
    result.isFrontFacing = signedVolume < 0.0;

    if (normalLengthSquared <= 1.0e-18) {
        result.barycentricWeights = float3(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
        result.barycentricDerivativeX = float3(0.0, 0.0, 0.0);
        result.barycentricDerivativeY = float3(0.0, 0.0, 0.0);
        result.hitPositionEyeRelativeMeters = rayFrame.centerRay * linearViewDepthMeters;
        result.positionDerivativeX = rayFrame.rayDerivativeX * linearViewDepthMeters;
        result.positionDerivativeY = rayFrame.rayDerivativeY * linearViewDepthMeters;
        return result;
    }

    const float normalLength = sqrt(normalLengthSquared);
    const float minimumRayDotNormal = 1.0e-5 * rayLength * normalLength;
    float resolvedRayDepth = linearViewDepthMeters;
    if (abs(rayDotNormal) > minimumRayDotNormal) {
        const float analyticalDepth = signedVolume / rayDotNormal;
        if (analyticalDepth > 0.0 && abs(analyticalDepth - linearViewDepthMeters) <= 0.35 * max(linearViewDepthMeters, 1.0)) {
            resolvedRayDepth = analyticalDepth;
        }
    }

    const float3 hitPoint = rayFrame.centerRay * resolvedRayDepth;
    const float3 relativeHit = hitPoint - vertexZeroEyeRelative;
    const float inverseNormalLengthSquared = 1.0 / normalLengthSquared;
    const float3 dualAxisU = cross(edgeTwo, geometricNormal) * inverseNormalLengthSquared;
    const float3 dualAxisV = cross(geometricNormal, edgeOne) * inverseNormalLengthSquared;

    const float rawU = dot(relativeHit, dualAxisU);
    const float rawV = dot(relativeHit, dualAxisV);
    const float rawW = 1.0 - rawU - rawV;
    const float3 clampedWeights = saturate(float3(rawW, rawU, rawV));
    const float weightSum = clampedWeights.x + clampedWeights.y + clampedWeights.z;
    result.barycentricWeights =
        weightSum > 1.0e-6 ? (clampedWeights / weightSum) : float3(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
    result.hitPositionEyeRelativeMeters =
        vertexZeroEyeRelative * result.barycentricWeights.x +
        vertexOneEyeRelative * result.barycentricWeights.y +
        vertexTwoEyeRelative * result.barycentricWeights.z;

    // Bound plane-projected grazing stretch at cos(theta) >= 0.12 so silhouette slivers never blow up footprints.
    const float boundedDenominatorSign = rayDotNormal >= 0.0 ? 1.0 : -1.0;
    const float boundedDenominator = boundedDenominatorSign * max(abs(rayDotNormal), 0.12 * rayLength * normalLength);
    const float inverseBoundedDenominator = 1.0 / boundedDenominator;

    const float3 positionDerivativeX =
        (rayFrame.rayDerivativeX - rayFrame.centerRay * (dot(rayFrame.rayDerivativeX, geometricNormal) * inverseBoundedDenominator)) *
        resolvedRayDepth;
    const float3 positionDerivativeY =
        (rayFrame.rayDerivativeY - rayFrame.centerRay * (dot(rayFrame.rayDerivativeY, geometricNormal) * inverseBoundedDenominator)) *
        resolvedRayDepth;

    const float derivativeUX = dot(positionDerivativeX, dualAxisU);
    const float derivativeVX = dot(positionDerivativeX, dualAxisV);
    const float derivativeUY = dot(positionDerivativeY, dualAxisU);
    const float derivativeVY = dot(positionDerivativeY, dualAxisV);

    result.barycentricDerivativeX = float3(-(derivativeUX + derivativeVX), derivativeUX, derivativeVX);
    result.barycentricDerivativeY = float3(-(derivativeUY + derivativeVY), derivativeUY, derivativeVY);
    result.positionDerivativeX = positionDerivativeX;
    result.positionDerivativeY = positionDerivativeY;
    return result;
}

uint unpackUint16FromPackedWord(uint packedWord, uint indexOffset) {
    return (indexOffset & 1u) != 0u ? (packedWord >> 16u) : (packedWord & 0xFFFFu);
}

struct VisibilityChannelPixelDispatch {
    bool inBounds;
    uint2 pixelCoordinate;
    uint pixelLinearIndex;
    uint2 payload;
};

bool tryResolveVisibilityChannelPixel(
    uint3 threadIdentifier, VisibilityCameraFrameUniforms cameraFrame, Texture2D<uint2> visibilityPayloadTexture,
    uint expectedChannelIdentifier, out VisibilityChannelPixelDispatch dispatchOut
) {
    dispatchOut.inBounds = false;
    dispatchOut.pixelCoordinate = uint2(0u, 0u);
    dispatchOut.pixelLinearIndex = 0u;
    dispatchOut.payload = uint2(0u, 0u);
    if (threadIdentifier.x >= cameraFrame.viewportExtentAndReserved.x ||
        threadIdentifier.y >= cameraFrame.viewportExtentAndReserved.y) {
        return false;
    }
    const uint2 pixelCoordinate = threadIdentifier.xy + cameraFrame.targetAndViewportDimensions.zw;
    if (pixelCoordinate.x >= cameraFrame.targetAndViewportDimensions.x ||
        pixelCoordinate.y >= cameraFrame.targetAndViewportDimensions.y) {
        return false;
    }
    dispatchOut.inBounds = true;
    dispatchOut.pixelCoordinate = pixelCoordinate;
    dispatchOut.pixelLinearIndex = pixelCoordinate.y * cameraFrame.targetAndViewportDimensions.x + pixelCoordinate.x;
    const uint2 payload = visibilityPayloadTexture.Load(int3(int2(pixelCoordinate), 0));
    dispatchOut.payload = payload;
    return (payload.x >> visibilityChannelShiftBits) == expectedChannelIdentifier;
}

float interpolateLocalObjectPositionAndFootprint(
    float3 vertexZeroLocalPosition, float3 vertexOneLocalPosition, float3 vertexTwoLocalPosition,
    AnalyticalTriangleDifferentials differentials, out float3 localObjectPositionOut
) {
    const float3 weights = differentials.barycentricWeights;
    localObjectPositionOut =
        vertexZeroLocalPosition * weights.x + vertexOneLocalPosition * weights.y + vertexTwoLocalPosition * weights.z;
    const float3 localDerivativeX =
        vertexZeroLocalPosition * differentials.barycentricDerivativeX.x +
        vertexOneLocalPosition * differentials.barycentricDerivativeX.y +
        vertexTwoLocalPosition * differentials.barycentricDerivativeX.z;
    const float3 localDerivativeY =
        vertexZeroLocalPosition * differentials.barycentricDerivativeY.x +
        vertexOneLocalPosition * differentials.barycentricDerivativeY.y +
        vertexTwoLocalPosition * differentials.barycentricDerivativeY.z;
    return max(length(localDerivativeX), length(localDerivativeY));
}

uint3 computeSeedLatticeBaseCell(uint seedBits) {
    return uint3((seedBits * 2654435761u) & 0x00FFFFFFu,
                 ((seedBits ^ 0x9E3779B9u) * 2246822519u) & 0x00FFFFFFu,
                 ((seedBits ^ 0x85EBCA6Bu) * 3266489917u) & 0x00FFFFFFu) +
           uint3(0x20000000u, 0x20000000u, 0x20000000u);
}
