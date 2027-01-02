// Shared constants, 16-byte std140 C++/Slang uniform layout, and unified on-screen/off-screen projective epipolar
// coordinate mappings for Yusov (SIGGRAPH 2013) Epipolar Sampling Volumetric Light Shafts (strictly <= 250 lines).
// Reference: Yusov, E. (2013), "Practical Implementation of Light Scattering Effects Using Epipolar Sampling and
// 1D Min/Max Binary Trees", Game Developers Conference / SIGGRAPH 2013, Intel Corporation (docs/credits.md).
#pragma once

#include "visibility-buffer/VisibilityBufferCommon.slang"

static const uint epipolarSliceCount = 512u;
static const uint epipolarSampleCount = 256u;
static const uint epipolarMaximumSampleIndex = 255u;
static const uint epipolarBuildThreadGroupSize = 256u;
static const uint epipolarRaymarchThreadGroupSize = 64u;
static const uint epipolarInterpolateThreadGroupSize = 64u;
static const uint epipolarCoarseSampleStride = 8u;

static const float epipolarSkyLinearDepthMeters = 1.0e7;
static const float epipolarSkyDepthThresholdMeters = 5.0e6;
static const float epipolarDiscontinuityRelativeThreshold = 0.08;
static const float epipolarDiscontinuityAbsoluteMeters = 4.0;

static const uint epipolarFlagVirtualShadowActive = 1u << 0u;
static const uint epipolarFlagClipmapActive = 1u << 1u;
static const uint epipolarFlagTransmittanceLookupActive = 1u << 2u;
static const uint epipolarFlagWrapSlices = 1u << 3u;
static const uint epipolarFlagCloudShadowActive = 1u << 4u;
static const uint epipolarFlagSolarEclipseActive = 1u << 5u;
static const uint epipolarFlagAntisolarMode = 1u << 6u;

static const uint epipolarCounterRaymarchedWord = 0u;
static const uint epipolarCounterDiscontinuityWord = 1u;
static const uint epipolarIndirectDispatchGroupXWord = 4u;

// Exact 80-byte (5 x 16B std140) mirror of C++ EpipolarGodRaysUniforms.
struct EpipolarGodRaysUniforms {
    // x = sunRight / tanHalfFovX, y = sunUp / tanHalfFovY, z = sunForwardCosine, w = compositeIntensityWeight [0..1].
    float4 sunHomogeneousAndWeight;
    // xy = on-screen sun normalized device coordinate (when wrap flag set),
    // z = maximum volumetric march distance [m], w = physical shaft scattering gain.
    float4 sunScreenNormalizedAndParameters;
    // Contiguous starting slice index for each perimeter exit edge: x = top, y = right, z = bottom, w = left.
    uint4 exitEdgeSliceOffsets;
    // Slice count assigned to each perimeter exit edge (sum == 512 when active): x = top, y = right, z = bottom, w = left.
    uint4 exitEdgeSliceCounts;
    // x = featureFlags bitmask, y = activeExitEdgeMask, z = maximumRaymarchSteps, w = reservedPadding.
    uint4 featureFlagsAndReserved;
};

uint packEpipolarInterpolationSources(uint leftSourceIndex, uint rightSourceIndex) {
    return (leftSourceIndex & 0xFFu) | ((rightSourceIndex & 0xFFu) << 8u);
}

void unpackEpipolarInterpolationSources(uint packedSources, out uint leftSourceIndexOut, out uint rightSourceIndexOut) {
    leftSourceIndexOut = packedSources & 0xFFu;
    rightSourceIndexOut = (packedSources >> 8u) & 0xFFu;
}

float3 reconstructEpipolarEyeRelativeRay(VisibilityCameraFrameUniforms cameraFrame,
                                         float2 normalizedDeviceCoordinate) {
    return cameraFrame.viewLookAndNearPlaneMeters.xyz +
           cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDeviceCoordinate.x +
           cameraFrame.viewUpScaledAndReserved.xyz * normalizedDeviceCoordinate.y;
}

// Intersects the backward ray (origin + distance * backwardDirection, distance >= 0) against inactive (entry) edges
// of the normalized device square [-1, 1]^2 when the solar pole lies off-screen.
float evaluateEpipolarEntryEdgeDistance(float2 originNormalizedDevice, float2 backwardDirection,
                                        uint4 exitEdgeSliceCounts) {
    float nearestDistance = 1.0e20;
    if (exitEdgeSliceCounts.x == 0u && backwardDirection.y > 1.0e-7) {
        nearestDistance = min(nearestDistance, (1.0 - originNormalizedDevice.y) / backwardDirection.y);
    }
    if (exitEdgeSliceCounts.y == 0u && backwardDirection.x > 1.0e-7) {
        nearestDistance = min(nearestDistance, (1.0 - originNormalizedDevice.x) / backwardDirection.x);
    }
    if (exitEdgeSliceCounts.z == 0u && backwardDirection.y < -1.0e-7) {
        nearestDistance = min(nearestDistance, (-1.0 - originNormalizedDevice.y) / backwardDirection.y);
    }
    if (exitEdgeSliceCounts.w == 0u && backwardDirection.x < -1.0e-7) {
        nearestDistance = min(nearestDistance, (-1.0 - originNormalizedDevice.x) / backwardDirection.x);
    }
    if (nearestDistance > 1.0e18) {
        // Fallback across all four edges if floating-point rounding grazed a corner.
        if (backwardDirection.y > 1.0e-7) {
            nearestDistance = min(nearestDistance, (1.0 - originNormalizedDevice.y) / backwardDirection.y);
        }
        if (backwardDirection.x > 1.0e-7) {
            nearestDistance = min(nearestDistance, (1.0 - originNormalizedDevice.x) / backwardDirection.x);
        }
        if (backwardDirection.y < -1.0e-7) {
            nearestDistance = min(nearestDistance, (-1.0 - originNormalizedDevice.y) / backwardDirection.y);
        }
        if (backwardDirection.x < -1.0e-7) {
            nearestDistance = min(nearestDistance, (-1.0 - originNormalizedDevice.x) / backwardDirection.x);
        }
    }
    return max(nearestDistance, 0.0);
}

// Resolves exact normalized-device [entry, exit] endpoints for epipolar sliceIndex in [0, 511].
// Handles both on-screen solar pole (4 exit edges) and off-screen / 90-deg / slightly-behind sun (1..3 exit edges)
// using unified projective tangent flow v(P) = (sunForward * P.x - sunH, sunForward * P.y - sunV).
void resolveEpipolarSliceEndpoints(uint sliceIndex, EpipolarGodRaysUniforms epipolarUniforms,
                                   out float2 entryNormalizedDeviceOut, out float2 exitNormalizedDeviceOut) {
    const uint4 offsets = epipolarUniforms.exitEdgeSliceOffsets;
    const uint4 counts = epipolarUniforms.exitEdgeSliceCounts;

    float2 exitPoint = float2(0.0, 1.0);
    if (counts.x > 0u && sliceIndex >= offsets.x && sliceIndex < offsets.x + counts.x) {
        const float edgeFraction = (float(sliceIndex - offsets.x) + 0.5) / float(counts.x);
        exitPoint = float2(-1.0 + 2.0 * edgeFraction, 1.0);
    } else if (counts.y > 0u && sliceIndex >= offsets.y && sliceIndex < offsets.y + counts.y) {
        const float edgeFraction = (float(sliceIndex - offsets.y) + 0.5) / float(counts.y);
        exitPoint = float2(1.0, 1.0 - 2.0 * edgeFraction);
    } else if (counts.z > 0u && sliceIndex >= offsets.z && sliceIndex < offsets.z + counts.z) {
        const float edgeFraction = (float(sliceIndex - offsets.z) + 0.5) / float(counts.z);
        exitPoint = float2(1.0 - 2.0 * edgeFraction, -1.0);
    } else {
        const uint safeLeftCount = max(counts.w, 1u);
        const float edgeFraction = (float(sliceIndex - offsets.w) + 0.5) / float(safeLeftCount);
        exitPoint = float2(-1.0, -1.0 + 2.0 * edgeFraction);
    }

    exitNormalizedDeviceOut = clamp(exitPoint, float2(-1.0, -1.0), float2(1.0, 1.0));
    if ((epipolarUniforms.featureFlagsAndReserved.x & epipolarFlagWrapSlices) != 0u) {
        entryNormalizedDeviceOut = clamp(epipolarUniforms.sunScreenNormalizedAndParameters.xy,
                                         float2(-1.0, -1.0), float2(1.0, 1.0));
        return;
    }

    const float2 backwardDirection = float2(
        epipolarUniforms.sunHomogeneousAndWeight.x - epipolarUniforms.sunHomogeneousAndWeight.z * exitPoint.x,
        epipolarUniforms.sunHomogeneousAndWeight.y - epipolarUniforms.sunHomogeneousAndWeight.z * exitPoint.y);
    const float entryDistance = evaluateEpipolarEntryEdgeDistance(exitPoint, backwardDirection, counts);
    entryNormalizedDeviceOut =
        clamp(exitPoint + backwardDirection * entryDistance, float2(-1.0, -1.0), float2(1.0, 1.0));
}

// Exact O(1) inverse mapping from screen normalized device coordinate [-1, 1]^2 to continuous epipolar coordinates
// (sliceCoordinate in [-0.5, 511.5], sampleFraction in [0, 1]) without trigonometry.
void projectScreenNormalizedDeviceToEpipolar(float2 pixelNormalizedDevice, EpipolarGodRaysUniforms epipolarUniforms,
                                             out float sliceCoordinateOut, out float sampleFractionOut) {
    const float sunHorizontal = epipolarUniforms.sunHomogeneousAndWeight.x;
    const float sunVertical = epipolarUniforms.sunHomogeneousAndWeight.y;
    const float sunForward = epipolarUniforms.sunHomogeneousAndWeight.z;
    const float2 forwardDirection = float2(sunForward * pixelNormalizedDevice.x - sunHorizontal,
                                           sunForward * pixelNormalizedDevice.y - sunVertical);
    if (dot(forwardDirection, forwardDirection) < 1.0e-10) {
        sliceCoordinateOut = 0.0;
        sampleFractionOut = 0.0;
        return;
    }

    const uint4 offsets = epipolarUniforms.exitEdgeSliceOffsets;
    const uint4 counts = epipolarUniforms.exitEdgeSliceCounts;
    float exitDistance = 1.0e20;
    uint exitEdgeIndex = 0u;

    if (counts.x > 0u && forwardDirection.y > 1.0e-7) {
        const float candidateDistance = (1.0 - pixelNormalizedDevice.y) / forwardDirection.y;
        if (candidateDistance < exitDistance) {
            exitDistance = candidateDistance;
            exitEdgeIndex = 0u;
        }
    }
    if (counts.y > 0u && forwardDirection.x > 1.0e-7) {
        const float candidateDistance = (1.0 - pixelNormalizedDevice.x) / forwardDirection.x;
        if (candidateDistance < exitDistance) {
            exitDistance = candidateDistance;
            exitEdgeIndex = 1u;
        }
    }
    if (counts.z > 0u && forwardDirection.y < -1.0e-7) {
        const float candidateDistance = (-1.0 - pixelNormalizedDevice.y) / forwardDirection.y;
        if (candidateDistance < exitDistance) {
            exitDistance = candidateDistance;
            exitEdgeIndex = 2u;
        }
    }
    if (counts.w > 0u && forwardDirection.x < -1.0e-7) {
        const float candidateDistance = (-1.0 - pixelNormalizedDevice.x) / forwardDirection.x;
        if (candidateDistance < exitDistance) {
            exitDistance = candidateDistance;
            exitEdgeIndex = 3u;
        }
    }

    exitDistance = max(exitDistance, 0.0);
    const float2 exitPoint =
        clamp(pixelNormalizedDevice + forwardDirection * exitDistance, float2(-1.0, -1.0), float2(1.0, 1.0));

    float edgeFraction = 0.0;
    uint selectedOffset = 0u;
    uint selectedCount = 1u;
    if (exitEdgeIndex == 0u) {
        edgeFraction = saturate(0.5 * (exitPoint.x + 1.0));
        selectedOffset = offsets.x;
        selectedCount = max(counts.x, 1u);
    } else if (exitEdgeIndex == 1u) {
        edgeFraction = saturate(0.5 * (1.0 - exitPoint.y));
        selectedOffset = offsets.y;
        selectedCount = max(counts.y, 1u);
    } else if (exitEdgeIndex == 2u) {
        edgeFraction = saturate(0.5 * (1.0 - exitPoint.x));
        selectedOffset = offsets.z;
        selectedCount = max(counts.z, 1u);
    } else {
        edgeFraction = saturate(0.5 * (exitPoint.y + 1.0));
        selectedOffset = offsets.w;
        selectedCount = max(counts.w, 1u);
    }

    sliceCoordinateOut = float(selectedOffset) + edgeFraction * float(selectedCount) - 0.5;
    float backwardDistance = 0.0;
    if ((epipolarUniforms.featureFlagsAndReserved.x & epipolarFlagWrapSlices) != 0u) {
        backwardDistance = 1.0 / max(sunForward, 1.0e-6);
    } else {
        backwardDistance = evaluateEpipolarEntryEdgeDistance(pixelNormalizedDevice, -forwardDirection, counts);
    }
    sampleFractionOut = saturate(backwardDistance / max(backwardDistance + exitDistance, 1.0e-6));
}
