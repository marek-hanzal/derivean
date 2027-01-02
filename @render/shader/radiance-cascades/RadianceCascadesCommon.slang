// Shared Radiance Cascades (Sannikov 2023-2024) std140 uniform layouts, octahedral full-sphere direction & solid-angle
// Jacobian mapping (Cigolle et al. 2014), deterministic probe coordinate projection, and safe linear HDR clamping.
// References: Sannikov, A. (2023-2024) Radiance Cascades: A Novel Approach to Calculating Global Illumination;
// Cigolle et al. (2014) A Survey of Efficient Representations for Independent Unit Vectors. See docs/credits.md.
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

static const uint radianceCascadeFlagPreviousSceneColorValid = 1u << 0u;
static const uint radianceCascadeFlagReprojectPreviousColor = 1u << 1u;
static const uint radianceCascadeFlagSurfaceClipmapActive = 1u << 2u;
static const uint radianceCascadeFlagHierarchicalDepthActive = 1u << 3u;
static const uint radianceCascadeFlagIncludeSkyDomeEmission = 1u << 4u;

static const uint radianceCascadeBaseAngularDimension = 4u;
static const uint radianceCascadeBaseDirectionCount = 16u;
static const uint radianceCascadeRaymarchStepCount = 5u;

// Matches C++ RadianceCascadesFrameUniforms (432 bytes, std140).
struct RadianceCascadesFrameUniforms {
    float4x4 currentViewProjection;
    float4x4 previousViewProjection;
    float4 eyeDeltaAndBounceDamping;
    float4 eyeMetersAndPlanetRadius;
    float4 localSunDirectionAndIrradiance;
    float4 ambientMoltenSkinParameters;
    float4 previousViewportOriginAndExtentCoordinate;
    float4 previousColorBoundsTextureCoordinate;
    float4 radianceGainAndFadeParameters;
    uint4 sceneProxyAndAtlasDimensions;
    uint4 baseProbeAndResolveDimensions;
    uint4 featureFlagsAndHierarchyCounts;
    uint4 resolveDispatchBounds;
    SurfaceClipmapUniforms surfaceClipmap;
};

// Matches C++ RadianceCascadesStepUniforms (32 bytes, std140).
struct RadianceCascadesStepUniforms {
    // x: cascadeIndex (0..3), y: probeGridWidth, z: probeGridHeight, w: angularDimension (4, 8, 16, 32).
    uint4 cascadeIndexAndGridDimensions;
    // x: intervalStartMeters, y: intervalEndMeters, z: upperProbeGridWidth, w: upperProbeGridHeight.
    float4 intervalBoundsAndUpperGrid;
};

// Sanitizes linear HDR radiance against NaN/Inf/negative values and softly compresses extreme peaks to stay fp16-safe.
float3 sanitizeRadianceCascadeRgb(float3 rawRadianceRgb, float maximumLuminance) {
    const float3 finiteRadiance = float3(
        (isnan(rawRadianceRgb.x) || isinf(rawRadianceRgb.x)) ? 0.0 : max(rawRadianceRgb.x, 0.0),
        (isnan(rawRadianceRgb.y) || isinf(rawRadianceRgb.y)) ? 0.0 : max(rawRadianceRgb.y, 0.0),
        (isnan(rawRadianceRgb.z) || isinf(rawRadianceRgb.z)) ? 0.0 : max(rawRadianceRgb.z, 0.0));
    const float luminance = dot(finiteRadiance, float3(0.2126, 0.7152, 0.0722));
    if (luminance <= 1.0e-6) {
        return float3(0.0, 0.0, 0.0);
    }
    const float safeLimit = max(maximumLuminance, 0.5);
    const float compressedLuminance = (luminance * safeLimit) / (luminance + safeLimit);
    return finiteRadiance * (compressedLuminance / luminance);
}

// Smoothly isolates emissive and high-energy indirect reflectors above the matte diffuse terrain floor already
// integrated by SurfaceLightingClipmap, preventing low-radiance diffuse double-counting and Frame-0/Frame-1 pops.
float3 isolateHighEnergyIndirectRadianceRgb(float3 sanitizedRadianceRgb) {
    const float luminance = dot(sanitizedRadianceRgb, float3(0.2126, 0.7152, 0.0722));
    return sanitizedRadianceRgb * smoothstep(0.45, 0.85, luminance);
}

// Reconstructs the linear eye-relative perspective ray passing through pixelCoordinate inside the active DRS viewport.
float3 reconstructRadianceCascadeEyeRay(VisibilityCameraFrameUniforms cameraFrame, uint2 pixelCoordinate) {
    const float2 normalizedViewport =
        (float2(pixelCoordinate) + float2(0.5, 0.5) - cameraFrame.viewportOriginAndInverseSize.xy) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 normalizedDevice = float2(normalizedViewport.x * 2.0 - 1.0, 1.0 - normalizedViewport.y * 2.0);
    return cameraFrame.viewLookAndNearPlaneMeters.xyz +
           cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDevice.x +
           cameraFrame.viewUpScaledAndReserved.xyz * normalizedDevice.y;
}

struct RadianceViewportBounds {
    uint targetWidthPixels;
    uint targetHeightPixels;
    uint viewportOriginX;
    uint viewportOriginY;
    uint viewportWidthPixels;
    uint viewportHeightPixels;
    uint maximumPixelX;
    uint maximumPixelY;
};

RadianceViewportBounds resolveRadianceViewportBounds(VisibilityCameraFrameUniforms cameraFrame) {
    RadianceViewportBounds bounds;
    bounds.targetWidthPixels = max(cameraFrame.targetAndViewportDimensions.x, 1u);
    bounds.targetHeightPixels = max(cameraFrame.targetAndViewportDimensions.y, 1u);
    bounds.viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    bounds.viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    bounds.viewportWidthPixels = max(cameraFrame.viewportExtentAndReserved.x, 1u);
    bounds.viewportHeightPixels = max(cameraFrame.viewportExtentAndReserved.y, 1u);
    bounds.maximumPixelX = min(bounds.viewportOriginX + bounds.viewportWidthPixels, bounds.targetWidthPixels) - 1u;
    bounds.maximumPixelY = min(bounds.viewportOriginY + bounds.viewportHeightPixels, bounds.targetHeightPixels) - 1u;
    return bounds;
}

// Deterministic mapping from cascade probe grid coordinate to exact representative backing pixel inside the active DRS
// viewport. Shared identically by TraceAndMergeRadianceCascade and ResolveRadianceCascades.
uint2 resolveRadianceProbePixelCoordinate(uint2 probeCoordinate, uint2 probeGridDimensions,
                                          VisibilityCameraFrameUniforms cameraFrame) {
    const RadianceViewportBounds bounds = resolveRadianceViewportBounds(cameraFrame);
    const float2 probeNormalizedViewport =
        (float2(probeCoordinate) + float2(0.5, 0.5)) / float2(max(probeGridDimensions, uint2(1u, 1u)));
    const uint localX = uint(floor(saturate(probeNormalizedViewport.x) * float(bounds.viewportWidthPixels)));
    const uint localY = uint(floor(saturate(probeNormalizedViewport.y) * float(bounds.viewportHeightPixels)));
    return uint2(min(bounds.viewportOriginX + localX, bounds.maximumPixelX),
                 min(bounds.viewportOriginY + localY, bounds.maximumPixelY));
}

// Decodes a 3D unit direction on the full 4*pi sphere from an octahedral grid cell (a_x, a_y) in [0, A_c)^2,
// together with the exact L1-octahedron-to-sphere solid-angle Jacobian dOmega / (du dv) = 1 / ||v_oct||^3.
// Because A_c in {4, 8, 16, 32} are even powers of two, 2x2 child cells partition every parent cell without crossing
// octahedral fold lines, aligning all cascade levels in one global chart/world frame regardless of surface normal.
float3 decodeRadianceCascadeOctahedralDirection(uint2 angularCoordinate, uint angularDimension,
                                                out float solidAngleWeightOut) {
    const float inverseDimension = rcp(float(max(angularDimension, 1u)));
    const float2 octahedral = (float2(angularCoordinate) + float2(0.5, 0.5)) * (2.0 * inverseDimension) - float2(1.0, 1.0);
    float3 unnormalizedOctahedron =
        float3(octahedral.x, 1.0 - abs(octahedral.x) - abs(octahedral.y), octahedral.y);
    if (unnormalizedOctahedron.y < 0.0) {
        const float2 folded = (float2(1.0, 1.0) - abs(unnormalizedOctahedron.zx)) *
                              float2(unnormalizedOctahedron.x >= 0.0 ? 1.0 : -1.0,
                                     unnormalizedOctahedron.z >= 0.0 ? 1.0 : -1.0);
        unnormalizedOctahedron.x = folded.x;
        unnormalizedOctahedron.z = folded.y;
    }
    const float lengthSquared = max(dot(unnormalizedOctahedron, unnormalizedOctahedron), 1.0e-8);
    const float inverseLength = rsqrt(lengthSquared);
    solidAngleWeightOut = inverseLength * inverseLength * inverseLength;
    return unnormalizedOctahedron * inverseLength;
}
