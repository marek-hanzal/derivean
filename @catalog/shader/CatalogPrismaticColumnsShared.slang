// Shared std140 uniform schema, organic Panská skála cluster silhouette envelope, and Reverse-Z projection helpers
// for @catalog's hybrid SDF substrate + sharp procedural GPU prismatic column meshlets.
#pragma once

#include "CatalogTurntableFrameTypes.slang"

static const uint catalogPrismaticColumnMaximumCapacity = 1024u;
static const float catalogPrismaticColumnNearPlaneMeters = 0.08;

// Matches C++ CatalogPrismaticColumnsUniforms (112 bytes, 7 x 16B std140).
struct CatalogPrismaticColumnsUniforms {
    float4x4 shadowViewProjection;
    float4 shadowParametersAndNearPlane;
    int4 cellGridOriginAndDimensions;
    uint4 capacityAndReserved;
};

// Evaluates the natural organic outer footprint of the Panská skála prismatic column cluster so peripheral stepping
// columns remain complete intact 5-7-sided polygons (zero vertical box-cutout sliced half-columns!).
bool isCatalogPrismaticColumnInsideCluster(float2 horizontalMeters, float3 specimenHalfExtents) {
    if (abs(horizontalMeters.x) > specimenHalfExtents.x - 0.55 ||
        abs(horizontalMeters.y) > specimenHalfExtents.z - 0.55) {
        return false;
    }
    const float2 shifted = horizontalMeters - float2(-0.55, -0.35);
    const float angleRadians = atan2(shifted.y, shifted.x);
    const float organicRadiusModulation =
        1.0 + 0.075 * sin(angleRadians * 3.0 + 0.45) + 0.045 * cos(angleRadians * 5.0 - 0.65);
    const float2 normalizedOffset = float2(shifted.x / (10.7 * organicRadiusModulation),
                                           shifted.y / (10.1 * organicRadiusModulation));
    return dot(normalizedOffset, normalizedOffset) <= 1.0;
}

// Infinite-far Reverse-Z projection matching CatalogTurntableFrameUniforms' exact camera basis and ray-direction math.
float4 projectCatalogTurntablePointReverseZ(CatalogTurntableFrameUniforms uniforms, float3 worldPointMeters,
                                            float nearPlaneMeters) {
    const float3 relativePoint = worldPointMeters - uniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = max(uniforms.cameraOriginAndVerticalHalfTangent.w, 1.0e-4);
    const float aspectRatio = max(uniforms.cameraRightScaledAndAspectRatio.w, 1.0e-4);
    const float3 rightUnit = uniforms.cameraRightScaledAndAspectRatio.xyz / (verticalHalfTangent * aspectRatio);
    const float3 upUnit = uniforms.cameraUpScaledAndViewportHeightPixels.xyz / verticalHalfTangent;
    const float viewRight = dot(relativePoint, rightUnit);
    const float viewUp = dot(relativePoint, upUnit);
    const float viewForward = dot(relativePoint, uniforms.cameraForwardAndExposureScale.xyz);
    return float4(
        viewRight / (verticalHalfTangent * aspectRatio),
        viewUp / verticalHalfTangent,
        nearPlaneMeters,
        viewForward);
}
