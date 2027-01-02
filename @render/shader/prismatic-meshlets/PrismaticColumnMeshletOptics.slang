// Shared optical surface resolver for procedural prismatic cooling column meshlets: computes exact planar triangle
// geometric normals, per-column and per-drum mineral tone variation, deep crevice darkening inside 2-4 cm joints and
// V-notch cross-fractures, and packs a canonical 32-byte Unified Visibility ResolvedSurfaceSample shared across
// production @render (Channel 2) and @catalog.
#pragma once

#include "prismatic-meshlets/PrismaticColumnMeshletShared.slang"
#include "sparse-sdf/VolumeStackPrismaticColumns.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/OctahedralNormalEncoding.slang"

struct PrismaticColumnResolvedTriangleGeometry {
    float3 hitChartPointMeters;
    float3 geometricChartNormalUnit;
    float creviceMask;
};

// Reconstructs exact interpolated chart position, exact planar geometric triangle normal (zero Gouraud smoothing
// across 60-degree prism edges or 1.5 cm bevels!), and crevice occlusion mask from the 3 hit triangle vertices.
PrismaticColumnResolvedTriangleGeometry evaluatePrismaticColumnTriangleGeometry(
    PrismaticColumnMeshletVertex vertexZero, PrismaticColumnMeshletVertex vertexOne,
    PrismaticColumnMeshletVertex vertexTwo, float3 barycentricWeights, float3 rayDirectionChartUnit) {
    const float3 positionZero = vertexZero.chartPositionAndCreviceMask.xyz;
    const float3 positionOne = vertexOne.chartPositionAndCreviceMask.xyz;
    const float3 positionTwo = vertexTwo.chartPositionAndCreviceMask.xyz;

    const float3 rawGeometricNormal = cross(positionOne - positionZero, positionTwo - positionZero);
    const float normalLength = length(rawGeometricNormal);
    float3 geometricNormalUnit = normalLength > 1.0e-7 ? (rawGeometricNormal / normalLength) : float3(0.0, 1.0, 0.0);
    if (dot(geometricNormalUnit, -rayDirectionChartUnit) < -0.15) {
        geometricNormalUnit = -geometricNormalUnit;
    }

    PrismaticColumnResolvedTriangleGeometry resolved;
    resolved.hitChartPointMeters =
        positionZero * barycentricWeights.x + positionOne * barycentricWeights.y + positionTwo * barycentricWeights.z;
    resolved.geometricChartNormalUnit = geometricNormalUnit;
    resolved.creviceMask = saturate(vertexZero.chartPositionAndCreviceMask.w * barycentricWeights.x +
                                    vertexOne.chartPositionAndCreviceMask.w * barycentricWeights.y +
                                    vertexTwo.chartPositionAndCreviceMask.w * barycentricWeights.z);
    return resolved;
}

// Packs exact geometric normal, per-column/per-drum mineralogy variation, fracture/joint crevice occlusion, and
// triplanar footprints into a canonical 32-byte ResolvedSurfaceSample for the single Unified Deferred Shading Pass.
ResolvedSurfaceSample packPrismaticColumnResolvedSurfaceSample(
    PrismaticColumnInstanceRecord instanceRecord, float3 hitChartPointMeters, float3 hitChartNormalUnit,
    float3 hitOutwardUnit, float creviceMask, float pixelConeRadiusMeters, float wetness, float temperatureKelvin,
    uint planetSeed, uint outputChannelIdentifier) {
    const int2 cellCoordinate = instanceRecord.cellCoordinateAndMatterClass.xy;
    const uint matterClass = uint(max(instanceRecord.cellCoordinateAndMatterClass.z, 0)) & 0x1Fu;
    const float perColumnTone = instanceRecord.opticalVariationParameters.x;
    const float baseMineralTint = instanceRecord.opticalVariationParameters.y;
    const float freshness = instanceRecord.opticalVariationParameters.z;
    const float activeWeight = saturate(instanceRecord.opticalVariationParameters.w);

    const float depthBelowCrownMeters = max(instanceRecord.crownCenterAndRadiusMeters.y - hitChartPointMeters.y, 0.0);
    const int drumSegmentIndex = int(floor(depthBelowCrownMeters * 0.85));
    const float drumToneHash = hashPrismaticCellUnitFloat(
        int3(cellCoordinate.x, drumSegmentIndex * 37 + 29, cellCoordinate.y), planetSeed ^ 0x4452544Eu);
    const float drumToneScale = lerp(0.93, 1.07, drumToneHash);

    const float crownTopMask = smoothstep(0.58, 0.88, hitChartNormalUnit.y);
    const float weatheredCrownBoost = lerp(1.0, lerp(1.03, 1.15, freshness), crownTopMask);
    const float creviceShade = lerp(1.0, 0.56, saturate(creviceMask * 0.92));
    const float mineralTintBias =
        (baseMineralTint + 0.28 * crownTopMask * freshness - 0.28 * creviceMask) * activeWeight;
    const float3 mineralTintRgb =
        lerp(float3(0.92, 0.96, 1.06), float3(1.08, 1.03, 0.93), saturate(0.5 + 0.5 * mineralTintBias));

    const float3 baseLinearAlbedo = instanceRecord.baseLinearAlbedoAndRoughness.xyz;
    const float baseRoughness = instanceRecord.baseLinearAlbedoAndRoughness.w;
    const float3 resolvedAlbedo = clamp(
        baseLinearAlbedo * lerp(1.0, perColumnTone * drumToneScale * weatheredCrownBoost * creviceShade, activeWeight) *
            mineralTintRgb,
        float3(0.008, 0.008, 0.008), float3(0.95, 0.95, 0.95));
    const float resolvedRoughness =
        clamp(lerp(baseRoughness + 0.04, baseRoughness - 0.07, freshness * activeWeight) + 0.12 * creviceMask,
              0.16, 0.96);

    float3 eastTangentUnit;
    float3 southTangentUnit;
    buildSafeChartCurvedTangentBasis(hitOutwardUnit, eastTangentUnit, southTangentUnit);
    const float3 worldNormalUnit = normalize(
        hitChartNormalUnit.x * eastTangentUnit + hitChartNormalUnit.y * hitOutwardUnit +
        hitChartNormalUnit.z * southTangentUnit);

    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float horizontalFootprintMeters = clamp(safeConeRadius / max(abs(hitChartNormalUnit.y), 0.18), 1.0e-3, 64.0);
    const float verticalFootprintMeters =
        clamp(safeConeRadius / max(length(hitChartNormalUnit.xz), 0.18), 1.0e-3, 64.0);

    // Deeply darken narrow 2-4 cm joints and V-notch fracture interiors via bakedOcclusion so both PBR and Clay Mode
    // preserve crisp sculptural joint readability without voxel holes.
    const float bakedOcclusion = clamp(1.0 - 0.56 * creviceMask, 0.36, 1.0);
    const float fractureProximity = saturate(creviceMask * 0.95);
    const float analyticalScaledCurvature = clamp(0.18 * (1.0 - creviceMask) - 0.65 * creviceMask, -1.2, 1.2);
    const uint packedMatterClasses = packResolvedMatterClassesAndBlend(matterClass, matterClass, 0.0);

    ResolvedSurfaceSample surfaceSample;
    surfaceSample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(worldNormalUnit),
        packGamma2AlbedoAndOcclusionUnorm8x4(resolvedAlbedo, bakedOcclusion),
        packUnorm8x4Words(float4(resolvedRoughness, saturate(wetness), 0.42, 0.0)),
        packResolvedSampleTemperatureAndChannel(temperatureKelvin, fractureProximity, false, outputChannelIdentifier));
    surfaceSample.word1 = uint4(
        packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
        packHalf2Words(float2(0.0, analyticalScaledCurvature)),
        packedMatterClasses,
        packSignedVectorAndUnorm8(float3(0.0, 1.0, 0.0), 1.25, 0.0));
    return surfaceSample;
}
