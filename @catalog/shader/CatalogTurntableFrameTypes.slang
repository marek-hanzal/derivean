// Shared std140 GPU schemas, 64-byte Geometry->Shade handoff record, and analytic bounding helpers for the catalog.
#pragma once

#include "visibility-buffer/VisibilityBufferCommon.slang"

static const uint catalogSpecimenRockBoulder = 0u;
static const uint catalogSpecimenFacetedCliffBlock = 1u;
static const uint catalogSpecimenPebbleCobble = 2u;
static const uint catalogSpecimenFracturedPrismColumn = 3u;
static const uint catalogSpecimenSandstonePillarTower = 4u;
static const uint catalogSpecimenPrismaticColumnCluster = 5u;
static const uint catalogSpecimenStratifiedCanyonWall = 6u;
static const uint catalogSpecimenRockyRidgeArch = 7u;
static const uint catalogSpecimenMaterialSphere = 8u;
static const uint catalogSpecimenMaterialSlab = 9u;
static const uint catalogSpecimenFracturedMaterialBlock = 10u;

// specimenConfiguration.w volume dispatch modes:
//   0 = direct analytical primitive raymarch,
//   1 = baked 192^3 VolumeStack landform + general analytical surface resolve,
//   2 = baked 192^3 prismatic column cluster + dedicated zero-spill columnar surface resolve,
//   3 = baked 192^3 heavy procedural primitive + hit-surface analytical refinement.
static const uint catalogVolumeModeDirectPrimitive = 0u;
static const uint catalogVolumeModeLandformStack = 1u;
static const uint catalogVolumeModePrismaticColumns = 2u;
static const uint catalogVolumeModeBakedPrimitive = 3u;

static const uint catalogSpecimenVolumeDimension = 192u;
static const uint catalogSpecimenVolumeSliceStride = 32u;
static const float catalogVolumePaddingMeters = 0.75;

// Matches C++ CatalogTurntableFrameUniforms (256 bytes, 16 x 16B std140).
struct CatalogTurntableFrameUniforms {
    float4 cameraOriginAndVerticalHalfTangent;
    float4 cameraForwardAndExposureScale;
    float4 cameraRightScaledAndAspectRatio;
    float4 cameraUpScaledAndViewportHeightPixels;
    float4 sunDirectionAndElevationSine;
    float4 sunIrradianceOverPiAndWetness;
    float4 skyZenithIrradianceAndPlinthRadius;
    float4 skyHorizonIrradianceAndPlinthGridSpacing;
    float4 groundBounceIrradianceAndReserved;
    float4 specimenHalfExtentsAndDetailScale;
    float4 specimenCenterOffsetAndBaseElevation;
    float4 overrideLinearAlbedoAndRoughness;
    uint4 specimenConfiguration;
    uint4 surfaceGrid;
    float4 weatheringAndHazeParameters;
    float4 viewportOriginAndSizePixels;
};

// 64-byte std140 per-pixel handoff between Pass 2/3 (Raymarch/Resolve Compute) and Pass 4 (Deferred PBR/AgX Fragment).
struct CatalogTurntableGeometrySample {
    ResolvedSurfaceSample surfaceSample;
    float4 hitPointAndEyeDistanceMeters;
    float4 geometricNormalAndLightingFactors;
};

void computeCatalogVolumeBoundsMeters(CatalogTurntableFrameUniforms frameUniforms, out float3 volumeMinimumMetersOut,
                                      out float3 volumeMaximumMetersOut) {
    const float3 halfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;
    volumeMinimumMetersOut = float3(-halfExtents.x - catalogVolumePaddingMeters, -catalogVolumePaddingMeters,
                                    -halfExtents.z - catalogVolumePaddingMeters);
    volumeMaximumMetersOut = float3(halfExtents.x + catalogVolumePaddingMeters,
                                    halfExtents.y * 2.0 + catalogVolumePaddingMeters,
                                    halfExtents.z + catalogVolumePaddingMeters);
}

float computeCatalogVolumeFilterWidthMeters(CatalogTurntableFrameUniforms frameUniforms) {
    float3 volumeMinimumMeters;
    float3 volumeMaximumMeters;
    computeCatalogVolumeBoundsMeters(frameUniforms, volumeMinimumMeters, volumeMaximumMeters);
    const float3 volumeSpanMeters = volumeMaximumMeters - volumeMinimumMeters;
    const float inverseMaximumIndex = 1.0 / float(catalogSpecimenVolumeDimension - 1u);
    return max(volumeSpanMeters.x, max(volumeSpanMeters.y, volumeSpanMeters.z)) * inverseMaximumIndex * 0.5;
}

float3 computeCatalogCameraRayDirectionUnit(CatalogTurntableFrameUniforms frameUniforms, uint2 pixelCoordinate,
                                            uint viewportWidth, uint viewportHeight) {
    const float2 normalizedPosition = float2(
        ((float(pixelCoordinate.x) + 0.5) / float(viewportWidth)) * 2.0 - 1.0,
        1.0 - ((float(pixelCoordinate.y) + 0.5) / float(viewportHeight)) * 2.0);
    return normalize(
        frameUniforms.cameraForwardAndExposureScale.xyz +
        frameUniforms.cameraRightScaledAndAspectRatio.xyz * normalizedPosition.x +
        frameUniforms.cameraUpScaledAndViewportHeightPixels.xyz * normalizedPosition.y);
}

float evaluateRoundedBoxSignedDistanceMeters(float3 localPointMeters, float3 halfExtentsMeters, float bevelRadiusMeters) {
    const float clampedBevel =
        min(bevelRadiusMeters, min(halfExtentsMeters.x, min(halfExtentsMeters.y, halfExtentsMeters.z)));
    const float3 coreExtents =
        max(halfExtentsMeters - float3(clampedBevel, clampedBevel, clampedBevel), float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 offsetFromFaces = abs(localPointMeters) - coreExtents;
    return length(max(offsetFromFaces, float3(0.0, 0.0, 0.0))) +
           min(max(offsetFromFaces.x, max(offsetFromFaces.y, offsetFromFaces.z)), 0.0) - clampedBevel;
}

float evaluateCylinderSignedDistanceMeters(float3 localPointMeters, float radiusMeters, float halfHeightMeters,
                                           float bevelRadiusMeters) {
    const float2 radialAndVertical = float2(length(localPointMeters.xz) - (radiusMeters - bevelRadiusMeters),
                                            abs(localPointMeters.y) - (halfHeightMeters - bevelRadiusMeters));
    return min(max(radialAndVertical.x, radialAndVertical.y), 0.0) +
           length(max(radialAndVertical, float2(0.0, 0.0))) - bevelRadiusMeters;
}

bool intersectCatalogBoundingBox(float3 rayOriginMeters, float3 rayDirectionUnit, float3 boxMinimumMeters,
                                 float3 boxMaximumMeters, out float entryDistanceMetersOut,
                                 out float exitDistanceMetersOut) {
    const float3 safeDirection = float3(
        abs(rayDirectionUnit.x) > 1.0e-6 ? rayDirectionUnit.x : (rayDirectionUnit.x >= 0.0 ? 1.0e-6 : -1.0e-6),
        abs(rayDirectionUnit.y) > 1.0e-6 ? rayDirectionUnit.y : (rayDirectionUnit.y >= 0.0 ? 1.0e-6 : -1.0e-6),
        abs(rayDirectionUnit.z) > 1.0e-6 ? rayDirectionUnit.z : (rayDirectionUnit.z >= 0.0 ? 1.0e-6 : -1.0e-6));
    const float3 inverseDirection = float3(1.0, 1.0, 1.0) / safeDirection;
    const float3 planeMinimum = (boxMinimumMeters - rayOriginMeters) * inverseDirection;
    const float3 planeMaximum = (boxMaximumMeters - rayOriginMeters) * inverseDirection;
    const float3 nearDistances = min(planeMinimum, planeMaximum);
    const float3 farDistances = max(planeMinimum, planeMaximum);
    entryDistanceMetersOut = max(max(nearDistances.x, nearDistances.y), max(nearDistances.z, 0.0));
    exitDistanceMetersOut = min(farDistances.x, min(farDistances.y, farDistances.z));
    return exitDistanceMetersOut > entryDistanceMetersOut;
}

struct CatalogResolvePixelContext {
    uint viewportWidth;
    uint viewportHeight;
    uint pixelLinearIndex;
    float4 packedFactors;
    float3 rayOrigin;
    float verticalHalfTangent;
    float3 rayDirectionUnit;
    float coarseDistanceMeters;
    float3 coarseNormalUnit;
};

bool tryComputeCatalogViewportPixelIndex(CatalogTurntableFrameUniforms frameUniforms, uint2 pixelCoordinate,
                                         out uint viewportWidthOut, out uint viewportHeightOut,
                                         out uint pixelLinearIndexOut) {
    viewportWidthOut = uint(max(frameUniforms.viewportOriginAndSizePixels.z, 1.0));
    viewportHeightOut = uint(max(frameUniforms.viewportOriginAndSizePixels.w, 1.0));
    if (pixelCoordinate.x >= viewportWidthOut || pixelCoordinate.y >= viewportHeightOut) {
        pixelLinearIndexOut = 0u;
        return false;
    }
    pixelLinearIndexOut = pixelCoordinate.y * viewportWidthOut + pixelCoordinate.x;
    return true;
}

bool tryPrepareCatalogResolvePixelContext(CatalogTurntableFrameUniforms frameUniforms, uint2 pixelCoordinate,
                                          uint viewportWidth, uint viewportHeight, uint pixelLinearIndex,
                                          CatalogTurntableGeometrySample sample,
                                          out CatalogResolvePixelContext outContext) {
    outContext.viewportWidth = viewportWidth;
    outContext.viewportHeight = viewportHeight;
    outContext.pixelLinearIndex = pixelLinearIndex;
    outContext.packedFactors = unpackUnorm8x4Words(asuint(sample.geometricNormalAndLightingFactors.w));
    outContext.rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    outContext.verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
    outContext.rayDirectionUnit =
        computeCatalogCameraRayDirectionUnit(frameUniforms, pixelCoordinate, viewportWidth, viewportHeight);
    outContext.coarseDistanceMeters = sample.hitPointAndEyeDistanceMeters.w;
    const float3 coarseNormalRaw = sample.geometricNormalAndLightingFactors.xyz;
    outContext.coarseNormalUnit =
        length(coarseNormalRaw) > 1.0e-5 ? normalize(coarseNormalRaw) : float3(0.0, 1.0, 0.0);
    return outContext.packedFactors.z >= 0.25 && outContext.packedFactors.z <= 0.75;
}
