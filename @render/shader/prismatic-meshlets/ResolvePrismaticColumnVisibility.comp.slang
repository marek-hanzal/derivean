// Analytical Visibility Buffer Channel 2 compute resolve for procedural sharp prismatic cooling column meshlets:
// reconstructs exact barycentric chart coordinates and planar geometric face normals (zero smoothing across sharp
// prism edges or 1.5 cm bevels) and packs canonical 32-byte ResolvedSurfaceSample for the Unified Deferred Shading Pass.
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "planet-surface/SurfaceThermalCycleFluid.slang"
#include "prismatic-meshlets/PrismaticColumnMeshletOptics.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer prismaticVertices : register(t2, space0);
ByteAddressBuffer prismaticLocalIndices : register(t3, space0);
ByteAddressBuffer prismaticInstances : register(t4, space0);
ByteAddressBuffer columnContextClipmap : register(t5, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
StructuredBuffer<uint> prismaticLocalIndices;
StructuredBuffer<PrismaticColumnInstanceRecord> prismaticInstances;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadPrismaticResolveDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

PrismaticColumnMeshletVertex loadPrismaticResolveVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticVertices.Load<PrismaticColumnMeshletVertex>(linearVertexIndex * 16u);
#else
    return prismaticVertices[linearVertexIndex];
#endif
}

PrismaticColumnInstanceRecord loadPrismaticResolveInstance(uint instanceIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticInstances.Load<PrismaticColumnInstanceRecord>(instanceIndex * 64u);
#else
    return prismaticInstances[instanceIndex];
#endif
}

uint loadPrismaticLocalIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = prismaticLocalIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = prismaticLocalIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelProceduralArchetypeMeshlet, dispatch)) {
        return;
    }
    const uint pixelLinearIndex = dispatch.pixelLinearIndex;
    const uint depthBits = loadPrismaticResolveDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);

    const uint columnInstanceIndex = dispatch.payload.x & visibilityDrawIdentifierMask;
    const uint localTriangleIndex = min(dispatch.payload.y, prismaticColumnTotalTriangleCount - 1u);
    const uint baseIndex = localTriangleIndex * 3u;
    const uint localIndex0 = loadPrismaticLocalIndex(baseIndex + 0u);
    const uint localIndex1 = loadPrismaticLocalIndex(baseIndex + 1u);
    const uint localIndex2 = loadPrismaticLocalIndex(baseIndex + 2u);

    const uint baseVertex = columnInstanceIndex * prismaticColumnTotalVertexCount;
    const PrismaticColumnMeshletVertex vertex0 = loadPrismaticResolveVertex(baseVertex + localIndex0);
    const PrismaticColumnMeshletVertex vertex1 = loadPrismaticResolveVertex(baseVertex + localIndex1);
    const PrismaticColumnMeshletVertex vertex2 = loadPrismaticResolveVertex(baseVertex + localIndex2);

    float3 outward0;
    float3 outward1;
    float3 outward2;
    const float3 eyeRelative0 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, vertex0.chartPositionAndCreviceMask.xz, vertex0.chartPositionAndCreviceMask.y, outward0);
    const float3 eyeRelative1 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, vertex1.chartPositionAndCreviceMask.xz, vertex1.chartPositionAndCreviceMask.y, outward1);
    const float3 eyeRelative2 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, vertex2.chartPositionAndCreviceMask.xz, vertex2.chartPositionAndCreviceMask.y, outward2);

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    const AnalyticalTriangleDifferentials differentials =
        evaluateAnalyticalTriangleBarycentrics(eyeRelative0, eyeRelative1, eyeRelative2, rayFrame, linearViewDepthMeters);
    const float3 weights = differentials.barycentricWeights;

    float3 unusedRayOriginChart;
    float3 rayDirectionChartUnit;
    computeBandAChartRayOriginAndDirection(rayFrame, surfaceUniforms.eyeMetersAndRadius, unusedRayOriginChart,
                                           rayDirectionChartUnit);

    const PrismaticColumnResolvedTriangleGeometry triangleGeometry =
        evaluatePrismaticColumnTriangleGeometry(vertex0, vertex1, vertex2, weights, rayDirectionChartUnit);
    const float3 hitOutwardUnit = normalize(outward0 * weights.x + outward1 * weights.y + outward2 * weights.z);

    const float eyeDistanceMeters = max(length(differentials.hitPositionEyeRelativeMeters), 1.0e-3);
    const float rayStepMagnitude = max(length(rayFrame.rayDerivativeX), length(rayFrame.rayDerivativeY));
    const float pixelConeRadiusMeters = max(eyeDistanceMeters * rayStepMagnitude, 1.0e-3);

    const GpuColumnContextCell columnContext =
        sampleColumnContextCell(gridUniforms, columnContextClipmap, triangleGeometry.hitChartPointMeters.xz);
    const float lapseRateKelvinPerMeter = max(gridUniforms.activeBrickVerticalBoundsAndLapseRate.w, 0.0);
    const float baseLocalTemperatureKelvin = max(
        columnContext.tectonicAndClimate.z -
            lapseRateKelvinPerMeter * (triangleGeometry.hitChartPointMeters.y - columnContext.elevationAndWater.y),
        50.0);
    const uint columnFlags = (columnContext.packedMetadata >> 24u) & sparseSdfColumnFlagsBitMask;
    const float temperatureKelvin = resolveDayTimeColumnInstantaneousTemperatureKelvin(
        baseLocalTemperatureKelvin, columnFlags, sparseSdfColumnFlagMoltenPlate, surfaceUniforms);
    const float wetness = max(saturate(columnContext.fluidWetness), saturate(columnContext.surficialThicknesses.w));
    const uint planetSeed =
        uint(gridUniforms.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(gridUniforms.anchorWorldFractionAndSeedHigh.w);
    const PrismaticColumnInstanceRecord instanceRecord = loadPrismaticResolveInstance(columnInstanceIndex);

    resolvedSurfaceBuffer[pixelLinearIndex] = packPrismaticColumnResolvedSurfaceSample(
        instanceRecord, triangleGeometry.hitChartPointMeters, triangleGeometry.geometricChartNormalUnit, hitOutwardUnit,
        triangleGeometry.creviceMask, pixelConeRadiusMeters, wetness, temperatureKelvin, planetSeed,
        visibilityChannelProceduralArchetypeMeshlet);
}
