// GPU Compute Band B/C Terrain Meshlet Synthesizer (<= 250 lines, 1 workgroup of 64 threads per meshlet):
// Synthesizes 8-byte quantized world-locked curved vertices, per-meshlet quantization bounds with virtual skirts,
// exact 2:1 outer edge stitching, cross-meshlet smooth normals, conservative planet-anchor bounding spheres, and
// geometric face-normal backface cones from LiveMesoSurfaceTilePool + ColumnContextClipmap.
#include "gpu-meshlets/GpuTerrainMeshletSampling.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
RWStructuredBuffer<GpuTerrainMeshletVertex> meshletVertices : register(u0, space1);
RWStructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors : register(u1, space1);
RWStructuredBuffer<GpuTerrainMeshletQuantizationBounds> meshletQuantizationBounds : register(u2, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<GpuTerrainMeshletBuildUniforms> buildUniforms : register(b1, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<GpuTerrainMeshletBuildUniforms> buildUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
[[vk::binding(0, 0)]] Sampler2DArray mesoElevationDeltaArray;
[[vk::binding(1, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(0, 1)]] RWStructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
[[vk::binding(1, 1)]] RWStructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors;
[[vk::binding(2, 1)]] RWStructuredBuffer<GpuTerrainMeshletQuantizationBounds> meshletQuantizationBounds;
#endif

groupshared float sharedElevations[81];
groupshared uint sharedMoltenFlags[81];
groupshared float3 sharedProjectedPositions[81];
groupshared float3 sharedQuadFaceNormalFirst[64];
groupshared float3 sharedQuadFaceNormalSecond[64];
groupshared GpuTerrainMeshletQuantizationBounds sharedQuantizationBounds;
groupshared float2 sharedElevationBoundsMeters;
groupshared uint sharedAnyMoltenFlag;

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint meshletIndex = buildUniforms.dirtyRingMaskAndCounts.w + groupIdentifier.x;
    if (meshletIndex >= buildUniforms.dirtyRingMaskAndCounts.y) {
        return;
    }

    uint ringIndex = 0u;
    uint localMeshletX = 0u;
    uint localMeshletZ = 0u;
    decodeTerrainMeshletRingSlot(meshletIndex, buildUniforms, ringIndex, localMeshletX, localMeshletZ);
    if (((buildUniforms.dirtyRingMaskAndCounts.x >> ringIndex) & 1u) == 0u) {
        return;
    }

    const GpuTerrainMeshletRingConfiguration ringConfiguration = buildUniforms.rings[ringIndex];
    const float meshletEdgeMeters = ringConfiguration.originChartEdgeAndFirstMeshlet.z;
    const float inverseQuadsPerSide = 1.0 / float(gpuTerrainMeshletQuadsPerSide);
    const float vertexSpacingMeters = meshletEdgeMeters * inverseQuadsPerSide;
    const float meshletWestMeters =
        ringConfiguration.originChartEdgeAndFirstMeshlet.x + float(localMeshletX) * meshletEdgeMeters;
    const float meshletNorthMeters =
        ringConfiguration.originChartEdgeAndFirstMeshlet.y + float(localMeshletZ) * meshletEdgeMeters;
    const float planetRadiusMeters = max(buildUniforms.planetRadiusAndReserved.x, 1.0);
    const float skirtDropMeters = clamp(meshletEdgeMeters * 0.065, 0.75, 450.0);

    const bool hasOuterRing = (ringIndex + 1u) < buildUniforms.dirtyRingMaskAndCounts.z;
    const bool stitchWest = hasOuterRing && (localMeshletX == 0u);
    const bool stitchEast = hasOuterRing && (localMeshletX + 1u == gpuTerrainMeshletRingGridSide);
    const bool stitchNorth = hasOuterRing && (localMeshletZ == 0u);
    const bool stitchSouth = hasOuterRing && (localMeshletZ + 1u == gpuTerrainMeshletRingGridSide);
    const uint linearThread = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    // Pass 1: Sample all 81 surface vertex elevations from LiveMesoSurfaceTilePool + ColumnContextClipmap.
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float2 chartPositionMeters = float2(meshletWestMeters + float(eastIndex) * vertexSpacingMeters,
                                                  meshletNorthMeters + float(southIndex) * vertexSpacingMeters);
        float unusedSlope = 0.0;
        uint moltenFlag = 0u;
        sharedElevations[vertexSlot] = sampleTerrainMeshletSolidElevationMeters(
            columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
            vertexSpacingMeters, unusedSlope, moltenFlag);
        sharedMoltenFlags[vertexSlot] = moltenFlag;
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 2: Enforce exact 2:1 outer-border T-junction snapping matching Ring r+1's coarse edge bit-for-bit.
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        if (stitchWest && eastIndex == 0u && ((southIndex & 1u) != 0u)) {
            sharedElevations[vertexSlot] =
                0.5 * (sharedElevations[(southIndex - 1u) * 9u] + sharedElevations[(southIndex + 1u) * 9u]);
        } else if (stitchEast && eastIndex == 8u && ((southIndex & 1u) != 0u)) {
            sharedElevations[vertexSlot] =
                0.5 * (sharedElevations[(southIndex - 1u) * 9u + 8u] + sharedElevations[(southIndex + 1u) * 9u + 8u]);
        } else if (stitchNorth && southIndex == 0u && ((eastIndex & 1u) != 0u)) {
            sharedElevations[vertexSlot] = 0.5 * (sharedElevations[eastIndex - 1u] + sharedElevations[eastIndex + 1u]);
        } else if (stitchSouth && southIndex == 8u && ((eastIndex & 1u) != 0u)) {
            sharedElevations[vertexSlot] =
                0.5 * (sharedElevations[8u * 9u + (eastIndex - 1u)] + sharedElevations[8u * 9u + (eastIndex + 1u)]);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 3a: Compute exact surface elevation bounds for full-range uint16 quantization & write bounds header.
    if (linearThread == 0u) {
        float minimumElevation = sharedElevations[0];
        float maximumElevation = sharedElevations[0];
        uint anyMolten = 0u;
        for (uint slot = 0u; slot < gpuTerrainMeshletSurfaceVertexCount; ++slot) {
            minimumElevation = min(minimumElevation, sharedElevations[slot]);
            maximumElevation = max(maximumElevation, sharedElevations[slot]);
            anyMolten |= sharedMoltenFlags[slot];
        }
        const GpuTerrainMeshletQuantizationBounds bounds = buildGpuTerrainMeshletQuantizationBounds(
            meshletWestMeters, meshletNorthMeters, meshletEdgeMeters, minimumElevation, maximumElevation,
            skirtDropMeters, ringIndex);
        sharedQuantizationBounds = bounds;
        sharedElevationBoundsMeters = float2(minimumElevation, maximumElevation);
        sharedAnyMoltenFlag = anyMolten;
        meshletQuantizationBounds[meshletIndex] = bounds;
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 3b: Compute cross-meshlet smooth normals and write all 81 compact 8-byte quantized surface vertices.
    const GpuTerrainMeshletQuantizationBounds meshletBounds = sharedQuantizationBounds;
    const uint baseVertexOffset = meshletIndex * gpuTerrainMeshletSurfaceVertexCount;
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float eastMeters = meshletWestMeters + float(eastIndex) * vertexSpacingMeters;
        const float southMeters = meshletNorthMeters + float(southIndex) * vertexSpacingMeters;
        const float centerElevation = sharedElevations[vertexSlot];

        float unusedSlope = 0.0;
        uint unusedMolten = 0u;
        const float heightWest =
            eastIndex > 0u ? sharedElevations[vertexSlot - 1u]
                           : sampleTerrainMeshletSolidElevationMeters(
                                 columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                 float2(eastMeters - vertexSpacingMeters, southMeters), vertexSpacingMeters,
                                 unusedSlope, unusedMolten);
        const float heightEast =
            eastIndex < 8u ? sharedElevations[vertexSlot + 1u]
                           : sampleTerrainMeshletSolidElevationMeters(
                                 columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                 float2(eastMeters + vertexSpacingMeters, southMeters), vertexSpacingMeters,
                                 unusedSlope, unusedMolten);
        const float heightNorth =
            southIndex > 0u ? sharedElevations[vertexSlot - 9u]
                            : sampleTerrainMeshletSolidElevationMeters(
                                  columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                  float2(eastMeters, southMeters - vertexSpacingMeters), vertexSpacingMeters,
                                  unusedSlope, unusedMolten);
        const float heightSouth =
            southIndex < 8u ? sharedElevations[vertexSlot + 9u]
                            : sampleTerrainMeshletSolidElevationMeters(
                                  columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                  float2(eastMeters, southMeters + vertexSpacingMeters), vertexSpacingMeters,
                                  unusedSlope, unusedMolten);

        const float3 chartNormalUnit =
            normalize(float3(heightWest - heightEast, 2.0 * vertexSpacingMeters, heightNorth - heightSouth));
        float3 unusedOutwardUnit;
        sharedProjectedPositions[vertexSlot] = projectPlanetChartPointToAnchorMeters(
            planetRadiusMeters, float2(eastMeters, southMeters), centerElevation, unusedOutwardUnit);

        meshletVertices[baseVertexOffset + vertexSlot] = packGpuTerrainMeshletVertexNormalized(
            float(eastIndex) * inverseQuadsPerSide, float(southIndex) * inverseQuadsPerSide, centerElevation,
            chartNormalUnit, meshletBounds);
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 4: Compute exact geometric face normals for all 128 rendered surface triangles.
    {
        const uint vertex00 = groupThreadIdentifier.y * gpuTerrainMeshletGridPointsPerSide + groupThreadIdentifier.x;
        const float3 position00 = sharedProjectedPositions[vertex00];
        const float3 position10 = sharedProjectedPositions[vertex00 + 1u];
        const float3 position01 = sharedProjectedPositions[vertex00 + gpuTerrainMeshletGridPointsPerSide];
        const float3 position11 = sharedProjectedPositions[vertex00 + gpuTerrainMeshletGridPointsPerSide + 1u];
        const float3 faceNormalFirst = cross(position01 - position00, position10 - position00);
        const float lengthFirst = length(faceNormalFirst);
        sharedQuadFaceNormalFirst[linearThread] =
            lengthFirst > 1.0e-6 ? (faceNormalFirst / lengthFirst) : float3(0.0, 0.0, 0.0);
        const float3 faceNormalSecond = cross(position01 - position10, position11 - position10);
        const float lengthSecond = length(faceNormalSecond);
        sharedQuadFaceNormalSecond[linearThread] =
            lengthSecond > 1.0e-6 ? (faceNormalSecond / lengthSecond) : float3(0.0, 0.0, 0.0);
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 5: Thread 0 computes conservative bounding sphere and backface normal cone.
    if (linearThread == 0u) {
        float3 minimumProjected = sharedProjectedPositions[0];
        float3 maximumProjected = sharedProjectedPositions[0];
        for (uint slot = 1u; slot < gpuTerrainMeshletSurfaceVertexCount; ++slot) {
            const float3 position = sharedProjectedPositions[slot];
            minimumProjected = min(minimumProjected, position);
            maximumProjected = max(maximumProjected, position);
        }
        float3 normalSum = float3(0.0, 0.0, 0.0);
        uint validTriangleCount = 0u;
        for (uint quadIndex = 0u; quadIndex < 64u; ++quadIndex) {
            const float3 firstNormal = sharedQuadFaceNormalFirst[quadIndex];
            const float3 secondNormal = sharedQuadFaceNormalSecond[quadIndex];
            const bool firstValid = dot(firstNormal, firstNormal) > 0.5;
            const bool secondValid = dot(secondNormal, secondNormal) > 0.5;
            normalSum += (firstValid ? firstNormal : float3(0.0, 0.0, 0.0)) +
                         (secondValid ? secondNormal : float3(0.0, 0.0, 0.0));
            validTriangleCount += (firstValid ? 1u : 0u) + (secondValid ? 1u : 0u);
        }
        const float3 sphereCenter = 0.5 * (minimumProjected + maximumProjected);
        const float normalSumLength = length(normalSum);
        const float3 coneAxisUnit = normalSumLength > 1.0e-5 ? (normalSum / normalSumLength) : float3(0.0, 1.0, 0.0);
        float maximumRadiusSquared = 0.0;
        for (uint slot = 0u; slot < gpuTerrainMeshletSurfaceVertexCount; ++slot) {
            const float3 delta = sharedProjectedPositions[slot] - sphereCenter;
            maximumRadiusSquared = max(maximumRadiusSquared, dot(delta, delta));
        }
        float minimumNormalDot = 1.0;
        for (uint quadIndex = 0u; quadIndex < 64u; ++quadIndex) {
            const float3 firstNormal = sharedQuadFaceNormalFirst[quadIndex];
            const float3 secondNormal = sharedQuadFaceNormalSecond[quadIndex];
            minimumNormalDot =
                min(minimumNormalDot, dot(firstNormal, firstNormal) > 0.5 ? dot(firstNormal, coneAxisUnit) : 1.0);
            minimumNormalDot =
                min(minimumNormalDot, dot(secondNormal, secondNormal) > 0.5 ? dot(secondNormal, coneAxisUnit) : 1.0);
        }
        meshletDescriptors[meshletIndex] = buildTerrainMeshletDescriptor(
            sphereCenter, maximumRadiusSquared, normalSum, validTriangleCount, minimumNormalDot,
            sharedElevationBoundsMeters.x, sharedElevationBoundsMeters.y, skirtDropMeters, meshletWestMeters,
            meshletNorthMeters, meshletEdgeMeters, ringIndex, sharedAnyMoltenFlag, stitchWest, stitchEast, stitchNorth,
            stitchSouth);
    }
}
