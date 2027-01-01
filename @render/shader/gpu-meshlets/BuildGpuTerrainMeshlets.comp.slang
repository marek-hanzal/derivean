// GPU Compute Band B/C Terrain Meshlet Synthesizer (<= 250 lines, 1 workgroup of 64 threads per meshlet):
// Synthesizes world-locked curved vertices, Strugar (2009) CDLOD relief-importance geomorphing deltas, exact 2:1 outer
// edge stitching, cross-meshlet smooth normals, downward watertight perimeter skirts, conservative planet-anchor
// bounding spheres, and geometric face-normal backface cones from LiveMesoSurfaceTilePool + ColumnContextClipmap.
#include "gpu-meshlets/GpuTerrainMeshletSampling.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
RWStructuredBuffer<GpuTerrainMeshletVertex> meshletVertices : register(u0, space1);
RWStructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors : register(u1, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<GpuTerrainMeshletBuildUniforms> buildUniforms : register(b1, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b2, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<GpuTerrainMeshletBuildUniforms> buildUniforms;
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
Sampler2DArray mesoElevationDeltaArray;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
RWStructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
RWStructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors;
#endif

groupshared float sharedElevations[81];
groupshared float sharedSlopes[81];
groupshared float sharedAbsMorphDeltas[81];
groupshared uint sharedMoltenFlags[81];
groupshared float3 sharedProjectedPositions[81];
groupshared float3 sharedQuadFaceNormalFirst[64];
groupshared float3 sharedQuadFaceNormalSecond[64];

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
    const float vertexSpacingMeters = meshletEdgeMeters * (1.0 / float(gpuTerrainMeshletQuadsPerSide));
    const float ringHalfExtentMeters = meshletEdgeMeters * float(gpuTerrainMeshletRingGridSide / 2u);
    // Ring 0 (+-160 m, min outer 150 m) morphs outside Band A (143..148.5 m); Rings 1..13 morph over [0.65..0.85]*R.
    const float ringMorphEndMeters = (ringIndex == 0u) ? 148.5 : (ringHalfExtentMeters * 0.85);
    const float meshletWestMeters =
        ringConfiguration.originChartEdgeAndFirstMeshlet.x + float(localMeshletX) * meshletEdgeMeters;
    const float meshletNorthMeters =
        ringConfiguration.originChartEdgeAndFirstMeshlet.y + float(localMeshletZ) * meshletEdgeMeters;
    const float planetRadiusMeters = max(buildUniforms.planetRadiusAndReserved.x, 1.0);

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
        float slope = 0.0;
        uint moltenFlag = 0u;
        sharedElevations[vertexSlot] = sampleTerrainMeshletSolidElevationMeters(
            columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
            vertexSpacingMeters, slope, moltenFlag);
        sharedSlopes[vertexSlot] = slope;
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

    // Pass 3: Compute cross-meshlet normals, CDLOD relief-importance morph range, and write all 81 surface vertices.
    const uint baseVertexOffset = meshletIndex * gpuTerrainMeshletTotalVertexCount;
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

        const float diagonalNorthEast =
            (eastIndex < 8u && southIndex > 0u) ? sharedElevations[(southIndex - 1u) * 9u + (eastIndex + 1u)]
                                                : centerElevation;
        const float diagonalSouthWest =
            (eastIndex > 0u && southIndex < 8u) ? sharedElevations[(southIndex + 1u) * 9u + (eastIndex - 1u)]
                                                : centerElevation;

        const float3 chartNormalUnit =
            normalize(float3(heightWest - heightEast, 2.0 * vertexSpacingMeters, heightNorth - heightSouth));
        const float resolvedSlope = max(sharedSlopes[vertexSlot],
                                        length(float2(heightEast - heightWest, heightSouth - heightNorth)) /
                                            max(2.0 * vertexSpacingMeters, 1.0e-3));
        const float coarseElevationDeltaMeters = computeCoarseParentElevationDeltaMeters(
            centerElevation, eastIndex, southIndex, hasOuterRing, heightWest, heightEast,
            heightNorth, heightSouth, diagonalNorthEast, diagonalSouthWest);
        const float morphStartMeters = clamp(
            computeTerrainMeshletCdlodMorphStartMeters(
                ringHalfExtentMeters, coarseElevationDeltaMeters, sharedSlopes[vertexSlot], vertexSpacingMeters),
            (ringIndex == 0u) ? 143.0 : 0.0, (ringIndex == 0u) ? 146.5 : ringMorphEndMeters);
        sharedAbsMorphDeltas[vertexSlot] = abs(coarseElevationDeltaMeters);

        float3 unusedOutwardUnit;
        sharedProjectedPositions[vertexSlot] = projectPlanetChartPointToAnchorMeters(
            planetRadiusMeters, float2(eastMeters, southMeters), centerElevation, unusedOutwardUnit);

        GpuTerrainMeshletVertex vertex;
        vertex.chartPositionAndSkirt = float4(eastMeters, centerElevation, southMeters, 0.0);
        vertex.chartNormalAndSlope = float4(chartNormalUnit, resolvedSlope);
        vertex.morphDeltaAndRingRange =
            float4(coarseElevationDeltaMeters, morphStartMeters, ringMorphEndMeters, float(ringIndex));
        meshletVertices[baseVertexOffset + vertexSlot] = vertex;
    }
    AllMemoryBarrierWithGroupSync();

    // Pass 4a: Compute exact geometric face normals for all 128 rendered surface triangles.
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

    // Pass 4b: Write 32 watertight downward perimeter skirt vertices (preserving top vertex morph delta & range).
    const float skirtDropMeters = clamp(meshletEdgeMeters * 0.065, 0.75, 450.0);
    if (linearThread < gpuTerrainMeshletSkirtVertexCount) {
        const uint topVertexSlot = resolveTerrainMeshletSkirtTopVertex(linearThread);
        GpuTerrainMeshletVertex skirtVertex = meshletVertices[baseVertexOffset + topVertexSlot];
        skirtVertex.chartPositionAndSkirt.y -= skirtDropMeters;
        skirtVertex.chartPositionAndSkirt.w = skirtDropMeters;
        meshletVertices[baseVertexOffset + gpuTerrainMeshletSurfaceVertexCount + linearThread] = skirtVertex;
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 5: Thread 0 computes conservative bounding sphere (+ CDLOD morph margin) and backface normal cone.
    if (linearThread == 0u) {
        float3 minimumProjected = sharedProjectedPositions[0];
        float3 maximumProjected = sharedProjectedPositions[0];
        float minimumElevation = sharedElevations[0];
        float maximumElevation = sharedElevations[0];
        float maximumAbsMorphDelta = 0.0;
        uint anyMolten = 0u;
        for (uint slot = 0u; slot < gpuTerrainMeshletSurfaceVertexCount; ++slot) {
            const float3 position = sharedProjectedPositions[slot];
            minimumProjected = min(minimumProjected, position);
            maximumProjected = max(maximumProjected, position);
            minimumElevation = min(minimumElevation, sharedElevations[slot]);
            maximumElevation = max(maximumElevation, sharedElevations[slot]);
            maximumAbsMorphDelta = max(maximumAbsMorphDelta, sharedAbsMorphDeltas[slot]);
            anyMolten |= sharedMoltenFlags[slot];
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
            minimumNormalDot = min(minimumNormalDot, dot(firstNormal, firstNormal) > 0.5 ? dot(firstNormal, coneAxisUnit) : 1.0);
            minimumNormalDot = min(minimumNormalDot, dot(secondNormal, secondNormal) > 0.5 ? dot(secondNormal, coneAxisUnit) : 1.0);
        }
        meshletDescriptors[meshletIndex] = buildTerrainMeshletDescriptor(
            sphereCenter, maximumRadiusSquared, normalSum, validTriangleCount, minimumNormalDot, minimumElevation,
            maximumElevation, maximumAbsMorphDelta, skirtDropMeters, meshletWestMeters, meshletNorthMeters,
            meshletEdgeMeters, ringIndex, anyMolten, stitchWest, stitchEast, stitchNorth, stitchSouth);
    }
}
