// Cohesive GPU Compute Band B/C Terrain Meshlet Synthesizer (320 lines, 1 workgroup of 64 threads per meshlet):
// Synthesizes world-locked curved vertices, exact 2:1 outer-ring edge stitching, cross-meshlet smooth normals,
// downward watertight perimeter skirts, conservative planet-anchor bounding spheres, and geometric face-normal
// backface cones directly from the unified 7-ring ColumnContextClipmap (zero CPU terrain meshing!).
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
RWStructuredBuffer<GpuTerrainMeshletVertex> meshletVertices : register(u0, space1);
RWStructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors : register(u1, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<GpuTerrainMeshletBuildUniforms> buildUniforms : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<GpuTerrainMeshletBuildUniforms> buildUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
RWStructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
RWStructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors;
#endif

groupshared float sharedElevations[81];
groupshared float sharedSlopes[81];
groupshared uint sharedMoltenFlags[81];
groupshared float3 sharedProjectedPositions[81];
groupshared float3 sharedQuadFaceNormalFirst[64];
groupshared float3 sharedQuadFaceNormalSecond[64];

// Field-only clipmap loader: reads ONLY elevationAndWater (16B @ offset 0) + packedMetadata (4B @ offset 164)
// instead of copying the full 176B GpuColumnContextCell (8.8x bandwidth reduction during meshlet synthesis).
void loadTerrainClipmapElevationSlopeAndFlags(uint cellIndex, out float solidBedElevationOut, out float slopeOut,
                                              out uint packedMetadataOut) {
#ifdef DERIVEAN_DXIL
    const uint baseByteOffset = cellIndex * sparseSdfColumnContextCellByteStride;
    const float4 elevationAndWater = columnContextClipmap.Load<float4>(baseByteOffset);
    solidBedElevationOut = elevationAndWater.x;
    slopeOut = elevationAndWater.w;
    packedMetadataOut = columnContextClipmap.Load(baseByteOffset + 164u);
#else
    const float4 elevationAndWater = columnContextClipmap[cellIndex].elevationAndWater;
    solidBedElevationOut = elevationAndWater.x;
    slopeOut = elevationAndWater.w;
    packedMetadataOut = columnContextClipmap[cellIndex].packedMetadata;
#endif
}

float sampleClipmapSolidElevationForCorners(SparseSdfToroidalCornerQuery corners, out float slopeOut,
                                            out uint moltenFlagOut) {
    float elevation00, slope00, elevation10, slope10, elevation01, slope01, elevation11, slope11;
    uint metadata00, metadata10, metadata01, metadata11;
    loadTerrainClipmapElevationSlopeAndFlags(corners.index00, elevation00, slope00, metadata00);
    loadTerrainClipmapElevationSlopeAndFlags(corners.index10, elevation10, slope10, metadata10);
    loadTerrainClipmapElevationSlopeAndFlags(corners.index01, elevation01, slope01, metadata01);
    loadTerrainClipmapElevationSlopeAndFlags(corners.index11, elevation11, slope11, metadata11);
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    slopeOut = slope00 * weight00 + slope10 * weight10 + slope01 * weight01 + slope11 * weight11;
    const uint combinedFlags = ((metadata00 | metadata10 | metadata01 | metadata11) >> 24u) & 0xFFu;
    moltenFlagOut = (combinedFlags & sparseSdfColumnFlagMoltenPlate) != 0u ? 1u : 0u;
    return elevation00 * weight00 + elevation10 * weight10 + elevation01 * weight01 + elevation11 * weight11;
}

float sampleClipmapSolidElevationMeters(float2 chartPositionMeters, out float slopeOut, out uint moltenFlagOut) {
    const SparseSdfToroidalCornerQuery fineCorners = resolveToroidalClipmapCorners(gridUniforms, chartPositionMeters);
    float fineSlope = 0.0;
    uint fineMolten = 0u;
    const float fineElevation = sampleClipmapSolidElevationForCorners(fineCorners, fineSlope, fineMolten);
    if (fineCorners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, fineCorners.ringIndex + 1u);
        float coarseSlope = 0.0;
        uint coarseMolten = 0u;
        const float coarseElevation = sampleClipmapSolidElevationForCorners(coarseCorners, coarseSlope, coarseMolten);
        slopeOut = lerp(fineSlope, coarseSlope, fineCorners.coarseRingBlendWeight);
        moltenFlagOut = (fineMolten | coarseMolten);
        return lerp(fineElevation, coarseElevation, fineCorners.coarseRingBlendWeight);
    }
    slopeOut = fineSlope;
    moltenFlagOut = fineMolten;
    return fineElevation;
}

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

    // Pass 1: Sample all 81 surface vertex elevations from ColumnContextClipmap.
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float2 chartPositionMeters = float2(meshletWestMeters + float(eastIndex) * vertexSpacingMeters,
                                                  meshletNorthMeters + float(southIndex) * vertexSpacingMeters);
        float slope = 0.0;
        uint moltenFlag = 0u;
        sharedElevations[vertexSlot] = sampleClipmapSolidElevationMeters(chartPositionMeters, slope, moltenFlag);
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

    // Pass 3: Compute cross-meshlet seamless normals, projected positions, and write all 81 surface vertices.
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
                           : sampleClipmapSolidElevationMeters(float2(eastMeters - vertexSpacingMeters, southMeters),
                                                               unusedSlope, unusedMolten);
        const float heightEast =
            eastIndex < 8u ? sharedElevations[vertexSlot + 1u]
                           : sampleClipmapSolidElevationMeters(float2(eastMeters + vertexSpacingMeters, southMeters),
                                                               unusedSlope, unusedMolten);
        const float heightNorth =
            southIndex > 0u ? sharedElevations[vertexSlot - 9u]
                            : sampleClipmapSolidElevationMeters(float2(eastMeters, southMeters - vertexSpacingMeters),
                                                                unusedSlope, unusedMolten);
        const float heightSouth =
            southIndex < 8u ? sharedElevations[vertexSlot + 9u]
                            : sampleClipmapSolidElevationMeters(float2(eastMeters, southMeters + vertexSpacingMeters),
                                                                unusedSlope, unusedMolten);

        const float3 chartNormalUnit =
            normalize(float3(heightWest - heightEast, 2.0 * vertexSpacingMeters, heightNorth - heightSouth));
        const float resolvedSlope = max(sharedSlopes[vertexSlot],
                                        length(float2(heightEast - heightWest, heightSouth - heightNorth)) /
                                            max(2.0 * vertexSpacingMeters, 1.0e-3));

        float3 unusedOutwardUnit;
        const float3 projectedPointMeters = projectPlanetChartPointToAnchorMeters(
            planetRadiusMeters, float2(eastMeters, southMeters), centerElevation, unusedOutwardUnit);

        sharedProjectedPositions[vertexSlot] = projectedPointMeters;

        GpuTerrainMeshletVertex vertex;
        vertex.chartPositionAndSkirt = float4(eastMeters, centerElevation, southMeters, 0.0);
        vertex.chartNormalAndSlope = float4(chartNormalUnit, resolvedSlope);
        meshletVertices[baseVertexOffset + vertexSlot] = vertex;
    }
    AllMemoryBarrierWithGroupSync();

    // Pass 4a: Compute exact geometric face normals for all 128 rendered surface triangles (post-Pass-2 edge snapping).
    {
        const uint quadEastIndex = groupThreadIdentifier.x;
        const uint quadSouthIndex = groupThreadIdentifier.y;
        const uint vertex00 = quadSouthIndex * gpuTerrainMeshletGridPointsPerSide + quadEastIndex;
        const uint vertex10 = vertex00 + 1u;
        const uint vertex01 = vertex00 + gpuTerrainMeshletGridPointsPerSide;
        const uint vertex11 = vertex01 + 1u;
        const float3 position00 = sharedProjectedPositions[vertex00];
        const float3 position10 = sharedProjectedPositions[vertex10];
        const float3 position01 = sharedProjectedPositions[vertex01];
        const float3 position11 = sharedProjectedPositions[vertex11];
        const float3 rawFaceNormalFirst = cross(position01 - position00, position10 - position00);
        const float rawLengthFirst = length(rawFaceNormalFirst);
        sharedQuadFaceNormalFirst[linearThread] =
            rawLengthFirst > 1.0e-6 ? (rawFaceNormalFirst / rawLengthFirst) : float3(0.0, 0.0, 0.0);
        const float3 rawFaceNormalSecond = cross(position01 - position10, position11 - position10);
        const float rawLengthSecond = length(rawFaceNormalSecond);
        sharedQuadFaceNormalSecond[linearThread] =
            rawLengthSecond > 1.0e-6 ? (rawFaceNormalSecond / rawLengthSecond) : float3(0.0, 0.0, 0.0);
    }

    // Pass 4b: Write 32 watertight downward perimeter skirt vertices (copying exact border coordinates & normals).
    const float skirtDropMeters = clamp(meshletEdgeMeters * 0.045, 0.45, 450.0);
    if (linearThread < gpuTerrainMeshletSkirtVertexCount) {
        const uint topVertexSlot = resolveTerrainMeshletSkirtTopVertex(linearThread);
        GpuTerrainMeshletVertex skirtVertex = meshletVertices[baseVertexOffset + topVertexSlot];
        skirtVertex.chartPositionAndSkirt.y -= skirtDropMeters;
        skirtVertex.chartPositionAndSkirt.w = skirtDropMeters;
        meshletVertices[baseVertexOffset + gpuTerrainMeshletSurfaceVertexCount + linearThread] = skirtVertex;
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 5: Thread 0 computes conservative curved bounding sphere + geometric face-normal backface cone descriptor.
    if (linearThread == 0u) {
        float3 minimumProjected = sharedProjectedPositions[0];
        float3 maximumProjected = sharedProjectedPositions[0];
        float minimumElevation = sharedElevations[0];
        float maximumElevation = sharedElevations[0];
        uint anyMolten = 0u;
        for (uint slot = 0u; slot < gpuTerrainMeshletSurfaceVertexCount; ++slot) {
            const float3 position = sharedProjectedPositions[slot];
            minimumProjected = min(minimumProjected, position);
            maximumProjected = max(maximumProjected, position);
            minimumElevation = min(minimumElevation, sharedElevations[slot]);
            maximumElevation = max(maximumElevation, sharedElevations[slot]);
            anyMolten |= sharedMoltenFlags[slot];
        }
        float3 normalSum = float3(0.0, 0.0, 0.0);
        uint validTriangleCount = 0u;
        for (uint quadIndex = 0u; quadIndex < 64u; ++quadIndex) {
            const float3 faceNormalFirst = sharedQuadFaceNormalFirst[quadIndex];
            if (dot(faceNormalFirst, faceNormalFirst) > 0.5) {
                normalSum += faceNormalFirst;
                ++validTriangleCount;
            }
            const float3 faceNormalSecond = sharedQuadFaceNormalSecond[quadIndex];
            if (dot(faceNormalSecond, faceNormalSecond) > 0.5) {
                normalSum += faceNormalSecond;
                ++validTriangleCount;
            }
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
            const float3 faceNormalFirst = sharedQuadFaceNormalFirst[quadIndex];
            if (dot(faceNormalFirst, faceNormalFirst) > 0.5) {
                minimumNormalDot = min(minimumNormalDot, dot(faceNormalFirst, coneAxisUnit));
            }
            const float3 faceNormalSecond = sharedQuadFaceNormalSecond[quadIndex];
            if (dot(faceNormalSecond, faceNormalSecond) > 0.5) {
                minimumNormalDot = min(minimumNormalDot, dot(faceNormalSecond, coneAxisUnit));
            }
        }
        // Account for perimeter skirt drop and optional 0.6 m molten heave inside the conservative bounding radius.
        const float boundingRadiusMeters =
            sqrt(maximumRadiusSquared) + skirtDropMeters + (anyMolten != 0u ? 1.0 : 0.25);
        // Disable backface cone culling on outer-ring stitched borders (where downward skirts seal 2:1 ring seams)
        // and on steep high-relief ridges/cliffs so front-facing mountain geometry is never falsely culled.
        const bool hasStitchedOuterBorder = stitchWest || stitchEast || stitchNorth || stitchSouth;
        const bool hasSteepVerticalRelief = (maximumElevation - minimumElevation) > (meshletEdgeMeters * 0.5);
        float coneCutoffSinAngle = 2.0;
        if (anyMolten == 0u && !hasStitchedOuterBorder && !hasSteepVerticalRelief && validTriangleCount > 0u &&
            minimumNormalDot > 0.35) {
            coneCutoffSinAngle = sqrt(max(1.0 - minimumNormalDot * minimumNormalDot, 0.0)) + 0.06;
        }

        uint descriptorFlags = gpuTerrainDescriptorFlagActive;
        if (stitchWest) {
            descriptorFlags |= gpuTerrainDescriptorFlagOuterWest;
        }
        if (stitchEast) {
            descriptorFlags |= gpuTerrainDescriptorFlagOuterEast;
        }
        if (stitchNorth) {
            descriptorFlags |= gpuTerrainDescriptorFlagOuterNorth;
        }
        if (stitchSouth) {
            descriptorFlags |= gpuTerrainDescriptorFlagOuterSouth;
        }
        if (anyMolten != 0u) {
            descriptorFlags |= gpuTerrainDescriptorFlagHasMoltenPlate;
        }

        GpuTerrainMeshletDescriptor descriptor;
        descriptor.projectedBoundingSphere = float4(sphereCenter, boundingRadiusMeters);
        descriptor.backfaceNormalCone = float4(coneAxisUnit, coneCutoffSinAngle);
        descriptor.chartOriginEdgeAndRing =
            float4(meshletWestMeters, meshletNorthMeters, meshletEdgeMeters, asfloat(ringIndex));
        descriptor.elevationBoundsAndFlags =
            float4(minimumElevation, maximumElevation, boundingRadiusMeters, asfloat(descriptorFlags));
        meshletDescriptors[meshletIndex] = descriptor;
    }
}
