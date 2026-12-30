// Cohesive GPU Compute Fluid Patch Synthesizer (277 lines): synthesizes 8x8-quad fluid meshlets (81 surface + 32
// downward perimeter skirt vertices) across 0.5 m .. 524 km directly from ColumnContextClipmap (zero CPU fluid
// meshing!), classifying empty / translucent / opaque fluid meshlets, clamping dry shoreline bank vertices, snapping
// 2:1 outer LOD borders, and packing exact curved bounding spheres.
#include "gpu-fluid/GpuFluidMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
RWStructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices : register(u0, space1);
RWStructuredBuffer<GpuFluidMeshletDescriptor> fluidMeshletDescriptors : register(u1, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<GpuFluidMeshletBuildUniforms> buildUniforms : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<GpuFluidMeshletBuildUniforms> buildUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
RWStructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices;
RWStructuredBuffer<GpuFluidMeshletDescriptor> fluidMeshletDescriptors;
#endif

groupshared float sharedFluidElevations[81];
groupshared float sharedBedElevations[81];
groupshared float sharedFluidPresence[81];
groupshared float sharedFluidDepths[81];
groupshared float sharedMeltFractions[81];
groupshared float sharedIceFractions[81];
groupshared float sharedCrustOrAeration[81];
groupshared float sharedTemperatures[81];
groupshared float4 sharedOpticsAndVelocity[81];
groupshared float4 sharedWaveAndDirection[81];
groupshared uint sharedNodeFlags[81];
groupshared uint sharedThreadFluidFlags[64];

GpuColumnContextCell loadFluidClipmapCell(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return columnContextClipmap.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return columnContextClipmap[cellIndex];
#endif
}

GpuColumnContextCell sampleFluidClipmapCell(float2 chartPositionMeters) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(gridUniforms, chartPositionMeters);
    GpuColumnContextCell fineCell = blendColumnContextCells(
        loadFluidClipmapCell(corners.index00), loadFluidClipmapCell(corners.index10),
        loadFluidClipmapCell(corners.index01), loadFluidClipmapCell(corners.index11), corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell = blendColumnContextCells(
            loadFluidClipmapCell(coarseCorners.index00), loadFluidClipmapCell(coarseCorners.index10),
            loadFluidClipmapCell(coarseCorners.index01), loadFluidClipmapCell(coarseCorners.index11),
            coarseCorners.bilinearFraction);
        fineCell = lerpColumnContextCells(fineCell, coarseCell, corners.coarseRingBlendWeight);
    }
    return fineCell;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint meshletIndex = groupIdentifier.x;
    if (meshletIndex >= buildUniforms.dirtyRingMaskAndCounts.y) {
        return;
    }

    uint ringIndex = 0u;
    uint localMeshletX = 0u;
    uint localMeshletZ = 0u;
    decodeFluidMeshletRingSlot(meshletIndex, buildUniforms, ringIndex, localMeshletX, localMeshletZ);
    if (((buildUniforms.dirtyRingMaskAndCounts.x >> ringIndex) & 1u) == 0u) {
        return;
    }

    const uint linearThread = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    const GpuTerrainMeshletRingConfig ringConfig = buildUniforms.rings[ringIndex];
    const float meshletEdgeMeters = ringConfig.originChartEdgeAndFirstMeshlet.z;
    const float vertexSpacingMeters = meshletEdgeMeters * (1.0 / float(gpuTerrainMeshletQuadsPerSide));
    const float meshletWestMeters = ringConfig.originChartEdgeAndFirstMeshlet.x + float(localMeshletX) * meshletEdgeMeters;
    const float meshletNorthMeters = ringConfig.originChartEdgeAndFirstMeshlet.y + float(localMeshletZ) * meshletEdgeMeters;
    const float planetRadiusMeters = max(buildUniforms.planetRadiusAndReserved.x, 1.0);

    // Pass 1: Sample all 81 surface nodes from ColumnContextClipmap.
    uint localFluidMask = 0u;
    for (uint slot = linearThread; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 64u) {
        const uint eastIndex = slot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = slot / gpuTerrainMeshletGridPointsPerSide;
        const float2 chartPositionMeters = float2(meshletWestMeters + float(eastIndex) * vertexSpacingMeters,
                                                  meshletNorthMeters + float(southIndex) * vertexSpacingMeters);
        const GpuColumnContextCell cell = sampleFluidClipmapCell(chartPositionMeters);
        const float4 fluidChannels = unpackFluidChannelsUnorm8x4(cell.packedFluidChannels);
        const uint flags = (cell.packedMetadata >> 24u) & 0xFFu;
        const float presence = fluidChannels.w;
        const bool nodeHasFluid = presence > 0.015 || ((flags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u);
        const bool nodeIsOpaque = nodeHasFluid &&
                                  ((fluidChannels.x > 0.05) || (fluidChannels.y >= 0.65) ||
                                   ((flags & sparseSdfColumnFlagIsOpaqueFluid) != 0u));
        sharedFluidElevations[slot] = cell.elevationAndWater.z;
        sharedBedElevations[slot] = cell.elevationAndWater.x;
        sharedFluidPresence[slot] = nodeHasFluid ? max(presence, 0.02) : 0.0;
        sharedFluidDepths[slot] = nodeHasFluid ? max(cell.waterDepthMeters, 0.0) : 0.0;
        sharedMeltFractions[slot] = fluidChannels.x;
        sharedIceFractions[slot] = fluidChannels.y;
        sharedCrustOrAeration[slot] = fluidChannels.z;
        sharedTemperatures[slot] = max(cell.fluidTemperatureKelvin, 1.0);
        sharedOpticsAndVelocity[slot] = cell.fluidOpticsAndVelocity;
        sharedWaveAndDirection[slot] = cell.fluidWaveAndFlow;
        sharedNodeFlags[slot] = flags;
        if (nodeHasFluid) {
            localFluidMask |= 1u;
        }
        if (nodeIsOpaque) {
            localFluidMask |= 2u;
        }
    }
    sharedThreadFluidFlags[linearThread] = localFluidMask;
    GroupMemoryBarrierWithGroupSync();
    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (linearThread < stride) {
            sharedThreadFluidFlags[linearThread] |= sharedThreadFluidFlags[linearThread + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    const uint combinedFluidFlags = sharedThreadFluidFlags[0u];
    if ((combinedFluidFlags & 1u) == 0u) {
        if (linearThread == 0u) {
            GpuFluidMeshletDescriptor emptyDescriptor;
            emptyDescriptor.projectedBoundingSphere = float4(0.0, 0.0, 0.0, 0.0);
            emptyDescriptor.chartOriginEdgeAndRing =
                float4(meshletWestMeters, meshletNorthMeters, meshletEdgeMeters, asfloat(ringIndex));
            emptyDescriptor.fluidKindAndFlags = uint4(gpuFluidKindEmpty, 0u, 0u, 0u);
            fluidMeshletDescriptors[meshletIndex] = emptyDescriptor;
        }
        return;
    }

    // Pass 2: Pull dry bank vertices adjacent to wet nodes smoothly onto local shoreline reference elevation.
    for (uint slot = linearThread; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 64u) {
        if (sharedFluidPresence[slot] > 0.015) {
            continue;
        }
        const int eastIndex = int(slot % gpuTerrainMeshletGridPointsPerSide);
        const int southIndex = int(slot / gpuTerrainMeshletGridPointsPerSide);
        float wetElevationSum = 0.0;
        float wetWeightSum = 0.0;
        uint neighborTerrestrial = 0u;
        for (int deltaSouth = -1; deltaSouth <= 1; ++deltaSouth) {
            for (int deltaEast = -1; deltaEast <= 1; ++deltaEast) {
                const int neighborEast = eastIndex + deltaEast;
                const int neighborSouth = southIndex + deltaSouth;
                if ((deltaEast == 0 && deltaSouth == 0) || neighborEast < 0 || neighborEast > 8 ||
                    neighborSouth < 0 || neighborSouth > 8) {
                    continue;
                }
                const uint neighborSlot = uint(neighborSouth) * 9u + uint(neighborEast);
                if (sharedFluidPresence[neighborSlot] > 0.015) {
                    wetElevationSum += sharedFluidElevations[neighborSlot];
                    wetWeightSum += 1.0;
                    neighborTerrestrial |= (sharedNodeFlags[neighborSlot] & sparseSdfColumnFlagIsTerrestrialFluid);
                }
            }
        }
        if (wetWeightSum > 0.0) {
            const float targetElevation = wetElevationSum / wetWeightSum;
            sharedFluidElevations[slot] =
                neighborTerrestrial != 0u ? min(targetElevation, sharedBedElevations[slot] - 0.05) : targetElevation;
        } else {
            sharedFluidElevations[slot] = min(sharedFluidElevations[slot], sharedBedElevations[slot]);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 3: Exact 2:1 outer-ring edge stitching so Ring r and Ring r+1 share watertight edges.
    const bool hasOuterRing = (ringIndex + 1u) < buildUniforms.dirtyRingMaskAndCounts.z;
    const bool stitchWest = hasOuterRing && (localMeshletX == 0u);
    const bool stitchEast = hasOuterRing && (localMeshletX + 1u == gpuFluidMeshletRingGridSide);
    const bool stitchNorth = hasOuterRing && (localMeshletZ == 0u);
    const bool stitchSouth = hasOuterRing && (localMeshletZ + 1u == gpuFluidMeshletRingGridSide);
    for (uint slot = linearThread; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 64u) {
        const uint eastIndex = slot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = slot / gpuTerrainMeshletGridPointsPerSide;
        if (stitchWest && eastIndex == 0u && ((southIndex & 1u) != 0u)) {
            sharedFluidElevations[slot] =
                0.5 * (sharedFluidElevations[(southIndex - 1u) * 9u] + sharedFluidElevations[(southIndex + 1u) * 9u]);
        } else if (stitchEast && eastIndex == 8u && ((southIndex & 1u) != 0u)) {
            sharedFluidElevations[slot] =
                0.5 * (sharedFluidElevations[(southIndex - 1u) * 9u + 8u] +
                       sharedFluidElevations[(southIndex + 1u) * 9u + 8u]);
        } else if (stitchNorth && southIndex == 0u && ((eastIndex & 1u) != 0u)) {
            sharedFluidElevations[slot] =
                0.5 * (sharedFluidElevations[eastIndex - 1u] + sharedFluidElevations[eastIndex + 1u]);
        } else if (stitchSouth && southIndex == 8u && ((eastIndex & 1u) != 0u)) {
            sharedFluidElevations[slot] =
                0.5 * (sharedFluidElevations[8u * 9u + (eastIndex - 1u)] +
                       sharedFluidElevations[8u * 9u + (eastIndex + 1u)]);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 4: Write all 81 surface fluid vertices with smooth chart normals.
    const uint baseVertex = meshletIndex * gpuTerrainMeshletTotalVertexCount;
    for (uint slot = linearThread; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 64u) {
        const uint eastIndex = slot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = slot / gpuTerrainMeshletGridPointsPerSide;
        const float eastMeters = meshletWestMeters + float(eastIndex) * vertexSpacingMeters;
        const float southMeters = meshletNorthMeters + float(southIndex) * vertexSpacingMeters;
        const uint previousEast = eastIndex > 0u ? (eastIndex - 1u) : 0u;
        const uint nextEast = eastIndex < 8u ? (eastIndex + 1u) : 8u;
        const uint previousSouth = southIndex > 0u ? (southIndex - 1u) : 0u;
        const uint nextSouth = southIndex < 8u ? (southIndex + 1u) : 8u;
        const float spanEast = max(float(nextEast - previousEast) * vertexSpacingMeters, 1.0e-3);
        const float spanSouth = max(float(nextSouth - previousSouth) * vertexSpacingMeters, 1.0e-3);
        const float slopeEast =
            (sharedFluidElevations[southIndex * 9u + nextEast] -
             sharedFluidElevations[southIndex * 9u + previousEast]) /
            spanEast;
        const float slopeSouth =
            (sharedFluidElevations[nextSouth * 9u + eastIndex] -
             sharedFluidElevations[previousSouth * 9u + eastIndex]) /
            spanSouth;
        const float3 chartNormalUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));

        GpuFluidMeshletVertex vertex;
        vertex.chartPositionAndDepthMeters =
            float4(eastMeters, sharedFluidElevations[slot], southMeters, sharedFluidDepths[slot]);
        vertex.chartNormalAndTemperatureKelvin = float4(chartNormalUnit, sharedTemperatures[slot]);
        vertex.meltIcePresenceAndVelocity = float4(sharedMeltFractions[slot], sharedIceFractions[slot],
                                                   sharedFluidPresence[slot], sharedOpticsAndVelocity[slot].w);
        vertex.opticalAbsorptionAndCrustSkin =
            float4(sharedOpticsAndVelocity[slot].xyz, sharedCrustOrAeration[slot]);
        vertex.oceanWaveStateAndDirectionChart = sharedWaveAndDirection[slot];
        fluidMeshletVertices[baseVertex + slot] = vertex;
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 5: Write 32 watertight downward perimeter skirt vertices.
    const float skirtDropMeters = clamp(meshletEdgeMeters * 0.035, 0.25, 220.0);
    if (linearThread < gpuTerrainMeshletSkirtVertexCount) {
        const uint topVertexSlot = resolveTerrainMeshletSkirtTopVertex(linearThread);
        GpuFluidMeshletVertex skirtVertex = fluidMeshletVertices[baseVertex + topVertexSlot];
        skirtVertex.chartPositionAndDepthMeters.y -= skirtDropMeters;
        fluidMeshletVertices[baseVertex + gpuTerrainMeshletSurfaceVertexCount + linearThread] = skirtVertex;
    }

    // Pass 6: Thread 0 computes conservative curved bounding sphere (accounting for JONSWAP wave crests + skirts).
    if (linearThread == 0u) {
        float3 minimumProjected = float3(1.0e20, 1.0e20, 1.0e20);
        float3 maximumProjected = float3(-1.0e20, -1.0e20, -1.0e20);
        float maximumWaveHeight = 0.0;
        for (uint slot = 0u; slot < gpuTerrainMeshletSurfaceVertexCount; ++slot) {
            const uint eastIndex = slot % gpuTerrainMeshletGridPointsPerSide;
            const uint southIndex = slot / gpuTerrainMeshletGridPointsPerSide;
            const float2 chartPositionMeters = float2(meshletWestMeters + float(eastIndex) * vertexSpacingMeters,
                                                      meshletNorthMeters + float(southIndex) * vertexSpacingMeters);
            float3 unusedOutward;
            const float3 projected = projectPlanetChartPointToAnchorMeters(
                planetRadiusMeters, chartPositionMeters, sharedFluidElevations[slot], unusedOutward);
            minimumProjected = min(minimumProjected, projected);
            maximumProjected = max(maximumProjected, projected);
            maximumWaveHeight = max(maximumWaveHeight, sharedWaveAndDirection[slot].x);
        }
        const float3 center = 0.5 * (minimumProjected + maximumProjected);
        const float halfDiagonal = 0.5 * length(maximumProjected - minimumProjected);
        const float boundingRadius = halfDiagonal + skirtDropMeters + maximumWaveHeight * 1.5 + 0.5;
        const uint fluidKind = (combinedFluidFlags & 2u) != 0u ? gpuFluidKindOpaque : gpuFluidKindTranslucent;

        GpuFluidMeshletDescriptor descriptor;
        descriptor.projectedBoundingSphere = float4(center, boundingRadius);
        descriptor.chartOriginEdgeAndRing =
            float4(meshletWestMeters, meshletNorthMeters, meshletEdgeMeters, asfloat(ringIndex));
        descriptor.fluidKindAndFlags = uint4(fluidKind, 0u, 0u, 0u);
        fluidMeshletDescriptors[meshletIndex] = descriptor;
    }
}
