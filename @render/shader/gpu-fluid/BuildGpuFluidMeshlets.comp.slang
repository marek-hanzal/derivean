// Cohesive GPU Compute Fluid Patch Synthesizer (407 lines): synthesizes 8x8-quad fluid meshlets (81 surface + 32
// downward perimeter skirt vertices) across 0.5 m .. 524 km directly from ColumnContextClipmap (zero CPU fluid
// meshing!), evaluating GPU SDF flowmaps, bend asymmetry, confluence momentum blending, estuary M1/M2 backwater
// relaxation, upwind clipmap wave sheltering, border-invariant dry bank intersection, 2:1 outer LOD edge snapping,
// and parallel-reduced curved bounding spheres.
#define DERIVEAN_GPU_FLUID_FLOWMAP_CLIPMAP
#include "gpu-fluid/GpuFluidFlowMap.slang"
#include "gpu-fluid/GpuFluidMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
RWStructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices : register(u0, space1);
RWStructuredBuffer<GpuFluidMeshletDescriptor> fluidMeshletDescriptors : register(u1, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<GpuFluidMeshletBuildUniforms> buildUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<GpuFluidMeshletBuildUniforms> buildUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(0, 1)]] RWStructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices;
[[vk::binding(1, 1)]] RWStructuredBuffer<GpuFluidMeshletDescriptor> fluidMeshletDescriptors;
#endif

struct EvaluatedFluidMeshletNode {
    float fluidElevationMeters;
    float bedElevationMeters;
    float presence;
    float depthMeters;
    float meltFraction;
    float iceFraction;
    float crustOrAeration;
    float temperatureKelvin;
    float4 opticsAndVelocity;
    float4 waveAndDirection;
    float4 flowDynamics;
    float estuaryPlume;
    float terrestrialFluidFraction;
    bool hasFluid;
    bool isMolten;
    bool isNonConsolidatedWater;
};

EvaluatedFluidMeshletNode evaluateFluidMeshletNode(SparseSdfGridUniforms uniforms,
                                                   ColumnContextClipmapBuffer clipmapBuffer,
                                                   float2 chartPositionMeters, float vertexSpacingMeters) {
    const FluidClipmapCellSample cell = sampleFluidClipmapCell(uniforms, clipmapBuffer, chartPositionMeters);
    const float4 fluidChannels = cell.fluidChannels;
    const uint columnFlags = cell.columnFlags;
    const float presence = fluidChannels.w;
    const bool nodeHasFluid = presence > 0.015 || ((columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u);
    const float intrinsicMelt = presence > 1.0e-3 ? saturate(fluidChannels.x / presence) : 0.0;
    const float intrinsicIce = presence > 1.0e-3 ? saturate(fluidChannels.y / presence) : 0.0;
    const bool nodeIsMolten =
        nodeHasFluid && (intrinsicMelt > 0.05 || ((columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u));
    const bool nodeIsConsolidatedSeaIce =
        nodeHasFluid && !nodeIsMolten &&
        (intrinsicIce >= gpuFluidConsolidatedSeaIceThreshold ||
         ((columnFlags & sparseSdfColumnFlagConsolidatedSeaIce) != 0u));
    const bool nodeIsNonConsolidatedWater = nodeHasFluid && !nodeIsMolten && !nodeIsConsolidatedSeaIce;

    float resolvedFluidElevationMeters = cell.fluidSurfaceElevationMeters;
    float4 resolvedOpticsAndVelocity = cell.fluidOpticsAndVelocity;
    float4 resolvedWaveAndDirection = cell.fluidWaveAndFlow;
    float4 resolvedFlowDynamics = float4(0.0, 0.0, 0.0, 0.5);
    float resolvedEstuaryPlume = 0.0;
    if (nodeIsNonConsolidatedWater) {
        const GpuFluidFlowMapSample flowMap =
            evaluateGpuFluidFlowMap(uniforms, clipmapBuffer, chartPositionMeters, cell, vertexSpacingMeters);
        resolvedFluidElevationMeters = flowMap.relaxedFluidElevationMeters;
        resolvedOpticsAndVelocity =
            float4(flowMap.blendedOpticalAbsorptionRgb, flowMap.flowSpeedMetersPerSecond);
        const float2 oceanDominantWaveDirectionChart = cell.fluidWaveAndFlow.zw;
        if (resolvedWaveAndDirection.x > 1.0e-4) {
            const float shelterFactor = evaluateClipmapWaveShelterFromColumnContext(
                uniforms, clipmapBuffer, chartPositionMeters, resolvedFluidElevationMeters,
                resolvedWaveAndDirection.x, oceanDominantWaveDirectionChart);
            resolvedWaveAndDirection.x *= shelterFactor * flowMap.waveExposureScale;
        }
        resolvedWaveAndDirection.zw = flowMap.flowDirectionChartUnit;
        resolvedFlowDynamics = float4(flowMap.obstaclePillowFoam, flowMap.downstreamWakeCalm,
                                      flowMap.confluenceShearFactor, flowMap.bendOuterThalwegFactor);
        resolvedEstuaryPlume = flowMap.estuaryPlumeTurbidity;
    }

    EvaluatedFluidMeshletNode node;
    node.fluidElevationMeters = resolvedFluidElevationMeters;
    node.bedElevationMeters = cell.solidBedElevationMeters;
    node.presence = nodeHasFluid ? max(presence, 0.02) : 0.0;
    node.depthMeters = nodeHasFluid ? max(cell.waterDepthMeters, 0.0) : 0.0;
    node.meltFraction = intrinsicMelt;
    node.iceFraction = intrinsicIce;
    node.crustOrAeration = fluidChannels.z;
    node.temperatureKelvin = max(cell.fluidTemperatureKelvin, 1.0);
    node.opticsAndVelocity = resolvedOpticsAndVelocity;
    node.waveAndDirection = resolvedWaveAndDirection;
    node.flowDynamics = resolvedFlowDynamics;
    node.estuaryPlume = resolvedEstuaryPlume;
    node.terrestrialFluidFraction = saturate(cell.terrestrialFluidFraction);
    node.hasFluid = nodeHasFluid;
    node.isMolten = nodeIsMolten;
    node.isNonConsolidatedWater = nodeIsNonConsolidatedWater;
    return node;
}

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
groupshared float4 sharedFlowDynamics[81];
groupshared float sharedEstuaryPlume[81];
groupshared float sharedTerrestrialFraction[81];
groupshared uint sharedThreadFluidFlags[64];
groupshared float3 sharedThreadMinimumProjected[64];
groupshared float3 sharedThreadMaximumProjected[64];
groupshared float sharedThreadMaximumWaveHeight[64];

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
    decodeFluidMeshletRingSlot(meshletIndex, buildUniforms, ringIndex, localMeshletX, localMeshletZ);
    if (((buildUniforms.dirtyRingMaskAndCounts.x >> ringIndex) & 1u) == 0u) {
        return;
    }

    const uint linearThread = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    const GpuTerrainMeshletRingConfiguration ringConfiguration = buildUniforms.rings[ringIndex];
    const float meshletEdgeMeters = ringConfiguration.originChartEdgeAndFirstMeshlet.z;
    const float vertexSpacingMeters = meshletEdgeMeters * (1.0 / float(gpuTerrainMeshletQuadsPerSide));
    const float meshletWestMeters =
        ringConfiguration.originChartEdgeAndFirstMeshlet.x + float(localMeshletX) * meshletEdgeMeters;
    const float meshletNorthMeters =
        ringConfiguration.originChartEdgeAndFirstMeshlet.y + float(localMeshletZ) * meshletEdgeMeters;
    const float planetRadiusMeters = max(buildUniforms.planetRadiusAndReserved.x, 1.0);

    // Pass 1: Sample all 81 surface nodes from ColumnContextClipmap using the single shared node evaluator.
    // Bit 0: anyWet, Bit 1: anyMolten, Bit 2: anyNonConsolidatedWater (marginal sea-ice & open water stay translucent).
    uint localFluidMask = 0u;
    for (uint slot = linearThread; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 64u) {
        const uint eastIndex = slot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = slot / gpuTerrainMeshletGridPointsPerSide;
        const float2 chartPositionMeters = float2(meshletWestMeters + float(eastIndex) * vertexSpacingMeters,
                                                  meshletNorthMeters + float(southIndex) * vertexSpacingMeters);
        const EvaluatedFluidMeshletNode node =
            evaluateFluidMeshletNode(gridUniforms, columnContextClipmap, chartPositionMeters, vertexSpacingMeters);
        sharedFluidElevations[slot] = node.fluidElevationMeters;
        sharedBedElevations[slot] = node.bedElevationMeters;
        sharedFluidPresence[slot] = node.presence;
        sharedFluidDepths[slot] = node.depthMeters;
        sharedMeltFractions[slot] = node.meltFraction;
        sharedIceFractions[slot] = node.iceFraction;
        sharedCrustOrAeration[slot] = node.crustOrAeration;
        sharedTemperatures[slot] = node.temperatureKelvin;
        sharedOpticsAndVelocity[slot] = node.opticsAndVelocity;
        sharedWaveAndDirection[slot] = node.waveAndDirection;
        sharedFlowDynamics[slot] = node.flowDynamics;
        sharedEstuaryPlume[slot] = node.estuaryPlume;
        sharedTerrestrialFraction[slot] = node.terrestrialFluidFraction;
        if (node.hasFluid) {
            localFluidMask |= 1u | (node.isMolten ? 2u : 0u) | (node.isNonConsolidatedWater ? 4u : 0u);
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

    // Pass 2: Pull dry bank vertices adjacent to wet nodes onto local shoreline level using border-invariant
    // world-space 8-neighbors (invoking the exact same evaluateFluidMeshletNode helper for out-of-bounds neighbors).
    float stagedElevations[2];
    float stagedPresences[2];
    float4 stagedOptics[2];
    float4 stagedWaves[2];
    float4 stagedDynamics[2];
    float stagedPlumes[2];
    float stagedTerrestrialFractions[2];
    uint stagedSlots[2];
    bool stagedHasWrite[2];
    bool stagedCopyAttributes[2];
    stagedHasWrite[0] = false;
    stagedHasWrite[1] = false;
    stagedCopyAttributes[0] = false;
    stagedCopyAttributes[1] = false;
    uint stageIndex = 0u;
    for (uint slot = linearThread; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 64u) {
        stagedSlots[stageIndex] = slot;
        if (sharedFluidPresence[slot] <= 0.015) {
            const int eastIndex = int(slot % gpuTerrainMeshletGridPointsPerSide);
            const int southIndex = int(slot / gpuTerrainMeshletGridPointsPerSide);
            float wetElevationSum = 0.0;
            float wetWeightSum = 0.0;
            float4 wetOpticsVelocitySum = float4(0.0, 0.0, 0.0, 0.0);
            float4 wetWaveDirectionSum = float4(0.0, 0.0, 0.0, 0.0);
            float4 wetFlowDynamicsSum = float4(0.0, 0.0, 0.0, 0.0);
            float wetEstuaryPlumeSum = 0.0;
            float wetTerrestrialFractionSum = 0.0;
            for (int deltaSouth = -1; deltaSouth <= 1; ++deltaSouth) {
                for (int deltaEast = -1; deltaEast <= 1; ++deltaEast) {
                    if (deltaEast == 0 && deltaSouth == 0) {
                        continue;
                    }
                    const int neighborEast = eastIndex + deltaEast;
                    const int neighborSouth = southIndex + deltaSouth;
                    if (neighborEast >= 0 && neighborEast <= 8 && neighborSouth >= 0 && neighborSouth <= 8) {
                        const uint neighborSlot = uint(neighborSouth) * 9u + uint(neighborEast);
                        if (sharedFluidPresence[neighborSlot] > 0.015) {
                            wetElevationSum += sharedFluidElevations[neighborSlot];
                            wetOpticsVelocitySum += sharedOpticsAndVelocity[neighborSlot];
                            wetWaveDirectionSum += sharedWaveAndDirection[neighborSlot];
                            wetFlowDynamicsSum += sharedFlowDynamics[neighborSlot];
                            wetEstuaryPlumeSum += sharedEstuaryPlume[neighborSlot];
                            wetTerrestrialFractionSum += sharedTerrestrialFraction[neighborSlot];
                            wetWeightSum += 1.0;
                        }
                    } else {
                        const float2 neighborChart = float2(
                            meshletWestMeters + float(neighborEast) * vertexSpacingMeters,
                            meshletNorthMeters + float(neighborSouth) * vertexSpacingMeters);
                        const EvaluatedFluidMeshletNode neighborNode = evaluateFluidMeshletNode(
                            gridUniforms, columnContextClipmap, neighborChart, vertexSpacingMeters);
                        if (neighborNode.presence > 0.015) {
                            wetElevationSum += neighborNode.fluidElevationMeters;
                            wetOpticsVelocitySum += neighborNode.opticsAndVelocity;
                            wetWaveDirectionSum += neighborNode.waveAndDirection;
                            wetFlowDynamicsSum += neighborNode.flowDynamics;
                            wetEstuaryPlumeSum += neighborNode.estuaryPlume;
                            wetTerrestrialFractionSum += neighborNode.terrestrialFluidFraction;
                            wetWeightSum += 1.0;
                        }
                    }
                }
            }
            const float neighborTerrestrialFraction =
                wetWeightSum > 0.0 ? (wetTerrestrialFractionSum / wetWeightSum) : 0.0;
            stagedHasWrite[stageIndex] = true;
            resolveDryShorelineBankVertex(sharedBedElevations[slot], sharedFluidElevations[slot],
                                          sharedFluidPresence[slot], wetElevationSum, wetWeightSum,
                                          neighborTerrestrialFraction, stagedElevations[stageIndex],
                                          stagedPresences[stageIndex]);
            if (wetWeightSum > 0.0) {
                const float inverseWetWeight = 1.0 / wetWeightSum;
                stagedOptics[stageIndex] = wetOpticsVelocitySum * inverseWetWeight;
                stagedWaves[stageIndex] = wetWaveDirectionSum * inverseWetWeight;
                stagedDynamics[stageIndex] = wetFlowDynamicsSum * inverseWetWeight;
                stagedPlumes[stageIndex] = wetEstuaryPlumeSum * inverseWetWeight;
                stagedTerrestrialFractions[stageIndex] = neighborTerrestrialFraction;
                stagedCopyAttributes[stageIndex] = true;
            }
        }
        ++stageIndex;
    }
    GroupMemoryBarrierWithGroupSync();
    for (uint writeIndex = 0u; writeIndex < stageIndex; ++writeIndex) {
        if (!stagedHasWrite[writeIndex]) {
            continue;
        }
        const uint writeSlot = stagedSlots[writeIndex];
        sharedFluidElevations[writeSlot] = stagedElevations[writeIndex];
        sharedFluidPresence[writeSlot] = stagedPresences[writeIndex];
        if (stagedCopyAttributes[writeIndex]) {
            sharedOpticsAndVelocity[writeSlot] = stagedOptics[writeIndex];
            sharedWaveAndDirection[writeSlot] = stagedWaves[writeIndex];
            sharedFlowDynamics[writeSlot] = stagedDynamics[writeIndex];
            sharedEstuaryPlume[writeSlot] = stagedPlumes[writeIndex];
            sharedTerrestrialFraction[writeSlot] = stagedTerrestrialFractions[writeIndex];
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

    // Pass 4: Write all 81 surface fluid vertices and accumulate per-thread curved bounding extrema in parallel.
    const uint baseVertex = meshletIndex * gpuTerrainMeshletTotalVertexCount;
    float3 threadMinimumProjected = float3(1.0e20, 1.0e20, 1.0e20);
    float3 threadMaximumProjected = float3(-1.0e20, -1.0e20, -1.0e20);
    float threadMaximumWaveHeight = 0.0;
    for (uint slot = linearThread; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 64u) {
        const uint eastIndex = slot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = slot / gpuTerrainMeshletGridPointsPerSide;
        const float eastMeters = meshletWestMeters + float(eastIndex) * vertexSpacingMeters;
        const float southMeters = meshletNorthMeters + float(southIndex) * vertexSpacingMeters;
        const uint previousEast = eastIndex > 0u ? (eastIndex - 1u) : 0u;
        const uint nextEast = eastIndex < 8u ? (eastIndex + 1u) : 8u;
        const uint previousSouth = southIndex > 0u ? (southIndex - 1u) : 0u;
        const uint nextSouth = southIndex < 8u ? (southIndex + 1u) : 8u;
        const float slopeEast = (sharedFluidElevations[southIndex * 9u + nextEast] -
                                 sharedFluidElevations[southIndex * 9u + previousEast]) /
                                max(float(nextEast - previousEast) * vertexSpacingMeters, 1.0e-3);
        const float slopeSouth = (sharedFluidElevations[nextSouth * 9u + eastIndex] -
                                  sharedFluidElevations[previousSouth * 9u + eastIndex]) /
                                 max(float(nextSouth - previousSouth) * vertexSpacingMeters, 1.0e-3);
        const float3 chartNormalUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));

        fluidMeshletVertices[baseVertex + slot] = packGpuFluidMeshletVertex(
            float4(eastMeters, sharedFluidElevations[slot], southMeters, sharedFluidDepths[slot]), chartNormalUnit,
            sharedTemperatures[slot], sharedMeltFractions[slot], sharedIceFractions[slot], sharedFluidPresence[slot],
            sharedOpticsAndVelocity[slot].w, sharedOpticsAndVelocity[slot].xyz, sharedCrustOrAeration[slot],
            sharedWaveAndDirection[slot], sharedFlowDynamics[slot], sharedEstuaryPlume[slot],
            sharedTerrestrialFraction[slot]);

        float3 unusedOutward;
        const float3 projected = projectPlanetChartPointToAnchorMeters(
            planetRadiusMeters, float2(eastMeters, southMeters), sharedFluidElevations[slot], unusedOutward);
        threadMinimumProjected = min(threadMinimumProjected, projected);
        threadMaximumProjected = max(threadMaximumProjected, projected);
        threadMaximumWaveHeight = max(threadMaximumWaveHeight, sharedWaveAndDirection[slot].x);
    }
    sharedThreadMinimumProjected[linearThread] = threadMinimumProjected;
    sharedThreadMaximumProjected[linearThread] = threadMaximumProjected;
    sharedThreadMaximumWaveHeight[linearThread] = threadMaximumWaveHeight;
    AllMemoryBarrierWithGroupSync();

    // Pass 5: Write 32 watertight downward perimeter skirt vertices.
    const float skirtDropMeters = clamp(meshletEdgeMeters * 0.035, 0.25, 220.0);
    if (linearThread < gpuTerrainMeshletSkirtVertexCount) {
        const uint topVertexSlot = resolveTerrainMeshletSkirtTopVertex(linearThread);
        GpuFluidMeshletVertex skirtVertex = fluidMeshletVertices[baseVertex + topVertexSlot];
        skirtVertex.chartPositionAndDepthMeters.y -= skirtDropMeters;
        fluidMeshletVertices[baseVertex + gpuTerrainMeshletSurfaceVertexCount + linearThread] = skirtVertex;
    }

    // Pass 6: Parallel 64-thread reduction of curved bounding sphere (accounting for JONSWAP wave crests + skirts).
    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (linearThread < stride) {
            sharedThreadMinimumProjected[linearThread] =
                min(sharedThreadMinimumProjected[linearThread], sharedThreadMinimumProjected[linearThread + stride]);
            sharedThreadMaximumProjected[linearThread] =
                max(sharedThreadMaximumProjected[linearThread], sharedThreadMaximumProjected[linearThread + stride]);
            sharedThreadMaximumWaveHeight[linearThread] =
                max(sharedThreadMaximumWaveHeight[linearThread], sharedThreadMaximumWaveHeight[linearThread + stride]);
        }
        GroupMemoryBarrierWithGroupSync();
    }
    if (linearThread == 0u) {
        const float3 minimumProjected = sharedThreadMinimumProjected[0u];
        const float3 maximumProjected = sharedThreadMaximumProjected[0u];
        const float3 center = 0.5 * (minimumProjected + maximumProjected);
        const float halfDiagonal = 0.5 * length(maximumProjected - minimumProjected);
        const float boundingRadius = halfDiagonal + skirtDropMeters + sharedThreadMaximumWaveHeight[0u] * 1.5 + 0.5;
        const bool anyMolten = (combinedFluidFlags & 2u) != 0u;
        const bool anyNonConsolidatedWater = (combinedFluidFlags & 4u) != 0u;
        const uint fluidKind = (anyMolten || !anyNonConsolidatedWater) ? gpuFluidKindOpaque : gpuFluidKindTranslucent;

        GpuFluidMeshletDescriptor descriptor;
        descriptor.projectedBoundingSphere = float4(center, boundingRadius);
        descriptor.chartOriginEdgeAndRing =
            float4(meshletWestMeters, meshletNorthMeters, meshletEdgeMeters, asfloat(ringIndex));
        descriptor.fluidKindAndFlags = uint4(fluidKind, 0u, 0u, 0u);
        fluidMeshletDescriptors[meshletIndex] = descriptor;
    }
}
