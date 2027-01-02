// Synthesizes 81 compact 8-byte quantized surface vertices + 32-byte quantization bounds per active adaptive quadtree
// leaf patch (Karis et al. SIGGRAPH 2021 Nanite uint16x3 + Cigolle et al. 2014 snorm8x2 octahedral normal).
// Perimeter skirts (indices 81..112) decode virtually from border vertices via bounds.skirtDropMeters (zero skirt VRAM).
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "gpu-meshlets/GpuTerrainMeshletSampling.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
ByteAddressBuffer leafPatchNodes : register(t2, space0);
RWStructuredBuffer<GpuTerrainMeshletVertex> patchVertices : register(u0, space1);
RWStructuredBuffer<GpuTerrainMeshletQuantizationBounds> patchQuantizationBounds : register(u1, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
[[vk::binding(0, 0)]] Sampler2DArray mesoElevationDeltaArray;
[[vk::binding(1, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(2, 0)]] StructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes;
[[vk::binding(0, 1)]] RWStructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
[[vk::binding(1, 1)]] RWStructuredBuffer<GpuTerrainMeshletQuantizationBounds> patchQuantizationBounds;
#endif

groupshared float sharedElevations[gpuTerrainMeshletSurfaceVertexCount];
groupshared float sharedBandMinimumElevations[8];
groupshared float sharedBandMaximumElevations[8];
groupshared GpuTerrainMeshletQuantizationBounds sharedQuantizationBounds;

AdaptiveTerrainQuadtreeNode loadLeafPatchNode(uint leafIndex) {
#ifdef DERIVEAN_DXIL
    return leafPatchNodes.Load<AdaptiveTerrainQuadtreeNode>(leafIndex * 16u);
#else
    return leafPatchNodes[leafIndex];
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint leafIndex = groupIdentifier.x;
    if (leafIndex >= adaptiveTerrainMaximumLeafPatches) {
        return;
    }

    const AdaptiveTerrainQuadtreeNode node = loadLeafPatchNode(leafIndex);
    const float patchWestMeters = node.originEdgeAndLevel.x;
    const float patchNorthMeters = node.originEdgeAndLevel.y;
    const float patchEdgeMeters = node.originEdgeAndLevel.z;
    const float packedLevelAndMorph = max(node.originEdgeAndLevel.w, 0.0);
    const float patchLevel = floor(packedLevelAndMorph);
    const float morphToParentFactor = saturate((packedLevelAndMorph - patchLevel) * (256.0 / 255.0));
    const float inverseQuadsPerSide = 1.0 / float(gpuTerrainMeshletQuadsPerSide);
    const float vertexSpacingMeters = patchEdgeMeters * inverseQuadsPerSide;
    const float effectiveMesoSpacingMeters = lerp(vertexSpacingMeters, vertexSpacingMeters * 2.0, morphToParentFactor);
    const uint linearThread = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    // Pass 1: Sample all 81 (9x9) surface vertex elevations into groupshared memory from ONE unified height truth.
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float2 chartPositionMeters = float2(
            patchWestMeters + float(eastIndex) * vertexSpacingMeters,
            patchNorthMeters + float(southIndex) * vertexSpacingMeters);
        float unusedSlope = 0.0;
        uint unusedMolten = 0u;
        sharedElevations[vertexSlot] = sampleTerrainMeshletSolidElevationMeters(
            columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
            effectiveMesoSpacingMeters, unusedSlope, unusedMolten);
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 1b: Continuous parent-grid geomorphing on odd vertices matching BuildStaticMeshletIndexTable's v10--v01
    // shared diagonal so every quadtree split/merge is C^0 seamless (reads strictly immutable even-even vertices).
    if (morphToParentFactor > 1.0e-4) {
        for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
            const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
            const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
            const bool eastOdd = (eastIndex & 1u) != 0u;
            const bool southOdd = (southIndex & 1u) != 0u;
            if (eastOdd || southOdd) {
                float parentGridElevation = sharedElevations[vertexSlot];
                if (eastOdd && !southOdd) {
                    parentGridElevation = 0.5 * (sharedElevations[vertexSlot - 1u] + sharedElevations[vertexSlot + 1u]);
                } else if (!eastOdd && southOdd) {
                    parentGridElevation = 0.5 * (sharedElevations[vertexSlot - 9u] + sharedElevations[vertexSlot + 9u]);
                } else {
                    parentGridElevation = 0.5 * (sharedElevations[vertexSlot - 8u] + sharedElevations[vertexSlot + 8u]);
                }
                sharedElevations[vertexSlot] =
                    lerp(sharedElevations[vertexSlot], parentGridElevation, morphToParentFactor);
            }
        }
        GroupMemoryBarrierWithGroupSync();
    }

    // Pass 2: Deterministic 8-band min/max reduction over surface elevations for full-range uint16 vertical precision.
    if (linearThread < 8u) {
        float localMinimum = sharedElevations[linearThread];
        float localMaximum = localMinimum;
        for (uint slot = linearThread + 8u; slot < gpuTerrainMeshletSurfaceVertexCount; slot += 8u) {
            const float sampleElevation = sharedElevations[slot];
            localMinimum = min(localMinimum, sampleElevation);
            localMaximum = max(localMaximum, sampleElevation);
        }
        sharedBandMinimumElevations[linearThread] = localMinimum;
        sharedBandMaximumElevations[linearThread] = localMaximum;
    }
    GroupMemoryBarrierWithGroupSync();

    if (linearThread == 0u) {
        float minimumSurfaceElevation = sharedBandMinimumElevations[0];
        float maximumSurfaceElevation = sharedBandMaximumElevations[0];
        [unroll]
        for (uint bandIndex = 1u; bandIndex < 8u; ++bandIndex) {
            minimumSurfaceElevation = min(minimumSurfaceElevation, sharedBandMinimumElevations[bandIndex]);
            maximumSurfaceElevation = max(maximumSurfaceElevation, sharedBandMaximumElevations[bandIndex]);
        }
        const float skirtDropMeters = clamp(patchEdgeMeters * 0.08, 0.25, 180.0);
        const GpuTerrainMeshletQuantizationBounds bounds = buildGpuTerrainMeshletQuantizationBounds(
            patchWestMeters, patchNorthMeters, patchEdgeMeters, minimumSurfaceElevation, maximumSurfaceElevation,
            skirtDropMeters, uint(max(patchLevel, 0.0)));
        sharedQuantizationBounds = bounds;
        patchQuantizationBounds[leafIndex] = bounds;
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 3: Compute in-patch finite-difference normals and pack all 81 surface vertices into 8 B/vertex.
    const GpuTerrainMeshletQuantizationBounds patchBounds = sharedQuantizationBounds;
    const uint baseVertexOffset = leafIndex * gpuTerrainMeshletSurfaceVertexCount;
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float centerElevation = sharedElevations[vertexSlot];

        const float heightWest = sharedElevations[eastIndex > 0u ? (vertexSlot - 1u) : vertexSlot];
        const float heightEast = sharedElevations[eastIndex < 8u ? (vertexSlot + 1u) : vertexSlot];
        const float heightNorth = sharedElevations[southIndex > 0u ? (vertexSlot - 9u) : vertexSlot];
        const float heightSouth = sharedElevations[southIndex < 8u ? (vertexSlot + 9u) : vertexSlot];
        const float spanEastMeters = ((eastIndex > 0u && eastIndex < 8u) ? 2.0 : 1.0) * vertexSpacingMeters;
        const float spanSouthMeters = ((southIndex > 0u && southIndex < 8u) ? 2.0 : 1.0) * vertexSpacingMeters;

        const float slopeEast = (heightEast - heightWest) / max(spanEastMeters, 1.0e-3);
        const float slopeSouth = (heightSouth - heightNorth) / max(spanSouthMeters, 1.0e-3);
        const float3 chartNormalUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));

        const float normalizedEast = float(eastIndex) * inverseQuadsPerSide;
        const float normalizedSouth = float(southIndex) * inverseQuadsPerSide;
        patchVertices[baseVertexOffset + vertexSlot] = packGpuTerrainMeshletVertexNormalized(
            normalizedEast, normalizedSouth, centerElevation, chartNormalUnit, patchBounds);
    }
}
