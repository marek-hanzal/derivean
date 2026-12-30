// GPU-driven 9x9x9 corner-aligned R16_FLOAT Sparse 3D SDF brick baker.
// Uses [numthreads(9, 9, 1)] looping vertically ly = 0..8 so ColumnContextClipmap, stack recipe, and 16-horizon
// stratigraphy are sampled ONCE per (lx, lz) column (9x memory bandwidth reduction). ALWAYS bound with cycle = false!
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer bakeJobs : register(t0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
ByteAddressBuffer stackRecipes : register(t2, space0);
ByteAddressBuffer stratigraphyRecords : register(t3, space0);
ByteAddressBuffer liveModificationDeltas : register(t4, space0);
WTexture3D<float> sparseSdfBrickAtlas : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<uint4> bakeDispatchHeader : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<uint4> bakeDispatchHeader;
StructuredBuffer<SparseSdfBrickBakeJob> bakeJobs;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
StructuredBuffer<GpuLiveModificationDelta> liveModificationDeltas;
WTexture3D<float> sparseSdfBrickAtlas;
#endif

SparseSdfBrickBakeJob loadBrickBakeJob(uint index) {
#ifdef DERIVEAN_DXIL
    return bakeJobs.Load<SparseSdfBrickBakeJob>(index * 32u);
#else
    return bakeJobs[index];
#endif
}

GpuColumnContextCell loadClipmapCell(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return columnContextClipmap.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return columnContextClipmap[cellIndex];
#endif
}

GpuGeologicalStackRecipe loadStackRecipe(uint index) {
#ifdef DERIVEAN_DXIL
    return stackRecipes.Load<GpuGeologicalStackRecipe>(index * 208u);
#else
    return stackRecipes[index];
#endif
}

GpuColumnStratigraphyRecord loadStratigraphyRecord(uint index) {
#ifdef DERIVEAN_DXIL
    return stratigraphyRecords.Load<GpuColumnStratigraphyRecord>(index * 528u);
#else
    return stratigraphyRecords[index];
#endif
}

GpuLiveModificationDelta loadLiveDelta(uint index) {
#ifdef DERIVEAN_DXIL
    return liveModificationDeltas.Load<GpuLiveModificationDelta>(index * 64u);
#else
    return liveModificationDeltas[index];
#endif
}

GpuColumnContextCell sampleToroidalColumnContext(SparseSdfGridUniforms grid, float2 chartXZ) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    GpuColumnContextCell fineCell = blendColumnContextCells(
        loadClipmapCell(corners.index00), loadClipmapCell(corners.index10),
        loadClipmapCell(corners.index01), loadClipmapCell(corners.index11), corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell = blendColumnContextCells(
            loadClipmapCell(coarseCorners.index00), loadClipmapCell(coarseCorners.index10),
            loadClipmapCell(coarseCorners.index01), loadClipmapCell(coarseCorners.index11),
            coarseCorners.bilinearFraction);
        fineCell = lerpColumnContextCells(fineCell, coarseCell, corners.coarseRingBlendWeight);
    }
    return fineCell;
}

[numthreads(9, 9, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint jobIndex = groupIdentifier.x;
    if (jobIndex >= bakeDispatchHeader.x) {
        return;
    }
    const SparseSdfBrickBakeJob job = loadBrickBakeJob(jobIndex);
    const uint ringIndex = uint(job.brickOriginAndRing.w);
    float brickEdgeMeters = 1.0;
    if (ringIndex == 0u) {
        brickEdgeMeters = asfloat(gridUniforms.ringBrickOrigin0AndEdge.w);
    } else if (ringIndex == 1u) {
        brickEdgeMeters = asfloat(gridUniforms.ringBrickOrigin1AndEdge.w);
    } else if (ringIndex == 2u) {
        brickEdgeMeters = asfloat(gridUniforms.ringBrickOrigin2AndEdge.w);
    } else {
        brickEdgeMeters = asfloat(gridUniforms.ringBrickOrigin3AndEdge.w);
    }

    const float voxelSizeMeters = brickEdgeMeters * 0.125;
    const float3 brickOriginChartMeters = float3(job.brickOriginAndRing.xyz) * brickEdgeMeters;
    const float eastMeters = brickOriginChartMeters.x + float(groupThreadIdentifier.x) * voxelSizeMeters;
    const float southMeters = brickOriginChartMeters.z + float(groupThreadIdentifier.y) * voxelSizeMeters;

    // Sample column context, recipe, and conserved stratigraphy ONCE per (lx, lz) column.
    const GpuColumnContextCell columnContext = sampleToroidalColumnContext(gridUniforms, float2(eastMeters, southMeters));
    const uint packedMetadata = columnContext.packedMetadata;
    const uint recipeIndex = packedMetadata & 0x3FFu;
    const uint stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;
    const GpuGeologicalStackRecipe recipe = loadStackRecipe(recipeIndex);
    const GpuColumnStratigraphyRecord stratigraphyRecord = loadStratigraphyRecord(stratigraphyIndex);

    const uint slotIndex = job.atlasSlotAndFlags.x;
    const uint slotX = slotIndex % sparseSdfAtlasBricksX;
    const uint slotY = (slotIndex / sparseSdfAtlasBricksX) % sparseSdfAtlasBricksY;
    const uint slotZ = slotIndex / (sparseSdfAtlasBricksX * sparseSdfAtlasBricksY);
    const uint3 atlasBaseTexel = uint3(slotX * sparseSdfBrickAtlasStride,
                                       slotY * sparseSdfBrickAtlasStride,
                                       slotZ * sparseSdfBrickAtlasStride);
    const uint liveDeltaCount = min(gridUniforms.clipmapDimensionsAndCounts.z, 64u);

    [loop]
    for (uint localY = 0u; localY < sparseSdfBrickAtlasStride; ++localY) {
        const float elevationMeters = brickOriginChartMeters.y + float(localY) * voxelSizeMeters;
        const float3 chartPointMeters = float3(eastMeters, elevationMeters, southMeters);
        float signedDistanceMeters = evaluateVolumeStackSignedDistanceMeters(
            gridUniforms, chartPointMeters, columnContext, recipe, stratigraphyRecord, voxelSizeMeters, 1.0);
        for (uint deltaIndex = 0u; deltaIndex < liveDeltaCount; ++deltaIndex) {
            signedDistanceMeters =
                evaluateLiveModificationDeltaSdf(signedDistanceMeters, chartPointMeters, loadLiveDelta(deltaIndex));
        }
        const uint3 targetTexel = atlasBaseTexel + uint3(groupThreadIdentifier.x, localY, groupThreadIdentifier.y);
        sparseSdfBrickAtlas.Store(targetTexel, clamp(signedDistanceMeters, -32000.0, 32000.0));
    }
}
