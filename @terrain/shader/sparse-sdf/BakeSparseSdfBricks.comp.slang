// GPU-driven 9x9x9 corner-aligned R16_FLOAT Sparse 3D SDF brick baker.
// Uses [numthreads(9, 9, 1)] looping vertically ly = 0..8 so ColumnContextClipmap, stack recipe, and 16-horizon
// stratigraphy are sampled ONCE per (lx, lz) column (9x memory bandwidth reduction). ALWAYS bound with cycle = false!
#include "sparse-sdf/SparseSdfCliffDistanceEnvelope.slang"
#include "sparse-sdf/SparseSdfClipmapElevationTileCache.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackSignedDistance.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer bakeJobs : register(t0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
ByteAddressBuffer stackRecipes : register(t2, space0);
ByteAddressBuffer stratigraphyRecords : register(t3, space0);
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
WTexture3D<float> sparseSdfBrickAtlas;
#endif

SparseSdfBrickBakeJob loadBrickBakeJob(uint index) {
#ifdef DERIVEAN_DXIL
    return bakeJobs.Load<SparseSdfBrickBakeJob>(index * 32u);
#else
    return bakeJobs[index];
#endif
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
    const float2 workgroupMinimumXZ = brickOriginChartMeters.xz;
    const float2 workgroupMaximumXZ = brickOriginChartMeters.xz + float2(brickEdgeMeters, brickEdgeMeters);
    const ClipmapElevationTileCacheHeader tileCacheHeader =
        resolveClipmapElevationTileCacheHeader(gridUniforms, workgroupMinimumXZ, workgroupMaximumXZ, 6.5);
    if (tileCacheHeader.valid) {
        const uint linearLocalThreadIndex = groupThreadIdentifier.y * 9u + groupThreadIdentifier.x;
        populateClipmapElevationTileCache(columnContextClipmap, tileCacheHeader, linearLocalThreadIndex, 81u);
    }
    GroupMemoryBarrierWithGroupSync();

    const float eastMeters = brickOriginChartMeters.x + float(groupThreadIdentifier.x) * voxelSizeMeters;
    const float southMeters = brickOriginChartMeters.z + float(groupThreadIdentifier.y) * voxelSizeMeters;

    // Sample column context, elevation gradient, recipe, and conserved stratigraphy ONCE per (lx, lz) column.
    const GpuColumnContextCell columnContext =
        sampleColumnContextCell(gridUniforms, columnContextClipmap, float2(eastMeters, southMeters));
    const float2 terrainGradientXZ = sampleTileCachedColumnElevationGradientXZ(
        gridUniforms, columnContextClipmap, tileCacheHeader, float2(eastMeters, southMeters),
        columnContext.elevationAndWater.x);
    const uint packedMetadata = columnContext.packedMetadata;
    const uint recipeIndex = packedMetadata & 0x3FFu;
    const uint stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;
    const GpuGeologicalStackRecipe recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, recipeIndex);
    const float4 terraceStepProfile = sampleTileCachedHorizontalTerraceStepProfile(
        gridUniforms, columnContextClipmap, tileCacheHeader, float2(eastMeters, southMeters),
        recipe.pass3ArchAndPrecipitate.z);
    const ColumnCliffDistanceStencil cliffDistanceStencil = sampleTileCachedColumnCliffDistanceStencil(
        gridUniforms, columnContextClipmap, tileCacheHeader, float2(eastMeters, southMeters),
        columnContext.elevationAndWater.x, max(columnContext.elevationAndWater.w, 0.0));

    const uint slotIndex = job.atlasSlotAndFlags.x;
    const uint slotX = slotIndex % sparseSdfAtlasBricksX;
    const uint slotY = (slotIndex / sparseSdfAtlasBricksX) % sparseSdfAtlasBricksY;
    const uint slotZ = slotIndex / (sparseSdfAtlasBricksX * sparseSdfAtlasBricksY);
    const uint3 atlasBaseTexel = uint3(slotX * sparseSdfBrickAtlasStride,
                                       slotY * sparseSdfBrickAtlasStride,
                                       slotZ * sparseSdfBrickAtlasStride);

    // Use a canonical ring-independent filter width across all 4 Band A rings so +-16/+-32/+-64 m cascade seams match.
    const float canonicalBakeFilterWidthMeters = 0.25;
    [loop]
    for (uint localY = 0u; localY < sparseSdfBrickAtlasStride; ++localY) {
        const float elevationMeters = brickOriginChartMeters.y + float(localY) * voxelSizeMeters;
        const float3 chartPointMeters = float3(eastMeters, elevationMeters, southMeters);
        const float baseEuclideanSignedDistanceMeters =
            evaluateColumnCliffEuclideanSignedDistanceMeters(elevationMeters, cliffDistanceStencil);
        const float signedDistanceMeters = evaluateVolumeStackSignedDistanceMeters(
            gridUniforms, chartPointMeters, columnContext, recipe, stratigraphyRecords, stratigraphyIndex,
            canonicalBakeFilterWidthMeters, 1.0, terrainGradientXZ, terraceStepProfile, true,
            baseEuclideanSignedDistanceMeters, cliffDistanceStencil.smoothedSlopeGateProfile, true);
        const uint3 targetTexel = atlasBaseTexel + uint3(groupThreadIdentifier.x, localY, groupThreadIdentifier.y);
        // Quantize via the exact same f32tof16 path used by EvaluateCollisionBubbleSdf so dry bricks match 0.0000 m.
        const float quantizedHalfSignedDistanceMeters =
            f16tof32(f32tof16(clamp(signedDistanceMeters, -32000.0, 32000.0)));
        sparseSdfBrickAtlas.Store(targetTexel, quantizedHalfSignedDistanceMeters);
    }
}
