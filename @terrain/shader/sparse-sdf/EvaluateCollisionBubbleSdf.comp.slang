// Lightweight 288 KiB (48x64x48 @ 0.5 m binary16) Jolt Collision Bubble evaluator executing the EXACT same
// single-source Slang VolumeStack SDF law as BakeSparseSdfBricks.comp.slang (zero C++ SDF mirror!) plus wet-weighted
// active fluid, consolidated sea-ice, and molten surface support parity.
// Uses one thread per (x, z) column with groupshared pair packing so every packed uint32 word is written ONCE to the
// write-only storage buffer (zero read-modify-write |= undefined behavior, 2x thread occupancy).
#include "sparse-sdf/SparseSdfCliffDistanceEnvelope.slang"
#include "sparse-sdf/SparseSdfClipmapElevationTileCache.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackSignedDistance.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
ByteAddressBuffer stackRecipes : register(t1, space0);
ByteAddressBuffer stratigraphyRecords : register(t2, space0);
RWStructuredBuffer<uint> collisionBubblePackedHalfBuffer : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<CollisionBubbleUniforms> bubbleUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<CollisionBubbleUniforms> bubbleUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(1, 0)]] StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
[[vk::binding(2, 0)]] StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> collisionBubblePackedHalfBuffer;
#endif

groupshared uint sharedColumnHalfWords[8][8];

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint dimensionX = bubbleUniforms.gridDimensionsAndReserved.x;
    const uint dimensionY = bubbleUniforms.gridDimensionsAndReserved.y;
    const uint dimensionZ = bubbleUniforms.gridDimensionsAndReserved.z;
    const uint xIndex = threadIdentifier.x;
    const uint zIndex = threadIdentifier.y;
    const bool columnInBounds = (xIndex < dimensionX) && (zIndex < dimensionZ);

    const float spacingMeters = max(bubbleUniforms.originChartAndSpacingMeters.w, 0.1);
    const float2 workgroupMinimumXZ =
        float2(bubbleUniforms.originChartAndSpacingMeters.x + float(groupIdentifier.x * 8u) * spacingMeters,
               bubbleUniforms.originChartAndSpacingMeters.z + float(groupIdentifier.y * 8u) * spacingMeters);
    const float2 workgroupMaximumXZ = workgroupMinimumXZ + float2(7.0 * spacingMeters, 7.0 * spacingMeters);
    const ClipmapElevationTileCacheHeader tileCacheHeader =
        resolveClipmapElevationTileCacheHeader(gridUniforms, workgroupMinimumXZ, workgroupMaximumXZ, 6.5);
    if (tileCacheHeader.valid) {
        const uint linearLocalThreadIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
        populateClipmapElevationTileCache(columnContextClipmap, tileCacheHeader, linearLocalThreadIndex, 64u);
    }
    GroupMemoryBarrierWithGroupSync();

    const float eastMeters = bubbleUniforms.originChartAndSpacingMeters.x + float(xIndex) * spacingMeters;
    const float southMeters = bubbleUniforms.originChartAndSpacingMeters.z + float(zIndex) * spacingMeters;

    float fluidSupportElevationMeters = 0.0;
    float fluidPresenceWeight = 0.0;
    float fluidSupportBlend = 0.0;
    GpuColumnContextCell columnContext = (GpuColumnContextCell)0;
    float2 terrainGradientXZ = float2(0.0, 0.0);
    float4 terraceStepProfile = float4(0.0, 0.0, 0.0, 0.0);
    ColumnCliffDistanceStencil cliffDistanceStencil = makeDefaultColumnCliffDistanceStencil(0.0, 0.0);
    GpuGeologicalStackRecipe recipe = (GpuGeologicalStackRecipe)0;
    uint stratigraphyIndex = 0u;

    if (columnInBounds) {
        columnContext = sampleColumnContextCellWithFluidSupport(
            gridUniforms, columnContextClipmap, float2(eastMeters, southMeters), fluidSupportElevationMeters,
            fluidPresenceWeight);
        terrainGradientXZ = sampleTileCachedColumnElevationGradientXZ(
            gridUniforms, columnContextClipmap, tileCacheHeader, float2(eastMeters, southMeters),
            columnContext.elevationAndWater.x);
        const uint packedMetadata = columnContext.packedMetadata;
        recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, packedMetadata & 0x3FFu);
        stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;
        terraceStepProfile = sampleTileCachedHorizontalTerraceStepProfile(
            gridUniforms, columnContextClipmap, tileCacheHeader, float2(eastMeters, southMeters),
            recipe.pass3ArchAndPrecipitate.z);
        cliffDistanceStencil = sampleTileCachedColumnCliffDistanceStencil(
            gridUniforms, columnContextClipmap, tileCacheHeader, float2(eastMeters, southMeters),
            columnContext.elevationAndWater.x, max(columnContext.elevationAndWater.w, 0.0));
        const uint columnFlags = (packedMetadata >> 24u) & sparseSdfColumnFlagsBitMask;
        const bool isSolidifiedFluidSurface =
            ((columnFlags & (sparseSdfColumnFlagConsolidatedSeaIce | sparseSdfColumnFlagMoltenPlate)) != 0u);
        const float solidSlopeGradient = max(columnContext.elevationAndWater.w, 0.0);
        // Gate walkable fluid support smoothly off steep free-falling waterfall walls and lateral shoreline edges so
        // underground solid rock is never overwritten by an unbounded vertical half-space (preserving |grad| <= 1.65).
        const float walkableSlopeGate =
            isSolidifiedFluidSurface ? 1.0 : (1.0 - smoothstep(0.85, 1.45, solidSlopeGradient));
        fluidSupportBlend = smoothstep(0.05, 0.55, fluidPresenceWeight) * walkableSlopeGate;
    }

    const bool bandACarvingActive = (gridUniforms.clipmapDimensionsAndCounts.w & 1u) != 0u;
    const float canonicalFilterWidthMeters = 0.25;
    [loop]
    for (uint yIndex = 0u; yIndex < dimensionY; ++yIndex) {
        uint lowHalfWord = 0u;
        if (columnInBounds) {
            const float elevationMeters = bubbleUniforms.originChartAndSpacingMeters.y + float(yIndex) * spacingMeters;
            const float baseEuclideanSignedDistanceMeters =
                evaluateColumnCliffEuclideanSignedDistanceMeters(elevationMeters, cliffDistanceStencil);
            float signedDistanceMeters = baseEuclideanSignedDistanceMeters;
            if (bandACarvingActive) {
                const float3 chartPointMeters = float3(eastMeters, elevationMeters, southMeters);
                signedDistanceMeters = evaluateVolumeStackSignedDistanceMeters(
                    gridUniforms, chartPointMeters, columnContext, recipe, stratigraphyRecords, stratigraphyIndex,
                    canonicalFilterWidthMeters, 1.0, terrainGradientXZ, terraceStepProfile, true,
                    baseEuclideanSignedDistanceMeters, cliffDistanceStencil.smoothedSlopeGateProfile);
            }
            if (fluidSupportBlend > 1.0e-4) {
                const float rockDepthFade = smoothstep(-0.75, 0.0, signedDistanceMeters);
                const float boundedFluidSupportDistanceMeters = max(
                    elevationMeters - fluidSupportElevationMeters,
                    min(signedDistanceMeters, -0.75 * rockDepthFade));
                signedDistanceMeters =
                    lerp(signedDistanceMeters, min(signedDistanceMeters, boundedFluidSupportDistanceMeters),
                         fluidSupportBlend);
            }
            lowHalfWord = f32tof16(clamp(signedDistanceMeters, -65000.0, 65000.0)) & 0xFFFFu;
        }

        sharedColumnHalfWords[groupThreadIdentifier.y][groupThreadIdentifier.x] = lowHalfWord;
        GroupMemoryBarrierWithGroupSync();

        if (columnInBounds && ((groupThreadIdentifier.x & 1u) == 0u) && ((xIndex + 1u) < dimensionX)) {
            const uint highHalfWord = sharedColumnHalfWords[groupThreadIdentifier.y][groupThreadIdentifier.x + 1u];
            const uint wordIndex = ((zIndex * dimensionY + yIndex) * dimensionX + xIndex) >> 1u;
            collisionBubblePackedHalfBuffer[wordIndex] = lowHalfWord | (highHalfWord << 16u);
        }

        GroupMemoryBarrierWithGroupSync();
    }
}
