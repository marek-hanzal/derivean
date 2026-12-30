// Lightweight 144 KB (48x32x48 @ 0.5 m float16) Jolt Collision Bubble evaluator executing the EXACT same single-source
// Slang VolumeStack SDF law as BakeSparseSdfBricks.comp.slang (zero C++ SDF mirror!) plus wet-weighted active fluid,
// consolidated sea-ice, and molten surface support parity.
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
ByteAddressBuffer stackRecipes : register(t1, space0);
ByteAddressBuffer stratigraphyRecords : register(t2, space0);
RWStructuredBuffer<uint> collisionBubblePackedHalfBuffer : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<CollisionBubbleUniforms> bubbleUniforms : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<CollisionBubbleUniforms> bubbleUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
RWStructuredBuffer<uint> collisionBubblePackedHalfBuffer;
#endif

void evaluateCollisionBubbleColumn(float eastMeters, float southMeters, uint pairX, uint zIndex, uint dimensionX,
                                   uint dimensionY, float spacingMeters, bool writeHighHalf) {
    float fluidSupportElevationMeters = 0.0;
    float fluidPresenceWeight = 0.0;
    const GpuColumnContextCell columnContext = sampleColumnContextCellWithFluidSupport(
        gridUniforms, columnContextClipmap, float2(eastMeters, southMeters), fluidSupportElevationMeters,
        fluidPresenceWeight);
    const float2 terrainGradientXZ = sampleColumnElevationGradientXZ(
        gridUniforms, columnContextClipmap, float2(eastMeters, southMeters), columnContext.elevationAndWater.x);
    const uint packedMetadata = columnContext.packedMetadata;
    const GpuGeologicalStackRecipe recipe =
        loadGeologicalStackRecipeFromBuffer(stackRecipes, packedMetadata & 0x3FFu);
    const uint stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;
    const bool hasActiveFluidSupport = fluidPresenceWeight >= 0.05;
    const float canonicalFilterWidthMeters = 0.25;
    [loop]
    for (uint yIndex = 0u; yIndex < dimensionY; ++yIndex) {
        const float elevationMeters = bubbleUniforms.originChartAndSpacingMeters.y + float(yIndex) * spacingMeters;
        const float3 chartPointMeters = float3(eastMeters, elevationMeters, southMeters);
        float signedDistanceMeters = evaluateVolumeStackSignedDistanceMeters(
            gridUniforms, chartPointMeters, columnContext, recipe, stratigraphyRecords, stratigraphyIndex,
            canonicalFilterWidthMeters, 1.0, terrainGradientXZ);
        if (hasActiveFluidSupport) {
            signedDistanceMeters = min(signedDistanceMeters, elevationMeters - fluidSupportElevationMeters);
        }
        const uint halfWord = f32tof16(clamp(signedDistanceMeters, -65000.0, 65000.0)) & 0xFFFFu;
        const uint wordIndex = ((zIndex * dimensionY + yIndex) * dimensionX + pairX * 2u) >> 1u;
        if (writeHighHalf) {
            collisionBubblePackedHalfBuffer[wordIndex] |= (halfWord << 16u);
        } else {
            collisionBubblePackedHalfBuffer[wordIndex] = halfWord;
        }
    }
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint dimensionX = bubbleUniforms.gridDimensionsAndReserved.x;
    const uint dimensionY = bubbleUniforms.gridDimensionsAndReserved.y;
    const uint dimensionZ = bubbleUniforms.gridDimensionsAndReserved.z;
    const uint pairX = threadIdentifier.x;
    const uint zIndex = threadIdentifier.y;
    if (pairX * 2u + 1u >= dimensionX || zIndex >= dimensionZ) {
        return;
    }

    const float spacingMeters = max(bubbleUniforms.originChartAndSpacingMeters.w, 0.1);
    const float southMeters = bubbleUniforms.originChartAndSpacingMeters.z + float(zIndex) * spacingMeters;
    const float eastFirstMeters = bubbleUniforms.originChartAndSpacingMeters.x + float(pairX * 2u) * spacingMeters;
    const float eastSecondMeters =
        bubbleUniforms.originChartAndSpacingMeters.x + float(pairX * 2u + 1u) * spacingMeters;

    // Evaluate each column in sequence so only ONE context + recipe (384 B) is live at a time instead of 1,824 B!
    evaluateCollisionBubbleColumn(eastFirstMeters, southMeters, pairX, zIndex, dimensionX, dimensionY, spacingMeters,
                                  false);
    evaluateCollisionBubbleColumn(eastSecondMeters, southMeters, pairX, zIndex, dimensionX, dimensionY, spacingMeters,
                                  true);
}
