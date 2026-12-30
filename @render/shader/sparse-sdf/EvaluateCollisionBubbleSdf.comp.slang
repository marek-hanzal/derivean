// Lightweight 144 KB (48x32x48 @ 0.5 m float16) Jolt Collision Bubble evaluator executing the EXACT same single-source
// Slang VolumeStack SDF law as BakeSparseSdfBricks.comp.slang (zero C++ SDF mirror!).
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
ByteAddressBuffer stackRecipes : register(t1, space0);
ByteAddressBuffer stratigraphyRecords : register(t2, space0);
ByteAddressBuffer liveModificationDeltas : register(t3, space0);
RWStructuredBuffer<uint> collisionBubblePackedHalfBuffer : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<CollisionBubbleUniforms> bubbleUniforms : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<CollisionBubbleUniforms> bubbleUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
StructuredBuffer<GpuLiveModificationDelta> liveModificationDeltas;
RWStructuredBuffer<uint> collisionBubblePackedHalfBuffer;
#endif

GpuColumnContextCell loadBubbleClipmapCell(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return columnContextClipmap.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return columnContextClipmap[cellIndex];
#endif
}

GpuGeologicalStackRecipe loadBubbleStackRecipe(uint index) {
#ifdef DERIVEAN_DXIL
    return stackRecipes.Load<GpuGeologicalStackRecipe>(index * 208u);
#else
    return stackRecipes[index];
#endif
}

GpuLiveModificationDelta loadBubbleLiveDelta(uint index) {
#ifdef DERIVEAN_DXIL
    return liveModificationDeltas.Load<GpuLiveModificationDelta>(index * 64u);
#else
    return liveModificationDeltas[index];
#endif
}

GpuColumnContextCell sampleBubbleColumnContext(SparseSdfGridUniforms grid, float2 chartPositionMeters) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartPositionMeters);
    GpuColumnContextCell fineContext = blendColumnContextCells(
        loadBubbleClipmapCell(corners.index00), loadBubbleClipmapCell(corners.index10),
        loadBubbleClipmapCell(corners.index01), loadBubbleClipmapCell(corners.index11), corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartPositionMeters, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseContext = blendColumnContextCells(
            loadBubbleClipmapCell(coarseCorners.index00), loadBubbleClipmapCell(coarseCorners.index10),
            loadBubbleClipmapCell(coarseCorners.index01), loadBubbleClipmapCell(coarseCorners.index11),
            coarseCorners.bilinearFraction);
        fineContext = lerpColumnContextCells(fineContext, coarseContext, corners.coarseRingBlendWeight);
    }
    return fineContext;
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
    const float east0 = bubbleUniforms.originChartAndSpacingMeters.x + float(pairX * 2u) * spacingMeters;
    const float east1 = bubbleUniforms.originChartAndSpacingMeters.x + float(pairX * 2u + 1u) * spacingMeters;
    const uint liveDeltaCount = min(gridUniforms.clipmapDimensionsAndCounts.z, 64u);

    // Evaluate each column in sequence so only ONE context + recipe (384 B) is live at a time instead of 1,824 B!
    {
        const GpuColumnContextCell context0 = sampleBubbleColumnContext(gridUniforms, float2(east0, southMeters));
        const uint packedMetadata0 = context0.packedMetadata;
        const GpuGeologicalStackRecipe recipe0 = loadBubbleStackRecipe(packedMetadata0 & 0x3FFu);
        const uint stratigraphyIndex0 = (packedMetadata0 >> 10u) & 0x3FFu;
        [loop]
        for (uint yIndex = 0u; yIndex < dimensionY; ++yIndex) {
            const float elevationMeters = bubbleUniforms.originChartAndSpacingMeters.y + float(yIndex) * spacingMeters;
            const float3 point0 = float3(east0, elevationMeters, southMeters);
            float signedDistance0 = evaluateVolumeStackSignedDistanceMeters(
                gridUniforms, point0, context0, recipe0, stratigraphyRecords, stratigraphyIndex0, spacingMeters, 1.0);
            for (uint deltaIndex = 0u; deltaIndex < liveDeltaCount; ++deltaIndex) {
                signedDistance0 =
                    evaluateLiveModificationDeltaSdf(signedDistance0, point0, loadBubbleLiveDelta(deltaIndex));
            }
            const uint wordIndex = ((zIndex * dimensionY + yIndex) * dimensionX + pairX * 2u) >> 1u;
            collisionBubblePackedHalfBuffer[wordIndex] = f32tof16(clamp(signedDistance0, -65000.0, 65000.0)) & 0xFFFFu;
        }
    }

    {
        const GpuColumnContextCell context1 = sampleBubbleColumnContext(gridUniforms, float2(east1, southMeters));
        const uint packedMetadata1 = context1.packedMetadata;
        const GpuGeologicalStackRecipe recipe1 = loadBubbleStackRecipe(packedMetadata1 & 0x3FFu);
        const uint stratigraphyIndex1 = (packedMetadata1 >> 10u) & 0x3FFu;
        [loop]
        for (uint yIndex = 0u; yIndex < dimensionY; ++yIndex) {
            const float elevationMeters = bubbleUniforms.originChartAndSpacingMeters.y + float(yIndex) * spacingMeters;
            const float3 point1 = float3(east1, elevationMeters, southMeters);
            float signedDistance1 = evaluateVolumeStackSignedDistanceMeters(
                gridUniforms, point1, context1, recipe1, stratigraphyRecords, stratigraphyIndex1, spacingMeters, 1.0);
            for (uint deltaIndex = 0u; deltaIndex < liveDeltaCount; ++deltaIndex) {
                signedDistance1 =
                    evaluateLiveModificationDeltaSdf(signedDistance1, point1, loadBubbleLiveDelta(deltaIndex));
            }
            const uint wordIndex = ((zIndex * dimensionY + yIndex) * dimensionX + pairX * 2u) >> 1u;
            collisionBubblePackedHalfBuffer[wordIndex] |=
                (f32tof16(clamp(signedDistance1, -65000.0, 65000.0)) & 0xFFFFu) << 16u;
        }
    }
}
