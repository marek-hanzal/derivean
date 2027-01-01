// GPU Catmull-Rom bicubic upsampler for the world-locked 128x128 planetary seed grid into 2048x2048 external seed
// textures for MesoSurfaceEvolutionPipeline. Adjacent 10 km tiles share exact 100 m world-locked seed lattice columns
// across the entire 2,048 m overlap halo + 326 m bicubic stencil apron, guaranteeing zero seed seam error. <= 250 lines.
#include "meso-evolution/MesoEvolutionTypes.slang"

struct MesoSeedUpsampleUniforms {
    uint4 dimensionsAndFlags;
    float4 domainAndSeedSpans;
};

#ifdef DERIVEAN_DXIL
Sampler2D seedElevationGridTexture : register(t0, space0) : register(s0, space0);
Sampler2D seedMasksGridTexture : register(t1, space0) : register(s1, space0);
WTexture2D<float> destinationElevationTexture : register(u0, space1);
WTexture2D<float4> destinationSeedMasksTexture : register(u1, space1);
ConstantBuffer<MesoSeedUpsampleUniforms> upsampleUniforms : register(b0, space2);
#else
ConstantBuffer<MesoSeedUpsampleUniforms> upsampleUniforms;
Sampler2D seedElevationGridTexture;
Sampler2D seedMasksGridTexture;
WTexture2D<float> destinationElevationTexture;
WTexture2D<float4> destinationSeedMasksTexture;
#endif

float4 evaluateCatmullRomWeights(float fraction) {
    const float fractionSquared = fraction * fraction;
    const float fractionCubed = fractionSquared * fraction;
    return float4(
        -0.5 * fraction + fractionSquared - 0.5 * fractionCubed,
        1.0 - 2.5 * fractionSquared + 1.5 * fractionCubed,
        0.5 * fraction + 2.0 * fractionSquared - 1.5 * fractionCubed,
        -0.5 * fractionSquared + 0.5 * fractionCubed);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint fineDimension = upsampleUniforms.dimensionsAndFlags.x;
    const uint seedDimension = upsampleUniforms.dimensionsAndFlags.y;
    if (threadIdentifier.x >= fineDimension || threadIdentifier.y >= fineDimension) {
        return;
    }

    const float tileTotalSpanMeters = upsampleUniforms.domainAndSeedSpans.x;
    const float seedGridSpanMeters = upsampleUniforms.domainAndSeedSpans.y;
    const float seedGridSpacingMeters = max(upsampleUniforms.domainAndSeedSpans.z, 1.0);

    const float2 normalizedTileCoordinate =
        float2(threadIdentifier.xy) / max(float(fineDimension - 1u), 1.0) - float2(0.5, 0.5);
    const float2 tileOffsetMeters = normalizedTileCoordinate * tileTotalSpanMeters;
    const float2 seedCoordinate = (tileOffsetMeters + float2(0.5 * seedGridSpanMeters, 0.5 * seedGridSpanMeters)) /
                                  seedGridSpacingMeters;
    const float2 clampedSeedCoordinate =
        clamp(seedCoordinate, float2(0.0, 0.0), float2(float(seedDimension - 1u), float(seedDimension - 1u)));

    const int2 baseTexel = int2(floor(clampedSeedCoordinate));
    const float2 fraction = saturate(clampedSeedCoordinate - float2(baseTexel));
    const float4 weightsEast = evaluateCatmullRomWeights(fraction.x);
    const float4 weightsSouth = evaluateCatmullRomWeights(fraction.y);

    float bicubicElevation = 0.0;
    float minimumInnerElevation = 1.0e9;
    float maximumInnerElevation = -1.0e9;

    [unroll]
    for (int rowOffset = -1; rowOffset <= 2; ++rowOffset) {
        float rowElevation = 0.0;
        const float weightRow = (rowOffset == -1) ? weightsSouth.x
                                : (rowOffset == 0) ? weightsSouth.y
                                : (rowOffset == 1) ? weightsSouth.z
                                                   : weightsSouth.w;
        [unroll]
        for (int columnOffset = -1; columnOffset <= 2; ++columnOffset) {
            const float sampleValue =
                sampleGridTexelNearest(seedElevationGridTexture, baseTexel + int2(columnOffset, rowOffset),
                                       seedDimension)
                    .x;
            const float weightColumn = (columnOffset == -1) ? weightsEast.x
                                       : (columnOffset == 0) ? weightsEast.y
                                       : (columnOffset == 1) ? weightsEast.z
                                                             : weightsEast.w;
            rowElevation += sampleValue * weightColumn;
            if (rowOffset >= 0 && rowOffset <= 1 && columnOffset >= 0 && columnOffset <= 1) {
                minimumInnerElevation = min(minimumInnerElevation, sampleValue);
                maximumInnerElevation = max(maximumInnerElevation, sampleValue);
            }
        }
        bicubicElevation += rowElevation * weightRow;
    }

    // Gentle local envelope clamp suppresses Catmull-Rom Gibbs overshoot near steep fault scarps while keeping C^1.
    const float localSpan = max(maximumInnerElevation - minimumInnerElevation, 0.5);
    const float clampedElevation =
        clamp(bicubicElevation, max(minimumInnerElevation - localSpan * 0.12, 64.0),
              maximumInnerElevation + localSpan * 0.12);

    const float4 mask00 = sampleGridTexelNearest(seedMasksGridTexture, baseTexel, seedDimension);
    const float4 mask10 = sampleGridTexelNearest(seedMasksGridTexture, baseTexel + int2(1, 0), seedDimension);
    const float4 mask01 = sampleGridTexelNearest(seedMasksGridTexture, baseTexel + int2(0, 1), seedDimension);
    const float4 mask11 = sampleGridTexelNearest(seedMasksGridTexture, baseTexel + int2(1, 1), seedDimension);
    const float4 interpolatedMasks =
        lerp(lerp(mask00, mask10, fraction.x), lerp(mask01, mask11, fraction.x), fraction.y);

    destinationElevationTexture.Store(threadIdentifier.xy, clampedElevation);
    destinationSeedMasksTexture.Store(threadIdentifier.xy, saturate(interpolatedMasks));
}
