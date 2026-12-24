#include "hdr-bloom/HdrBloomCommon.slang"

// Shared-memory tiled 9-tap 3x3 tent filter compute upsample accumulating in-place into the next finer mip
// (Jimenez 2014, SIGGRAPH Advances in Real-Time Rendering, see docs/credits.md).
// Each 8x8 threadgroup cooperatively caches the 12x12 half-coarse-texel bilinear tap grid (144 taps instead of 576)
// and accumulates directly via RWTexture2D without LOADOP_LOAD render-pass blending overhead.
#ifdef DERIVEAN_DXIL
Sampler2D sourceTexture : register(t0, space0) : register(s0, space0);
RWTexture2D<float4> destinationTexture : register(u0, space1);
ConstantBuffer<HdrBloomUpsampleUniforms> uniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
ConstantBuffer<HdrBloomUpsampleUniforms> uniforms;
Sampler2D sourceTexture;
RWTexture2D<float4> destinationTexture;
#endif

groupshared float3 sharedCoarseTaps[12][12];

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const float2 inverseDestination = uniforms.inverseDestinationAndScatterWeight.xy;
    const int2 groupOrigin = int2(groupIdentifier.xy * 8u);
    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    for (uint sampleIndex = localLinearIndex; sampleIndex < 144u; sampleIndex += 64u) {
        const uint tapRow = sampleIndex / 12u;
        const uint tapColumn = sampleIndex - tapRow * 12u;
        const float2 textureCoordinate =
            (float2(groupOrigin + int2(int(tapColumn) - 2, int(tapRow) - 2)) + 0.5) * inverseDestination;
        sharedCoarseTaps[tapRow][tapColumn] = sourceTexture.SampleLevel(textureCoordinate, 0.0).rgb;
    }

    GroupMemoryBarrierWithGroupSync();

    if (threadIdentifier.x >= uniforms.destinationDimensions.x ||
        threadIdentifier.y >= uniforms.destinationDimensions.y) {
        return;
    }

    const uint localColumn = groupThreadIdentifier.x;
    const uint localRow = groupThreadIdentifier.y;

    const float3 topLeft = sharedCoarseTaps[localRow][localColumn];
    const float3 topCenter = sharedCoarseTaps[localRow][localColumn + 2u];
    const float3 topRight = sharedCoarseTaps[localRow][localColumn + 4u];

    const float3 middleLeft = sharedCoarseTaps[localRow + 2u][localColumn];
    const float3 middleCenter = sharedCoarseTaps[localRow + 2u][localColumn + 2u];
    const float3 middleRight = sharedCoarseTaps[localRow + 2u][localColumn + 4u];

    const float3 bottomLeft = sharedCoarseTaps[localRow + 4u][localColumn];
    const float3 bottomCenter = sharedCoarseTaps[localRow + 4u][localColumn + 2u];
    const float3 bottomRight = sharedCoarseTaps[localRow + 4u][localColumn + 4u];

    const float3 tentFiltered =
        (middleCenter * 4.0 + (topCenter + middleLeft + middleRight + bottomCenter) * 2.0 +
         (topLeft + topRight + bottomLeft + bottomRight)) *
        (1.0 / 16.0);
    const float scatterWeight = uniforms.inverseDestinationAndScatterWeight.z;
    const float3 existingRadiance = destinationTexture[threadIdentifier.xy].rgb;
    const float3 accumulatedRadiance = min(
        existingRadiance + max(tentFiltered, float3(0.0, 0.0, 0.0)) * scatterWeight,
        float3(65000.0, 65000.0, 65000.0));
    destinationTexture[threadIdentifier.xy] = float4(accumulatedRadiance, 1.0);
}
