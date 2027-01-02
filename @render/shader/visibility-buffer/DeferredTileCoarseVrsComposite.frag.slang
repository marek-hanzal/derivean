// Full-resolution 32x32 coarse-VRS tile composite fragment shader: exports exact full-resolution Reversed-Z SV_Depth
// for sky/horizon/fluid/plumes/TSR and performs strict in-tile clamped bilinear reconstruction from the half-resolution
// 2x2 coarse radiance texture so aliased neighboring 1x1 tiles are never sampled across tile boundaries.
// References: Yang et al. (2019, I3D); Vaidyanathan et al. (2014, HPG) (docs/credits.md).
#include "visibility-buffer/WaveTileClassificationCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> coarseVariableRateRadianceTexture : register(t0, space2) : register(s0, space2);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space2);
#else
[[vk::binding(0, 2)]] Sampler2D<half4> coarseVariableRateRadianceTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
#endif

struct DeferredCoarseCompositeFragmentInput {
    float4 clipPosition : SV_Position;
    float3 eyeRelativeRay : TEXCOORD0;
    nointerpolation float2 nearAndFarPlanesMeters : TEXCOORD1;
    nointerpolation uint2 targetDimensions : TEXCOORD2;
    nointerpolation uint packedTileMetadata : TEXCOORD3;
    nointerpolation uint2 viewportOrigin : TEXCOORD4;
    nointerpolation uint2 tileCoordinate : TEXCOORD5;
};

struct DeferredCoarseCompositeFragmentOutput {
    half4 color : SV_Target;
    float depth : SV_Depth;
};

uint loadCoarseCompositeVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

[shader("fragment")]
DeferredCoarseCompositeFragmentOutput fragmentMain(DeferredCoarseCompositeFragmentInput input) {
    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    if (pixelCoordinate.x >= input.targetDimensions.x || pixelCoordinate.y >= input.targetDimensions.y) {
        discard;
    }
    const uint pixelLinearIndex = pixelCoordinate.y * input.targetDimensions.x + pixelCoordinate.x;
    const uint depthBits = loadCoarseCompositeVisibilityDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        discard;
    }

    const uint2 localPixelCoordinate = pixelCoordinate - input.viewportOrigin;
    const uint2 tileOriginLocalPixels = input.tileCoordinate * deferredShadingTileSizePixels;
    const float2 inTilePixelOffset = float2(localPixelCoordinate - tileOriginLocalPixels);
    // Strict inward clamp [0.005, 14.995] guarantees bilinear hardware taps stay strictly inside [0..15] of this tile,
    // making cross-tile bleed from unwritten/aliased 1x1 neighbor texels mathematically impossible.
    const float2 inTileHalfTexelOffset = clamp(inTilePixelOffset * 0.5, float2(0.005, 0.005), float2(14.995, 14.995));
    const uint2 halfTargetDimensions = max((input.targetDimensions + uint2(1u, 1u)) >> 1u, uint2(1u, 1u));
    const float2 coarseTexelCoordinate =
        float2(input.tileCoordinate * 16u) + inTileHalfTexelOffset + float2(0.5, 0.5);
    const float2 coarseTextureCoordinate = coarseTexelCoordinate / float2(halfTargetDimensions);

    const half4 sampledRadiance = coarseVariableRateRadianceTexture.SampleLevel(coarseTextureCoordinate, 0.0);
    const half3 finiteRadiance = half3(
        isfinite(float(sampledRadiance.r)) ? max(sampledRadiance.r, half(0.0h)) : half(0.0h),
        isfinite(float(sampledRadiance.g)) ? max(sampledRadiance.g, half(0.0h)) : half(0.0h),
        isfinite(float(sampledRadiance.b)) ? max(sampledRadiance.b, half(0.0h)) : half(0.0h));

    DeferredCoarseCompositeFragmentOutput output;
    output.color = half4(finiteRadiance, half(1.0h));
    output.depth = asfloat(depthBits);
    return output;
}
