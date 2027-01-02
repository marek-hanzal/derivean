// Layer C Pass 1a Fragment Shader: Analytic sphere impostor depth + frontmost material attribute splatting.
// Tests each sphere surface fragment against the opaque VisBuffer depth (preventing X-ray occlusion through solid
// terrain), writes exact Reversed-Z sphere surface depth to hardware depth buffer, and outputs linear view-space depth
// plus material channels for Truong & Yuksel (2018) narrow-range filtering.
#include "unified-fluid/UnifiedFluidSharedTypes.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<UnifiedFluidNarrowRangeUniforms> narrowRangeUniforms : register(b0, space3);
ByteAddressBuffer visibilityDepthBuffer : register(t0, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<UnifiedFluidNarrowRangeUniforms> narrowRangeUniforms;
[[vk::binding(0, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
#endif

uint loadSplatVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

struct FluidParticleSplatFragmentInput {
    float4 clipPosition : SV_Position;
    float2 billboardCoordinate : TEXCOORD0;
    float3 centerEyeRelativeMeters : TEXCOORD1;
    float4 sphereMetricsAndThermal : TEXCOORD2;
    float4 dynamicsAndProjection : TEXCOORD3;
};

struct FluidParticleDepthFragmentOutput {
    float linearDepthMeters : SV_Target0;
    half4 materialAttributes : SV_Target1;
    float reversedZDepth : SV_Depth;
};

[shader("fragment")]
FluidParticleDepthFragmentOutput fragmentMain(FluidParticleSplatFragmentInput input) {
    const float radiusSquared = dot(input.billboardCoordinate, input.billboardCoordinate);
    if (radiusSquared > 1.0) {
        discard;
    }

    const float sphereZFraction = sqrt(max(1.0 - radiusSquared, 0.0));
    const float particleRadiusMeters = max(input.sphereMetricsAndThermal.x, 0.05);
    const float nearPlaneMeters = max(input.dynamicsAndProjection.z, 0.01);
    const float farPlaneMeters = max(input.dynamicsAndProjection.w, nearPlaneMeters + 1.0);
    const float surfaceLinearDepthMeters =
        max(input.sphereMetricsAndThermal.y - sphereZFraction * particleRadiusMeters, nearPlaneMeters + 1.0e-3);

    // Reject particles occluded behind opaque solid terrain/rocks from the authoritative Visibility Buffer depth.
    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    const uint targetWidthPixels = narrowRangeUniforms.targetAndViewportDimensions.x;
    const uint targetHeightPixels = narrowRangeUniforms.targetAndViewportDimensions.y;
    if (narrowRangeUniforms.projectionNearFarAndFlags.w > 0.5 && pixelCoordinate.x < targetWidthPixels &&
        pixelCoordinate.y < targetHeightPixels) {
        const uint depthBits = loadSplatVisibilityDepthBits(pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x);
        if (depthBits != 0u) {
            const float opaqueSceneLinearDepthMeters =
                convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
            if (isfinite(opaqueSceneLinearDepthMeters) &&
                surfaceLinearDepthMeters > opaqueSceneLinearDepthMeters + 0.05) {
                discard;
            }
        }
    }

    // Exact Reversed-Z device depth: z_ndc = near * (far - d) / (d * (far - near)).
    const float reversedZDepth =
        saturate((nearPlaneMeters * (farPlaneMeters - surfaceLinearDepthMeters)) /
                 max(surfaceLinearDepthMeters * (farPlaneMeters - nearPlaneMeters), 1.0e-6));

    FluidParticleDepthFragmentOutput output;
    output.linearDepthMeters = surfaceLinearDepthMeters;
    output.materialAttributes = half4(
        half(input.sphereMetricsAndThermal.z),
        half(input.dynamicsAndProjection.y),
        half(input.dynamicsAndProjection.x),
        half(input.sphereMetricsAndThermal.w));
    output.reversedZDepth = reversedZDepth;
    return output;
}
