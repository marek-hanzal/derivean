// Pass 3 of Frostbite / Wronski Exponential-Depth 3D Froxel Volumetric Fog:
// Fullscreen depth-bounded single hardware 3D trilinear lookup (zero raymarching) composited via linear radiative-
// transfer hardware blend (destination = source.rgb + source.a * destination) across opaque terrain, Band A SDF,
// surfels, dynamic voxels, sky, horizon panorama, and translucent water.
// References: Wronski (SIGGRAPH 2014); Hillaire (SIGGRAPH 2015, Frostbite) (docs/credits.md).
#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "volumetric-fog/VolumetricFogShared.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VolumetricFogApplyUniforms> applyUniforms : register(b0, space3);
Sampler2D sceneDepthTexture : register(t0, space2) : register(s0, space2);
Sampler3D<half4> integratedVolumetricFogTexture : register(t1, space2) : register(s1, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<VolumetricFogApplyUniforms> applyUniforms;
[[vk::binding(0, 2)]] Sampler2D sceneDepthTexture;
[[vk::binding(1, 2)]] Sampler3D<half4> integratedVolumetricFogTexture;
#endif

[shader("fragment")]
half4 fragmentMain(float4 clipPosition : SV_Position) : SV_Target0 {
    if (applyUniforms.exposureAndOutputFlags.z <= 0.5) {
        return half4(half(0.0h), half(0.0h), half(0.0h), half(1.0h));
    }

    const float2 viewportNormalizedCoordinate =
        saturate((clipPosition.xy - applyUniforms.viewportOriginAndInverseSize.xy) *
                 applyUniforms.viewportOriginAndInverseSize.zw);
    const float2 depthTextureCoordinate =
        saturate(clipPosition.xy * applyUniforms.targetInverseDimensionsAndPlanes.xy);
    const float deviceDepth = sceneDepthTexture.SampleLevel(depthTextureCoordinate, 0.0).r;

    // Reversed-Z depth == 0 represents sky / distant horizon panorama -> integrate full 0..600 m fog frustum.
    const float fogFarPlaneMeters = applyUniforms.depthDistributionParameters.y;
    const float linearViewDepthMeters =
        (deviceDepth <= 1.0e-6)
            ? fogFarPlaneMeters
            : convertVisibilityDepthToLinearMeters(deviceDepth, applyUniforms.targetInverseDimensionsAndPlanes.z,
                                                   applyUniforms.targetInverseDimensionsAndPlanes.w);

    const float4 integratedFog = sampleIntegratedVolumetricFog(
        integratedVolumetricFogTexture, applyUniforms, viewportNormalizedCoordinate, linearViewDepthMeters);
    const float cameraExposure =
        applyUniforms.exposureAndOutputFlags.x > 0.0 ? applyUniforms.exposureAndOutputFlags.x : 0.94;
    const bool useLinearHdr = applyUniforms.exposureAndOutputFlags.y > 0.5;
    const float displayScale = useLinearHdr ? cameraExposure : (cameraExposure * 0.35);
    const float maximumOutputRadiance = useLinearHdr ? maximumSafeHalfFloatRadiance : 1.0;

    const half3 scaledInScatterRgb =
        clampLinearRadianceToSafeHalf3(integratedFog.rgb * displayScale, maximumOutputRadiance);
    return half4(scaledInScatterRgb, half(saturate(integratedFog.a)));
}
