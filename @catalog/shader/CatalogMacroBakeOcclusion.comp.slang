// Pass 0b (One-time FP32 Normal + Multi-Scale Horizon Occlusion Bake): computes exact FP32 central-difference unit
// macro normals (normalX, normalZ) and 6-azimuth multi-scale valley/cirque horizon AO into a 2048x2048 RGBA16F texture
// for single-tap hardware-bilinear fragment shading at 100-300+ FPS (zero float16 elevation stair-stepping!).

#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D macroElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D macroMasksTexture : register(t1, space0) : register(s1, space0);
WTexture2D<float4> macroNormalOcclusionTexture : register(u0, space1);
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space2);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
Sampler2D macroElevationTexture;
Sampler2D macroMasksTexture;
WTexture2D<float4> macroNormalOcclusionTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= catalogMacroHeightfieldDimension ||
        threadIdentifier.y >= catalogMacroHeightfieldDimension) {
        return;
    }
    const int2 centerTexel = int2(threadIdentifier.xy);
    const float texelSpacingMeters = catalogMacroDomainSpanMeters / float(catalogMacroHeightfieldDimension - 1u);

    const float centerElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel).x;
    const float westElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(-1, 0)).x;
    const float eastElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(1, 0)).x;
    const float northElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(0, -1)).x;
    const float southElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(0, 1)).x;
    const float northWestElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(-1, -1)).x;
    const float northEastElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(1, -1)).x;
    const float southWestElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(-1, 1)).x;
    const float southEastElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(1, 1)).x;

    // Isotropic 3x3 Sobel gradient eliminates diagonal grid anisotropy on steep 45-degree ridges.
    const float slopeEastScaled =
        (northWestElevationMeters + 2.0 * westElevationMeters + southWestElevationMeters) -
        (northEastElevationMeters + 2.0 * eastElevationMeters + southEastElevationMeters);
    const float slopeSouthScaled =
        (northWestElevationMeters + 2.0 * northElevationMeters + northEastElevationMeters) -
        (southWestElevationMeters + 2.0 * southElevationMeters + southEastElevationMeters);
    const float3 normalUnit = normalize(float3(slopeEastScaled, 8.0 * texelSpacingMeters, slopeSouthScaled));

    const float4 masks = sampleMacroTexelNearest(macroMasksTexture, centerTexel);

    static const float2 azimuthDirections[6] = {
        float2(1.0, 0.0),
        float2(0.5, 0.8660254),
        float2(-0.5, 0.8660254),
        float2(-1.0, 0.0),
        float2(-0.5, -0.8660254),
        float2(0.5, -0.8660254),
    };
    static const float probeTexelRadii[4] = {10.0, 30.0, 80.0, 190.0};

    float skyVisibilityAccumulator = 0.0;
    [loop]
    for (uint directionIndex = 0u; directionIndex < 6u; ++directionIndex) {
        float maximumHorizonSine = 0.0;
        [loop]
        for (uint radiusIndex = 0u; radiusIndex < 4u; ++radiusIndex) {
            const float radiusTexels = probeTexelRadii[radiusIndex];
            const int2 probeTexel = centerTexel + int2(round(azimuthDirections[directionIndex] * radiusTexels));
            const float sampleElevationMeters = sampleMacroTexelNearest(macroElevationTexture, probeTexel).x;
            const float elevationDeltaMeters = sampleElevationMeters - centerElevationMeters;
            if (elevationDeltaMeters > 0.0) {
                const float probeMeters = radiusTexels * texelSpacingMeters;
                const float horizonSine =
                    elevationDeltaMeters * rsqrt(elevationDeltaMeters * elevationDeltaMeters + probeMeters * probeMeters);
                maximumHorizonSine = max(maximumHorizonSine, horizonSine);
            }
        }
        skyVisibilityAccumulator += saturate(1.0 - maximumHorizonSine * 0.90);
    }

    const float couloirDarkening = 1.0 - masks.z * 0.16;
    const float combinedMacroOcclusion = clamp(skyVisibilityAccumulator * (1.0 / 6.0) * couloirDarkening, 0.24, 1.0);
    macroNormalOcclusionTexture.Store(threadIdentifier.xy,
                                      float4(normalUnit.x, normalUnit.z, masks.x, combinedMacroOcclusion));
}
