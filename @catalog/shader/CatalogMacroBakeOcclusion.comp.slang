// Pass 0d (One-time FP32 Normal + 12-Direction Bilinear Tangent-Relative Heightfield GTAO Bake):
// Computes exact FP32 isotropic 3x3 Sobel normals and 6-pair (12-direction) multi-scale Ground-Truth Ambient Occlusion
// (Jimenez et al. 2016) with FP32 bilinear heightfield sampling and geometric tangent-plane baseline subtraction so
// steep 75-degree cliff brows never self-occlude in diagonal texel staircases while deep gullies and valleys darken
// smoothly. Runs once per variant bake with zero per-frame overhead.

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
    const float inverseSpanIndex = 1.0 / float(catalogMacroHeightfieldDimension - 1u);
    const float texelSpacingMeters = catalogMacroDomainSpanMeters * inverseSpanIndex;
    const float2 centerDomainMeters =
        cacheNormalizedToDomainHorizontal(float2(float(threadIdentifier.x), float(threadIdentifier.y)) * inverseSpanIndex);

    const float centerElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel).x;
    const float westElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(-1, 0)).x;
    const float eastElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(1, 0)).x;
    const float northElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(0, -1)).x;
    const float southElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(0, 1)).x;
    const float northWestElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(-1, -1)).x;
    const float northEastElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(1, -1)).x;
    const float southWestElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(-1, 1)).x;
    const float southEastElevationMeters = sampleMacroTexelNearest(macroElevationTexture, centerTexel + int2(1, 1)).x;

    // Isotropic 3x3 Sobel gradient eliminates diagonal grid anisotropy on steep 45-degree ridges and cliff faces.
    const float slopeEastScaled =
        (northWestElevationMeters + 2.0 * westElevationMeters + southWestElevationMeters) -
        (northEastElevationMeters + 2.0 * eastElevationMeters + southEastElevationMeters);
    const float slopeSouthScaled =
        (northWestElevationMeters + 2.0 * northElevationMeters + northEastElevationMeters) -
        (southWestElevationMeters + 2.0 * southElevationMeters + southEastElevationMeters);
    const float3 normalUnit = normalize(float3(slopeEastScaled, 8.0 * texelSpacingMeters, slopeSouthScaled));

    // Surface gradient (dh/dx, dh/dz) = (-normalX / normalY, -normalZ / normalY) for exact tangent-plane baseline.
    const float safeNormalY = max(normalUnit.y, 0.08);
    const float2 surfaceGradientEastSouth = float2(-normalUnit.x / safeNormalY, -normalUnit.z / safeNormalY);
    const float4 masks = sampleMacroTexelNearest(macroMasksTexture, centerTexel);

    // Six opposite azimuth pairs (12 evenly spaced directions every 30 degrees) evaluated via smooth FP32 bilinear
    // probes eliminate diagonal staircase teeth on steep escarpment rims.
    static const float2 azimuthPairs[6] = {
        float2(1.0, 0.0),
        float2(0.8660254, 0.5),
        float2(0.5, 0.8660254),
        float2(0.0, 1.0),
        float2(-0.5, 0.8660254),
        float2(-0.8660254, 0.5),
    };
    static const float probeTexelRadii[6] = {3.0, 8.0, 22.0, 56.0, 130.0, 250.0};
    static const float tangentAngleBiasRadians = 0.048;
    static const float inverseBiasCosine = 1.0 / 0.9988482;

    float skyVisibilityAccumulator = 0.0;
    [loop]
    for (uint pairIndex = 0u; pairIndex < 6u; ++pairIndex) {
        const float2 directionUnit = azimuthPairs[pairIndex];
        const float tangentSlope = dot(surfaceGradientEastSouth, directionUnit);
        const float tangentAngle = atan(tangentSlope);
        const float tangentSine = sin(tangentAngle);

        float positiveHorizonAngle = clamp(tangentAngle + tangentAngleBiasRadians, -1.52, 1.54);
        float negativeHorizonAngle = clamp(-tangentAngle + tangentAngleBiasRadians, -1.52, 1.54);

        [loop]
        for (uint radiusIndex = 0u; radiusIndex < 6u; ++radiusIndex) {
            const float radiusTexels = probeTexelRadii[radiusIndex];
            const float probeMeters = radiusTexels * texelSpacingMeters;
            const float distanceWeight = 1.0 - smoothstep(130.0, 260.0, radiusTexels) * 0.22;

            const float2 positiveDomain = centerDomainMeters + directionUnit * probeMeters;
            const float positiveSampleElevation =
                sampleMacroElevationFp32Bilinear(macroElevationTexture, positiveDomain);
            const float positiveElevationDelta = (positiveSampleElevation - centerElevationMeters) * distanceWeight;
            const float positiveSampleAngle = atan2(positiveElevationDelta, probeMeters);
            positiveHorizonAngle = max(positiveHorizonAngle, min(positiveSampleAngle, 1.54));

            const float2 negativeDomain = centerDomainMeters - directionUnit * probeMeters;
            const float negativeSampleElevation =
                sampleMacroElevationFp32Bilinear(macroElevationTexture, negativeDomain);
            const float negativeElevationDelta = (negativeSampleElevation - centerElevationMeters) * distanceWeight;
            const float negativeSampleAngle = atan2(negativeElevationDelta, probeMeters);
            negativeHorizonAngle = max(negativeHorizonAngle, min(negativeSampleAngle, 1.54));
        }

        // Exact cosine-weighted hemisphere slice visibility over [horizon, pi/2] on both sides of the normal.
        const float positiveVisibility = cos(positiveHorizonAngle - tangentAngle) - tangentSine;
        const float negativeVisibility = cos(negativeHorizonAngle + tangentAngle) + tangentSine;
        const float sliceVisibility = saturate(0.5 * (positiveVisibility + negativeVisibility) * inverseBiasCosine);
        skyVisibilityAccumulator += sliceVisibility;
    }

    const float geometricSkyVisibility = pow(max(saturate(skyVisibilityAccumulator * (1.0 / 6.0)), 1.0e-5), 1.15);
    const float channelDarkening = 1.0 - masks.z * 0.14;
    const float combinedMacroOcclusion = clamp(geometricSkyVisibility * channelDarkening, 0.24, 1.0);
    macroNormalOcclusionTexture.Store(threadIdentifier.xy,
                                      float4(normalUnit.x, normalUnit.z, masks.x, combinedMacroOcclusion));
}
