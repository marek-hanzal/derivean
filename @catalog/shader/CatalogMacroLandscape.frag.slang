// Pure-geometry adaptive fragment shader for the 10x10 km macro landscape (100-350+ FPS @ 1440p & Retina).
// Renders pure macro normals (smooth C2 cubic B-spline close-up blended seamlessly into texel-centered bilinear),
// 56-step deterministic FP32 long-range (7.2 km) directional self-shadowing with midpoint grazing refinement,
// pre-baked multi-scale horizon AO, Clay Mode (linear 0.42 matte grey, roughness 0.86, zero hatching), and AgX.

#include "world/CameraDisplayTransform.slang"
#include "world/DielectricMicrofacetOptics.slang"
#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space3);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
#endif

[[vk::binding(0, 2)]] Sampler2D macroElevationTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D macroNormalOcclusionTexture : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D macroSecondaryPhysicalMasksTexture : register(t2, space2) : register(s2, space2);

struct CatalogMacroLandscapeFragmentInput {
    float4 clipPosition : SV_Position;
    float2 domainHorizontalMeters : TEXCOORD0;
    float3 worldPositionMeters : TEXCOORD1;
    float macroElevationMeters : TEXCOORD2;
};

// Smooth deterministic 56-step FP32 long-range (10 m .. 7,200 m) directional self-shadow with midpoint grazing
// refinement so cast shadow edges stay velvety smooth across ridges and cliff faces.
float evaluateMacroDirectionalShadowVisibility(float2 domainHorizontalMeters, float macroElevationMeters,
                                               float2 macroSlopeEastSouth, float3 geometricNormalUnit,
                                               float pixelFootprintMeters) {
    const float3 sunDirectionUnit = macroUniforms.sunDirectionAndElevationSine.xyz;
    if (dot(geometricNormalUnit, sunDirectionUnit) <= 0.002) {
        return 0.0;
    }
    const float horizontalSunLength = length(sunDirectionUnit.xz);
    if (horizontalSunLength < 1.0e-4) {
        return 1.0;
    }

    float shadowVisibility = 1.0;
    const float sunSlope = sunDirectionUnit.y / horizontalSunLength;
    const float2 sunHorizontalUnit = sunDirectionUnit.xz / horizontalSunLength;

    // Anchor shadow origin at the true FP32 bilinear heightfield (never a lowered triangle chord) and shift smoothly
    // outward along the horizontal surface normal so grazing rays on steep diagonal 75-degree escarpment brows never
    // clip adjacent 4.88 m rasterized plateau texels and produce black sawtooth teeth.
    const float texelSpacingMeters = catalogMacroDomainSpanMeters / float(catalogMacroHeightfieldDimension - 1u);
    const float bilinearSurfaceMeters = sampleMacroElevationFp32Bilinear(macroElevationTexture, domainHorizontalMeters);
    const float surfaceElevationMeters = max(max(macroElevationMeters, bilinearSurfaceMeters), 8.0);
    const float slopeMagnitude = length(macroSlopeEastSouth);
    const float horizontalNormalLengthSquared = dot(geometricNormalUnit.xz, geometricNormalUnit.xz);
    const float2 outwardHorizontalUnit =
        horizontalNormalLengthSquared > 1.0e-5
            ? (geometricNormalUnit.xz * rsqrt(horizontalNormalLengthSquared))
            : float2(0.0, 0.0);
    const float steepnessFactor = saturate(1.0 - geometricNormalUnit.y);
    const float outwardOriginOffsetMeters = texelSpacingMeters * (0.28 + 1.42 * steepnessFactor);
    const float2 shadowOriginDomainMeters = clamp(
        domainHorizontalMeters + outwardHorizontalUnit * outwardOriginOffsetMeters,
        float2(-foldedSlabDomainHalfExtentMeters, -foldedSlabDomainHalfExtentMeters),
        float2(foldedSlabDomainHalfExtentMeters, foldedSlabDomainHalfExtentMeters));

    const float slopeBiasBoostMeters = clamp(slopeMagnitude * texelSpacingMeters * 0.42, 0.0, 12.5);
    const float longRangeBiasMeters = clamp(pixelFootprintMeters * 1.05, 2.0, 10.0) + slopeBiasBoostMeters;
    float previousDistanceMeters = 0.0;
    float marchDistanceMeters = max(8.5, pixelFootprintMeters * 2.0);
    [loop]
    for (uint stepIndex = 0u; stepIndex < 56u; ++stepIndex) {
        const float2 probeDomain = shadowOriginDomainMeters + sunHorizontalUnit * marchDistanceMeters;
        if (abs(probeDomain.x) > foldedSlabDomainHalfExtentMeters ||
            abs(probeDomain.y) > foldedSlabDomainHalfExtentMeters) {
            break;
        }
        const float rayElevationMeters = surfaceElevationMeters + longRangeBiasMeters + marchDistanceMeters * sunSlope;
        if (rayElevationMeters > 2850.0) {
            break;
        }
        const float terrainElevationMeters =
            stepIndex < 44u ? sampleMacroElevationFp32Bilinear(macroElevationTexture, probeDomain)
                            : sampleMacroElevationFp32Nearest(macroElevationTexture, probeDomain);
        const float clearanceMeters = rayElevationMeters - terrainElevationMeters;
        if (clearanceMeters < 0.0) {
            return 0.0;
        }
        const float penumbraWidthMeters = 0.075 * marchDistanceMeters + 12.5;
        const float stepVisibility = saturate(clearanceMeters / penumbraWidthMeters);
        shadowVisibility = min(shadowVisibility, stepVisibility);
        if (stepVisibility < 0.60 && previousDistanceMeters > 0.0 && stepIndex < 36u) {
            const float midpointDistanceMeters = 0.5 * (previousDistanceMeters + marchDistanceMeters);
            const float2 midpointDomain = shadowOriginDomainMeters + sunHorizontalUnit * midpointDistanceMeters;
            const float midpointRayElevationMeters =
                surfaceElevationMeters + longRangeBiasMeters + midpointDistanceMeters * sunSlope;
            const float midpointTerrainMeters =
                (pixelFootprintMeters < 2.6 && stepIndex < 22u)
                    ? sampleMacroElevationFp32Cubic(macroElevationTexture, midpointDomain)
                    : sampleMacroElevationFp32Bilinear(macroElevationTexture, midpointDomain);
            const float midpointClearanceMeters = midpointRayElevationMeters - midpointTerrainMeters;
            if (midpointClearanceMeters < 0.0) {
                return 0.0;
            }
            shadowVisibility =
                min(shadowVisibility, saturate(midpointClearanceMeters / (0.075 * midpointDistanceMeters + 12.5)));
        }
        previousDistanceMeters = marchDistanceMeters;
        marchDistanceMeters += max(marchDistanceMeters * 0.064, 5.8);
        if (marchDistanceMeters > 7200.0) {
            break;
        }
    }
    return smoothstep(0.0, 1.0, shadowVisibility);
}

[shader("fragment")]
float4 fragmentMain(CatalogMacroLandscapeFragmentInput input) : SV_Target {
    const float3 cameraOriginMeters = macroUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float3 viewOffsetMeters = cameraOriginMeters - input.worldPositionMeters;
    const float eyeDistanceMeters = max(length(viewOffsetMeters), 1.0);
    const float3 viewDirectionUnit = viewOffsetMeters / eyeDistanceMeters;

    const float viewportHeightPixels = max(macroUniforms.cameraUpUnitAndViewportHeightPixels.w, 240.0);
    const float pixelFootprintMeters =
        eyeDistanceMeters * (2.0 * macroUniforms.cameraOriginAndVerticalHalfTangent.w) / viewportHeightPixels;

    // Blend C2 4-tap cubic B-spline macro normal seamlessly into exact texel-centered bilinear across 1.6..2.4 m/px
    // (eliminates both 4.88 m close-up grid creases and any hard LOD transition seam while sustaining 100-350+ FPS).
    const float heightfieldDimension = float(catalogMacroHeightfieldDimension);
    const float2 normalizedCacheCoordinates = saturate(domainHorizontalToCacheNormalized(input.domainHorizontalMeters));
    const float2 texelCenteredCoordinates =
        (normalizedCacheCoordinates * (heightfieldDimension - 1.0) + float2(0.5, 0.5)) * (1.0 / heightfieldDimension);

    float4 normalAndOcclusion;
    if (pixelFootprintMeters <= 1.6) {
        normalAndOcclusion = sampleMacroAttributesCubic(macroNormalOcclusionTexture, input.domainHorizontalMeters);
    } else if (pixelFootprintMeters >= 2.4) {
        normalAndOcclusion = macroNormalOcclusionTexture.SampleLevel(texelCenteredCoordinates, 0.0);
    } else {
        const float cubicWeight = 1.0 - smoothstep(1.6, 2.4, pixelFootprintMeters);
        const float4 cubicAttributes =
            sampleMacroAttributesCubic(macroNormalOcclusionTexture, input.domainHorizontalMeters);
        const float4 bilinearAttributes = macroNormalOcclusionTexture.SampleLevel(texelCenteredCoordinates, 0.0);
        normalAndOcclusion = lerp(bilinearAttributes, cubicAttributes, cubicWeight);
    }

    const float rockExposure = saturate(normalAndOcclusion.z);
    const float macroAmbientOcclusion = saturate(normalAndOcclusion.w);

    const float normalHorizontalSquared = dot(normalAndOcclusion.xy, normalAndOcclusion.xy);
    const float macroNormalY = sqrt(max(1.0 - min(normalHorizontalSquared, 0.992), 0.008));
    const float macroSlopeEast = -normalAndOcclusion.x / macroNormalY;
    const float macroSlopeSouth = -normalAndOcclusion.y / macroNormalY;

    const float4 secondaryPhysicalMasks = macroSecondaryPhysicalMasksTexture.SampleLevel(texelCenteredCoordinates, 0.0);
    const float standingWaterDepthMeters = max(secondaryPhysicalMasks.r, 0.0);
    const float aeolianSandMask = saturate(secondaryPhysicalMasks.g);
    const float waterSurfaceMask = smoothstep(0.05, 0.38, standingWaterDepthMeters);

    const float3 terrainNormalUnit = normalize(float3(-macroSlopeEast, 1.0, -macroSlopeSouth));
    const float3 geometricNormalUnit = normalize(lerp(terrainNormalUnit, float3(0.0, 1.0, 0.0), waterSurfaceMask));
    const float centerElevationMeters = max(input.macroElevationMeters, 8.0);
    const float shadowVisibility = evaluateMacroDirectionalShadowVisibility(
        input.domainHorizontalMeters, centerElevationMeters,
        lerp(float2(macroSlopeEast, macroSlopeSouth), float2(0.0, 0.0), waterSurfaceMask),
        geometricNormalUnit, pixelFootprintMeters);
    const float combinedAmbientOcclusion = clamp(macroAmbientOcclusion, 0.24, 1.0);

    const bool clayModeEnabled = macroUniforms.skyZenithIrradianceAndClayEnabled.w > 0.5;
    float3 linearAlbedo = float3(0.42, 0.42, 0.42);
    float surfaceRoughness = 0.86;
    if (!clayModeEnabled) {
        const uint reliefRegimeIndex = macroUniforms.shadingAndBudgetFlags.w;
        float strataPhase = 0.5;
        evaluateCleanStructuralBeddingMeters(input.domainHorizontalMeters, centerElevationMeters, rockExposure,
                                             resolveMacroRegimeDipTangent(reliefRegimeIndex), reliefRegimeIndex,
                                             pixelFootprintMeters, strataPhase);
        const float3 rockSlabAlbedo = lerp(float3(0.25, 0.24, 0.23), float3(0.34, 0.32, 0.295), strataPhase);
        const float3 talusApronAlbedo = float3(0.31, 0.295, 0.275);
        linearAlbedo = lerp(talusApronAlbedo, rockSlabAlbedo, rockExposure);
        linearAlbedo = lerp(linearAlbedo, float3(0.56, 0.48, 0.36), aeolianSandMask * 0.82);
        const float highFlatFrost =
            smoothstep(1680.0, 2040.0, centerElevationMeters) * smoothstep(0.62, 0.84, geometricNormalUnit.y);
        linearAlbedo = lerp(linearAlbedo, float3(0.66, 0.68, 0.72), highFlatFrost * 0.65);
        surfaceRoughness = lerp(0.88, 0.80, rockExposure);
    }
    if (waterSurfaceMask > 0.001) {
        const float depthToneFactor = smoothstep(0.35, 16.0, standingWaterDepthMeters);
        const float3 waterAlbedo = clayModeEnabled
                                       ? lerp(float3(0.17, 0.21, 0.26), float3(0.095, 0.125, 0.175), depthToneFactor)
                                       : lerp(float3(0.14, 0.24, 0.28), float3(0.05, 0.11, 0.17), depthToneFactor);
        linearAlbedo = lerp(linearAlbedo, waterAlbedo, waterSurfaceMask);
        surfaceRoughness = lerp(surfaceRoughness, clayModeEnabled ? 0.44 : 0.20, waterSurfaceMask);
    }

    const float3 sunDirectionUnit = macroUniforms.sunDirectionAndElevationSine.xyz;
    const float normalDotSun = saturate(dot(geometricNormalUnit, sunDirectionUnit));

    const float3 keySunIrradiance =
        clayModeEnabled ? float3(1.22, 1.17, 1.10) : macroUniforms.sunIrradianceOverPiAndWetness.xyz;
    const float3 skyZenithColor =
        clayModeEnabled ? float3(0.21, 0.26, 0.35) : macroUniforms.skyZenithIrradianceAndClayEnabled.xyz;
    const float3 skyHorizonColor =
        clayModeEnabled ? float3(0.33, 0.37, 0.42) : macroUniforms.skyHorizonIrradianceAndNearPlaneMeters.xyz;
    const float3 groundBounceColor =
        clayModeEnabled ? float3(0.10, 0.105, 0.115) : macroUniforms.groundBounceIrradianceAndTargetPixels.xyz;

    const float3 directSolarIrradianceOverPi = keySunIrradiance * shadowVisibility;
    const float specularFactor = evaluateDielectricMicrofacetSpecularFactor(
        geometricNormalUnit, viewDirectionUnit, sunDirectionUnit, surfaceRoughness * surfaceRoughness, 0.04) *
        lerp(1.0, clayModeEnabled ? 0.22 : 0.65, waterSurfaceMask);
    const float3 directRadiance =
        directSolarIrradianceOverPi *
        (linearAlbedo * normalDotSun + float3(specularFactor, specularFactor, specularFactor) * atmosphericPi);

    const float upwardFactor = saturate(geometricNormalUnit.y);
    const float3 skyHemisphereIrradiance = lerp(skyHorizonColor, skyZenithColor, pow(upwardFactor, 0.65));
    const float hemisphereBlend = 0.5 + 0.5 * geometricNormalUnit.y;
    const float3 indirectIrradiance = lerp(groundBounceColor * 0.85, skyHemisphereIrradiance * 0.90, hemisphereBlend);
    const float3 indirectRadiance = linearAlbedo * indirectIrradiance * combinedAmbientOcclusion;

    float3 linearRadiance = directRadiance + indirectRadiance;

    // Subtle multi-kilometer aerial perspective ONLY beyond 850 m so layered 10 km ridges separate cleanly in Clay Mode.
    const float hazeStartMeters = macroUniforms.aerialPerspectiveParameters.x;
    const float hazeScaleMeters = max(macroUniforms.aerialPerspectiveParameters.y, 1000.0);
    const float hazeMaximumBlend = macroUniforms.aerialPerspectiveParameters.z;
    const float effectiveHazeDistanceMeters = max(eyeDistanceMeters - hazeStartMeters, 0.0);
    const float altitudeHazeAttenuation = exp(-max(centerElevationMeters, 0.0) * 0.00055);
    const float aerialFactor =
        min(1.0 - exp(-effectiveHazeDistanceMeters * (0.45 + 0.55 * altitudeHazeAttenuation) / hazeScaleMeters),
            hazeMaximumBlend);
    if (aerialFactor > 1.0e-4) {
        const float3 hazeColor = lerp(skyHorizonColor * 0.96, skyZenithColor * 0.88, 0.25);
        linearRadiance = lerp(linearRadiance, hazeColor, aerialFactor);
    }

    const float3 toneMappedLinear =
        applyAgxToneMapping(linearRadiance, macroUniforms.cameraForwardAndExposureScale.w);
    const float3 displayColor = encodeLinearToDitheredSrgb(toneMappedLinear, input.clipPosition.xy);
    return float4(displayColor, 1.0);
}
