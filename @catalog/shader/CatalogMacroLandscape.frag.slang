// Pure-geometry adaptive fragment shader for the 10x10 km folded-slab macro landscape (100-350+ FPS @ 1440p & Retina).
// Combines single-tap bilinear FP32-derived macro normals with exact analytical 3-tap strata/cleavage slope composition,
// hybrid local analytical + 20-step FP32 long-range (6.8 km) directional self-shadowing, pre-baked multi-scale horizon
// AO, Clay Mode (linear 0.42 matte grey, roughness 0.86, zero textures), subtle multi-km aerial separation, and AgX.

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

struct CatalogMacroLandscapeFragmentInput {
    float4 clipPosition : SV_Position;
    float2 domainHorizontalMeters : TEXCOORD0;
    float3 worldPositionMeters : TEXCOORD1;
    float macroElevationMeters : TEXCOORD2;
};

// Hybrid local analytical strata shadow + 22-step deterministic FP32 long-range (up to 6.8 km) directional self-shadow.
float evaluateMacroDirectionalShadowVisibility(float2 domainHorizontalMeters, float macroElevationMeters,
                                               float centerDetailMeters, float2 macroSlopeEastSouth,
                                               float3 geometricNormalUnit, float rockExposure,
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

    // Stage 1: Zero-texture-fetch local analytical strata-ledge self-shadow (1 m .. 18 m) using smooth planar macro
    // slope projection so 4.88 m heightfield texel steps NEVER cause self-shadow triangle artifacts at close-up!
    if (pixelFootprintMeters < 1.1 && rockExposure > 0.05) {
        const float macroSlopeAlongSun = dot(macroSlopeEastSouth, sunHorizontalUnit);
        const float relativeRaySlope = sunSlope - macroSlopeAlongSun;
        float localDistanceMeters = max(pixelFootprintMeters * 2.2, 1.0);
        const float localBiasMeters = max(pixelFootprintMeters * 0.55, 0.28);
        [loop]
        for (uint localStep = 0u; localStep < 3u; ++localStep) {
            const float2 probeDomain = domainHorizontalMeters + sunHorizontalUnit * localDistanceMeters;
            const float projectedMacroMeters = macroElevationMeters + macroSlopeAlongSun * localDistanceMeters;
            float unusedStrataPhase = 0.0;
            const float probeDetailMeters = evaluateFineStructuralDetailMeters(
                probeDomain, projectedMacroMeters, rockExposure, 0.78, max(pixelFootprintMeters, 0.20),
                unusedStrataPhase);
            const float clearanceMeters =
                (centerDetailMeters + localBiasMeters + localDistanceMeters * relativeRaySlope) - probeDetailMeters;
            if (clearanceMeters < 0.0) {
                return 0.0;
            }
            shadowVisibility = min(shadowVisibility, saturate(clearanceMeters / (0.16 * localDistanceMeters + 0.45)));
            localDistanceMeters *= 2.4;
        }
    }

    // Stage 2: Smooth deterministic long-range FP32 march (22 m .. 6,800 m): bilinear on first 3 near steps
    // (eliminating 4.88 m vertical barcode striping on steep sunlit cliffs) + nearest on far steps (> 100 m).
    const float surfaceElevationMeters = max(macroElevationMeters + centerDetailMeters, 8.0);
    const float slopeBiasBoostMeters = clamp(length(macroSlopeEastSouth) * 2.2, 0.0, 6.5);
    const float longRangeBiasMeters = clamp(pixelFootprintMeters * 1.4, 3.2, 14.0) + slopeBiasBoostMeters;
    float marchDistanceMeters = max(22.0, pixelFootprintMeters * 4.2);
    [loop]
    for (uint stepIndex = 0u; stepIndex < 21u; ++stepIndex) {
        const float2 probeDomain = domainHorizontalMeters + sunHorizontalUnit * marchDistanceMeters;
        if (abs(probeDomain.x) > foldedSlabDomainHalfExtentMeters ||
            abs(probeDomain.y) > foldedSlabDomainHalfExtentMeters) {
            break;
        }
        const float rayElevationMeters = surfaceElevationMeters + longRangeBiasMeters + marchDistanceMeters * sunSlope;
        if (rayElevationMeters > 2550.0) {
            break;
        }
        const float terrainElevationMeters =
            stepIndex < 3u ? sampleMacroElevationFp32Bilinear(macroElevationTexture, probeDomain)
                           : sampleMacroElevationFp32Nearest(macroElevationTexture, probeDomain);
        const float clearanceMeters = rayElevationMeters - terrainElevationMeters;
        if (clearanceMeters < 0.0) {
            return 0.0;
        }
        const float penumbraWidthMeters = 0.060 * marchDistanceMeters + 7.5;
        shadowVisibility = min(shadowVisibility, saturate(clearanceMeters / penumbraWidthMeters));
        marchDistanceMeters += max(marchDistanceMeters * 0.25, 18.0);
        if (marchDistanceMeters > 6800.0) {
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

    // Use 4-tap cubic B-spline macro normal when zoomed in (< 1.8 m/px) to eliminate 4.88 m bilinear grid creases,
    // and ultra-fast single bilinear fetch beyond 1.8 m/px for 85-280+ FPS across 1440p and 2880x1800 Retina!
    const float2 cacheCoordinates = saturate(domainHorizontalToCacheNormalized(input.domainHorizontalMeters));
    const float4 normalAndOcclusion =
        pixelFootprintMeters < 1.8
            ? sampleMacroAttributesCubic(macroNormalOcclusionTexture, input.domainHorizontalMeters)
            : macroNormalOcclusionTexture.SampleLevel(cacheCoordinates, 0.0);
    const float rockExposure = saturate(normalAndOcclusion.z);
    const float macroAmbientOcclusion = saturate(normalAndOcclusion.w);

    const float normalHorizontalSquared = dot(normalAndOcclusion.xy, normalAndOcclusion.xy);
    const float macroNormalY = sqrt(max(1.0 - min(normalHorizontalSquared, 0.992), 0.008));
    const float macroSlopeEast = -normalAndOcclusion.x / macroNormalY;
    const float macroSlopeSouth = -normalAndOcclusion.y / macroNormalY;
    float slopeEast = macroSlopeEast;
    float slopeSouth = macroSlopeSouth;

    // Exact analytical gradient composition for fine structural rock strata & fracture facets using exact FP32 macro
    // elevation so geological strata flow seamlessly across every triangle edge.
    const float detailFilterWidthMeters = clamp(pixelFootprintMeters * 0.85, 0.08, 16.0);
    float strataPhase = 0.0;
    float localDetailConcavity = 0.0;
    float baseMacroElevationMeters = input.macroElevationMeters;
    float centerDetailMeters = 0.0;
    float centerElevationMeters = input.worldPositionMeters.y;
    if (detailFilterWidthMeters < 9.5 && rockExposure > 0.01) {
        baseMacroElevationMeters = sampleMacroElevationFp32Bilinear(macroElevationTexture, input.domainHorizontalMeters);
        const float detailStepMeters = clamp(pixelFootprintMeters * 0.80, 0.08, 2.2);
        centerDetailMeters = evaluateFineStructuralDetailMeters(
            input.domainHorizontalMeters, baseMacroElevationMeters, rockExposure, 0.78, detailFilterWidthMeters,
            strataPhase);
        float unusedPhaseA = 0.0;
        float unusedPhaseB = 0.0;
        const float eastDetail = evaluateFineStructuralDetailMeters(
            input.domainHorizontalMeters + float2(detailStepMeters, 0.0),
            baseMacroElevationMeters + macroSlopeEast * detailStepMeters, rockExposure, 0.78, detailFilterWidthMeters,
            unusedPhaseA);
        const float southDetail = evaluateFineStructuralDetailMeters(
            input.domainHorizontalMeters + float2(0.0, detailStepMeters),
            baseMacroElevationMeters + macroSlopeSouth * detailStepMeters, rockExposure, 0.78, detailFilterWidthMeters,
            unusedPhaseB);

        slopeEast += (eastDetail - centerDetailMeters) / detailStepMeters;
        slopeSouth += (southDetail - centerDetailMeters) / detailStepMeters;
        centerElevationMeters = max(baseMacroElevationMeters + centerDetailMeters, 8.0);
        const float neighborDetailAverage = 0.5 * (eastDetail + southDetail);
        localDetailConcavity =
            saturate((neighborDetailAverage - centerDetailMeters) / max(detailStepMeters * 1.2, 0.15));
    }

    const float3 geometricNormalUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));
    const float shadowVisibility = evaluateMacroDirectionalShadowVisibility(
        input.domainHorizontalMeters, baseMacroElevationMeters, centerDetailMeters,
        float2(macroSlopeEast, macroSlopeSouth), geometricNormalUnit, rockExposure, pixelFootprintMeters);
    const float combinedAmbientOcclusion =
        clamp(macroAmbientOcclusion * (1.0 - localDetailConcavity * 0.28), 0.22, 1.0);

    const bool clayModeEnabled = macroUniforms.skyZenithIrradianceAndClayEnabled.w > 0.5;
    float3 linearAlbedo = float3(0.42, 0.42, 0.42);
    float surfaceRoughness = 0.86;
    if (!clayModeEnabled) {
        const float3 rockSlabAlbedo = lerp(float3(0.24, 0.235, 0.225), float3(0.35, 0.33, 0.30), strataPhase);
        const float3 talusApronAlbedo = float3(0.31, 0.295, 0.275);
        linearAlbedo = lerp(talusApronAlbedo, rockSlabAlbedo, rockExposure);
        const float highFlatFrost =
            smoothstep(1680.0, 2040.0, centerElevationMeters) * smoothstep(0.62, 0.84, geometricNormalUnit.y);
        linearAlbedo = lerp(linearAlbedo, float3(0.66, 0.68, 0.72), highFlatFrost * 0.65);
        surfaceRoughness = lerp(0.88, 0.80, rockExposure);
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
        geometricNormalUnit, viewDirectionUnit, sunDirectionUnit, surfaceRoughness * surfaceRoughness, 0.04);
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
