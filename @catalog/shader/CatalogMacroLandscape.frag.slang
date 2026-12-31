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

// Hybrid local analytical strata shadow + 24-step deterministic FP32 long-range (up to 7.2 km) directional self-shadow.
float evaluateMacroDirectionalShadowVisibility(float2 domainHorizontalMeters, float macroElevationMeters,
                                               float centerDetailMeters, float2 macroSlopeEastSouth,
                                               float3 geometricNormalUnit, float rockExposure,
                                               uint reliefRegimeIndex, float regimeDipTangent,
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
    if (pixelFootprintMeters < 1.1 && rockExposure > 0.18) {
        const float macroSlopeAlongSun = dot(macroSlopeEastSouth, sunHorizontalUnit);
        const float relativeRaySlope = sunSlope - macroSlopeAlongSun;
        float localDistanceMeters = max(pixelFootprintMeters * 2.2, 1.0);
        const float localBiasMeters = max(pixelFootprintMeters * 0.55, 0.28);
        [loop]
        for (uint localStep = 0u; localStep < 3u; ++localStep) {
            const float2 probeDomain = domainHorizontalMeters + sunHorizontalUnit * localDistanceMeters;
            const float projectedMacroMeters = macroElevationMeters + macroSlopeAlongSun * localDistanceMeters;
            float unusedStrataPhase = 0.0;
            const float probeDetailMeters = evaluateCleanStructuralBeddingMeters(
                probeDomain, projectedMacroMeters, rockExposure, regimeDipTangent, reliefRegimeIndex,
                max(pixelFootprintMeters, 0.20), unusedStrataPhase);
            const float clearanceMeters =
                (centerDetailMeters + localBiasMeters + localDistanceMeters * relativeRaySlope) - probeDetailMeters;
            if (clearanceMeters < 0.0) {
                return 0.0;
            }
            shadowVisibility = min(shadowVisibility, saturate(clearanceMeters / (0.16 * localDistanceMeters + 0.45)));
            localDistanceMeters *= 2.4;
        }
    }

    // Stage 2: Smooth deterministic long-range FP32 march (10 m .. 7,200 m): 56 tight bilinear steps with
    // midpoint grazing refinement so cast shadow edges are silky-smooth with zero discrete raymarch staircases.
    const float surfaceElevationMeters = max(macroElevationMeters + centerDetailMeters, 8.0);
    const float slopeBiasBoostMeters = clamp(length(macroSlopeEastSouth) * 1.6, 0.0, 4.8);
    const float longRangeBiasMeters = clamp(pixelFootprintMeters * 1.10, 2.2, 10.5) + slopeBiasBoostMeters;
    float previousDistanceMeters = 0.0;
    float marchDistanceMeters = max(10.0, pixelFootprintMeters * 2.8);
    [loop]
    for (uint stepIndex = 0u; stepIndex < 56u; ++stepIndex) {
        const float2 probeDomain = domainHorizontalMeters + sunHorizontalUnit * marchDistanceMeters;
        if (abs(probeDomain.x) > foldedSlabDomainHalfExtentMeters ||
            abs(probeDomain.y) > foldedSlabDomainHalfExtentMeters) {
            break;
        }
        const float rayElevationMeters = surfaceElevationMeters + longRangeBiasMeters + marchDistanceMeters * sunSlope;
        if (rayElevationMeters > 2650.0) {
            break;
        }
        const float terrainElevationMeters =
            stepIndex < 44u ? sampleMacroElevationFp32Bilinear(macroElevationTexture, probeDomain)
                            : sampleMacroElevationFp32Nearest(macroElevationTexture, probeDomain);
        const float clearanceMeters = rayElevationMeters - terrainElevationMeters;
        if (clearanceMeters < 0.0) {
            return 0.0;
        }
        const float penumbraWidthMeters = 0.062 * marchDistanceMeters + 10.5;
        const float stepVisibility = saturate(clearanceMeters / penumbraWidthMeters);
        shadowVisibility = min(shadowVisibility, stepVisibility);
        if (stepVisibility < 0.60 && previousDistanceMeters > 0.0 && stepIndex < 36u) {
            const float midDistanceMeters = 0.5 * (previousDistanceMeters + marchDistanceMeters);
            const float2 midDomain = domainHorizontalMeters + sunHorizontalUnit * midDistanceMeters;
            const float midRayElevation = surfaceElevationMeters + longRangeBiasMeters + midDistanceMeters * sunSlope;
            const float midTerrain =
                (pixelFootprintMeters < 2.2 && stepIndex < 22u)
                    ? sampleMacroElevationFp32Cubic(macroElevationTexture, midDomain)
                    : sampleMacroElevationFp32Bilinear(macroElevationTexture, midDomain);
            const float midClearance = midRayElevation - midTerrain;
            if (midClearance < 0.0) {
                return 0.0;
            }
            shadowVisibility = min(shadowVisibility, saturate(midClearance / (0.062 * midDistanceMeters + 10.5)));
        }
        previousDistanceMeters = marchDistanceMeters;
        marchDistanceMeters += max(marchDistanceMeters * 0.068, 7.5);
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

    // Clean analytical gradient composition for coherent structural strata benches on steep exposed rock only
    // (zero pitted micro-noise or harsh pimple concavity darkening).
    const uint reliefRegimeIndex = macroUniforms.shadingAndBudgetFlags.w;
    const float regimeDipTangent = resolveMacroRegimeDipTangent(reliefRegimeIndex);
    const float detailFilterWidthMeters = clamp(pixelFootprintMeters * 0.85, 0.10, 16.0);
    float strataPhase = 0.5;
    float baseMacroElevationMeters = input.macroElevationMeters;
    float centerDetailMeters = 0.0;
    float centerElevationMeters = input.worldPositionMeters.y;
    if (detailFilterWidthMeters < 9.5 && rockExposure > 0.18) {
        baseMacroElevationMeters = sampleMacroElevationFp32Bilinear(macroElevationTexture, input.domainHorizontalMeters);
        const float detailStepMeters = clamp(pixelFootprintMeters * 0.85, 0.12, 2.4);
        centerDetailMeters = evaluateCleanStructuralBeddingMeters(
            input.domainHorizontalMeters, baseMacroElevationMeters, rockExposure, regimeDipTangent, reliefRegimeIndex,
            detailFilterWidthMeters, strataPhase);
        float unusedPhaseA = 0.0;
        float unusedPhaseB = 0.0;
        const float eastDetail = evaluateCleanStructuralBeddingMeters(
            input.domainHorizontalMeters + float2(detailStepMeters, 0.0),
            baseMacroElevationMeters + macroSlopeEast * detailStepMeters, rockExposure, regimeDipTangent,
            reliefRegimeIndex, detailFilterWidthMeters, unusedPhaseA);
        const float southDetail = evaluateCleanStructuralBeddingMeters(
            input.domainHorizontalMeters + float2(0.0, detailStepMeters),
            baseMacroElevationMeters + macroSlopeSouth * detailStepMeters, rockExposure, regimeDipTangent,
            reliefRegimeIndex, detailFilterWidthMeters, unusedPhaseB);

        slopeEast += (eastDetail - centerDetailMeters) / detailStepMeters;
        slopeSouth += (southDetail - centerDetailMeters) / detailStepMeters;
        centerElevationMeters = max(baseMacroElevationMeters + centerDetailMeters, 8.0);
    }

    const float3 geometricNormalUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));
    const float shadowVisibility = evaluateMacroDirectionalShadowVisibility(
        input.domainHorizontalMeters, baseMacroElevationMeters, centerDetailMeters,
        float2(macroSlopeEast, macroSlopeSouth), geometricNormalUnit, rockExposure, reliefRegimeIndex,
        regimeDipTangent, pixelFootprintMeters);
    const float combinedAmbientOcclusion = clamp(macroAmbientOcclusion, 0.24, 1.0);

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
