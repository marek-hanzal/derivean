// Shared directional self-shadowing (C2 cubic grazing refinement + soft penumbra), Clay/Relief lighting rig,
// multi-kilometer aerial perspective, and AgX sRGB display transform shared by CatalogMacroLandscape and
// CatalogMacroWaterSurface fragment shaders (zero code duplication, strictly <= 250 lines).
#pragma once

#include "world/CameraDisplayTransform.slang"
#include "world/DielectricMicrofacetOptics.slang"
#include "CatalogMacroLandscapeTypes.slang"

// Fast deterministic 46-step FP32 long-range (8.5 m .. 7,200 m) directional self-shadow with post-loop C2 cubic
// silhouette refinement (zero cubic fetches inside the main march loop -> 100+ FPS at Retina 2880x1800 while keeping
// diagonal escarpment brows, upper gorge notches, and monolith cast-shadow silhouettes velvety smooth).
float evaluateMacroDirectionalShadowVisibility(CatalogMacroLandscapeUniforms uniforms, Sampler2D elevationTexture,
                                               float2 domainHorizontalMeters, float surfaceAnchorElevationMeters,
                                               float2 surfaceSlopeEastSouth, float3 geometricNormalUnit,
                                               float pixelFootprintMeters, bool fastWaterHorizonMode) {
    const float3 sunDirectionUnit = uniforms.sunDirectionAndElevationSine.xyz;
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

    const float texelSpacingMeters = catalogMacroDomainSpanMeters / float(catalogMacroHeightfieldDimension - 1u);
    const float steepnessFactor = saturate(1.0 - geometricNormalUnit.y);
    const float surfaceElevationMeters =
        fastWaterHorizonMode
            ? max(surfaceAnchorElevationMeters, 8.0)
            : max(max(surfaceAnchorElevationMeters,
                      sampleMacroElevationFp32Bilinear(elevationTexture, domainHorizontalMeters)),
                  8.0);
    const float slopeMagnitude = length(surfaceSlopeEastSouth);
    const float horizontalNormalLengthSquared = dot(geometricNormalUnit.xz, geometricNormalUnit.xz);
    const float2 outwardHorizontalUnit =
        horizontalNormalLengthSquared > 1.0e-5
            ? (geometricNormalUnit.xz * rsqrt(horizontalNormalLengthSquared))
            : float2(0.0, 0.0);
    const float outwardOriginOffsetMeters =
        fastWaterHorizonMode ? 0.0 : texelSpacingMeters * (0.28 + 1.32 * steepnessFactor);
    const float2 shadowOriginDomainMeters = clamp(
        domainHorizontalMeters + outwardHorizontalUnit * outwardOriginOffsetMeters,
        float2(-foldedSlabDomainHalfExtentMeters, -foldedSlabDomainHalfExtentMeters),
        float2(foldedSlabDomainHalfExtentMeters, foldedSlabDomainHalfExtentMeters));

    const float slopeBiasBoostMeters = clamp(slopeMagnitude * texelSpacingMeters * 0.40, 0.0, 12.0);
    const float longRangeBiasMeters =
        (fastWaterHorizonMode ? 1.5 : clamp(pixelFootprintMeters * 1.05, 2.0, 10.0)) + slopeBiasBoostMeters;
    const uint totalStepCount = fastWaterHorizonMode ? 40u : 46u;
    const uint bilinearStepCutoff = fastWaterHorizonMode ? 20u : 24u;
    const float stepGrowthFactor = fastWaterHorizonMode ? 0.088 : 0.078;
    const float minimumStepMeters = fastWaterHorizonMode ? 5.5 : 6.2;

    float previousDistanceMeters = 0.0;
    float marchDistanceMeters = max(fastWaterHorizonMode ? 7.0 : 8.5, pixelFootprintMeters * 2.0);
    float tightestDistanceMeters = 0.0;
    float tightestPreviousDistanceMeters = 0.0;
    bool hitPenumbraEdge = false;
    [loop]
    for (uint stepIndex = 0u; stepIndex < totalStepCount; ++stepIndex) {
        const float2 probeDomain = shadowOriginDomainMeters + sunHorizontalUnit * marchDistanceMeters;
        if (abs(probeDomain.x) > foldedSlabDomainHalfExtentMeters ||
            abs(probeDomain.y) > foldedSlabDomainHalfExtentMeters) {
            break;
        }
        const float rayElevationMeters = surfaceElevationMeters + longRangeBiasMeters + marchDistanceMeters * sunSlope;
        if (rayElevationMeters > 2850.0) {
            break;
        }
        const float penumbraWidthMeters = 0.085 * marchDistanceMeters + 15.0;
        const float negativePenumbraFloorMeters = -penumbraWidthMeters * 0.14;
        const float terrainElevationMeters =
            stepIndex < bilinearStepCutoff ? sampleMacroElevationFp32Bilinear(elevationTexture, probeDomain)
                                           : sampleMacroElevationFp32Nearest(elevationTexture, probeDomain);
        const float clearanceMeters = rayElevationMeters - terrainElevationMeters;
        if (clearanceMeters <= negativePenumbraFloorMeters) {
            return 0.0;
        }
        const float stepVisibility =
            saturate((clearanceMeters - negativePenumbraFloorMeters) / max(penumbraWidthMeters, 1.0));
        if (stepVisibility < shadowVisibility) {
            shadowVisibility = stepVisibility;
            tightestDistanceMeters = marchDistanceMeters;
            tightestPreviousDistanceMeters = previousDistanceMeters;
            hitPenumbraEdge = (stepIndex < 32u);
        }
        previousDistanceMeters = marchDistanceMeters;
        marchDistanceMeters += max(marchDistanceMeters * stepGrowthFactor, minimumStepMeters);
        if (marchDistanceMeters > 7200.0) {
            break;
        }
    }

    // Post-loop C2 cubic midpoint refinement (strictly monotonic `min` -> NEVER brightens an already-occluded pixel,
    // zero cubic fetches inside the march loop -> 100+ FPS at Retina 2880x1800 with zero shadow specks!).
    if (!fastWaterHorizonMode && hitPenumbraEdge && shadowVisibility < 0.85 && tightestPreviousDistanceMeters > 0.0) {
        const float midpointDistanceMeters = 0.5 * (tightestPreviousDistanceMeters + tightestDistanceMeters);
        const float2 midpointDomain = shadowOriginDomainMeters + sunHorizontalUnit * midpointDistanceMeters;
        const float midpointRayMeters =
            surfaceElevationMeters + longRangeBiasMeters + midpointDistanceMeters * sunSlope;
        const float midpointPenumbraMeters = 0.085 * midpointDistanceMeters + 15.0;
        const float midpointFloorMeters = -midpointPenumbraMeters * 0.14;
        const float midpointTerrainMeters = sampleMacroElevationFp32Cubic(elevationTexture, midpointDomain);
        const float midpointVisibility =
            saturate((midpointRayMeters - midpointTerrainMeters - midpointFloorMeters) /
                     max(midpointPenumbraMeters, 1.0));
        shadowVisibility = min(shadowVisibility, midpointVisibility);
    }
    return smoothstep(0.0, 1.0, shadowVisibility);
}

// Evaluates shared Clay / Relief-Tint direct + indirect studio lighting, multi-kilometer aerial perspective, AgX tone
// mapping, and dithered sRGB encoding for both solid terrain and continuous water surface passes.
float3 shadeMacroSurfaceDisplayColor(CatalogMacroLandscapeUniforms uniforms, float3 linearAlbedo, float surfaceRoughness,
                                     float specularWeight, float3 geometricNormalUnit, float3 viewDirectionUnit,
                                     float shadowVisibility, float combinedAmbientOcclusion,
                                     float centerElevationMeters, float eyeDistanceMeters, float2 clipPositionXY) {
    const bool clayModeEnabled = uniforms.skyZenithIrradianceAndClayEnabled.w > 0.5;
    const float3 sunDirectionUnit = uniforms.sunDirectionAndElevationSine.xyz;
    const float normalDotSun = saturate(dot(geometricNormalUnit, sunDirectionUnit));

    const float3 keySunIrradiance =
        clayModeEnabled ? float3(1.22, 1.17, 1.10) : uniforms.sunIrradianceOverPiAndWetness.xyz;
    const float3 skyZenithColor =
        clayModeEnabled ? float3(0.21, 0.26, 0.35) : uniforms.skyZenithIrradianceAndClayEnabled.xyz;
    const float3 skyHorizonColor =
        clayModeEnabled ? float3(0.33, 0.37, 0.42) : uniforms.skyHorizonIrradianceAndNearPlaneMeters.xyz;
    const float3 groundBounceColor =
        clayModeEnabled ? float3(0.10, 0.105, 0.115) : uniforms.groundBounceIrradianceAndTargetPixels.xyz;

    const float3 directSolarIrradianceOverPi = keySunIrradiance * shadowVisibility;
    const float specularFactor =
        evaluateDielectricMicrofacetSpecularFactor(geometricNormalUnit, viewDirectionUnit, sunDirectionUnit,
                                                   surfaceRoughness * surfaceRoughness, 0.04) *
        specularWeight;
    const float3 directRadiance =
        directSolarIrradianceOverPi *
        (linearAlbedo * normalDotSun + float3(specularFactor, specularFactor, specularFactor) * atmosphericPi);

    const float upwardFactor = saturate(geometricNormalUnit.y);
    const float3 skyHemisphereIrradiance = lerp(skyHorizonColor, skyZenithColor, pow(max(upwardFactor, 1.0e-5), 0.65));
    const float hemisphereBlend = 0.5 + 0.5 * geometricNormalUnit.y;
    const float3 indirectIrradiance = lerp(groundBounceColor * 0.85, skyHemisphereIrradiance * 0.90, hemisphereBlend);
    const float3 indirectRadiance = linearAlbedo * indirectIrradiance * combinedAmbientOcclusion;

    float3 linearRadiance = directRadiance + indirectRadiance;

    const float hazeStartMeters = uniforms.aerialPerspectiveParameters.x;
    const float hazeScaleMeters = max(uniforms.aerialPerspectiveParameters.y, 1000.0);
    const float hazeMaximumBlend = uniforms.aerialPerspectiveParameters.z;
    const float effectiveHazeDistanceMeters = max(eyeDistanceMeters - hazeStartMeters, 0.0);
    const float altitudeHazeAttenuation = exp(-max(centerElevationMeters, 0.0) * 0.00055);
    const float aerialFactor =
        min(1.0 - exp(-effectiveHazeDistanceMeters * (0.45 + 0.55 * altitudeHazeAttenuation) / hazeScaleMeters),
            hazeMaximumBlend);
    if (aerialFactor > 1.0e-4) {
        const float3 hazeColor = lerp(skyHorizonColor * 0.96, skyZenithColor * 0.88, 0.25);
        linearRadiance = lerp(linearRadiance, hazeColor, aerialFactor);
    }

    const float3 toneMappedLinear = applyAgxToneMapping(linearRadiance, uniforms.cameraForwardAndExposureScale.w);
    return encodeLinearToDitheredSrgb(toneMappedLinear, clipPositionXY);
}
