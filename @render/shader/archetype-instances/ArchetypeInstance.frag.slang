#include "archetype-instances/ArchetypeInstanceCommon.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms : register(b2, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms;
#endif

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray cascadeShadowDepthArray : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D screenSpaceAmbientOcclusionTexture : register(t9, space2) : register(s9, space2);

// Untextured PBR dielectric shading for hardware-instanced procedural 3D micro-clutter (categories 1U..6U):
// combines 4-cascade shadows, clipmap sky/GI bounce, GTAO, band-limited 3D procedural grain, soft foliage velvet
// and translucent backlit scatter on category 6U blades, Planck blackbody thermal emission, and froxel aerial
// perspective (Hillaire 2020) matching VolumetricTerrain.frag.slang.
[shader("fragment")]
float4 fragmentMain(ArchetypeInstanceVertexOutput input, bool isFrontFace : SV_IsFrontFace) : SV_Target {
    // Keep screen-space derivatives strictly in uniform control flow before any conditional shading branches.
    const float3 localDerivativeX = ddx(input.localObjectPositionMeters);
    const float3 localDerivativeY = ddy(input.localObjectPositionMeters);
    const float objectFootprintMeters = max(length(localDerivativeX), length(localDerivativeY));

    const bool isVegetationTuft = input.categoryCode == 6u;
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float3 radialUp = normalize(surfacePointMeters);
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    float3 surfaceNormal = normalize(input.worldCurvedNormal);
    if (isVegetationTuft && !isFrontFace) {
        surfaceNormal = -surfaceNormal;
    }

    const float2 chartPositionMeters = input.chartPositionMeters;
    const float surfaceElevationMeters = input.thermalHeightAndOcclusion.w;
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float horizonShadowStartDistanceMeters = cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 ? 24.0 : 0.0;

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, planetCenteredPosition, radialUp);
    const float3 sunDirection = solarContext.sunDirectionUnit;
    const float horizonFraction = solarContext.horizonFraction;
    const float solarEclipseVisibility = solarContext.solarEclipseVisibility;

    const float rawSolarFacing = dot(surfaceNormal, sunDirection);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || isVegetationTuft)) {
        directSolarVisibility *= evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, surfaceElevationMeters,
            surfaceElevationMeters, radialUp, input.surfaceOffsetFromEyeMeters,
            isVegetationTuft ? radialUp : surfaceNormal, sunDirection, input.clipPosition.xy, planetRadiusMeters,
            uniforms.localObserverAndSolarRadiusRadians.w, clipmapOuterFadeWeight, baseClipmapRingIndex,
            horizonShadowStartDistanceMeters, 1.0, atmospherePressureScale);
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);

    const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 unusedDirectMoonTransmittance = float3(-1.0, -1.0, -1.0);
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, cascadeShadowDepthArray, cascadeShadowUniforms,
        uniforms, surfacePointMeters, chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUp,
        input.surfaceOffsetFromEyeMeters, surfaceNormal, input.clipPosition.xy, planetRadiusMeters,
        clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, atmospherePressureScale, 1.0,
        0.0, sunlight, directLunarLightTint, moonDirectionUnit, unusedDirectMoonTransmittance);

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(
        uniforms.surfaceClipmap, chartPositionMeters, radialUp, surfaceNormal, clipmapOuterFadeWeight,
        baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float effectiveAmbientOcclusion = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float baseAmbientIrradiance = (0.020 + 0.016 * upwardFacing) * effectiveAmbientOcclusion *
        lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
        effectiveAmbientOcclusion;
    const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, surfaceNormal,
        sunDirection, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, effectiveAmbientOcclusion, uniforms.atmosphericOptics,
        directSunTransmittance, atmosphericSkyDomeBoost);
    const float3 diffuseSkyAndBounceIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);

    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    // Band-limited object-space procedural micro-grain and per-instance tonal variation (zero external textures).
    const uint seedBits = input.deterministicSeed;
    const uint3 seedBaseCell =
        uint3((seedBits * 2654435761u) & 0x00FFFFFFu,
              ((seedBits ^ 0x9E3779B9u) * 2246822519u) & 0x00FFFFFFu,
              ((seedBits ^ 0x85EBCA6Bu) * 3266489917u) & 0x00FFFFFFu) +
        uint3(0x20000000u, 0x20000000u, 0x20000000u);
    const float instanceToneShift = evaluateInstanceHashUnitFloat(seedBits, 0x45D9F3Bu) * 2.0 - 1.0;
    const float vertexHeightFraction = saturate(input.thermalHeightAndOcclusion.y);
    const float localVertexOcclusion = saturate(input.thermalHeightAndOcclusion.z);

    float3 resolvedAlbedoRgb = max(input.linearAlbedoAndRoughness.xyz, float3(0.0, 0.0, 0.0));
    float resolvedRoughness = clamp(input.linearAlbedoAndRoughness.w, 0.08, 0.98);
    float cavityAmbientOcclusion = 1.0;
    float vegetationVelvetWeight = 0.0;
    float3 translucentBackscatterRadiance = float3(0.0, 0.0, 0.0);

    if (isVegetationTuft) {
        // Root-to-tip tonal gradient and subtle translucent backlit scatter across thin 3D grass blades.
        const float heightTintScale = lerp(0.66, 1.14, vertexHeightFraction);
        const float warmTipShift = 1.0 + 0.06 * instanceToneShift;
        resolvedAlbedoRgb = saturate(resolvedAlbedoRgb * heightTintScale * float3(warmTipShift, 1.0, 1.0 / warmTipShift));
        resolvedRoughness = clamp(lerp(resolvedRoughness, 0.72, 0.35), 0.38, 0.95);
        cavityAmbientOcclusion = lerp(0.55, 1.0, vertexHeightFraction);
        vegetationVelvetWeight = 0.85;
        const float backlightAlignment = saturate(dot(viewDirectionUnit, -sunDirection));
        const float backlightLobe = backlightAlignment * backlightAlignment * backlightAlignment;
        translucentBackscatterRadiance =
            directSolarIrradianceOverPi * resolvedAlbedoRgb * (0.24 * backlightLobe * (0.35 + 0.65 * vertexHeightFraction));
    } else {
        const float coarseGrainWeight = 1.0 - smoothstep(0.08, 0.28, objectFootprintMeters);
        const float fineGrainWeight = 1.0 - smoothstep(0.015, 0.065, objectFootprintMeters);
        const float coarseGrain = coarseGrainWeight > 1.0e-3
            ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell, input.localObjectPositionMeters * 5.0)
            : 0.0;
        const float fineGrain = fineGrainWeight > 1.0e-3
            ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell + uint3(193u, 389u, 613u),
                                                       input.localObjectPositionMeters * 20.0)
            : 0.0;
        const float combinedGrain = 0.58 * coarseGrain * coarseGrainWeight + 0.42 * fineGrain * fineGrainWeight;
        const float albedoMultiplier = clamp(1.0 + 0.16 * combinedGrain + 0.07 * instanceToneShift, 0.76, 1.24);
        resolvedAlbedoRgb = saturate(resolvedAlbedoRgb * albedoMultiplier);
        resolvedRoughness = clamp(resolvedRoughness - 0.10 * combinedGrain, 0.12, 0.98);
        cavityAmbientOcclusion = clamp(0.86 + 0.14 * combinedGrain, 0.68, 1.0);
    }

    const float screenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, input.clipPosition.xy);
    const float effectiveScreenOcclusion =
        isVegetationTuft ? lerp(1.0, screenSpaceOcclusion, 0.45) : screenSpaceOcclusion;
    const float combinedIndirectOcclusion =
        saturate(localVertexOcclusion * cavityAmbientOcclusion * effectiveScreenOcclusion);

    const float4 opticalChannels = float4(resolvedRoughness, 0.0, isVegetationTuft ? 0.0 : 0.75, 0.0);
    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedoRgb, surfaceNormal, surfaceNormal, viewDirectionUnit, opticalChannels, 0.0, 0.0,
        diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, cavityAmbientOcclusion, combinedIndirectOcclusion, 1.0, true,
        vegetationVelvetWeight);
    reflectedRadiance += translucentBackscatterRadiance;

    // Physical conductive-base to radiative-top thermal gradient on incandescent chilled crust blocks.
    float emissionTemperatureKelvin = input.thermalHeightAndOcclusion.x;
    if (emissionTemperatureKelvin > 750.0) {
        emissionTemperatureKelvin *= lerp(1.0, 0.78, vertexHeightFraction);
    }

    return finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        emissionTemperatureKelvin, surfacePointMeters, input.surfaceOffsetFromEyeMeters, input.clipPosition.xy,
        planetRadiusMeters, atmospherePressureScale);
}
