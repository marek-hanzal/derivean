// Per-tile opaque FluidChannel fragment shader evaluating molten silicate cooling crust + convective incandescent
// rifts and consolidated surface ice strictly from continuous vertex fluid state (zero per-material branches).
// References: Planck (1901); Hon et al. (1994); Solomatov (2000); Pollack, Toon & Khare (1973); Hillaire (2020).
#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "archetype-fluid/ArchetypeOpaqueFluidCrustShading.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "planet-surface/SurfaceFragmentUniformBindings.slang"

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray cascadeShadowDepthArray : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D screenSpaceAmbientOcclusionTexture : register(t9, space2) : register(s9, space2);

[shader("fragment")]
float4 fragmentMain(ArchetypeFluidVertexOutput input) : SV_Target {
    // Evaluate screen-space derivatives strictly in uniform control flow BEFORE conditional discard.
    const float3 materialDerivativeX = ddx(input.materialCoordinatesMeters);
    const float3 materialDerivativeY = ddy(input.materialCoordinatesMeters);
    const float fluidPresence = saturate(input.opticalAbsorptionAndPresence.w);
    if (fluidPresence < 0.01) {
        discard;
    }

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float3 radialUp = normalize(surfacePointMeters);
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    const float3 macroNormal = normalize(input.worldCurvedNormal);
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = input.materialCoordinatesMeters.y;
    const float eyeDistanceMeters = max(length(input.surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / eyeDistanceMeters;

    const float bulkTemperatureKelvin = max(input.fluidStateChannels.y, 1.0);
    const float meltFraction = saturate(input.fluidStateChannels.z);
    const float iceCoverFraction = saturate(input.fluidStateChannels.w);
    const float coolingCrustSkinFraction = saturate(input.crustVelocityAndBedElevation.x);
    const float meltWeight = smoothstep(0.01, 0.16, meltFraction);
    const float iceWeight = iceCoverFraction * (1.0 - meltWeight);

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, planetCenteredPosition, radialUp);
    const float3 sunDirection = solarContext.sunDirectionUnit;
    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float horizonShadowStartDistanceMeters = cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 ? 24.0 : 0.0;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

    float directSolarVisibility = solarContext.horizonFraction * solarContext.solarEclipseVisibility;
    if (directSolarVisibility > 0.0 && dot(macroNormal, sunDirection) > -0.06) {
        directSolarVisibility *= evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, surfaceElevationMeters,
            surfaceElevationMeters, radialUp, input.surfaceOffsetFromEyeMeters, macroNormal, sunDirection,
            input.clipPosition.xy, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, 1.0,
            atmospherePressureScale);
    }

    const float sunlight = directSolarVisibility * saturate(dot(macroNormal, sunDirection));
    const float3 directLunarLightTint =
        evaluateSurfaceLunarLightTintRgb(uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 unusedMoonTransmittance = float3(-1.0, -1.0, -1.0);
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, cascadeShadowDepthArray, cascadeShadowUniforms,
        uniforms, surfacePointMeters, chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUp,
        input.surfaceOffsetFromEyeMeters, macroNormal, input.clipPosition.xy, planetRadiusMeters,
        clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, atmospherePressureScale, 1.0,
        0.0, sunlight, directLunarLightTint, moonDirectionUnit, unusedMoonTransmittance);

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    if (clipmapOuterFadeWeight > 0.0) {
        samplePreintegratedTerrainOcclusionAndBounce(
            uniforms.surfaceClipmap, chartPositionMeters, radialUp, macroNormal, clipmapOuterFadeWeight,
            baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(macroNormal, radialUp);
    const float skyExposureFactor = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationWeight =
        smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarContext.solarEclipseVisibility;
    const float atmosphereBlendWeight = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float ambientFloorRadiance = (0.020 + 0.016 * upwardFacing) * skyExposureFactor *
        lerp(1.0, 0.22, atmosphereBlendWeight * solarElevationWeight);
    const float airlessSkyContribution =
        0.020 * (1.0 - atmosphereBlendWeight) * solarContext.horizonFraction *
        uniforms.solarIrradianceAndLightingOptions.x * skyExposureFactor;

    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 skyDomeIrradiance = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, macroNormal, sunDirection,
        planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationWeight, terrainSkyVisibility * terrainSkyVisibility, skyExposureFactor,
        uniforms.atmosphericOptics, directSunTransmittance, skyDomeIrradiance);

    const float3 diffuseSkyAndBounceIrradiance =
        float3(ambientFloorRadiance + airlessSkyContribution) + skyDomeIrradiance + unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);
    const float screenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, input.clipPosition.xy);

    const OpaqueFluidMicroReliefSample microRelief = evaluateProceduralOpaqueFluidMicroRelief(
        input.materialCoordinatesMeters, uniforms.surfaceGrid.xy, uniforms.surfaceGrid.z, eyeDistanceMeters);

    const float3 chilledSilicateAlbedo = float3(0.068, 0.064, 0.060);
    const float3 consolidatedIceAlbedo = float3(0.76, 0.82, 0.88);
    const float3 baseSurfaceAlbedo = lerp(chilledSilicateAlbedo, consolidatedIceAlbedo, iceWeight) *
        (1.0 + 0.32 * (microRelief.albedoModulation - 0.5));
    const float baseRoughness = lerp(lerp(0.42, 0.72, coolingCrustSkinFraction), 0.24, iceWeight);
    const float3 baseTangentTilt = microRelief.normalTiltChart - macroNormal * dot(microRelief.normalTiltChart, macroNormal);
    float3 baseShadingNormal = normalize(macroNormal + baseTangentTilt * lerp(0.55, 0.30, iceWeight));
    const float baseNormalDotView = dot(baseShadingNormal, viewDirectionUnit);
    if (baseNormalDotView < 0.03) {
        baseShadingNormal = normalize(baseShadingNormal + viewDirectionUnit * (0.03 - baseNormalDotView));
    }

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        baseSurfaceAlbedo, baseShadingNormal, macroNormal, viewDirectionUnit,
        float4(baseRoughness, 0.0, 1.0 - iceWeight, iceWeight), 0.0, microRelief.sparkleSignal * iceWeight,
        diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, microRelief.cavityOcclusion,
        saturate(microRelief.cavityOcclusion * screenSpaceOcclusion), 1.0, true, 0.0);
    float resolvedEmissionTemperatureKelvin = bulkTemperatureKelvin * meltWeight;

    const OpaqueFluidMoltenCrustResult moltenCrust = evaluateOpaqueFluidMoltenCrustShading(
        magmaCrustUniforms, meltWeight, bulkTemperatureKelvin, chilledSilicateAlbedo, input.materialCoordinatesMeters,
        materialDerivativeX, materialDerivativeY, macroNormal, radialUp, viewDirectionUnit, sunDirection,
        directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, diffuseSkyAndBounceIrradiance,
        flashlightSample, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
        uniforms.chartSouthWorldAndReserved.xyz, eyeDistanceMeters, screenSpaceOcclusion, microRelief);
    if (moltenCrust.activeBlendWeight > 1.0e-3) {
        reflectedRadiance = lerp(reflectedRadiance, moltenCrust.reflectedRadianceRgb, moltenCrust.activeBlendWeight);
        resolvedEmissionTemperatureKelvin =
            lerp(resolvedEmissionTemperatureKelvin, moltenCrust.resolvedTemperatureKelvin, moltenCrust.activeBlendWeight);
    }

    return finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        resolvedEmissionTemperatureKelvin, surfacePointMeters, input.surfaceOffsetFromEyeMeters, input.clipPosition.xy,
        planetRadiusMeters, atmospherePressureScale);
}
