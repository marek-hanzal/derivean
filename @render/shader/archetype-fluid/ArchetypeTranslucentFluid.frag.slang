// Per-tile Pass 2 translucent FluidChannel fragment shader evaluating JONSWAP wave normals, Fresnel sky/sun
// reflection, Beer-Lambert depth absorption from vertex opticalAbsorptionRgb, half-resolution opaque color/depth
// refraction for real seabed visibility and shoreline fade, and continuous floating sea-ice blending.
// References: Pope & Fry (1997); Hasselmann et al. (1973); Cox & Munk (1954); Morel & Prieur (1977); Hillaire (2020).
#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/CloudShadows.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"
#include "world/SurfaceWaterWaveDetail.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms : register(b1, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b2, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
#endif

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D oceanWaveSwellFieldTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D oceanWaveChopFieldTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D opaqueSceneColorTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2D opaqueDepthTexture : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t9, space2) : register(s9, space2);
[[vk::binding(10, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t10, space2) : register(s10, space2);
[[vk::binding(11, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t11, space2) : register(s11, space2);

float evaluateTranslucentFluidClipmapShadow(
    PlanetSurfaceUniforms surfaceUniforms, float2 chartPositionMeters, float elevationMeters, float3 radialUpUnit,
    float3 lightDirectionUnit, float planetRadiusMeters, float lightAngularRadiusRadians, float clipmapOuterFadeWeight,
    int baseClipmapRingIndex, float atmospherePressureScale
) {
    float shadowVisibility = evaluateSurfaceHorizonShadow(
        surfaceUniforms.surfaceClipmap, chartPositionMeters, elevationMeters, radialUpUnit, lightDirectionUnit,
        planetRadiusMeters, lightAngularRadiusRadians, clipmapOuterFadeWeight, baseClipmapRingIndex, 12, 0.0);
    if (atmospherePressureScale > 0.0) {
        shadowVisibility *= evaluateSurfaceChartCloudShadow(
            radialUpUnit, lightDirectionUnit, surfaceUniforms.chartEastWorldAndReserved.xyz,
            surfaceUniforms.chartUpWorldAndReserved.xyz, surfaceUniforms.chartSouthWorldAndReserved.xyz,
            planetRadiusMeters, elevationMeters, surfaceUniforms.atmosphericOptics);
    }
    return shadowVisibility;
}

[shader("fragment")]
float4 fragmentMain(ArchetypeFluidVertexOutput input) : SV_Target {
    const float fluidPresence = saturate(input.opticalAbsorptionAndPresence.w);
    if (fluidPresence < 0.01) {
        discard;
    }

    const float fluidDepthHintMeters = max(input.fluidStateChannels.x, 0.0);
    const float iceCoverFraction = saturate(input.fluidStateChannels.w);
    const float3 vertexAbsorptionRgb = input.opticalAbsorptionAndPresence.xyz;
    const float hasVertexAbsorption =
        (vertexAbsorptionRgb.x + vertexAbsorptionRgb.y + vertexAbsorptionRgb.z) > 1.0e-5 ? 1.0 : 0.0;
    const float3 absorptionCoefficientPerMeter = lerp(popeFryAbsorptionPerMeter, vertexAbsorptionRgb, hasVertexAbsorption);

    const float3 radialUpUnit = normalize(input.planetCenteredPosition);
    const float3 baseNormalUnit = normalize(input.worldCurvedNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float3 surfacePointChartMeters = input.surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz;
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float fluidElevationMeters = input.materialCoordinatesMeters.y;
    const float eyeDistanceMeters = max(length(input.surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / eyeDistanceMeters;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, input.planetCenteredPosition, radialUpUnit);
    const float3 sunDirectionUnit = solarContext.sunDirectionUnit;
    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;

    float directSolarVisibility = solarContext.horizonFraction * solarContext.solarEclipseVisibility;
    if (directSolarVisibility > 0.0) {
        directSolarVisibility *= evaluateTranslucentFluidClipmapShadow(
            uniforms, chartPositionMeters, fluidElevationMeters, radialUpUnit, sunDirectionUnit, planetRadiusMeters,
            uniforms.localObserverAndSolarRadiusRadians.w, clipmapOuterFadeWeight, baseClipmapRingIndex, atmospherePressureScale);
    }
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 directMoonTransmittanceRgb = float3(-1.0, -1.0, -1.0);
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    const float3 lunarLightTintRgb =
        evaluateSurfaceLunarLightTintRgb(uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        float directMoonVisibility = smoothstep(-0.02, 0.04, dot(radialUpUnit, moonDirectionUnit));
        if (directMoonVisibility > 0.0 && directSolarVisibility * saturate(dot(radialUpUnit, sunDirectionUnit)) < 0.05) {
            directMoonVisibility *= evaluateTranslucentFluidClipmapShadow(
                uniforms, chartPositionMeters, fluidElevationMeters, radialUpUnit, moonDirectionUnit,
                planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex, atmospherePressureScale);
        }
        directMoonIrradianceOverPi = evaluateSurfaceDirectMoonIrradianceOverPiWithLookup(
            atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, moonDirectionUnit,
            planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
            uniforms.atmosphericOptics, lunarLightTintRgb, directMoonVisibility, lunarIrradianceScale,
            directMoonTransmittanceRgb);
        if (directMoonVisibility <= 0.0) {
            directMoonTransmittanceRgb = float3(-1.0, -1.0, -1.0);
        }
    }

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradianceRgb = float3(0.0, 0.0, 0.0);
    if (clipmapOuterFadeWeight > 0.0) {
        samplePreintegratedTerrainOcclusionAndBounce(
            uniforms.surfaceClipmap, chartPositionMeters, radialUpUnit, baseNormalUnit, clipmapOuterFadeWeight,
            baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradianceRgb);
    }

    const float skyDomeOcclusionFactor = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationFactor =
        smoothstep(-0.14, 0.22, dot(radialUpUnit, sunDirectionUnit)) * solarContext.solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float baseAmbient = (0.020 + 0.016 * (0.5 + 0.5 * dot(baseNormalUnit, radialUpUnit))) *
                              skyDomeOcclusionFactor * lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float airlessSky = 0.020 * (1.0 - atmosphericPresence) * solarContext.horizonFraction *
                             uniforms.solarIrradianceAndLightingOptions.x * skyDomeOcclusionFactor;

    float3 directSunTransmittanceRgb = float3(1.0, 1.0, 1.0);
    float3 skyDomeBoostRgb = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, baseNormalUnit,
        sunDirectionUnit, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, terrainSkyVisibility * terrainSkyVisibility, skyDomeOcclusionFactor,
        uniforms.atmosphericOptics, directSunTransmittanceRgb, skyDomeBoostRgb);

    const float3 directSolarIrradianceOverPi = directSunTransmittanceRgb *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    const float3 diffuseSkyAndBounceIrradiance = float3(baseAmbient + airlessSky) + skyDomeBoostRgb + unifiedBounceIrradianceRgb;
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    // JONSWAP swell + chop + capillary wave normals damped continuously by shallow depth and surface ice cover.
    const float localWaveExposure = smoothstep(0.05, 1.25, fluidDepthHintMeters) * (1.0 - 0.85 * iceCoverFraction);
    float unresolvedWaveSlopeVariance = 0.0015;
    float3 fluidNormalUnit = baseNormalUnit;
    if (localWaveExposure > 1.0e-4 && uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5) {
        fluidNormalUnit = evaluateOceanWaveSurfaceNormalAndVariance(
            oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, uniforms.oceanWaveField, baseNormalUnit,
            radialUpUnit, viewDirectionUnit, surfacePointChartMeters, eyeDistanceMeters, planetRadiusMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, unresolvedWaveSlopeVariance, localWaveExposure);
    }
    const float effectiveRoughness = evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);
    WaterSurfaceLightAccumulator directLights = makeEmptyWaterSurfaceLightAccumulator();
    accumulateWaterDirectionalLight(directLights, makeWaterDirectionalLight(sunDirectionUnit, directSolarIrradianceOverPi, 0.0), fluidNormalUnit, viewDirectionUnit, effectiveRoughness);
    accumulateWaterDirectionalLight(directLights, makeWaterDirectionalLight(moonDirectionUnit, directMoonIrradianceOverPi, 0.0), fluidNormalUnit, viewDirectionUnit, effectiveRoughness);
    if (flashlightSample.valid > 0.0) {
        accumulateWaterDirectionalLight(directLights, makeWaterDirectionalLight(flashlightSample.directionToLightUnit, flashlightSample.incidentIrradianceRgb, 0.06), fluidNormalUnit, viewDirectionUnit, effectiveRoughness);
    }

    const float3 totalSubsurfaceIrradiance = diffuseSkyAndBounceIrradiance + directLights.transmittedSubsurfaceIrradianceRgb;
    const float3 skyReflectionRadiance = evaluateWaterReflectedSkyRadiance(
        surfacePointMeters, fluidNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
        uniforms.solarIrradianceAndLightingOptions.x, solarContext.solarEclipseVisibility,
        solarContext.horizonFraction, directSunTransmittanceRgb, uniforms.localMoonDirectionAndIrradianceScale.xyz,
        lunarIrradianceScale, lunarLightTintRgb, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, skyDomeOcclusionFactor, uniforms.atmosphericOptics, directMoonTransmittanceRgb);

    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    float3 airInscatter = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, surfacePointMeters,
        input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, uniforms.chartEastWorldAndReserved.xyz,
        uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy,
        airTransmittance, airInscatter, uniforms.cascadeAnchorSurfacePointAndReserved.w);

    const float effectiveRefractedCosine =
        evaluateWaterSnellRefractedLightCosine(max(dot(sunDirectionUnit, radialUpUnit), 0.15));
    const float3 cameraLookUnit = normalize(passUniforms.cameraLookChartAndReserved.xyz);
    const WaterRefractionResult refraction = evaluateWaterRefractionAndVolumeRadiance(
        opaqueSceneColorTexture, opaqueDepthTexture, uniforms.viewProjection,
        passUniforms.viewportOriginAndInverseDepthSize, passUniforms.viewportSizeAndOffsets.yz,
        passUniforms.projectionNearFarAndOutputFlags, cameraLookUnit, input.clipPosition.xy,
        input.surfaceOffsetFromEyeMeters, fluidNormalUnit, radialUpUnit, viewDirectionUnit, fluidDepthHintMeters,
        fluidPresence, airTransmittance, airInscatter, uniforms.cameraExposureScale, totalSubsurfaceIrradiance,
        0.92, effectiveRefractedCosine, 0.0, 0.0);

    // Preserve 100% crisp Snell refraction on standard water while applying exact Beer-Lambert spectral modulation
    // whenever vertex opticalAbsorptionRgb departs from the default Pope & Fry spectrum.
    const float resolvedDepthMeters = max(refraction.submergedDepthMeters, fluidDepthHintMeters);
    const float customSpectrumWeight =
        hasVertexAbsorption * smoothstep(1.0e-3, 1.5e-2, length(absorptionCoefficientPerMeter - popeFryAbsorptionPerMeter));
    float3 dataDrivenUnderwaterRadiance = refraction.underwaterWaterLeavingRadianceRgb;
    if (customSpectrumWeight > 1.0e-3) {
        const float3 customDepthTransmittance = exp(-absorptionCoefficientPerMeter * min(2.0 * resolvedDepthMeters, 2.0e4));
        const float3 volumeScatterAlbedo = lerp(
            shallowShelfVolumeScatterAlbedoRgb, deepOceanVolumeScatterAlbedoRgb, 1.0 - exp(-resolvedDepthMeters / 35.0));
        const float3 customRadiativeColumn =
            customDepthTransmittance * refraction.unrefractedSeabedLinearRadianceRgb * 0.92 +
            (float3(1.0, 1.0, 1.0) - customDepthTransmittance) * (volumeScatterAlbedo * totalSubsurfaceIrradiance);
        dataDrivenUnderwaterRadiance = lerp(dataDrivenUnderwaterRadiance, customRadiativeColumn, customSpectrumWeight);
    }

    const float fresnelView = evaluateWaterRoughFresnelReflectance(dot(fluidNormalUnit, viewDirectionUnit), effectiveRoughness);
    float3 preFogRadiance = (1.0 - fresnelView) * dataDrivenUnderwaterRadiance +
                            fresnelView * skyReflectionRadiance + directLights.directSpecularRadianceRgb;

    // Continuous brash/pancake surface ice blending where surfaceIceCoverFraction > 0.
    if (iceCoverFraction > 1.0e-3) {
        const float3 iceAlbedoRgb = float3(0.74, 0.80, 0.86);
        const float3 iceRadianceRgb = evaluateDielectricSolidSurfaceRadiance(
            iceAlbedoRgb, baseNormalUnit, baseNormalUnit, viewDirectionUnit, float4(0.28, 0.0, 0.0, iceCoverFraction),
            0.0, 0.0, diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit,
            directMoonIrradianceOverPi, flashlightSample, 1.0, 1.0, 1.0, true, 0.0);
        preFogRadiance = lerp(preFogRadiance, iceRadianceRgb, smoothstep(0.02, 0.92, iceCoverFraction));
    }

    const float shorelineDepthFade = saturate(fluidPresence * smoothstep(0.0, 0.14, max(resolvedDepthMeters, 0.02)));
    if (shorelineDepthFade < 0.999 && passUniforms.projectionNearFarAndOutputFlags.w > 0.5) {
        preFogRadiance = lerp(refraction.unrefractedSeabedLinearRadianceRgb, preFogRadiance, shorelineDepthFade);
    }

    const float3 finalSceneRadiance = preFogRadiance * airTransmittance + airInscatter;
    return resolveSurfaceDisplayOutput(
        finalSceneRadiance, 1.0, uniforms.cameraExposureScale, passUniforms.projectionNearFarAndOutputFlags.z > 0.5);
}
