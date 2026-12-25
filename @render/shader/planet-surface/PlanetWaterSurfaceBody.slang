// Shared Pass 2 translucent physical 3D refracting water surface shading body, shared cleanly between the shoreline
// discard entry point (PlanetWaterSurface.frag.slang) and the Early-Z / HSR-preserving interior entry point
// (PlanetWaterSurfaceInterior.frag.slang).
// References: Pope & Fry (1997); Morel & Prieur (1977); Gordon et al. (1988); Koepke (1984); Vlachos (2010);
// Booij, Ris & Holthuijsen (1999); Holthuijsen (2007); Hillaire (2020) (docs/credits.md).
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/PlanetWaterPassUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceFarFieldWaterWave.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceWaterColumnLighting.slang"
#include "planet-surface/SurfaceWaterDirectLighting.slang"
#include "planet-surface/SurfaceWaterFlowFoam.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<PlanetWaterPassUniforms> waterPassUniforms : register(b1, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b2, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<PlanetWaterPassUniforms> waterPassUniforms;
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

float4 shadePlanetWaterSurfaceFragment(PlanetWaterSurfaceVertexOutput input, float waterPresenceWeight) {
    const float breakingWhitecapFoamFraction = saturate(input.waterAttributes.x);
    const float shorelineContactOcclusion = saturate(input.waterAttributes.z);
    const float opticalDepthHintMeters = max(input.waterAttributes.w, 0.0);
    const float rawLocalWaveExposure = saturate(input.localWaveExposureAndVelocityChart.x);
    const float2 waterVelocityChartMetersPerSecond = input.localWaveExposureAndVelocityChart.yz;
    const float3 radialUpUnit = normalize(input.planetCenteredPosition);
    const float3 baseSurfaceNormalUnit = normalize(input.surfaceNormalChart);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float3 surfacePointChartMeters = input.surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz;
    const float eyeDistanceMeters = max(length(input.surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / eyeDistanceMeters;
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;

    const WaterIncidentLightingState lighting = evaluateWaterIncidentLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms, input.planetCenteredPosition,
        surfacePointMeters, input.surfaceCoordinatesMeters.xz, input.surfaceCoordinatesMeters.y, radialUpUnit,
        baseSurfaceNormalUnit, planetRadiusMeters);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    float2 dominantWindChartUnit = float2(1.0, 0.0);
    const float localWaveExposure = resolveClipmapShelteredWaterWaveExposure(
        uniforms, surfacePointChartMeters, input.surfaceCoordinatesMeters.xz, input.surfaceCoordinatesMeters.y,
        planetRadiusMeters, rawLocalWaveExposure, dominantWindChartUnit);
    const float significantWaveHeightMeters = uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y;

    float unresolvedWaveSlopeVariance = 0.0015;
    float3 waterNormalUnit = baseSurfaceNormalUnit;
    if (localWaveExposure > 1.0e-4 && uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5) {
        waterNormalUnit = evaluateOceanWaveSurfaceNormalAndVariance(
            oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, uniforms.oceanWaveField, baseSurfaceNormalUnit,
            radialUpUnit, viewDirectionUnit, surfacePointChartMeters, eyeDistanceMeters, planetRadiusMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, unresolvedWaveSlopeVariance, localWaveExposure);
    }
    const float2 observerDeltaChartMeters = input.surfaceCoordinatesMeters.xz -
        float2(uniforms.chartEastWorldAndReserved.w, uniforms.chartSouthWorldAndReserved.w);
    const float radialHandoffDistanceMeters = uniforms.reservedOutputPaddingZero > 0.5
        ? length(float3(observerDeltaChartMeters.x, max(uniforms.chartUpWorldAndReserved.w, 0.0),
                        observerDeltaChartMeters.y))
        : eyeDistanceMeters;
    const float passTwoToPassOneHandoff = smoothstep(180.0, 276.0, radialHandoffDistanceMeters);
    const float effectiveShorelineContactOcclusion = shorelineContactOcclusion * (1.0 - passTwoToPassOneHandoff);
    const float contactAmbientVisibility = 1.0 - 0.65 * effectiveShorelineContactOcclusion;
    const float effectiveSkyDomeOcclusionFactor = lighting.skyDomeOcclusionFactor * contactAmbientVisibility;

    const float metersPerVoxelCell = 1.0 / max(float(uniforms.surfaceGrid.z), 1.0);
    applySubVoxelAtmosphericMicroCapillaryWavelets(
        uniforms.surfaceGrid.xy, input.surfaceCoordinatesMeters.xz, metersPerVoxelCell,
        uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.x, eyeDistanceMeters,
        atmospherePressureScale, effectiveShorelineContactOcclusion, localWaveExposure, significantWaveHeightMeters,
        dominantWindChartUnit, waterVelocityChartMetersPerSecond, radialUpUnit, viewDirectionUnit, waterNormalUnit,
        unresolvedWaveSlopeVariance);
    const float waterEffectiveRoughness =
        evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);

    const float3 lunarLightTintRgb = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    WaterEnvironmentDome waterEnvironmentDome;
    waterEnvironmentDome.skyDomeReflectionRadianceRgb = evaluateWaterReflectedSkyRadiance(
        surfacePointMeters, waterNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        uniforms.solarIrradianceAndLightingOptions.x, lighting.solarEclipseVisibility, lighting.solarHorizonFraction,
        lighting.directSunTransmittanceRgb, uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale,
        lunarLightTintRgb, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, effectiveSkyDomeOcclusionFactor, uniforms.atmosphericOptics, daylightEnabled,
        lighting.directMoonTransmittanceRgb);
    waterEnvironmentDome.skyDomeDiffuseIrradianceRgb =
        lighting.diffuseSkyAndBounceIrradianceRgb * contactAmbientVisibility;
    waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb = float3(0.0, 0.0, 0.0);

    const WaterColumnDirectLightingState columnLighting = evaluateWaterColumnDirectLighting(
        lighting, flashlightSample, waterEnvironmentDome.skyDomeDiffuseIrradianceRgb, waterNormalUnit, radialUpUnit,
        viewDirectionUnit, waterEffectiveRoughness, daylightEnabled);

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
        uniforms.regionalGeometry.y != 0u, daylightEnabled, uniforms.chartEastWorldAndReserved.xyz,
        uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy,
        airTransmittance, airInscatter, uniforms.cascadeAnchorSurfacePointAndReserved.w);

    const WaterRefractionResult refractionResult = evaluateWaterRefractionAndVolumeRadiance(
        opaqueSceneColorTexture, opaqueDepthTexture, uniforms.viewProjection,
        waterPassUniforms.viewportOriginAndInverseDepthSize, waterPassUniforms.waterGeometryOffsets.yz,
        waterPassUniforms.projectionNearFarAndOutputFlags, normalize(waterPassUniforms.cameraLookChartAndReserved.xyz),
        input.clipPosition.xy, input.surfaceOffsetFromEyeMeters, waterNormalUnit, radialUpUnit, viewDirectionUnit,
        opticalDepthHintMeters, waterPresenceWeight, airTransmittance, airInscatter, uniforms.cameraExposureScale,
        columnLighting.totalSubsurfaceIrradianceRgb, columnLighting.surfaceEntryTransmission,
        columnLighting.effectiveRefractedLightCosine, columnLighting.flashlightDominanceWeight, passTwoToPassOneHandoff);

    const float fresnelView =
        evaluateWaterRoughFresnelReflectance(dot(waterNormalUnit, viewDirectionUnit), waterEffectiveRoughness);
    const float underwaterContactCreviceScale = lerp(1.0, contactAmbientVisibility, 0.50);
    float3 cleanWaterRadianceRgb =
        (1.0 - fresnelView) * refractionResult.underwaterWaterLeavingRadianceRgb * underwaterContactCreviceScale +
        fresnelView * (waterEnvironmentDome.skyDomeReflectionRadianceRgb +
                       waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb) +
        columnLighting.directSpecularRadianceRgb;

    float3 waterSurfacePreFogRadianceRgb = cleanWaterRadianceRgb;
    const float totalFoamCoverage = evaluateFlowMappedBreakingFoamCoverage(
        breakingWhitecapFoamFraction, uniforms.surfaceGrid.xyz, input.surfaceCoordinatesMeters.xz, metersPerVoxelCell,
        eyeDistanceMeters, uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.x,
        waterVelocityChartMetersPerSecond);
    if (totalFoamCoverage > 1.0e-4) {
        const float waveNormalDirectionalModulation =
            daylightEnabled ? (0.72 + 0.28 * saturate(dot(waterNormalUnit, lighting.sunDirectionUnit))) : 0.85;
        waterSurfacePreFogRadianceRgb = lerp(
            cleanWaterRadianceRgb,
            koepkeBreakingWhitecapFoamAlbedoRgb * columnLighting.airIncidentIrradianceRgb *
                waveNormalDirectionalModulation,
            totalFoamCoverage);
    }
    if (waterPresenceWeight < 1.0 && waterPassUniforms.projectionNearFarAndOutputFlags.w > 0.5) {
        waterSurfacePreFogRadianceRgb =
            lerp(refractionResult.unrefractedSeabedLinearRadianceRgb, waterSurfacePreFogRadianceRgb, waterPresenceWeight);
    }

    const float3 waterSceneRadianceRgb = waterSurfacePreFogRadianceRgb * airTransmittance + airInscatter;
    return resolveSurfaceDisplayOutput(waterSceneRadianceRgb, 1.0, uniforms.cameraExposureScale,
                                       waterPassUniforms.projectionNearFarAndOutputFlags.z > 0.5);
}
