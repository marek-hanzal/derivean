// Shared Pass 2 translucent physical 3D refracting water surface shading body, shared cleanly between the shoreline
// discard entry point (PlanetWaterSurface.frag.slang) and the Early-Z / HSR-preserving interior entry point
// (PlanetWaterSurfaceInterior.frag.slang).
// References: Pope & Fry (1997); Morel & Prieur (1977); Gordon et al. (1988); Koepke (1984); Hillaire (2020)
// (docs/credits.md).
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/PlanetWaterPassUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceFaceCoordinates.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceVoxelGrid.slang"
#include "planet-surface/SurfaceWaterColumnLighting.slang"
#include "planet-surface/SurfaceWaterDirectLighting.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"
#include "world/SurfaceWaterWaveDetail.slang"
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

static const float3 koepkeBreakingWhitecapFoamAlbedoRgb = float3(0.53, 0.56, 0.58);

float4 shadePlanetWaterSurfaceFragment(PlanetWaterSurfaceVertexOutput input, float waterPresenceWeight) {
    const float verticalWallWeight = saturate(input.waterVoxelParameters.z);
    const float breakingWhitecapFoamFraction = saturate(input.waterAttributes.x);
    const float shorelineContactOcclusion = saturate(input.waterAttributes.z);
    const float opticalDepthHintMeters = max(input.waterAttributes.w, 0.0);
    const float localWaveExposure = saturate(input.waterVoxelParameters.x);
    const float voxelDetailWeight = saturate(input.waterVoxelParameters.y);
    const float3 radialUpUnit = normalize(input.planetCenteredPosition);
    const float3 baseSurfaceNormalUnit = normalize(input.surfaceNormalChart);
    const float3 volumeLightingNormalUnit = normalize(lerp(baseSurfaceNormalUnit, radialUpUnit, verticalWallWeight));
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float eyeDistanceMeters = max(length(input.surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / eyeDistanceMeters;
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;

    const WaterIncidentLightingState lighting = evaluateWaterIncidentLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms, input.planetCenteredPosition,
        surfacePointMeters, input.surfaceCoordinatesMeters.xz, input.surfaceCoordinatesMeters.y, radialUpUnit,
        volumeLightingNormalUnit, planetRadiusMeters
    );
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance
    );

    float unresolvedWaveSlopeVariance = 0.0015;
    float3 waterNormalUnit = baseSurfaceNormalUnit;
    if (localWaveExposure > 1.0e-4 && uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.w > 0.5) {
        waterNormalUnit = evaluateOceanWaveSurfaceNormalAndVariance(
            oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, uniforms.oceanWaveField, baseSurfaceNormalUnit,
            radialUpUnit, viewDirectionUnit, input.surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz,
            eyeDistanceMeters, planetRadiusMeters, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz,
            unresolvedWaveSlopeVariance, localWaveExposure
        );
    }
    const float metersPerVoxelCell = 1.0 / max(float(uniforms.surfaceGrid.z), 1.0);
    applySubVoxelAtmosphericMicroCapillaryWavelets(
        uniforms.surfaceGrid.xy, input.surfaceCoordinatesMeters.xz, metersPerVoxelCell,
        uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.x, eyeDistanceMeters,
        atmospherePressureScale, shorelineContactOcclusion, radialUpUnit, viewDirectionUnit,
        waterNormalUnit, unresolvedWaveSlopeVariance
    );
    const float waterEffectiveRoughness =
        evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);

    const float contactAmbientVisibility = 1.0 - 0.65 * shorelineContactOcclusion;
    const float effectiveSkyDomeOcclusionFactor = lighting.skyDomeOcclusionFactor * contactAmbientVisibility;

    const float3 lunarLightTintRgb = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale
    );
    WaterEnvironmentDome waterEnvironmentDome;
    waterEnvironmentDome.skyDomeReflectionRadianceRgb = evaluateWaterReflectedSkyRadiance(
        surfacePointMeters, waterNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        uniforms.solarIrradianceAndLightingOptions.x, lighting.solarEclipseVisibility, lighting.solarHorizonFraction,
        lighting.directSunTransmittanceRgb, uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale,
        lunarLightTintRgb, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, effectiveSkyDomeOcclusionFactor, uniforms.atmosphericOptics, daylightEnabled,
        lighting.directMoonTransmittanceRgb
    );
    waterEnvironmentDome.skyDomeDiffuseIrradianceRgb =
        lighting.diffuseSkyAndBounceIrradianceRgb * contactAmbientVisibility;
    waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb = float3(0.0, 0.0, 0.0);

    const WaterColumnDirectLightingState columnLighting = evaluateWaterColumnDirectLighting(
        lighting, flashlightSample, waterEnvironmentDome.skyDomeDiffuseIrradianceRgb, waterNormalUnit, radialUpUnit,
        viewDirectionUnit, waterEffectiveRoughness, verticalWallWeight, daylightEnabled
    );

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
        airTransmittance, airInscatter, uniforms.cascadeAnchorSurfacePointAndReserved.w
    );

    const WaterRefractionResult refractionResult = evaluateWaterRefractionAndVolumeRadiance(
        opaqueSceneColorTexture, opaqueDepthTexture, uniforms.viewProjection,
        waterPassUniforms.viewportOriginAndInverseDepthSize, waterPassUniforms.waterGeometryOffsets.yz,
        waterPassUniforms.projectionNearFarAndOutputFlags, normalize(waterPassUniforms.cameraLookChartAndReserved.xyz),
        input.clipPosition.xy, input.surfaceOffsetFromEyeMeters, waterNormalUnit, radialUpUnit, viewDirectionUnit,
        opticalDepthHintMeters, waterPresenceWeight, airTransmittance, airInscatter, uniforms.cameraExposureScale,
        columnLighting.totalSubsurfaceIrradianceRgb, columnLighting.surfaceEntryTransmission,
        columnLighting.effectiveRefractedLightCosine, columnLighting.flashlightDominanceWeight
    );

    const float fresnelView =
        evaluateWaterRoughFresnelReflectance(dot(waterNormalUnit, viewDirectionUnit), waterEffectiveRoughness);
    const float underwaterContactCreviceScale = lerp(1.0, contactAmbientVisibility, 0.50);
    float3 cleanWaterRadianceRgb =
        (1.0 - fresnelView) * refractionResult.underwaterWaterLeavingRadianceRgb * underwaterContactCreviceScale +
        fresnelView * (waterEnvironmentDome.skyDomeReflectionRadianceRgb +
                       waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb) +
        columnLighting.directSpecularRadianceRgb;

    float3 waterSurfacePreFogRadianceRgb = cleanWaterRadianceRgb;
    if (breakingWhitecapFoamFraction > 0.0) {
        const float3 breakingFoamRadianceRgb =
            koepkeBreakingWhitecapFoamAlbedoRgb * columnLighting.airIncidentIrradianceRgb;
        waterSurfacePreFogRadianceRgb =
            lerp(cleanWaterRadianceRgb, breakingFoamRadianceRgb, breakingWhitecapFoamFraction);
    }
    if (waterPresenceWeight < 1.0 && waterPassUniforms.projectionNearFarAndOutputFlags.w > 0.5) {
        waterSurfacePreFogRadianceRgb =
            lerp(refractionResult.unrefractedSeabedLinearRadianceRgb, waterSurfacePreFogRadianceRgb, waterPresenceWeight);
    }

    const float3 waterSceneRadianceRgb = waterSurfacePreFogRadianceRgb * airTransmittance + airInscatter;
    float voxelGridDarkeningWeight = 0.0;
    if (uniforms.voxelGridVisible != 0u && voxelDetailWeight > 0.001) {
        const float3 voxelCoordinates = input.surfaceCoordinatesMeters * float(uniforms.surfaceGrid.z);
        const float2 faceCoordinates = readSurfaceFaceCoordinates(voxelCoordinates, input.waterFaceAxis);
        voxelGridDarkeningWeight = voxelDetailWeight * evaluateSurfaceVoxelGrid(faceCoordinates) * 0.35;
    }
    return resolveSurfaceDisplayOutput(
        waterSceneRadianceRgb, 1.0, uniforms.cameraExposureScale,
        waterPassUniforms.projectionNearFarAndOutputFlags.z > 0.5, voxelGridDarkeningWeight
    );
}
