#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/PlanetWaterPassUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceWaterDirectLighting.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"
#include "world/SurfaceWaterWaveDetail.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<PlanetWaterPassUniforms> waterPassUniforms : register(b1, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<PlanetWaterPassUniforms> waterPassUniforms;
#endif

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D oceanWaveSwellFieldTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D oceanWaveChopFieldTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D opaqueSceneColorTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2D opaqueDepthTexture : register(t8, space2) : register(s8, space2);

static const float3 koepkeBreakingWhitecapFoamAlbedoRgb = float3(0.53, 0.56, 0.58);
static const float3 relativeLuminanceWeightsRgb = float3(0.2126, 0.7152, 0.0722);

// Pass 2 dedicated translucent physical 3D refracting water surface: hardware Early-Z against Pass 1 solid cliffs
// and sea-ice floes, depth-safe 3D Snell refraction over Pass 1 seabed & submerged ice keels, zero-double-fog
// aerial perspective recovery, two-way Pope & Fry Beer-Lambert absorption, Morel & Prieur / Gordon volume
// backscatter, unified multi-light GGX/Fresnel optics, and Koepke (1984) breaking whitecap foam (docs/credits.md).
[shader("fragment")]
float4 fragmentMain(PlanetWaterSurfaceVertexOutput input) : SV_Target {
    const float waterPresenceWeight = saturate(input.waterAttributes.y);
    if (waterPresenceWeight < 0.01) {
        discard;
    }

    const float breakingWhitecapFoamFraction = saturate(input.waterAttributes.x);
    const float opticalDepthHintMeters = max(input.waterAttributes.w, 0.0);
    const float3 radialUpUnit = normalize(input.planetCenteredPosition);
    const float3 baseSurfaceNormalUnit = normalize(input.surfaceNormalChart);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float eyeDistanceMeters = max(length(input.surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / eyeDistanceMeters;
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;

    const WaterIncidentLightingState lighting = evaluateWaterIncidentLighting(
        uniforms, input.planetCenteredPosition, surfacePointMeters, input.surfaceCoordinatesMeters.xz,
        input.surfaceCoordinatesMeters.y, radialUpUnit, baseSurfaceNormalUnit, planetRadiusMeters
    );
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance
    );

    float unresolvedWaveSlopeVariance = 0.0015;
    const float3 waterNormalUnit = evaluateOceanWaveSurfaceNormalAndVariance(
        oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, uniforms.oceanWaveField, baseSurfaceNormalUnit,
        radialUpUnit, viewDirectionUnit, input.surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz,
        eyeDistanceMeters, planetRadiusMeters, uniforms.chartEastWorldAndReserved.xyz,
        uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, unresolvedWaveSlopeVariance
    );
    const float waterEffectiveRoughness =
        evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);

    WaterEnvironmentDome waterEnvironmentDome;
    waterEnvironmentDome.skyDomeReflectionRadianceRgb = evaluateWaterReflectedSkyRadiance(
        surfacePointMeters, waterNormalUnit, radialUpUnit, viewDirectionUnit, lighting.sunDirectionUnit,
        uniforms.solarIrradianceAndLightingOptions.x, lighting.solarEclipseVisibility, lighting.solarHorizonFraction,
        lighting.directSunTransmittanceRgb, uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale,
        waterLunarLightTintRgb, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, lighting.skyDomeOcclusionFactor, uniforms.atmosphericOptics, daylightEnabled
    );
    waterEnvironmentDome.skyDomeDiffuseIrradianceRgb = lighting.diffuseSkyAndBounceIrradianceRgb;
    waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb = float3(0.0, 0.0, 0.0);

    WaterSurfaceLightAccumulator waterLights = makeEmptyWaterSurfaceLightAccumulator();
    float sunSubsurfaceWeight = 0.0;
    float moonSubsurfaceWeight = 0.0;
    float flashlightSubsurfaceWeight = 0.0;
    float3 directMoonEffectiveIrradianceOverPiRgb = float3(0.0, 0.0, 0.0);
    if (daylightEnabled) {
        const float3 beforeSunIrradiance = waterLights.transmittedSubsurfaceIrradianceRgb;
        accumulateWaterDirectionalLight(
            waterLights, makeWaterDirectionalLight(lighting.sunDirectionUnit, lighting.directSolarIrradianceOverPiRgb, 0.0),
            waterNormalUnit, viewDirectionUnit, waterEffectiveRoughness
        );
        sunSubsurfaceWeight = dot(waterLights.transmittedSubsurfaceIrradianceRgb - beforeSunIrradiance,
                                  relativeLuminanceWeightsRgb);

        const float lunarOvercastTransmission = atmospherePressureScale > 0.0
            ? (1.0 - smoothstep(0.35, 0.85, saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w)))
            : 1.0;
        directMoonEffectiveIrradianceOverPiRgb = lighting.directMoonIrradianceOverPiRgb * lunarOvercastTransmission;
        const float3 beforeMoonIrradiance = waterLights.transmittedSubsurfaceIrradianceRgb;
        accumulateWaterDirectionalLight(
            waterLights,
            makeWaterDirectionalLight(lighting.moonDirectionUnit, directMoonEffectiveIrradianceOverPiRgb, 0.0),
            waterNormalUnit, viewDirectionUnit, waterEffectiveRoughness
        );
        moonSubsurfaceWeight = dot(waterLights.transmittedSubsurfaceIrradianceRgb - beforeMoonIrradiance,
                                   relativeLuminanceWeightsRgb);
    }
    if (flashlightSample.valid > 0.0) {
        const float3 beforeFlashlightIrradiance = waterLights.transmittedSubsurfaceIrradianceRgb;
        accumulateWaterDirectionalLight(
            waterLights,
            makeWaterDirectionalLight(flashlightSample.directionToLightUnit, flashlightSample.incidentIrradianceRgb,
                                      0.06),
            waterNormalUnit, viewDirectionUnit, waterEffectiveRoughness
        );
        flashlightSubsurfaceWeight = dot(waterLights.transmittedSubsurfaceIrradianceRgb - beforeFlashlightIrradiance,
                                         relativeLuminanceWeightsRgb);
    }

    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    float3 airInscatter = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericAndCloudAerialPerspective(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, surfacePointMeters,
        input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, daylightEnabled, uniforms.chartEastWorldAndReserved.xyz,
        uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy,
        airTransmittance, airInscatter
    );

    const float skySubsurfaceWeight = dot(lighting.diffuseSkyAndBounceIrradianceRgb, relativeLuminanceWeightsRgb);
    const float celestialWeightSum = sunSubsurfaceWeight + moonSubsurfaceWeight + skySubsurfaceWeight;
    const float effectiveRefractedLightCosine = celestialWeightSum > 1.0e-5
        ? ((sunSubsurfaceWeight * evaluateWaterSnellRefractedLightCosine(dot(lighting.sunDirectionUnit, radialUpUnit)) +
            moonSubsurfaceWeight * evaluateWaterSnellRefractedLightCosine(dot(lighting.moonDirectionUnit, radialUpUnit)) +
            skySubsurfaceWeight * 0.85) / celestialWeightSum)
        : 0.85;
    const float flashlightDominanceWeight =
        flashlightSubsurfaceWeight / max(celestialWeightSum + flashlightSubsurfaceWeight, 1.0e-5);
    const float3 airIncidentIrradianceRgb =
        lighting.diffuseSkyAndBounceIrradianceRgb +
        (daylightEnabled
             ? (lighting.directSolarIrradianceOverPiRgb * saturate(dot(waterNormalUnit, lighting.sunDirectionUnit)) +
                directMoonEffectiveIrradianceOverPiRgb * saturate(dot(waterNormalUnit, lighting.moonDirectionUnit)))
             : float3(0.0, 0.0, 0.0)) +
        (flashlightSample.valid > 0.0
             ? (flashlightSample.incidentIrradianceRgb *
                saturate(dot(waterNormalUnit, flashlightSample.directionToLightUnit)))
             : float3(0.0, 0.0, 0.0));
    const float3 totalSubsurfaceIrradianceRgb =
        waterEnvironmentDome.skyDomeDiffuseIrradianceRgb + waterLights.transmittedSubsurfaceIrradianceRgb;
    // Account for air-to-water Fresnel reflection loss (1 - F_in) on Pass 1 seabed illumination so energy stays
    // conserved at grazing solar angles and shallow shelves match 64 m+ single-pass water brightness across seams.
    const float surfaceEntryTransmission = saturate(
        dot(totalSubsurfaceIrradianceRgb, relativeLuminanceWeightsRgb) /
        max(dot(airIncidentIrradianceRgb, relativeLuminanceWeightsRgb), 1.0e-5)
    );

    const WaterRefractionResult refractionResult = evaluateWaterRefractionAndVolumeRadiance(
        opaqueSceneColorTexture, opaqueDepthTexture, uniforms.viewProjection,
        waterPassUniforms.viewportOriginAndInverseDepthSize, waterPassUniforms.waterGeometryOffsets.yz,
        waterPassUniforms.projectionNearFarAndOutputFlags, normalize(waterPassUniforms.cameraLookChartAndReserved.xyz),
        input.clipPosition.xy, input.surfaceOffsetFromEyeMeters, waterNormalUnit, radialUpUnit, viewDirectionUnit,
        opticalDepthHintMeters, waterPresenceWeight, airTransmittance, airInscatter, uniforms.cameraExposureScale,
        totalSubsurfaceIrradianceRgb, surfaceEntryTransmission, effectiveRefractedLightCosine,
        flashlightDominanceWeight
    );

    const float fresnelView =
        evaluateWaterRoughFresnelReflectance(dot(waterNormalUnit, viewDirectionUnit), waterEffectiveRoughness);
    const float3 cleanWaterRadianceRgb =
        (1.0 - fresnelView) * refractionResult.underwaterWaterLeavingRadianceRgb +
        fresnelView * (waterEnvironmentDome.skyDomeReflectionRadianceRgb +
                       waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb) +
        waterLights.directSpecularRadianceRgb;

    float3 waterSurfacePreFogRadianceRgb = cleanWaterRadianceRgb;
    if (breakingWhitecapFoamFraction > 0.0) {
        const float3 breakingFoamRadianceRgb = koepkeBreakingWhitecapFoamAlbedoRgb * airIncidentIrradianceRgb;
        waterSurfacePreFogRadianceRgb =
            lerp(cleanWaterRadianceRgb, breakingFoamRadianceRgb, breakingWhitecapFoamFraction);
    }
    if (waterPresenceWeight < 1.0 && waterPassUniforms.projectionNearFarAndOutputFlags.w > 0.5) {
        waterSurfacePreFogRadianceRgb =
            lerp(refractionResult.unrefractedSeabedLinearRadianceRgb, waterSurfacePreFogRadianceRgb, waterPresenceWeight);
    }

    const float3 waterSceneRadianceRgb = waterSurfacePreFogRadianceRgb * airTransmittance + airInscatter;
    return resolveSurfaceDisplayOutput(
        waterSceneRadianceRgb, 1.0, uniforms.cameraExposureScale,
        waterPassUniforms.projectionNearFarAndOutputFlags.z > 0.5
    );
}
