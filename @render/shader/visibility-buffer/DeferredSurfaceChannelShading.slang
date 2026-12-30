// Cohesive per-channel deferred surface optics header (265 lines): unpacks the compact 32-byte ResolvedSurfaceSample
// Fullscreen Deferred Shading Pass: terrain matter unpacking, 3D surfel PBR + root-to-tip velvet + Toksvig AA,
// dynamic boulder dielectric shading, and opaque fluid (consolidated sea-ice) micro-relief PBR (ZERO ddx/ddy).
#pragma once

#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/PhysicalBlackbodyCommon.slang"

ResolvedTerrainMatterInputs unpackResolvedTerrainMatterInputs(ResolvedSurfaceSample sample,
                                                              float3 materialCoordinatesMeters,
                                                              float3 surfaceNormalUnit, float3 radialUpUnit) {
    float3 linearAlbedoRgb = float3(0.0, 0.0, 0.0);
    float bakedOcclusion = 1.0;
    unpackGamma2AlbedoAndOcclusionUnorm8x4(sample.word0.y, linearAlbedoRgb, bakedOcclusion);
    const float4 opticalParameters = unpackUnorm8x4Words(sample.word0.z);
    const float surfaceTemperatureKelvin = f16tof32(sample.word0.w & 0xFFFFu);
    const float fractureProximity = float((sample.word0.w >> 16u) & 0xFFu) * (1.0 / 255.0);
    const float moltenPlateWeight = ((sample.word0.w >> 24u) & 1u) != 0u ? 1.0 : 0.0;

    const float2 horizontalAndVerticalFootprint = unpackHalf2Words(sample.word1.x);
    const float2 stratigraphicOffsetAndCurvature = unpackHalf2Words(sample.word1.y);
    const float normalUpAbs = max(abs(dot(surfaceNormalUnit, radialUpUnit)), 0.18);
    const float normalHorizontalAbs = max(sqrt(max(1.0 - normalUpAbs * normalUpAbs, 0.0)), 0.18);
    const float isotropicFootprintMeters = clamp(
        horizontalAndVerticalFootprint.x < 63.5
            ? (horizontalAndVerticalFootprint.x * normalUpAbs)
            : (horizontalAndVerticalFootprint.y * normalHorizontalAbs),
        1.0e-3, 64.0);
    const float stratigraphicFootprintMeters = max(horizontalAndVerticalFootprint.y, 1.0e-3);

    const uint packedMatterClasses = sample.word1.z;
    const uint primaryMatterClass = packedMatterClasses & 0xFu;
    const uint secondaryMatterClass = (packedMatterClasses >> 4u) & 0xFu;
    const float secondaryMatterBlend = float((packedMatterClasses >> 8u) & 0xFFu) * (1.0 / 255.0);
    float4 primarySurfaceWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 cryosphereAndSandWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 bedrockLithologyWeights = float4(0.0, 0.0, 0.0, 0.0);
    accumulateSurfaceMatterClassWeights(primaryMatterClass, 1.0 - secondaryMatterBlend, primarySurfaceWeights,
                                        cryosphereAndSandWeights, bedrockLithologyWeights);
    accumulateSurfaceMatterClassWeights(secondaryMatterClass, secondaryMatterBlend, primarySurfaceWeights,
                                        cryosphereAndSandWeights, bedrockLithologyWeights);

    float3 stratigraphicGradientDirectionChart = float3(0.0, 1.0, 0.0);
    float stratigraphicDipExposure = 0.0;
    unpackSignedVectorAndUnorm8(sample.word1.w, 1.25, stratigraphicGradientDirectionChart, stratigraphicDipExposure);

    ResolvedTerrainMatterInputs inputs;
    inputs.materialCoordinatesMeters = materialCoordinatesMeters;
    inputs.linearAlbedoRgb = linearAlbedoRgb;
    inputs.bakedVolumetricOcclusion = bakedOcclusion;
    inputs.primarySurfaceWeights = primarySurfaceWeights;
    inputs.cryosphereAndSandWeights = cryosphereAndSandWeights;
    inputs.bedrockLithologyWeights = bedrockLithologyWeights;
    inputs.roughness = opticalParameters.x;
    inputs.wetness = opticalParameters.y;
    inputs.stratigraphicBandPhase = opticalParameters.z;
    inputs.surfaceTemperatureKelvin = surfaceTemperatureKelvin;
    inputs.moltenPlateWeight = moltenPlateWeight;
    inputs.waterContactProximity = opticalParameters.w;
    inputs.stratigraphicHeightMeters = materialCoordinatesMeters.y + stratigraphicOffsetAndCurvature.x;
    inputs.fractureProximity = fractureProximity;
    inputs.horizontalFootprintMeters = horizontalAndVerticalFootprint.x;
    inputs.verticalFootprintMeters = horizontalAndVerticalFootprint.y;
    inputs.isotropicFootprintMeters = isotropicFootprintMeters;
    inputs.stratigraphicFootprintMeters = stratigraphicFootprintMeters;
    inputs.stratigraphicGradientDirectionChart = stratigraphicGradientDirectionChart;
    inputs.stratigraphicDipExposure = stratigraphicDipExposure;
    inputs.analyticalScaledCurvature = stratigraphicOffsetAndCurvature.y;
    return inputs;
}

float3 evaluateDeferredThreeDimensionalSurfelRadiance(
    ResolvedSurfaceSample sample, float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float3 directSolarIrradianceOverPi, float3 moonDirectionUnit, float3 directMoonIrradianceOverPi,
    float3 diffuseSkyAndBounceIrradiance, SurfaceFlashlightLightSample flashlightSample, float screenSpaceOcclusion,
    out float emissionTemperatureKelvinOut
) {
    float3 resolvedAlbedoRgb = float3(0.0, 0.0, 0.0);
    float localOcclusion = 1.0;
    unpackGamma2AlbedoAndOcclusionUnorm8x4(sample.word0.y, resolvedAlbedoRgb, localOcclusion);
    const float4 surfelParameters = unpackUnorm8x4Words(sample.word0.z);
    const float2 wetnessAndNormalVariance = unpackHalf2Words(sample.word1.x);

    localOcclusion = saturate(localOcclusion);
    const float resolvedRoughness = clamp(surfelParameters.x, 0.10, 0.98);
    const float surfelHeightFraction = saturate(surfelParameters.y);
    const float cavityAmbientOcclusion = saturate(surfelParameters.z);
    const bool isVegetationTuft = surfelParameters.w > 0.5;
    const float surfaceWetness = isVegetationTuft ? 0.0 : saturate(wetnessAndNormalVariance.x);
    const float unresolvedNormalVariance = max(wetnessAndNormalVariance.y, 0.0);
    const float vegetationVelvetWeight =
        isVegetationTuft ? lerp(0.18, 0.88, smoothstep(0.12, 0.72, surfelHeightFraction)) : 0.0;

    const float effectiveScreenOcclusion =
        isVegetationTuft ? lerp(1.0, screenSpaceOcclusion, 0.50) : screenSpaceOcclusion;
    const float combinedIndirectOcclusion =
        saturate(localOcclusion * cavityAmbientOcclusion * effectiveScreenOcclusion);
    const float4 opticalChannels = float4(resolvedRoughness, surfaceWetness, isVegetationTuft ? 0.0 : 0.72, 0.0);

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedoRgb, surfaceNormalUnit, surfaceNormalUnit, viewDirectionUnit, opticalChannels,
        unresolvedNormalVariance, 0.0, diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi,
        moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample, cavityAmbientOcclusion,
        combinedIndirectOcclusion, 1.0, true, vegetationVelvetWeight);

    if (isVegetationTuft) {
        const float backlightAlignment = saturate(dot(viewDirectionUnit, -sunDirectionUnit));
        const float backlightLobe = backlightAlignment * backlightAlignment * backlightAlignment;
        reflectedRadiance +=
            directSolarIrradianceOverPi * resolvedAlbedoRgb * (0.24 * backlightLobe * (0.35 + 0.65 * surfelHeightFraction));
    }

    emissionTemperatureKelvinOut = f16tof32(sample.word0.w & 0xFFFFu);
    return reflectedRadiance;
}

void accumulateDeferredBoulderDirectLight(
    float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 lightDirectionUnit, float3 incidentIrradianceOverPi,
    float rockMicrofacetAlpha, float minimumLightMicrofacetAlpha, float rockNormalReflectance,
    float rockSpecularCoherence, inout float3 directDiffuseIrradianceInOut, inout float3 directSpecularRadianceInOut
) {
    const float lightFacing = saturate(dot(surfaceNormalUnit, lightDirectionUnit));
    if (lightFacing <= 0.0) {
        return;
    }
    const float lightFresnel =
        evaluateDielectricSchlickFresnel(lightFacing, rockNormalReflectance) * rockSpecularCoherence;
    directDiffuseIrradianceInOut += incidentIrradianceOverPi * ((1.0 - lightFresnel) * lightFacing);
    const float specularFactor = evaluateDielectricMicrofacetSpecularFactor(
        surfaceNormalUnit, viewDirectionUnit, lightDirectionUnit, max(rockMicrofacetAlpha, minimumLightMicrofacetAlpha),
        rockNormalReflectance);
    directSpecularRadianceInOut += incidentIrradianceOverPi * (rockSpecularCoherence * atmosphericPi * specularFactor);
}

float3 evaluateDeferredDynamicVoxelRadiance(
    ResolvedSurfaceSample sample, float3 surfaceNormalUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float3 directSolarIrradianceOverPi, float3 moonDirectionUnit, float3 directMoonIrradianceOverPi,
    float lunarIrradianceScale, float3 skyDomeIrradiance, SurfaceFlashlightLightSample flashlightSample,
    float screenSpaceOcclusion, out float3 directEmissionRadianceOut
) {
    float3 rockAlbedo = float3(0.0, 0.0, 0.0);
    float unusedOcclusion = 1.0;
    unpackGamma2AlbedoAndOcclusionUnorm8x4(sample.word0.y, rockAlbedo, unusedOcclusion);
    const float4 voxelParameters = unpackUnorm8x4Words(sample.word0.z);
    const float rockPerceptualRoughness = clamp(voxelParameters.x, 0.58, 0.90);
    const float rockMicrofacetAlpha = rockPerceptualRoughness * rockPerceptualRoughness;
    const float rockNormalReflectance = 0.032;
    const float rockSpecularCoherence = (1.0 - smoothstep(0.45, 0.92, rockPerceptualRoughness)) * 0.45;

    float3 directDiffuseIrradiance = float3(0.0, 0.0, 0.0);
    float3 directSpecularRadiance = float3(0.0, 0.0, 0.0);
    accumulateDeferredBoulderDirectLight(
        surfaceNormalUnit, viewDirectionUnit, sunDirectionUnit, directSolarIrradianceOverPi, rockMicrofacetAlpha, 0.0,
        rockNormalReflectance, rockSpecularCoherence, directDiffuseIrradiance, directSpecularRadiance);
    if (lunarIrradianceScale > 1.0e-5) {
        accumulateDeferredBoulderDirectLight(
            surfaceNormalUnit, viewDirectionUnit, moonDirectionUnit, directMoonIrradianceOverPi, rockMicrofacetAlpha,
            0.0, rockNormalReflectance, rockSpecularCoherence, directDiffuseIrradiance, directSpecularRadiance);
    }
    if (flashlightSample.valid > 0.0) {
        accumulateDeferredBoulderDirectLight(
            surfaceNormalUnit, viewDirectionUnit, flashlightSample.directionToLightUnit,
            flashlightSample.incidentIrradianceRgb, rockMicrofacetAlpha, 0.06, rockNormalReflectance,
            rockSpecularCoherence, directDiffuseIrradiance, directSpecularRadiance);
    }

    const float normalDotView = saturate(dot(surfaceNormalUnit, viewDirectionUnit));
    const float roughFresnelView =
        evaluateDielectricRoughFresnel(normalDotView, rockPerceptualRoughness, rockNormalReflectance);
    const float skySheenWeight = roughFresnelView * (1.0 - rockPerceptualRoughness) * 0.25 * screenSpaceOcclusion;
    const float3 occludedSkyDomeIrradiance = skyDomeIrradiance * screenSpaceOcclusion;
    const float temperatureKelvin = f16tof32(sample.word0.w & 0xFFFFu);
    directEmissionRadianceOut = computePhysicalBlackbodyLinearColor(temperatureKelvin) * referenceSilicateThermalEmissivity;
    return (1.0 - skySheenWeight) * rockAlbedo * (occludedSkyDomeIrradiance + directDiffuseIrradiance) +
           directSpecularRadiance + skySheenWeight * occludedSkyDomeIrradiance;
}

#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
struct OpaqueFluidMicroReliefSample {
    float3 normalTiltChart;
    float cavityOcclusion;
    float albedoModulation;
    float sparkleSignal;
};

OpaqueFluidMicroReliefSample evaluateProceduralOpaqueFluidMicroRelief(
    float3 chartCoordinatesMeters, uint2 originCells, uint cellsPerMeterUnsigned, float eyeDistanceMeters
) {
    OpaqueFluidMicroReliefSample result = {float3(0.0, 0.0, 0.0), 1.0, 0.5, 0.0};
    const float detailFade = 1.0 - smoothstep(24.0, 140.0, eyeDistanceMeters);
    if (detailFade <= 1.0e-3) {
        return result;
    }
    const float cellsPerMeter = max(float(cellsPerMeterUnsigned), 1.0);
    const float3 voxelCoordinates = chartCoordinatesMeters * cellsPerMeter;
    const float3 voxelFloor = floor(voxelCoordinates);
    const float3 voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedCell = uint3(originCells.x, 0u, originCells.y) + asuint(int3(voxelFloor)) +
                             uint3(0x40000000u, 0x20000000u, 0x40000000u);

    const float4 coarseNoise =
        evaluateRebaseInvariantOctaveThreeDimensional(biasedCell, voxelFraction, 1u, 3u, uint3(137u, 271u, 523u));
    const float fineFade = (1.0 - smoothstep(10.0, 48.0, eyeDistanceMeters)) * detailFade;
    float4 fineNoise = float4(0.0, 0.0, 0.0, 0.0);
    if (fineFade > 1.0e-3) {
        fineNoise = evaluateRebaseInvariantOctaveThreeDimensional(
            biasedCell, voxelFraction, 1u, 1u, uint3(619u, 313u, 881u)) * fineFade;
    }

    const float combinedValue = 0.62 * coarseNoise.x + 0.38 * fineNoise.x;
    const float reliefHeight = saturate(0.5 + 0.45 * combinedValue);
    result.normalTiltChart = -(coarseNoise.yzw * 0.24 + fineNoise.yzw * 0.32) * detailFade;
    result.cavityOcclusion = clamp(lerp(1.0, 0.58 + 0.42 * reliefHeight, detailFade), 0.28, 1.0);
    result.albedoModulation = saturate(0.5 + 0.36 * combinedValue * detailFade);
    result.sparkleSignal = smoothstep(0.42, 0.78, fineNoise.x) * fineFade;
    return result;
}

float3 evaluateDeferredOpaqueFluidRadiance(
    ResolvedSurfaceSample sample, PlanetSurfaceUniforms uniforms, float3 materialCoordinatesMeters,
    float3 macroNormalUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float3 directSolarIrradianceOverPi,
    float3 moonDirectionUnit, float3 directMoonIrradianceOverPi, float3 diffuseSkyAndBounceIrradiance,
    SurfaceFlashlightLightSample flashlightSample, float eyeDistanceMeters, float screenSpaceOcclusion,
    out float emissionTemperatureKelvinOut
) {
    const float4 fluidParameters = unpackUnorm8x4Words(sample.word0.z);
    const float meltFraction = fluidParameters.y;
    const float iceCoverFraction = fluidParameters.z;
    const float coolingCrustSkinFraction = fluidParameters.w;
    const float bulkTemperatureKelvin = max(f16tof32(sample.word0.w & 0xFFFFu), 1.0);
    const float meltWeight = smoothstep(0.01, 0.16, meltFraction);
    const float iceWeight = iceCoverFraction * (1.0 - meltWeight);

    const OpaqueFluidMicroReliefSample microRelief = evaluateProceduralOpaqueFluidMicroRelief(
        materialCoordinatesMeters, uniforms.surfaceGrid.xy, uniforms.surfaceGrid.z, eyeDistanceMeters);
    const SurfaceMatterOpticalRow opaqueFluidRow =
        lookupSurfaceMatterOpticalRow(surfaceMatterClassMoltenSilicateCrust);
    const float3 baseSurfaceAlbedo =
        lerp(opaqueFluidRow.primaryLinearAlbedoRgb, opaqueFluidRow.secondaryLinearAlbedoRgb, iceWeight) *
        (1.0 + 0.32 * (microRelief.albedoModulation - 0.5));
    const float baseRoughness =
        lerp(lerp(opaqueFluidRow.primaryRoughness, 0.72, coolingCrustSkinFraction), opaqueFluidRow.secondaryRoughness,
             iceWeight);
    const float3 baseTangentTilt =
        microRelief.normalTiltChart - macroNormalUnit * dot(microRelief.normalTiltChart, macroNormalUnit);
    float3 baseShadingNormal = normalize(macroNormalUnit + baseTangentTilt * lerp(0.55, 0.30, iceWeight));
    const float baseNormalDotView = dot(baseShadingNormal, viewDirectionUnit);
    if (baseNormalDotView < 0.03) {
        baseShadingNormal = normalize(baseShadingNormal + viewDirectionUnit * (0.03 - baseNormalDotView));
    }

    emissionTemperatureKelvinOut = bulkTemperatureKelvin * meltWeight;
    return evaluateDielectricSolidSurfaceRadiance(
        baseSurfaceAlbedo, baseShadingNormal, macroNormalUnit, viewDirectionUnit,
        float4(baseRoughness, 0.0, 1.0 - iceWeight, iceWeight), 0.0, microRelief.sparkleSignal * iceWeight,
        diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, microRelief.cavityOcclusion,
        saturate(microRelief.cavityOcclusion * screenSpaceOcclusion), 1.0, true, 0.0);
}
#endif
