// Per-channel deferred surface optics header: unpacks the compact 32-byte ResolvedSurfaceSample (5-bit matter classes)
// for the Fullscreen Deferred Shading Pass: terrain matter unpacking, 3D surfel PBR, and dynamic boulder shading.
#pragma once

#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "visibility-buffer/DeferredOpaqueFluidShading.slang"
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

    uint primaryMatterClass = 0u;
    uint secondaryMatterClass = 0u;
    float secondaryMatterBlend = 0.0;
    unpackResolvedMatterClassesAndBlend(sample.word1.z, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend);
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
    float3 diffuseSkyAndBounceIrradiance, SurfaceFlashlightLightSample flashlightSample, float ambientOcclusion,
    out float emissionTemperatureKelvinOut, float3 screenSpaceMicroBounceIrradianceRgb = float3(0.0, 0.0, 0.0)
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

    const float effectiveAmbientOcclusion =
        isVegetationTuft ? lerp(1.0, ambientOcclusion, 0.50) : ambientOcclusion;
    const float combinedIndirectOcclusion =
        saturate(localOcclusion * cavityAmbientOcclusion * effectiveAmbientOcclusion);
    const float4 opticalChannels = float4(resolvedRoughness, surfaceWetness, isVegetationTuft ? 0.0 : 0.72, 0.0);

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedoRgb, surfaceNormalUnit, surfaceNormalUnit, viewDirectionUnit, opticalChannels,
        unresolvedNormalVariance, 0.0, diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi,
        moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample, cavityAmbientOcclusion,
        combinedIndirectOcclusion, 1.0, true, vegetationVelvetWeight, 0.0, screenSpaceMicroBounceIrradianceRgb);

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
    float ambientOcclusion, out float3 directEmissionRadianceOut,
    float3 screenSpaceMicroBounceIrradianceRgb = float3(0.0, 0.0, 0.0)
) {
    float3 rockAlbedo = float3(0.0, 0.0, 0.0);
    float unusedOcclusion = 1.0;
    unpackGamma2AlbedoAndOcclusionUnorm8x4(sample.word0.y, rockAlbedo, unusedOcclusion);
    const float4 voxelParameters = unpackUnorm8x4Words(sample.word0.z);
    const float rockPerceptualRoughness = clamp(voxelParameters.x, 0.78, 0.94);
    const float rockMicrofacetAlpha = rockPerceptualRoughness * rockPerceptualRoughness;
    const float rockNormalReflectance = 0.028;
    const float rockSpecularCoherence = (1.0 - smoothstep(0.40, 0.80, rockPerceptualRoughness)) * 0.32;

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

    const half normalDotView = half(saturate(dot(surfaceNormalUnit, viewDirectionUnit)));
    const half roughFresnelView = evaluateDielectricRoughFresnelHalf(
        normalDotView, half(rockPerceptualRoughness), half(rockNormalReflectance));
    const half skySheenWeight =
        roughFresnelView * (half(1.0h) - half(rockPerceptualRoughness)) * half(0.25h) * half(saturate(ambientOcclusion));
    const half3 occludedSkyDomeIrradiance =
        clampLinearRadianceToSafeHalf3(skyDomeIrradiance) * half(saturate(ambientOcclusion));
    const half3 microBounceIrradiance = clampLinearRadianceToSafeHalf3(screenSpaceMicroBounceIrradianceRgb);
    const float temperatureKelvin = f16tof32(sample.word0.w & 0xFFFFu);
    directEmissionRadianceOut = computePhysicalBlackbodyLinearColor(temperatureKelvin) * referenceSilicateThermalEmissivity;
    const half3 directDiffuseHalf = clampLinearRadianceToSafeHalf3(directDiffuseIrradiance);
    const half3 directSpecularHalf = clampLinearRadianceToSafeHalf3(directSpecularRadiance);
    const half3 rockAlbedoHalf = half3(saturate(rockAlbedo));
    const half3 totalDiffuseHalf = min(
        occludedSkyDomeIrradiance + microBounceIrradiance + directDiffuseHalf,
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    const half3 resolvedRadianceHalf = min(
        (half(1.0h) - skySheenWeight) * rockAlbedoHalf * totalDiffuseHalf + directSpecularHalf +
            skySheenWeight * occludedSkyDomeIrradiance,
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    return float3(resolvedRadianceHalf);
}
