// Multi-light air-water interface specular and subsurface accumulation for Pass 2 continuous water surfaces.
#pragma once

#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceWaterDirectLighting.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"

static const float3 waterRelativeLuminanceWeightsRgb = float3(0.2126, 0.7152, 0.0722);

struct WaterColumnDirectLightingState {
    float3 directSpecularRadianceRgb;
    float3 totalSubsurfaceIrradianceRgb;
    float3 airIncidentIrradianceRgb;
    float surfaceEntryTransmission;
    float effectiveRefractedLightCosine;
    float flashlightDominanceWeight;
};

WaterColumnDirectLightingState evaluateWaterColumnDirectLighting(
    WaterIncidentLightingState lighting, SurfaceFlashlightLightSample flashlightSample,
    float3 skyDomeDiffuseIrradianceRgb, float3 waterNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float waterEffectiveRoughness, bool daylightEnabled
) {
    WaterSurfaceLightAccumulator waterLights = makeEmptyWaterSurfaceLightAccumulator();
    float sunSubsurfaceWeight = 0.0;
    float moonSubsurfaceWeight = 0.0;
    float flashlightSubsurfaceWeight = 0.0;
    const float3 directMoonEffectiveIrradianceOverPiRgb =
        daylightEnabled ? lighting.directMoonIrradianceOverPiRgb : float3(0.0, 0.0, 0.0);

    if (daylightEnabled) {
        const float3 beforeSunIrradiance = waterLights.transmittedSubsurfaceIrradianceRgb;
        accumulateWaterDirectionalLight(
            waterLights, makeWaterDirectionalLight(lighting.sunDirectionUnit, lighting.directSolarIrradianceOverPiRgb, 0.0),
            waterNormalUnit, viewDirectionUnit, waterEffectiveRoughness
        );
        sunSubsurfaceWeight = dot(waterLights.transmittedSubsurfaceIrradianceRgb - beforeSunIrradiance,
                                  waterRelativeLuminanceWeightsRgb);

        const float3 beforeMoonIrradiance = waterLights.transmittedSubsurfaceIrradianceRgb;
        accumulateWaterDirectionalLight(
            waterLights,
            makeWaterDirectionalLight(lighting.moonDirectionUnit, directMoonEffectiveIrradianceOverPiRgb, 0.0),
            waterNormalUnit, viewDirectionUnit, waterEffectiveRoughness
        );
        moonSubsurfaceWeight = dot(waterLights.transmittedSubsurfaceIrradianceRgb - beforeMoonIrradiance,
                                   waterRelativeLuminanceWeightsRgb);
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
                                         waterRelativeLuminanceWeightsRgb);
    }

    const float3 transmittedSubsurfaceIrradianceRgb = waterLights.transmittedSubsurfaceIrradianceRgb;
    const float skySubsurfaceWeight = dot(skyDomeDiffuseIrradianceRgb, waterRelativeLuminanceWeightsRgb);
    const float celestialWeightSum = sunSubsurfaceWeight + moonSubsurfaceWeight + skySubsurfaceWeight;
    const float effectiveRefractedLightCosine = celestialWeightSum > 1.0e-5
        ? ((sunSubsurfaceWeight * evaluateWaterSnellRefractedLightCosine(dot(lighting.sunDirectionUnit, radialUpUnit)) +
            moonSubsurfaceWeight * evaluateWaterSnellRefractedLightCosine(dot(lighting.moonDirectionUnit, radialUpUnit)) +
            skySubsurfaceWeight * 0.85) / celestialWeightSum)
        : 0.85;
    const float flashlightDominanceWeight =
        flashlightSubsurfaceWeight / max(celestialWeightSum + flashlightSubsurfaceWeight, 1.0e-5);
    const float3 airIncidentIrradianceRgb =
        skyDomeDiffuseIrradianceRgb +
        (daylightEnabled
             ? (lighting.directSolarIrradianceOverPiRgb *
                    saturate(dot(waterNormalUnit, lighting.sunDirectionUnit)) +
                directMoonEffectiveIrradianceOverPiRgb *
                    saturate(dot(waterNormalUnit, lighting.moonDirectionUnit)))
             : float3(0.0, 0.0, 0.0)) +
        (flashlightSample.valid > 0.0
             ? (flashlightSample.incidentIrradianceRgb *
                saturate(dot(waterNormalUnit, flashlightSample.directionToLightUnit)))
             : float3(0.0, 0.0, 0.0));
    const float3 totalSubsurfaceIrradianceRgb = skyDomeDiffuseIrradianceRgb + transmittedSubsurfaceIrradianceRgb;
    const float surfaceEntryTransmission = saturate(
        dot(totalSubsurfaceIrradianceRgb, waterRelativeLuminanceWeightsRgb) /
        max(dot(airIncidentIrradianceRgb, waterRelativeLuminanceWeightsRgb), 1.0e-5)
    );

    WaterColumnDirectLightingState result;
    result.directSpecularRadianceRgb = waterLights.directSpecularRadianceRgb;
    result.totalSubsurfaceIrradianceRgb = totalSubsurfaceIrradianceRgb;
    result.airIncidentIrradianceRgb = airIncidentIrradianceRgb;
    result.surfaceEntryTransmission = surfaceEntryTransmission;
    result.effectiveRefractedLightCosine = effectiveRefractedLightCosine;
    result.flashlightDominanceWeight = flashlightDominanceWeight;
    return result;
}
