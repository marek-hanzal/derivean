// Incident celestial, clipmap horizon/cloud shadow, terrain ambient occlusion, 1-bounce GI, multi-light water column
// accumulation, and upwind clipmap wave sheltering for Pass 2 translucent archetype ocean surfaces.
// References: Booij, Ris & Holthuijsen (1999); Holthuijsen (2007); Mobley (1994) (docs/credits.md).
// Cohesion (251 lines): keeps one translucent water incident-lighting and Beer cloud-shadow evaluation unit together.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "volumetric-shadows/SampleVolumetricBeerShadowMap.slang"
#include "world/CloudShadows.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterRefraction.slang"
#include "world/SurfaceWaterWaveFrame.slang"

static const float3 fluidRelativeLuminanceWeightsRgb = float3(0.2126, 0.7152, 0.0722);

struct ArchetypeFluidIncidentLighting {
    float3 sunDirectionUnit;
    float3 moonDirectionUnit;
    float3 directSunTransmittanceRgb;
    float3 directMoonTransmittanceRgb;
    float3 directSolarIrradianceOverPiRgb;
    float3 directMoonIrradianceOverPiRgb;
    float3 diffuseSkyAndBounceIrradianceRgb;
    float3 lunarLightTintRgb;
    float solarHorizonFraction;
    float solarEclipseVisibility;
    float skyDomeOcclusionFactor;
};

struct ArchetypeFluidColumnLighting {
    float3 directSpecularRadianceRgb;
    float3 totalSubsurfaceIrradianceRgb;
    float3 airIncidentIrradianceRgb;
    float surfaceEntryTransmission;
    float effectiveRefractedLightCosine;
    float flashlightDominanceWeight;
};

float evaluateArchetypeFluidClipmapShadow(
    PlanetSurfaceUniforms surfaceUniforms, float2 chartPositionMeters, float elevationMeters, float3 radialUpUnit,
    float3 lightDirectionUnit, float planetRadiusMeters, float lightAngularRadiusRadians, float clipmapOuterFadeWeight,
    int baseClipmapRingIndex, float atmospherePressureScale, float beerShadowTransmittance = 1.0,
    float beerShadowCoverageWeight = 0.0
) {
    float shadowVisibility = evaluateSurfaceHorizonShadow(
        surfaceUniforms.surfaceClipmap, chartPositionMeters, elevationMeters, radialUpUnit, lightDirectionUnit,
        planetRadiusMeters, lightAngularRadiusRadians, clipmapOuterFadeWeight, baseClipmapRingIndex, 12, 0.0,
        surfaceUniforms.maximumPlanetaryReliefMeters);
    if (atmospherePressureScale > 0.0) {
        const float clampedBeerWeight = saturate(beerShadowCoverageWeight);
        const float analyticCloudShadow = (clampedBeerWeight < 0.999)
            ? evaluateSurfaceChartCloudShadow(
                  radialUpUnit, lightDirectionUnit, surfaceUniforms.chartEastWorldAndReserved.xyz,
                  surfaceUniforms.chartUpWorldAndReserved.xyz, surfaceUniforms.chartSouthWorldAndReserved.xyz,
                  planetRadiusMeters, elevationMeters, surfaceUniforms.atmosphericOptics)
            : 1.0;
        shadowVisibility *= lerp(analyticCloudShadow, saturate(beerShadowTransmittance), clampedBeerWeight);
    }
    return shadowVisibility;
}

ArchetypeFluidIncidentLighting evaluateArchetypeFluidIncidentLighting(
    Sampler2D<half4> atmosphereDirectTransmittanceTexture, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer, PlanetSurfaceUniforms uniforms,
    float3 planetCenteredPosition, float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters,
    float2 chartPositionMeters, float fluidElevationMeters, float3 radialUpUnit, float3 baseNormalUnit,
    float planetRadiusMeters
) {
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, planetCenteredPosition, radialUpUnit);
    const float3 sunDirectionUnit = solarContext.sunDirectionUnit;
    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;

    const VolumetricBeerShadowEvaluation beerShadow = (atmospherePressureScale > 0.0)
        ? evaluateVolumetricBeerShadowAtChartOffset(volumetricBeerShadowBuffer, surfaceOffsetFromEyeMeters)
        : (VolumetricBeerShadowEvaluation)0;
    const float beerShadowTransmittance = (atmospherePressureScale > 0.0) ? beerShadow.transmittance : 1.0;
    const float beerShadowCoverageWeight = (atmospherePressureScale > 0.0) ? beerShadow.mapCoverageWeight : 0.0;

    float directSolarVisibility = solarContext.horizonFraction * solarContext.solarEclipseVisibility;
    if (directSolarVisibility > 0.0) {
        directSolarVisibility *= evaluateArchetypeFluidClipmapShadow(
            uniforms, chartPositionMeters, fluidElevationMeters, radialUpUnit, sunDirectionUnit, planetRadiusMeters,
            uniforms.localObserverAndSolarRadiusRadians.w, clipmapOuterFadeWeight, baseClipmapRingIndex,
            atmospherePressureScale, beerShadowTransmittance, beerShadowCoverageWeight);
    }

    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 directMoonTransmittanceRgb = float3(-1.0, -1.0, -1.0);
    float3 directMoonIrradianceOverPiRgb = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    const float3 lunarLightTintRgb =
        evaluateSurfaceLunarLightTintRgb(uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        const float lunarZenithCosine = dot(radialUpUnit, moonDirectionUnit);
        float directMoonVisibility = smoothstep(-0.02, 0.04, lunarZenithCosine);
        if (directMoonVisibility > 0.0 && directSolarVisibility * saturate(dot(radialUpUnit, sunDirectionUnit)) < 0.05) {
            directMoonVisibility *= evaluateArchetypeFluidClipmapShadow(
                uniforms, chartPositionMeters, fluidElevationMeters, radialUpUnit, moonDirectionUnit,
                planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex, atmospherePressureScale);
        }
        directMoonIrradianceOverPiRgb = evaluateSurfaceDirectMoonIrradianceOverPiWithLookup(
            atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, moonDirectionUnit,
            planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
            uniforms.atmosphericOptics, lunarLightTintRgb, directMoonVisibility, lunarIrradianceScale,
            directMoonTransmittanceRgb);
        if (directMoonVisibility <= 0.0) {
            // Supply the 2D LUT sky transmittance for terrain-shadowed moonlit water so sky reflections never fall
            // back to a redundant per-fragment atmospheric transmittance raymarch.
            if (lunarZenithCosine > -0.02 && atmospherePressureScale > 0.0 &&
                atmosphereLookupUniforms.aerialRangeAndLookupFlags.w > 0.5) {
                const float surfaceAltitudeMeters = max(0.0, length(surfacePointMeters) - planetRadiusMeters);
                directMoonTransmittanceRgb = sampleAtmosphereDirectTransmittanceLookup(
                    atmosphereDirectTransmittanceTexture, surfaceAltitudeMeters, clamp(lunarZenithCosine, -1.0, 1.0),
                    planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w);
            } else {
                directMoonTransmittanceRgb = float3(-1.0, -1.0, -1.0);
            }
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
    const float solarZenithCosine = dot(radialUpUnit, sunDirectionUnit);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * solarContext.solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float daylightMultiBounceAmbient =
        0.022 * atmosphericPresence * smoothstep(0.0, 0.25, solarZenithCosine) * solarContext.solarEclipseVisibility *
        uniforms.solarIrradianceAndLightingOptions.x * skyDomeOcclusionFactor;
    const float baseAmbient = (0.020 + 0.016 * (0.5 + 0.5 * dot(baseNormalUnit, radialUpUnit))) *
                                  skyDomeOcclusionFactor * lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) +
                              daylightMultiBounceAmbient;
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
    skyDomeBoostRgb = applySurfaceOvercastSkyDomeTransition(
        skyDomeBoostRgb, uniforms, atmospherePressureScale, solarZenithCosine, beerShadowCoverageWeight,
        beerShadow.eddingtonDiffuseTransmission, 1.0, skyDomeOcclusionFactor, solarContext.solarEclipseVisibility);

    ArchetypeFluidIncidentLighting lighting;
    lighting.sunDirectionUnit = sunDirectionUnit;
    lighting.moonDirectionUnit = moonDirectionUnit;
    lighting.directSunTransmittanceRgb = directSunTransmittanceRgb;
    lighting.directMoonTransmittanceRgb = directMoonTransmittanceRgb;
    lighting.directSolarIrradianceOverPiRgb = directSunTransmittanceRgb *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    lighting.directMoonIrradianceOverPiRgb = directMoonIrradianceOverPiRgb;
    lighting.diffuseSkyAndBounceIrradianceRgb =
        float3(baseAmbient + airlessSky) + skyDomeBoostRgb + unifiedBounceIrradianceRgb;
    lighting.lunarLightTintRgb = lunarLightTintRgb;
    lighting.solarHorizonFraction = solarContext.horizonFraction;
    lighting.solarEclipseVisibility = solarContext.solarEclipseVisibility;
    lighting.skyDomeOcclusionFactor = skyDomeOcclusionFactor;
    return lighting;
}

ArchetypeFluidColumnLighting evaluateArchetypeFluidColumnLighting(
    ArchetypeFluidIncidentLighting lighting, SurfaceFlashlightLightSample flashlightSample,
    float3 fluidNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float effectiveRoughness
) {
    WaterSurfaceLightAccumulator directLights = makeEmptyWaterSurfaceLightAccumulator();
    const float3 beforeSun = directLights.transmittedSubsurfaceIrradianceRgb;
    accumulateWaterDirectionalLight(
        directLights, makeWaterDirectionalLight(lighting.sunDirectionUnit, lighting.directSolarIrradianceOverPiRgb, 0.0),
        fluidNormalUnit, viewDirectionUnit, effectiveRoughness);
    const float sunWeight = dot(directLights.transmittedSubsurfaceIrradianceRgb - beforeSun, fluidRelativeLuminanceWeightsRgb);

    const float3 beforeMoon = directLights.transmittedSubsurfaceIrradianceRgb;
    accumulateWaterDirectionalLight(
        directLights, makeWaterDirectionalLight(lighting.moonDirectionUnit, lighting.directMoonIrradianceOverPiRgb, 0.0),
        fluidNormalUnit, viewDirectionUnit, effectiveRoughness);
    const float moonWeight = dot(directLights.transmittedSubsurfaceIrradianceRgb - beforeMoon, fluidRelativeLuminanceWeightsRgb);

    float flashlightWeight = 0.0;
    if (flashlightSample.valid > 0.0) {
        const float3 beforeFlashlight = directLights.transmittedSubsurfaceIrradianceRgb;
        accumulateWaterDirectionalLight(
            directLights,
            makeWaterDirectionalLight(flashlightSample.directionToLightUnit, flashlightSample.incidentIrradianceRgb, 0.06),
            fluidNormalUnit, viewDirectionUnit, effectiveRoughness);
        flashlightWeight =
            dot(directLights.transmittedSubsurfaceIrradianceRgb - beforeFlashlight, fluidRelativeLuminanceWeightsRgb);
    }

    const float skyWeight = dot(lighting.diffuseSkyAndBounceIrradianceRgb, fluidRelativeLuminanceWeightsRgb);
    const float celestialWeightSum = sunWeight + moonWeight + skyWeight;
    const float effectiveRefractedLightCosine = celestialWeightSum > 1.0e-5
        ? ((sunWeight * evaluateWaterSnellRefractedLightCosine(dot(lighting.sunDirectionUnit, radialUpUnit)) +
            moonWeight * evaluateWaterSnellRefractedLightCosine(dot(lighting.moonDirectionUnit, radialUpUnit)) +
            skyWeight * 0.85) / celestialWeightSum)
        : 0.85;
    const float3 airIncidentIrradianceRgb =
        lighting.diffuseSkyAndBounceIrradianceRgb +
        lighting.directSolarIrradianceOverPiRgb * saturate(dot(fluidNormalUnit, lighting.sunDirectionUnit)) +
        lighting.directMoonIrradianceOverPiRgb * saturate(dot(fluidNormalUnit, lighting.moonDirectionUnit)) +
        (flashlightSample.valid > 0.0
             ? (flashlightSample.incidentIrradianceRgb * saturate(dot(fluidNormalUnit, flashlightSample.directionToLightUnit)))
             : float3(0.0, 0.0, 0.0));
    const float3 totalSubsurfaceIrradianceRgb =
        lighting.diffuseSkyAndBounceIrradianceRgb + directLights.transmittedSubsurfaceIrradianceRgb;

    ArchetypeFluidColumnLighting result;
    result.directSpecularRadianceRgb = directLights.directSpecularRadianceRgb;
    result.totalSubsurfaceIrradianceRgb = totalSubsurfaceIrradianceRgb;
    result.airIncidentIrradianceRgb = airIncidentIrradianceRgb;
    result.surfaceEntryTransmission = saturate(
        dot(totalSubsurfaceIrradianceRgb, fluidRelativeLuminanceWeightsRgb) /
        max(dot(airIncidentIrradianceRgb, fluidRelativeLuminanceWeightsRgb), 1.0e-5));
    result.effectiveRefractedLightCosine = effectiveRefractedLightCosine;
    result.flashlightDominanceWeight = flashlightWeight / max(celestialWeightSum + flashlightWeight, 1.0e-5);
    return result;
}

float resolveArchetypeFluidShelteredWaveExposure(
    PlanetSurfaceUniforms uniforms, float2 chartPositionMeters, float fluidElevationMeters,
    float baseLocalWaveExposure, float2 vertexWaveDirectionChart, out float2 dominantWindChartUnitOut
) {
    (void)chartPositionMeters;
    (void)fluidElevationMeters;
    const float2 fieldWindChartUnit = resolveDominantWindChartUnit(
        uniforms.oceanWaveField, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz);
    const float vertexDirectionLength = length(vertexWaveDirectionChart);
    dominantWindChartUnitOut =
        vertexDirectionLength > 1.0e-4 ? (vertexWaveDirectionChart / vertexDirectionLength) : fieldWindChartUnit;
    // Topographic upwind clipmap wave sheltering is already baked per 0.5 m vertex in BuildGpuFluidMeshlets.comp.slang.
    return saturate(baseLocalWaveExposure);
}
