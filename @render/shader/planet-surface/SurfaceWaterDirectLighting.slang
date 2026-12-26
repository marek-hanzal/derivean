// Incident celestial, clipmap horizon/cloud shadow, terrain ambient occlusion, 1-bounce GI, and atmospheric
// sky-dome illumination evaluation for Pass 2 translucent water surfaces.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/CloudShadows.slang"

struct WaterIncidentLightingState {
    float3 sunDirectionUnit;
    float3 moonDirectionUnit;
    float3 directSunTransmittanceRgb;
    float3 directMoonTransmittanceRgb;
    float3 directSolarIrradianceOverPiRgb;
    float3 directMoonIrradianceOverPiRgb;
    float3 diffuseSkyAndBounceIrradianceRgb;
    float solarHorizonFraction;
    float solarEclipseVisibility;
    float skyDomeOcclusionFactor;
};

float evaluateWaterShadowVisibility(
    PlanetSurfaceUniforms uniforms, float2 chartPositionMeters, float elevationMeters, float3 radialUpUnit,
    float3 lightDirectionUnit, float planetRadiusMeters, float lightAngularRadiusRadians,
    float clipmapOuterFadeWeight, int baseClipmapRingIndex, float atmospherePressureScale,
    float minimumStartDistanceMeters = 0.0
) {
    float shadowVisibility = evaluateSurfaceHorizonShadow(
        uniforms.surfaceClipmap, chartPositionMeters, elevationMeters, radialUpUnit, lightDirectionUnit,
        planetRadiusMeters, lightAngularRadiusRadians, clipmapOuterFadeWeight, baseClipmapRingIndex, 12,
        minimumStartDistanceMeters
    );
    if (atmospherePressureScale > 0.0) {
        shadowVisibility *= evaluateSurfaceChartCloudShadow(
            radialUpUnit, lightDirectionUnit, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters,
            elevationMeters, uniforms.atmosphericOptics
        );
    }
    return shadowVisibility;
}

WaterIncidentLightingState evaluateWaterIncidentLighting(
    Sampler2D directTransmittanceTexture, AtmosphereLookupSamplingUniforms lookupUniforms,
    PlanetSurfaceUniforms uniforms, float3 planetCenteredPosition, float3 surfacePointMeters,
    float2 chartPositionMeters, float waterElevationMeters, float3 radialUpUnit, float3 baseSurfaceNormalUnit,
    float planetRadiusMeters, float minimumHorizonShadowStartDistanceMeters = 0.0,
    bool skipBackfacingHorizonShadows = false
) {
    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - planetCenteredPosition;
    const float3 sunDirectionUnit = hasSolarDisc ? normalize(toSun) : uniforms.localSunAndCellsPerSide.xyz;
    const float solarHorizonFraction = hasSolarDisc
        ? evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUpUnit)
        : (dot(radialUpUnit, sunDirectionUnit) > 0.0 ? 1.0 : 0.0);
    const float solarEclipseVisibility =
        (solarHorizonFraction > 0.0 && uniforms.regionalGeometry.y != 0u)
            ? evaluatePlanetSolarVisibility(planetCenteredPosition, radialUpUnit, uniforms.localEclipseGeometry)
            : 1.0;

    float directSolarVisibility = solarHorizonFraction * solarEclipseVisibility;
    if (directSolarVisibility > 0.0 &&
        (!skipBackfacingHorizonShadows || dot(baseSurfaceNormalUnit, sunDirectionUnit) > -0.06)) {
        directSolarVisibility *= evaluateWaterShadowVisibility(
            uniforms, chartPositionMeters, waterElevationMeters, radialUpUnit, sunDirectionUnit, planetRadiusMeters,
            uniforms.localObserverAndSolarRadiusRadians.w, clipmapOuterFadeWeight, baseClipmapRingIndex,
            atmospherePressureScale, minimumHorizonShadowStartDistanceMeters
        );
    }

    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 directMoonTransmittanceRgb = float3(-1.0, -1.0, -1.0);
    float3 directMoonIrradianceOverPiRgb = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    if (lunarIrradianceScale > 1.0e-5) {
        const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
        if (moonDirectionLength > 1.0e-5) {
            moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
            float directMoonVisibility = smoothstep(-0.02, 0.04, dot(radialUpUnit, moonDirectionUnit));
            const float solarUpwardWeight = directSolarVisibility * saturate(dot(radialUpUnit, sunDirectionUnit));
            if (directMoonVisibility > 0.0 && solarUpwardWeight < 0.05 &&
                (!skipBackfacingHorizonShadows || dot(baseSurfaceNormalUnit, moonDirectionUnit) > -0.06)) {
                directMoonVisibility *= evaluateWaterShadowVisibility(
                    uniforms, chartPositionMeters, waterElevationMeters, radialUpUnit, moonDirectionUnit,
                    planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex, atmospherePressureScale,
                    minimumHorizonShadowStartDistanceMeters
                );
            }
            const float3 lunarLightTintRgb = evaluateSurfaceLunarLightTintRgb(
                uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale
            );
            directMoonIrradianceOverPiRgb = evaluateSurfaceDirectMoonIrradianceOverPiWithLookup(
                directTransmittanceTexture, lookupUniforms, surfacePointMeters, moonDirectionUnit, planetRadiusMeters,
                uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale, uniforms.atmosphericOptics,
                lunarLightTintRgb, directMoonVisibility, lunarIrradianceScale, directMoonTransmittanceRgb
            );
            if (directMoonVisibility <= 0.0) {
                directMoonTransmittanceRgb = float3(-1.0, -1.0, -1.0);
            }
        }
    }

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradianceRgb = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(
        uniforms.surfaceClipmap, chartPositionMeters, radialUpUnit, baseSurfaceNormalUnit, clipmapOuterFadeWeight,
        baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradianceRgb
    );

    const float upwardFacing = 0.5 + 0.5 * dot(baseSurfaceNormalUnit, radialUpUnit);
    const float skyDomeOcclusionFactor = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationFactor =
        smoothstep(-0.14, 0.22, dot(radialUpUnit, sunDirectionUnit)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float atmosphericWhiteFloorScale = lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float baseAmbientIrradiance =
        (0.020 + 0.016 * upwardFacing) * skyDomeOcclusionFactor * atmosphericWhiteFloorScale;
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * solarHorizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
        skyDomeOcclusionFactor;

    float3 directSunTransmittanceRgb = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoostRgb = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        directTransmittanceTexture, lookupUniforms, surfacePointMeters, baseSurfaceNormalUnit, sunDirectionUnit,
        planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, terrainSkyVisibility * terrainSkyVisibility, skyDomeOcclusionFactor,
        uniforms.atmosphericOptics, directSunTransmittanceRgb, atmosphericSkyDomeBoostRgb
    );

    WaterIncidentLightingState lighting;
    lighting.sunDirectionUnit = sunDirectionUnit;
    lighting.moonDirectionUnit = moonDirectionUnit;
    lighting.directSunTransmittanceRgb = directSunTransmittanceRgb;
    lighting.directMoonTransmittanceRgb = directMoonTransmittanceRgb;
    lighting.directSolarIrradianceOverPiRgb = directSunTransmittanceRgb *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    lighting.directMoonIrradianceOverPiRgb = directMoonIrradianceOverPiRgb;
    lighting.diffuseSkyAndBounceIrradianceRgb =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoostRgb +
        unifiedBounceIrradianceRgb;
    lighting.solarHorizonFraction = solarHorizonFraction;
    lighting.solarEclipseVisibility = solarEclipseVisibility;
    lighting.skyDomeOcclusionFactor = skyDomeOcclusionFactor;
    return lighting;
}
