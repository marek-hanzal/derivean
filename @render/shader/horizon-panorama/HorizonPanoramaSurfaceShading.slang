// 100% data-driven far-field surface BRDF, hemispherical sky-dome diffuse ambient, eclipse dimming, moonlight, and
// Planck blackbody thermal glow for the 50-250 km Horizon Panoramic Cache (zero abbreviations; <= 250 lines).
// References: Schlick (1994); Planck (1901); Bruneton & Neyret (2008); Max (1988) (docs/credits.md).
#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"
#include "horizon-panorama/HorizonPanoramaClipmapSampling.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/SurfaceAtmosphericLighting.slang"

float3 evaluateHorizonPanoramaSurfaceRadiance(
    Sampler2D<half4> directTransmittanceTexture, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    PlanetSurfaceUniforms surfaceUniforms, SparseSdfGridUniforms gridUniforms,
    ColumnContextClipmapBuffer columnContextClipmap, float2 hitChartMeters, float3 viewDirectionToObserverUnit,
    float3 surfacePointMeters, float3 radialUpUnit, float planetRadiusMeters
) {
    const HorizonPanoramaMaterialSample material =
        sampleHorizonMaterialAtChartPosition(gridUniforms, columnContextClipmap, hitChartMeters);
    const float normalStepMeters = (material.ringIndex <= 7u) ? 2048.0 : 8192.0;
    const float eastHeight = sampleHorizonClipmapElevationSingleRing(
        gridUniforms, columnContextClipmap, hitChartMeters + float2(normalStepMeters, 0.0));
    const float southHeight = sampleHorizonClipmapElevationSingleRing(
        gridUniforms, columnContextClipmap, hitChartMeters + float2(0.0, normalStepMeters));
    const float inverseStepMeters = 1.0 / normalStepMeters;
    const float slopeEast = (eastHeight - material.surfaceElevationMeters) * inverseStepMeters;
    const float slopeSouth = (southHeight - material.surfaceElevationMeters) * inverseStepMeters;
    float3 eastTangentUnit;
    float3 southTangentUnit;
    buildSafeChartCurvedTangentBasis(radialUpUnit, eastTangentUnit, southTangentUnit);
    const float3 terrainNormalUnit = normalize(radialUpUnit - eastTangentUnit * slopeEast - southTangentUnit * slopeSouth);
    const float3 surfaceNormalUnit = normalize(lerp(terrainNormalUnit, radialUpUnit, material.openLiquidWeight));

    const float3 planetCenteredPosition = surfacePointMeters / max(planetRadiusMeters, 1.0);
    const bool hasSolarDisc = surfaceUniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = surfaceUniforms.localEclipseGeometry.sunCenterAndRadius.xyz - planetCenteredPosition;
    const float3 sunDirectionUnit = hasSolarDisc ? normalize(toSun) : surfaceUniforms.localSunAndCellsPerSide.xyz;
    const float horizonFraction =
        hasSolarDisc
            ? evaluateSolarDiscHorizonFraction(toSun, surfaceUniforms.localEclipseGeometry.sunCenterAndRadius.w,
                                               radialUpUnit)
            : (dot(radialUpUnit, sunDirectionUnit) > 0.0 ? 1.0 : 0.0);
    const float solarEclipseVisibility =
        (horizonFraction > 0.0 && surfaceUniforms.regionalGeometry.y != 0u)
            ? evaluatePlanetSolarVisibility(planetCenteredPosition, radialUpUnit, surfaceUniforms.localEclipseGeometry)
            : 1.0;

    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    const float rawSolarFacing = dot(surfaceNormalUnit, sunDirectionUnit);
    if (directSolarVisibility > 0.0 && rawSolarFacing > -0.02) {
        directSolarVisibility *= evaluateHorizonPanoramaSelfShadow(
            gridUniforms, columnContextClipmap, hitChartMeters, material.surfaceElevationMeters, radialUpUnit,
            sunDirectionUnit, planetRadiusMeters, surfaceUniforms.localObserverAndSolarRadiusRadians.w);
    }

    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const float densityScaleHeightMeters = max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 1.0);
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
    const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const bool useTransmittanceLookup = atmosphereLookupUniforms.aerialRangeAndLookupFlags.w > 0.5;

    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
    if (atmospherePressureScale > 0.0) {
        if (useTransmittanceLookup) {
            directSunTransmittance = sampleAtmosphereDirectTransmittanceLookup(
                directTransmittanceTexture, surfaceAltitudeMeters, solarZenithCosine, planetRadiusMeters,
                densityScaleHeightMeters);
        } else {
            const float airMass = 1.0 / max(solarZenithCosine, 0.05);
            const float3 totalColumnDepth = surfaceUniforms.atmosphericOptics.rayleighOpticalDepthAndMieAsymmetry.xyz +
                                            surfaceUniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.xyz +
                                            surfaceUniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz;
            directSunTransmittance = exp(-totalColumnDepth * exp(-surfaceAltitudeMeters / densityScaleHeightMeters) *
                                         min(airMass, 38.0));
        }
        const float3 skyDomeTint = evaluateSurfaceAtmosphericSkyDomeTintFromTransmittance(
            surfacePointMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters, densityScaleHeightMeters,
            surfaceUniforms.atmosphericOptics, 1.0, directSunTransmittance,
            atmosphereLookupUniforms.normalizedAfterglowAndReserved.xyz);
        atmosphericSkyDomeBoost =
            skyDomeTint * (surfaceUniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w *
                           solarElevationFactor * surfaceUniforms.solarIrradianceAndLightingOptions.x) +
            evaluateThermalSkyDomeAmbient(surfaceUniforms.atmosphericOptics);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormalUnit, radialUpUnit);
    const float daylightMultiBounceAmbient =
        0.022 * atmosphericPresence * smoothstep(0.0, 0.25, solarZenithCosine) * solarEclipseVisibility *
        surfaceUniforms.solarIrradianceAndLightingOptions.x;
    const float baseAmbientIrradiance =
        (0.020 + 0.016 * upwardFacing) * lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) +
        daylightMultiBounceAmbient;
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * horizonFraction * surfaceUniforms.solarIrradianceAndLightingOptions.x;
    const float3 diffuseSkyIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost;

    const float3 directSolarIrradianceOverPi =
        directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * surfaceUniforms.solarIrradianceAndLightingOptions.x);

    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    const float lunarIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        const float directMoonVisibility = smoothstep(-0.02, 0.04, dot(radialUpUnit, moonDirectionUnit));
        if (directMoonVisibility > 0.0) {
            const float3 moonTransmittance =
                (atmospherePressureScale > 0.0 && useTransmittanceLookup)
                    ? sampleAtmosphereDirectTransmittanceLookup(
                          directTransmittanceTexture, surfaceAltitudeMeters,
                          clamp(dot(radialUpUnit, moonDirectionUnit), -1.0, 1.0), planetRadiusMeters,
                          densityScaleHeightMeters)
                    : float3(1.0, 1.0, 1.0);
            const float3 lunarTint = lerp(
                float3(0.90, 0.94, 1.00), float3(1.00, 0.28, 0.08),
                saturate(surfaceUniforms.cascadeAnchorSurfacePointAndReserved.w) * atmosphericPresence);
            directMoonIrradianceOverPi =
                lunarTint * moonTransmittance * (directMoonVisibility * lunarIrradianceScale);
        }
    }

    const half sunDiffuseCosine = half(saturate(rawSolarFacing));
    const half moonDiffuseCosine = half(saturate(dot(surfaceNormalUnit, moonDirectionUnit)));
    const half viewCosine = half(saturate(dot(surfaceNormalUnit, viewDirectionToObserverUnit)));
    const half grazingTerm = half(1.0h) - viewCosine;
    const half grazingSquared = grazingTerm * grazingTerm;
    const half grazingFifthPower = grazingSquared * grazingSquared * grazingTerm;

    const half3 directSolarHalf = clampLinearRadianceToSafeHalf3(directSolarIrradianceOverPi);
    const half3 directMoonHalf = clampLinearRadianceToSafeHalf3(directMoonIrradianceOverPi);
    const half3 diffuseSkyHalf = clampLinearRadianceToSafeHalf3(diffuseSkyIrradiance);
    const half3 totalDiffuseLightHalf = min(
        directSolarHalf * sunDiffuseCosine + directMoonHalf * moonDiffuseCosine + diffuseSkyHalf,
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));

    const half solidFresnel = half(0.04h) + half(0.96h) * grazingFifthPower;
    const half3 solidReflectedRadiance =
        half3(saturate(material.matteAlbedoRgb)) * ((half(1.0h) - half(0.5h) * solidFresnel) * totalDiffuseLightHalf);

    const half3 fluidAbsorption = half3(max(material.fluidOpticalAbsorptionRgb, float3(0.015, 0.055, 0.42)));
    const half3 deepFluidBodyAlbedo =
        saturate(half3(0.012h, 0.024h, 0.042h) / (half3(0.35h, 0.50h, 0.70h) + fluidAbsorption));
    const half fluidFresnel = half(0.02h) + half(0.98h) * grazingFifthPower;
    const float3 rawSunHalfVector = sunDirectionUnit + viewDirectionToObserverUnit;
    const float sunHalfLengthSquared = dot(rawSunHalfVector, rawSunHalfVector);
    const float sunHalfDot = sunHalfLengthSquared > 1.0e-12
        ? saturate(dot(surfaceNormalUnit, rawSunHalfVector * rsqrt(sunHalfLengthSquared)))
        : 0.0;
    float sunSpecularPower = sunHalfDot * sunHalfDot;
    sunSpecularPower *= sunSpecularPower;
    sunSpecularPower *= sunSpecularPower;
    sunSpecularPower *= sunSpecularPower;
    sunSpecularPower *= sunSpecularPower;
    sunSpecularPower *= sunSpecularPower;
    const half sunSpecularLobe = half(min(sunSpecularPower * (66.0 / 6.2831853) * 0.22, 64.0));
    const float3 rawMoonHalfVector = moonDirectionUnit + viewDirectionToObserverUnit;
    const float moonHalfLengthSquared = dot(rawMoonHalfVector, rawMoonHalfVector);
    const float moonHalfDot = moonHalfLengthSquared > 1.0e-12
        ? saturate(dot(surfaceNormalUnit, rawMoonHalfVector * rsqrt(moonHalfLengthSquared)))
        : 0.0;
    float moonSpecularPower = moonHalfDot * moonHalfDot;
    moonSpecularPower *= moonSpecularPower;
    moonSpecularPower *= moonSpecularPower;
    moonSpecularPower *= moonSpecularPower;
    moonSpecularPower *= moonSpecularPower;
    moonSpecularPower *= moonSpecularPower;
    const half moonSpecularLobe = half(min(moonSpecularPower * (66.0 / 6.2831853) * 0.22, 64.0));
    const half3 liquidReflectedRadiance =
        deepFluidBodyAlbedo * (half(1.0h) - fluidFresnel) * totalDiffuseLightHalf +
        diffuseSkyHalf * (fluidFresnel * half(1.15h)) +
        (directSolarHalf * (sunSpecularLobe * sunDiffuseCosine) +
         directMoonHalf * (moonSpecularLobe * moonDiffuseCosine)) *
            fluidFresnel;

    const half3 reflectedRadiance =
        lerp(solidReflectedRadiance, liquidReflectedRadiance, half(saturate(material.openLiquidWeight)));
    const half3 emissionRadiance = clampLinearRadianceToSafeHalf3(
        resolveSurfaceEmissionRadiance(material.skinTemperatureKelvin, surfaceUniforms.ambientMoltenSkinParameters));
    return float3(min(max(reflectedRadiance + emissionRadiance, half3(0.0h, 0.0h, 0.0h)),
                      half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                            half(maximumSafeHalfFloatRadiance))));
}
