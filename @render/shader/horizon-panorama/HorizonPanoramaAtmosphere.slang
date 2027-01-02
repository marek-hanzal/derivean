// Cohesive LUT-assisted 8-band [380, 740] nm CIE 1931 spectral aerial perspective integration (313 lines) for the
// 50-250 km Horizon Panoramic Cache: shares the exact Rayleigh/Mie/ozone/twilight/absorption/fog/thermal/eclipse laws
// with PlanetSurfaceSky and AerialPerspectiveFroxels while reading the cached 256x64 direct transmittance lookup texture.
// References: Bruneton & Neyret (2008); Hillaire (2020); Burkholder & Talukdar (1994); Lee (2015);
// Lynch & Livingston (2001); Jendersie & d'Eon (2023); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "eclipse-light/EclipseAtmosphericInscatter.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "world/AtmosphericCloudCompositing.slang"
#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/MieScatteringPhase.slang"
#include "world/PlanetaryRayGeometry.slang"

static const int horizonPanoramaAtmosphereStepCount = 3;

// Fast analytical Beer-Lambert fallback used strictly when the 256x64 direct transmittance lookup is unavailable.
float3 evaluateHorizonAnalyticalDirectTransmittance(float sampleAltitudeMeters, float solarZenithCosine,
                                                    float scaleHeightMeters, float mieScaleHeightRatio,
                                                    float3 physicalRayleigh, float3 physicalMieAndAbsorption) {
    const float airMass =
        1.0 / max(solarZenithCosine + 0.15 * pow(max(solarZenithCosine + 0.068, 1.0e-4), -1.253), 0.04);
    const float rayleighColumn = exp(-max(sampleAltitudeMeters, 0.0) / max(scaleHeightMeters, 1.0));
    const float mieColumn = exp(-max(sampleAltitudeMeters, 0.0) / max(scaleHeightMeters * mieScaleHeightRatio, 1.0));
    return exp(-(physicalRayleigh * rayleighColumn + physicalMieAndAbsorption * mieColumn) * min(airMass, 38.0));
}

float4 evaluateHorizonPanoramaFourBandSource(
    float4 rayleighCrossSection, float4 chappuisOzoneCrossSection, float rayleighOpticalDepth550, float4 mieBands,
    float4 absorptionBands, float4 mieAndAbsorptionBands, float4 tintBands, float4 groundFogAlbedoBands,
    float4 lowerThermalBands, float4 sunlightBands, float rayleighDensity, float mieDensity, float fogDensity,
    float rayleighScale, float mieScale, float ozoneExtinctionScale, float fogExtinctionSample,
    float groundFogVerticalOpticalDepth, float mieAsymmetry, float multiScatterWeight, float solarLuminosityScale,
    float sampleSolarZenith, float rayleighPhase, float miePhase, float fogForwardPhase, float multiScatterScale,
    float thinFogFillScale, float smoothUpward, bool hasSolarContribution, bool hasLocalGroundFog,
    bool hasThermalUnderglow, float twilightOzoneSlantColumn, out float4 totalExtinctionOut
) {
    const float4 rayleighExtinction = rayleighCrossSection * (rayleighOpticalDepth550 * rayleighScale);
    const float4 mieExtinction = mieBands * mieScale;
    totalExtinctionOut = rayleighExtinction + mieAndAbsorptionBands * mieScale +
                         chappuisOzoneCrossSection * ozoneExtinctionScale +
                         float4(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
    const float4 inverseTotal =
        float4(1.0, 1.0, 1.0, 1.0) / max(totalExtinctionOut, float4(1.0e-12, 1.0e-12, 1.0e-12, 1.0e-12));
    const float4 airSingleScatter = (rayleighExtinction + mieExtinction) * inverseTotal;
    const float isotropicWeight = 1.0 - mieAsymmetry;

    float4 sourceRadiance = float4(0.0, 0.0, 0.0, 0.0);
    if (hasSolarContribution) {
        const float fogTransportAbove = groundFogVerticalOpticalDepth * (isotropicWeight * fogDensity);
        const float4 transportAbove = rayleighCrossSection * (rayleighOpticalDepth550 * rayleighDensity) +
                                      mieBands * (isotropicWeight * mieDensity) +
                                      float4(fogTransportAbove, fogTransportAbove, fogTransportAbove, fogTransportAbove);
        const float4 twilightOzoneTransmittance = twilightOzoneSlantColumn > 1.0e-5
            ? exp(-chappuisOzoneCrossSection * twilightOzoneSlantColumn)
            : float4(1.0, 1.0, 1.0, 1.0);
        const float4 multiScatter =
            tintBands * twilightOzoneTransmittance *
            evaluateFourBandTopDownPenetration(transportAbove, multiScatterWeight, max(sampleSolarZenith, 0.0)) *
            multiScatterScale;
        float4 solarContribution =
            ((rayleighExtinction * rayleighPhase + mieExtinction * miePhase) * inverseTotal) *
                (sunlightBands * referenceSolarIrradianceScale) +
            airSingleScatter * multiScatter;
        if (hasLocalGroundFog) {
            const float4 fogShare = fogExtinctionSample * inverseTotal;
            solarContribution += fogShare * groundFogAlbedoBands *
                                 (sunlightBands * (fogForwardPhase * referenceSolarIrradianceScale) + multiScatter +
                                  tintBands * thinFogFillScale);
        }
        sourceRadiance += solarContribution * solarLuminosityScale;
    }

    if (hasThermalUnderglow) {
        const float thermalScale = 0.45 * lerp(1.0, 1.22 - 0.64 * smoothUpward, multiScatterWeight);
        const float belowRayleigh = saturate(1.0 - rayleighDensity);
        const float belowMie = saturate(1.0 - mieDensity);
        const float4 transportBelow = rayleighCrossSection * (rayleighOpticalDepth550 * belowRayleigh) +
                                      mieBands * (isotropicWeight * belowMie);
        sourceRadiance += airSingleScatter * lowerThermalBands *
                          (thermalScale * exp(-1.66 * absorptionBands * belowMie) /
                           (float4(1.0, 1.0, 1.0, 1.0) + 0.75 * transportBelow));
    }
    return sourceRadiance;
}

void evaluateHorizonPanoramaAerialPerspective(
    Sampler2D<half4> directTransmittanceTexture, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    PlanetSurfaceUniforms surfaceUniforms, float3 observerPositionMeters, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float hitDistanceMeters, out float3 airTransmittanceOut, out float3 airInscatterOut
) {
    airTransmittanceOut = float3(1.0, 1.0, 1.0);
    airInscatterOut = float3(0.0, 0.0, 0.0);

    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    if (atmospherePressureScale <= 0.0 || hitDistanceMeters <= 1.0) {
        return;
    }

    const UnpackedAtmosphericOptics unpacked = unpackAtmosphericOptics(surfaceUniforms.atmosphericOptics);
    const bool includeMieColumn =
        max(unpacked.physicalMieAndAbsorption.x,
            max(unpacked.physicalMieAndAbsorption.y, unpacked.physicalMieAndAbsorption.z)) > 1.0e-7;
    const bool hasStratosphericOzone = unpacked.stratosphericOzoneColumnScale > 1.0e-7 &&
        unpacked.stratosphericOzoneHalfWidthMeters > 1.0;
    const bool hasLocalGroundFog = unpacked.groundFogExtinctionPerMeter > 1.0e-9;
    if (unpacked.rayleighOpticalDepth550 <= 1.0e-7 && !includeMieColumn && !hasLocalGroundFog && !hasStratosphericOzone) {
        return;
    }

    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const float safeScaleHeightMeters = max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float inverseMieScaleHeight = inverseScaleHeight / unpacked.mieScaleHeightRatio;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;

    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float atmosphereDiscriminant =
        atmosphereRadiusMeters * atmosphereRadiusMeters - rayFrame.impactDistanceSquared;
    if (atmosphereDiscriminant <= 0.0) {
        return;
    }
    const float atmosphereHalfChordMeters = sqrt(atmosphereDiscriminant);
    const float segmentStartMeters = max(rayFrame.observerProjectionMeters, -atmosphereHalfChordMeters);
    const float segmentEndMeters = min(atmosphereHalfChordMeters, rayFrame.observerProjectionMeters + hitDistanceMeters);
    if (segmentEndMeters <= segmentStartMeters) {
        return;
    }

    const float solarLuminosityScale = max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0);
    const bool hasSolarContribution = solarLuminosityScale > 0.0;
    const bool enableLunarEclipse = surfaceUniforms.regionalGeometry.y != 0u;
    const bool useTransmittanceLookup = atmosphereLookupUniforms.aerialRangeAndLookupFlags.w > 0.5;
    const float solarAngularRadiusRadians = max(surfaceUniforms.localObserverAndSolarRadiusRadians.w, 0.0);

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float rayleighPhase = evaluateRayleighPhase(cosineScatteringAngle);
    const float miePhase = evaluateAtmosphericMieScatteringPhase(
        cosineScatteringAngle, unpacked.mieAsymmetry, 8.5 * atmosphericInverseFourPi
    );
    const float fogForwardPhase =
        lerp(atmosphericInverseFourPi, min(miePhase, 5.5 * atmosphericInverseFourPi), 0.65);
    const float aureoleStrength = (0.32 + 0.28 * unpacked.mieAsymmetry) *
        (cosineScatteringAngle > 1.0e-5
             ? pow(cosineScatteringAngle, lerp(4.0, 2.2, unpacked.multiScatterWeight))
             : 0.0);
    const float eclipseUmbraTransportWeight =
        (enableLunarEclipse && hasSolarContribution)
            ? evaluateEclipseUmbraHorizontalTransportWeight(
                  surfaceUniforms.localEclipseGeometry, planetRadiusMeters, safeScaleHeightMeters,
                  solarLuminosityScale, true)
            : 0.0;

    const float4 shortMieBands = interpolateRgbToShortBands(unpacked.physicalMie);
    const float4 shortAbsorptionBands = interpolateRgbToShortBands(unpacked.physicalAbsorption);
    const float4 shortMieAndAbsorptionBands = shortMieBands + shortAbsorptionBands;
    const float4 longMieBands = interpolateRgbToLongBands(unpacked.physicalMie);
    const float4 longAbsorptionBands = interpolateRgbToLongBands(unpacked.physicalAbsorption);
    const float4 longMieAndAbsorptionBands = longMieBands + longAbsorptionBands;
    const float4 shortGroundFogAlbedo =
        hasLocalGroundFog ? interpolateRgbToShortBands(unpacked.groundFogAlbedo) : float4(0.0, 0.0, 0.0, 0.0);
    const float4 longGroundFogAlbedo =
        hasLocalGroundFog ? interpolateRgbToLongBands(unpacked.groundFogAlbedo) : float4(0.0, 0.0, 0.0, 0.0);
    const bool hasThermalUnderglow =
        max(unpacked.lowerThermalRadiance.x, max(unpacked.lowerThermalRadiance.y, unpacked.lowerThermalRadiance.z)) >
        1.0e-5;
    const float4 shortLowerThermal =
        hasThermalUnderglow ? resolveLowerThermalShortBands(surfaceUniforms.atmosphericOptics, unpacked.lowerThermalRadiance)
                            : float4(0.0, 0.0, 0.0, 0.0);
    const float4 longLowerThermal =
        hasThermalUnderglow ? resolveLowerThermalLongBands(surfaceUniforms.atmosphericOptics, unpacked.lowerThermalRadiance)
                            : float4(0.0, 0.0, 0.0, 0.0);

    const float lowestRayMeters = clamp(0.0, segmentStartMeters, segmentEndMeters);
    const float spacingScaleMeters = max(2.5 * safeScaleHeightMeters, 18000.0);
    const float hyperbolicStart =
        safeAtmosphericInverseHyperbolicSine((segmentStartMeters - lowestRayMeters) / spacingScaleMeters);
    const float hyperbolicEnd =
        safeAtmosphericInverseHyperbolicSine((segmentEndMeters - lowestRayMeters) / spacingScaleMeters);
    const float hyperbolicStep = (hyperbolicEnd - hyperbolicStart) / float(horizonPanoramaAtmosphereStepCount);
    float positiveExponential = exp(hyperbolicStart);
    float negativeExponential = 1.0 / max(positiveExponential, 1.0e-30);
    const float stepPositiveExponential = exp(hyperbolicStep);
    const float stepNegativeExponential = 1.0 / stepPositiveExponential;

    float4 accumulatedShort = float4(0.0, 0.0, 0.0, 0.0);
    float4 accumulatedLong = float4(0.0, 0.0, 0.0, 0.0);
    float4 transmittanceShort = float4(1.0, 1.0, 1.0, 1.0);
    float4 transmittanceLong = float4(1.0, 1.0, 1.0, 1.0);

    for (int stepIndex = 0; stepIndex < horizonPanoramaAtmosphereStepCount; ++stepIndex) {
        const float leftMeters =
            (stepIndex == 0)
                ? segmentStartMeters
                : (lowestRayMeters + 0.5 * spacingScaleMeters * (positiveExponential - negativeExponential));
        positiveExponential *= stepPositiveExponential;
        negativeExponential *= stepNegativeExponential;
        const float rightMeters =
            (stepIndex == horizonPanoramaAtmosphereStepCount - 1)
                ? segmentEndMeters
                : (lowestRayMeters + 0.5 * spacingScaleMeters * (positiveExponential - negativeExponential));

        const float stepMeters = max(0.0, rightMeters - leftMeters);
        const float midpointMeters = 0.5 * (leftMeters + rightMeters);
        const float sampleRadiusSquared = rayFrame.impactDistanceSquared + midpointMeters * midpointMeters;
        const float sampleRadiusMeters = sqrt(max(sampleRadiusSquared, 1.0));
        const float sampleAltitudeMeters = max(0.0, sampleRadiusMeters - planetRadiusMeters);
        const float rayleighDensity = exp(-sampleAltitudeMeters * inverseScaleHeight);
        const float mieDensity = exp(-sampleAltitudeMeters * inverseMieScaleHeight);
        const float fogDensity =
            hasLocalGroundFog ? exp(-sampleAltitudeMeters / unpacked.groundFogScaleHeightMeters) : 0.0;
        const float fogExtinctionSample = hasLocalGroundFog ? (unpacked.groundFogExtinctionPerMeter * fogDensity) : 0.0;
        const float3 samplePosition = rayFrame.closestPointMeters + viewDirectionUnit * midpointMeters;
        const float inverseSampleRadius = 1.0 / max(sampleRadiusMeters, 1.0);
        const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseSampleRadius;
        const float smoothUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));

        float sampleSolarZenith = 0.0;
        float multiScatterScale = 0.0;
        float thinFogFillScale = 0.0;
        float twilightOzoneSlantColumn = 0.0;
        float3 tintWarmthRgb = float3(1.0, 1.0, 1.0);
        float3 sunTransmittanceRgb = float3(0.0, 0.0, 0.0);
        float directSunVisibility = 0.0;
        if (hasSolarContribution) {
            sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseSampleRadius;
            const float horizonRadiusRatio = planetRadiusMeters / max(sampleRadiusMeters, 1.0);
            const float horizonCosine = -sqrt(max(0.0, 1.0 - horizonRadiusRatio * horizonRadiusRatio));
            const float limbWidth = max(solarAngularRadiusRadians, 0.002);
            const float lunarSolarVisibility =
                enableLunarEclipse
                    ? evaluateLunarSolarVisibilityAtRadii(samplePosition / planetRadiusMeters,
                                                          surfaceUniforms.localEclipseGeometry)
                    : 1.0;
            directSunVisibility =
                smoothstep(horizonCosine - limbWidth, horizonCosine + limbWidth, sampleSolarZenith) *
                lunarSolarVisibility;
            if (directSunVisibility > 1.0e-4) {
                sunTransmittanceRgb =
                    useTransmittanceLookup
                        ? sampleAtmosphereDirectTransmittanceLookup(directTransmittanceTexture, sampleAltitudeMeters,
                                                                    sampleSolarZenith, planetRadiusMeters,
                                                                    safeScaleHeightMeters)
                        : evaluateHorizonAnalyticalDirectTransmittance(
                              sampleAltitudeMeters, sampleSolarZenith, safeScaleHeightMeters,
                              unpacked.mieScaleHeightRatio, unpacked.physicalRayleigh,
                              unpacked.physicalMieAndAbsorption);
            }
            const float diffuseSolarVisibility = evaluateTwilightDiffuseSolarVisibility(
                sampleSolarZenith, horizonCosine, directSunVisibility, planetRadiusMeters * inverseScaleHeight,
                unpacked.multiScatterWeight, lunarSolarVisibility);
            twilightOzoneSlantColumn = evaluateTwilightMultiScatterOzoneSlantColumn(
                sampleSolarZenith, unpacked.stratosphericOzoneColumnScale);
            const float eddingtonGradient = lerp(1.0, 0.54 + 0.86 * smoothUpward, unpacked.multiScatterWeight);
            const float solarAureole =
                aureoleStrength * smoothstep(-0.08, 0.22, sampleSolarZenith) * lunarSolarVisibility;
            multiScatterScale = unpacked.multiScatterWeight * 0.45 *
                                (diffuseSolarVisibility * eddingtonGradient + solarAureole) *
                                referenceSolarIrradianceOverPi;
            thinFogFillScale = (1.0 - unpacked.multiScatterWeight) * 0.16 * diffuseSolarVisibility *
                               referenceSolarIrradianceOverPi;
            tintWarmthRgb = unpacked.multiScatterTint *
                            evaluateDenseTwilightWarmth(sampleSolarZenith, unpacked.multiScatterWeight);
            if (eclipseUmbraTransportWeight > 1.0e-4 && lunarSolarVisibility < 0.999) {
                const float4 eclipseMultiScatter = evaluateEclipseUmbraInscatterTintAndScale(
                    eclipseUmbraTransportWeight, lunarSolarVisibility, sampleSolarZenith, rayleighDensity,
                    viewUpCosine, referenceSolarIrradianceOverPi, multiScatterScale, tintWarmthRgb);
                tintWarmthRgb = eclipseMultiScatter.xyz;
                multiScatterScale = eclipseMultiScatter.w;
            }
        }

        const float ozoneExtinctionScale = hasStratosphericOzone
            ? (unpacked.stratosphericOzoneColumnScale * evaluateStratosphericOzoneDensityPerMeter(
                   sampleAltitudeMeters, unpacked.stratosphericOzoneCenterAltitudeMeters,
                   unpacked.stratosphericOzoneHalfWidthMeters))
            : 0.0;
        float4 shortExtinction;
        const float4 shortSource = evaluateHorizonPanoramaFourBandSource(
            spectralRayleighCrossSectionShort, spectralChappuisOzoneOpticalDepthShort, unpacked.rayleighOpticalDepth550,
            shortMieBands, shortAbsorptionBands, shortMieAndAbsorptionBands, interpolateRgbToShortBands(tintWarmthRgb),
            shortGroundFogAlbedo, shortLowerThermal, interpolateRgbToShortBands(sunTransmittanceRgb) * directSunVisibility,
            rayleighDensity, mieDensity, fogDensity, rayleighDensity * inverseScaleHeight,
            mieDensity * inverseMieScaleHeight, ozoneExtinctionScale, fogExtinctionSample,
            unpacked.groundFogVerticalOpticalDepth, unpacked.mieAsymmetry, unpacked.multiScatterWeight,
            solarLuminosityScale, sampleSolarZenith, rayleighPhase, miePhase, fogForwardPhase, multiScatterScale,
            thinFogFillScale, smoothUpward, hasSolarContribution, hasLocalGroundFog, hasThermalUnderglow,
            twilightOzoneSlantColumn, shortExtinction);
        float4 longExtinction;
        const float4 longSource = evaluateHorizonPanoramaFourBandSource(
            spectralRayleighCrossSectionLong, spectralChappuisOzoneOpticalDepthLong, unpacked.rayleighOpticalDepth550,
            longMieBands, longAbsorptionBands, longMieAndAbsorptionBands, interpolateRgbToLongBands(tintWarmthRgb),
            longGroundFogAlbedo, longLowerThermal, interpolateRgbToLongBands(sunTransmittanceRgb) * directSunVisibility,
            rayleighDensity, mieDensity, fogDensity, rayleighDensity * inverseScaleHeight,
            mieDensity * inverseMieScaleHeight, ozoneExtinctionScale, fogExtinctionSample,
            unpacked.groundFogVerticalOpticalDepth, unpacked.mieAsymmetry, unpacked.multiScatterWeight,
            solarLuminosityScale, sampleSolarZenith, rayleighPhase, miePhase, fogForwardPhase, multiScatterScale,
            thinFogFillScale, smoothUpward, hasSolarContribution, hasLocalGroundFog, hasThermalUnderglow,
            twilightOzoneSlantColumn, longExtinction);

        accumulateFourBandStep(shortExtinction, shortSource, stepMeters, accumulatedShort, transmittanceShort);
        accumulateFourBandStep(longExtinction, longSource, stepMeters, accumulatedLong, transmittanceLong);
        const float4 peakTransmittance = max(transmittanceShort, transmittanceLong);
        if (max(max(peakTransmittance.x, peakTransmittance.y), max(peakTransmittance.z, peakTransmittance.w)) < 1.0e-6) {
            break;
        }
    }

    airTransmittanceOut = projectSpectralBandEightTransmittanceToRgb(transmittanceShort, transmittanceLong);
    airInscatterOut = projectSpectralBandEightRadianceToRgb(accumulatedShort, accumulatedLong);
}
