// Cohesive hyperbolic-sine density-aware atmospheric shell segment quadrature (276 lines) integrated across 8
// CIE 1931 [380, 740] nm bands via native float4 halves (420.9..524.6 nm + 558.2..663.4 nm) with stratospheric
// Chappuis ozone absorption, spherical Earth's Shadow / Belt of Venus twilight transfer, and distance-ordered clouds.
// References: Bruneton & Neyret (2008); Hillaire (2020); Burkholder & Talukdar (1994); Lee (2015);
// Lynch & Livingston (2001); Chandrasekhar (1960); Eddington (1916); Meador & Weaver (1980);
// van de Hulst (1980); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "eclipse-light/EclipseAtmosphericInscatter.slang"
#include "world/AtmosphericCloudCompositing.slang"
#include "world/AtmosphericSampleSource.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/MieScatteringPhase.slang"
#include "world/PlanetaryRayGeometry.slang"

float3 evaluateAtmosphericShellSegment(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 closestPointMeters, float impactDistanceSquared, float segmentStartMeters, float segmentEndMeters,
    float planetRadiusMeters, float densityScaleHeightMeters, float spacingScaleMeters, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, int sampleCount,
    out float3 segmentTotalTransmittance,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    bool enableLocalGroundFog = true,
    float3 cloud0Radiance = float3(0.0, 0.0, 0.0), float cloud0Transmittance = 1.0, float cloud0SplitRayMeters = -1.0e30,
    float3 cloud1Radiance = float3(0.0, 0.0, 0.0), float cloud1Transmittance = 1.0, float cloud1SplitRayMeters = -1.0e30
) {
    segmentTotalTransmittance = float3(1.0, 1.0, 1.0);
    if (segmentEndMeters <= segmentStartMeters || sampleCount <= 0) {
        return float3(0.0, 0.0, 0.0);
    }

    AtmosphericOrderedCloudLayer layer0 = buildAtmosphericSegmentCloudLayer(
        cloud0Radiance, cloud0Transmittance, cloud0SplitRayMeters, segmentStartMeters
    );
    AtmosphericOrderedCloudLayer layer1 = buildAtmosphericSegmentCloudLayer(
        cloud1Radiance, cloud1Transmittance, cloud1SplitRayMeters, segmentStartMeters
    );

    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float rayleighOpticalDepth550 = unpackedOptics.rayleighOpticalDepth550;
    const float3 physicalMie = unpackedOptics.physicalMie;
    const float3 physicalAbsorption = unpackedOptics.physicalAbsorption;
    const float3 initialMieAndAbsorption = unpackedOptics.physicalMieAndAbsorption;
    const bool includeMieColumn =
        max(initialMieAndAbsorption.x, max(initialMieAndAbsorption.y, initialMieAndAbsorption.z)) > 1.0e-7;
    const bool hasStratosphericOzone = unpackedOptics.stratosphericOzoneColumnScale > 1.0e-7 &&
        unpackedOptics.stratosphericOzoneHalfWidthMeters > 1.0;
    const float fogExtinctionPerMeter = enableLocalGroundFog ? unpackedOptics.groundFogExtinctionPerMeter : 0.0;
    const bool hasLocalGroundFog = fogExtinctionPerMeter > 1.0e-9;
    if (rayleighOpticalDepth550 <= 1.0e-7 && !includeMieColumn && !hasLocalGroundFog && !hasStratosphericOzone) {
        return compositeTwoOrderedCloudLayersOnly(layer0, layer1, segmentTotalTransmittance);
    }

    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);

    const float mieAsymmetry = unpackedOptics.mieAsymmetry;
    const float multiScatterWeight = unpackedOptics.multiScatterWeight;
    const float mieScaleHeightRatio = unpackedOptics.mieScaleHeightRatio;
    const float sunGroundFogExtinctionPerMeter = unpackedOptics.groundFogExtinctionPerMeter;
    const float groundFogScaleHeightMeters = unpackedOptics.groundFogScaleHeightMeters;
    const float groundFogVerticalOpticalDepth = unpackedOptics.groundFogVerticalOpticalDepth;
    const float inverseGroundFogScaleHeight = 1.0 / groundFogScaleHeightMeters;
    const bool hasAnyGroundFog = hasLocalGroundFog || sunGroundFogExtinctionPerMeter > 1.0e-9;
    const float3 groundFogAlbedo = unpackedOptics.groundFogAlbedo;
    const float3 lowerThermalRadiance = unpackedOptics.lowerThermalRadiance;
    const bool hasThermalUnderglow =
        max(lowerThermalRadiance.x, max(lowerThermalRadiance.y, lowerThermalRadiance.z)) > 1.0e-5;
    const float3 multiScatterTint = unpackedOptics.multiScatterTint;
    const bool hasSolarContribution = solarLuminosityScale > 0.0;
    const float inversePlanetRadiusMeters = 1.0 / max(planetRadiusMeters, 1.0);
    const float multiScatterIrradianceScale = multiScatterWeight * 0.45 * referenceSolarIrradianceOverPi;
    const float thinFogFillIrradianceScale = (1.0 - multiScatterWeight) * 0.16 * referenceSolarIrradianceOverPi;

    // Hoist loop-invariant 8-band spectral interpolations and lower-boundary spectra out of the raymarch inner loop.
    const float4 shortMieBands = interpolateRgbToShortBands(physicalMie);
    const float4 shortAbsorptionBands = interpolateRgbToShortBands(physicalAbsorption);
    const float4 shortMieAndAbsorptionBands = shortMieBands + shortAbsorptionBands;
    const float4 shortGroundFogAlbedoBands =
        hasLocalGroundFog ? interpolateRgbToShortBands(groundFogAlbedo) : float4(0.0, 0.0, 0.0, 0.0);
    const float4 shortLowerThermalBands =
        hasThermalUnderglow ? resolveLowerThermalShortBands(optics, lowerThermalRadiance) : float4(0.0, 0.0, 0.0, 0.0);
    const float4 longMieBands = interpolateRgbToLongBands(physicalMie);
    const float4 longAbsorptionBands = interpolateRgbToLongBands(physicalAbsorption);
    const float4 longMieAndAbsorptionBands = longMieBands + longAbsorptionBands;
    const float4 longGroundFogAlbedoBands =
        hasLocalGroundFog ? interpolateRgbToLongBands(groundFogAlbedo) : float4(0.0, 0.0, 0.0, 0.0);
    const float4 longLowerThermalBands =
        hasThermalUnderglow ? resolveLowerThermalLongBands(optics, lowerThermalRadiance) : float4(0.0, 0.0, 0.0, 0.0);

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float rayleighPhase = evaluateRayleighPhase(cosineScatteringAngle);
    const float miePhase =
        evaluateAtmosphericMieScatteringPhase(cosineScatteringAngle, mieAsymmetry, 8.5 * atmosphericInverseFourPi);
    const float fogForwardPhase = lerp(atmosphericInverseFourPi, min(miePhase, 5.5 * atmosphericInverseFourPi), 0.65);
    const float aureoleStrength = (0.32 + 0.28 * mieAsymmetry) *
        (cosineScatteringAngle > 1.0e-5 ? pow(cosineScatteringAngle, lerp(4.0, 2.2, multiScatterWeight)) : 0.0);

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float planetRadiusInScaleHeights = planetRadiusMeters * inverseScaleHeight;
    const float inverseMieScaleHeight = inverseScaleHeight / mieScaleHeightRatio;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float eclipseUmbraTransportWeight = (enableLunarEclipse && hasSolarContribution)
        ? evaluateEclipseUmbraHorizontalTransportWeight(
              eclipseGeometry, planetRadiusMeters, safeScaleHeightMeters, solarLuminosityScale, true
          )
        : 0.0;

    const float lowestRayMeters = clamp(0.0, segmentStartMeters, segmentEndMeters);
    const float safeSpacingScaleMeters = max(spacingScaleMeters, 15000.0);
    const float halfSpacingScaleMeters = 0.5 * safeSpacingScaleMeters;
    const float hyperbolicStart =
        safeAtmosphericInverseHyperbolicSine((segmentStartMeters - lowestRayMeters) / safeSpacingScaleMeters);
    const float hyperbolicEnd =
        safeAtmosphericInverseHyperbolicSine((segmentEndMeters - lowestRayMeters) / safeSpacingScaleMeters);
    const float hyperbolicStep = (hyperbolicEnd - hyperbolicStart) / float(sampleCount);
    float positiveExponential = exp(hyperbolicStart);
    float negativeExponential = 1.0 / max(positiveExponential, 1.0e-30);
    const float stepPositiveExponential = exp(hyperbolicStep);
    const float stepNegativeExponential = 1.0 / stepPositiveExponential;

    float4 accumulatedShort = float4(0.0, 0.0, 0.0, 0.0);
    float4 accumulatedLong = float4(0.0, 0.0, 0.0, 0.0);
    float4 transmittanceShort = float4(1.0, 1.0, 1.0, 1.0);
    float4 transmittanceLong = float4(1.0, 1.0, 1.0, 1.0);
    float3 accumulatedCloudRgb = float3(0.0, 0.0, 0.0);
    bool layer0Applied = false;
    bool layer1Applied = false;
    float leftMeters = segmentStartMeters;

    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        positiveExponential *= stepPositiveExponential;
        negativeExponential *= stepNegativeExponential;
        const bool isFinalSample = (sampleIndex == sampleCount - 1);
        const float rightMeters = isFinalSample
            ? segmentEndMeters
            : (lowestRayMeters + halfSpacingScaleMeters * (positiveExponential - negativeExponential));

        const float sampleDistanceMeters = 0.5 * (leftMeters + rightMeters);
        const float sampleRadiusSquared = impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters;
        const float sampleRadiusMeters = sqrt(sampleRadiusSquared);
        const float sampleAltitudeMeters = max(0.0, sampleRadiusMeters - planetRadiusMeters);
        const float rayleighDensity = exp(-sampleAltitudeMeters * inverseScaleHeight);
        const float mieDensity = exp(-sampleAltitudeMeters * inverseMieScaleHeight);
        const float fogDensity = hasAnyGroundFog ? exp(-sampleAltitudeMeters * inverseGroundFogScaleHeight) : 0.0;
        const float fogExtinctionSample = hasLocalGroundFog ? (fogExtinctionPerMeter * fogDensity) : 0.0;
        const float rayleighScale = rayleighDensity * inverseScaleHeight;
        const float mieScale = mieDensity * inverseMieScaleHeight;
        const float ozoneExtinctionScale = hasStratosphericOzone
            ? (unpackedOptics.stratosphericOzoneColumnScale * evaluateStratosphericOzoneDensityPerMeter(
                   sampleAltitudeMeters, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
                   unpackedOptics.stratosphericOzoneHalfWidthMeters
               ))
            : 0.0;
        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleDistanceMeters;
        const float inverseSampleRadius = 1.0 / max(sampleRadiusMeters, 1.0);
        const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseSampleRadius;
        const float smoothUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));

        AtmosphericSunColumns solarColumns;
        solarColumns.rayleighColumn = 0.0;
        solarColumns.mieColumn = 0.0;
        solarColumns.fogOpticalDepth = 0.0;
        solarColumns.stratosphericOzoneColumn = 0.0;
        solarColumns.visibleSolarFraction = 0.0;
        float sampleSolarZenith = 0.0;
        float multiScatterScale = 0.0;
        float thinFogFillScale = 0.0;
        float twilightOzoneSlantColumn = 0.0;
        float3 tintWarmthRgb = float3(1.0, 1.0, 1.0);
        if (hasSolarContribution) {
            const float lunarSolarVisibility = enableLunarEclipse
                ? evaluateLunarSolarVisibilityAtRadii(samplePosition * inversePlanetRadiusMeters, eclipseGeometry)
                : 1.0;
            solarColumns = integrateAtmosphericSunColumns(
                samplePosition, sampleRadiusSquared, rayleighDensity, mieDensity, sunDirectionUnit,
                solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
                mieScaleHeightRatio, includeMieColumn, true, sunGroundFogExtinctionPerMeter, groundFogScaleHeightMeters,
                unpackedOptics.stratosphericOzoneColumnScale, unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
                unpackedOptics.stratosphericOzoneHalfWidthMeters
            );
            solarColumns.visibleSolarFraction *= lunarSolarVisibility;
            sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseSampleRadius;
            const float sampleRadiusRatio = min(planetRadiusMeters * inverseSampleRadius, 1.0);
            const float sampleHorizonCosine = -sqrt(max(0.0, 1.0 - sampleRadiusRatio * sampleRadiusRatio));
            const float diffuseSolarVisibility = evaluateTwilightDiffuseSolarVisibility(
                sampleSolarZenith, sampleHorizonCosine, solarColumns.visibleSolarFraction,
                planetRadiusInScaleHeights, multiScatterWeight, lunarSolarVisibility
            );
            twilightOzoneSlantColumn = evaluateTwilightMultiScatterOzoneSlantColumn(
                sampleSolarZenith, unpackedOptics.stratosphericOzoneColumnScale
            );
            const float eddingtonGradient = lerp(1.0, 0.54 + 0.86 * smoothUpward, multiScatterWeight);
            const float solarAureole =
                aureoleStrength * smoothstep(-0.08, 0.22, sampleSolarZenith) * lunarSolarVisibility;
            multiScatterScale = multiScatterIrradianceScale * (diffuseSolarVisibility * eddingtonGradient + solarAureole);
            thinFogFillScale = thinFogFillIrradianceScale * diffuseSolarVisibility;
            tintWarmthRgb = multiScatterTint * evaluateDenseTwilightWarmth(sampleSolarZenith, multiScatterWeight);
            if (eclipseUmbraTransportWeight > 1.0e-4 && lunarSolarVisibility < 0.999) {
                const float4 eclipseMultiScatter = evaluateEclipseUmbraInscatterTintAndScale(
                    eclipseUmbraTransportWeight, lunarSolarVisibility, sampleSolarZenith, rayleighDensity,
                    viewUpCosine, referenceSolarIrradianceOverPi, multiScatterScale, tintWarmthRgb
                );
                tintWarmthRgb = eclipseMultiScatter.xyz;
                multiScatterScale = eclipseMultiScatter.w;
            }
        }

        const float thermalScale = 0.45 * lerp(1.0, 1.22 - 0.64 * smoothUpward, multiScatterWeight);
        const bool applyLayer0Here = layer0.active && !layer0Applied &&
            (layer0.splitRayMeters <= rightMeters || isFinalSample);
        const bool applyLayer1Here = layer1.active && !layer1Applied &&
            (layer1.splitRayMeters <= rightMeters || isFinalSample);

        const float rayleighExtinctionScale = rayleighOpticalDepth550 * rayleighScale;
        const float4 shortRayleighExtinction = spectralRayleighCrossSectionShort * rayleighExtinctionScale;
        const float4 shortMieExtinction = shortMieBands * mieScale;
        const float4 shortExtinction = shortRayleighExtinction + shortMieAndAbsorptionBands * mieScale +
            spectralChappuisOzoneOpticalDepthShort * ozoneExtinctionScale +
            float4(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float4 shortSource = evaluateFourBandSampleSource(
            spectralRayleighCrossSectionShort, spectralChappuisOzoneOpticalDepthShort, rayleighOpticalDepth550,
            shortMieBands, shortAbsorptionBands, shortMieAndAbsorptionBands, interpolateRgbToShortBands(tintWarmthRgb),
            shortGroundFogAlbedoBands, shortLowerThermalBands, shortRayleighExtinction, shortMieExtinction,
            shortExtinction, groundFogVerticalOpticalDepth, mieAsymmetry, multiScatterWeight, rayleighDensity,
            mieDensity, fogDensity, fogExtinctionSample, hasLocalGroundFog, hasSolarContribution, solarColumns,
            solarLuminosityScale, sampleSolarZenith, rayleighPhase, miePhase, fogForwardPhase, multiScatterScale,
            thinFogFillScale, hasThermalUnderglow, thermalScale, twilightOzoneSlantColumn
        );
        const float4 longRayleighExtinction = spectralRayleighCrossSectionLong * rayleighExtinctionScale;
        const float4 longMieExtinction = longMieBands * mieScale;
        const float4 longExtinction = longRayleighExtinction + longMieAndAbsorptionBands * mieScale +
            spectralChappuisOzoneOpticalDepthLong * ozoneExtinctionScale +
            float4(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float4 longSource = evaluateFourBandSampleSource(
            spectralRayleighCrossSectionLong, spectralChappuisOzoneOpticalDepthLong, rayleighOpticalDepth550,
            longMieBands, longAbsorptionBands, longMieAndAbsorptionBands, interpolateRgbToLongBands(tintWarmthRgb),
            longGroundFogAlbedoBands, longLowerThermalBands, longRayleighExtinction, longMieExtinction,
            longExtinction, groundFogVerticalOpticalDepth, mieAsymmetry, multiScatterWeight, rayleighDensity,
            mieDensity, fogDensity, fogExtinctionSample, hasLocalGroundFog, hasSolarContribution, solarColumns,
            solarLuminosityScale, sampleSolarZenith, rayleighPhase, miePhase, fogForwardPhase, multiScatterScale,
            thinFogFillScale, hasThermalUnderglow, thermalScale, twilightOzoneSlantColumn
        );

        float cursorMeters = leftMeters;
        if (applyLayer0Here) {
            advanceSpectralAtmosphericStepAcrossCloudLayer(
                layer0, rightMeters, shortExtinction, longExtinction, shortSource, longSource,
                cursorMeters, accumulatedShort, accumulatedLong, accumulatedCloudRgb, transmittanceShort,
                transmittanceLong
            );
        }
        if (applyLayer1Here) {
            advanceSpectralAtmosphericStepAcrossCloudLayer(
                layer1, rightMeters, shortExtinction, longExtinction, shortSource, longSource,
                cursorMeters, accumulatedShort, accumulatedLong, accumulatedCloudRgb, transmittanceShort,
                transmittanceLong
            );
        }
        const float remainingMeters = max(0.0, rightMeters - cursorMeters);
        accumulateFourBandStep(shortExtinction, shortSource, remainingMeters, accumulatedShort, transmittanceShort);
        accumulateFourBandStep(longExtinction, longSource, remainingMeters, accumulatedLong, transmittanceLong);

        layer0Applied = layer0Applied || applyLayer0Here;
        layer1Applied = layer1Applied || applyLayer1Here;
        leftMeters = rightMeters;

        const float4 maximumPair = max(transmittanceShort, transmittanceLong);
        if (max(max(maximumPair.x, maximumPair.y), max(maximumPair.z, maximumPair.w)) < 1.0e-7) {
            break;
        }
    }

    segmentTotalTransmittance = projectSpectralBandEightTransmittanceToRgb(transmittanceShort, transmittanceLong);
    return projectSpectralBandEightRadianceToRgb(accumulatedShort, accumulatedLong) + accumulatedCloudRgb;
}
