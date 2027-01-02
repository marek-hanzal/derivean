// Hyperbolic-sine density-aware atmospheric shell segment quadrature integrated across 6 full-spectrum CIE 1931 D65
// visible bands via compact 3-band halves (short 444.5..536.2 nm + long 578.4..651.8 nm) with ordered clouds.
// References: Bruneton & Neyret (2008); Hillaire (2020); Chandrasekhar (1960); Eddington (1916);
// Meador & Weaver (1980); van de Hulst (1980); ISO/CIE 11664-2:2022 (docs/credits.md).
#pragma once

#include "eclipse-light/EclipseAtmosphericInscatter.slang"
#include "world/AtmosphericCloudCompositing.slang"
#include "world/AtmosphericSampleSource.slang"
#include "world/AtmosphericTransmittance.slang"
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

    const float rayleighOpticalDepth550 = max(optics.rayleighOpticalDepthAndMieAsymmetry.y, 0.0);
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0));
    const float3 physicalAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0));
    const float3 initialMieAndAbsorption = physicalMie + physicalAbsorption;
    const bool includeMieColumn =
        max(initialMieAndAbsorption.x, max(initialMieAndAbsorption.y, initialMieAndAbsorption.z)) > 1.0e-7;
    const float fogExtinctionPerMeter =
        enableLocalGroundFog ? max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0) : 0.0;
    const bool hasLocalGroundFog = fogExtinctionPerMeter > 1.0e-9;
    if (rayleighOpticalDepth550 <= 1.0e-7 && !includeMieColumn && !hasLocalGroundFog) {
        return compositeTwoOrderedCloudLayersOnly(layer0, layer1, segmentTotalTransmittance);
    }

    swapOrderedCloudLayersIfOutOfOrder(layer0, layer1);

    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float sunGroundFogExtinctionPerMeter = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    const float groundFogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
    const float groundFogVerticalOpticalDepth = sunGroundFogExtinctionPerMeter * groundFogScaleHeightMeters;
    const float inverseGroundFogScaleHeight = 1.0 / groundFogScaleHeightMeters;
    const bool hasAnyGroundFog = hasLocalGroundFog || sunGroundFogExtinctionPerMeter > 1.0e-9;
    const float3 groundFogAlbedo = max(optics.groundFogAlbedoAndScaleHeightMeters.xyz, float3(0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0));
    const bool hasThermalUnderglow =
        max(lowerThermalRadiance.x, max(lowerThermalRadiance.y, lowerThermalRadiance.z)) > 1.0e-5;
    const float3 multiScatterTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0));
    const bool hasSolarContribution = solarLuminosityScale > 0.0;
    const float inversePlanetRadiusMeters = 1.0 / max(planetRadiusMeters, 1.0);
    const float multiScatterIrradianceScale = multiScatterWeight * 0.45 * referenceSolarIrradianceOverPi;
    const float thinFogFillIrradianceScale = (1.0 - multiScatterWeight) * 0.16 * referenceSolarIrradianceOverPi;

    // Hoist loop-invariant 6-band spectral interpolations and lower-boundary spectra out of the raymarch inner loop.
    const float3 shortMieBands = interpolateRgbToShortBands(physicalMie);
    const float3 shortAbsorptionBands = interpolateRgbToShortBands(physicalAbsorption);
    const float3 shortMieAndAbsorptionBands = shortMieBands + shortAbsorptionBands;
    const float3 shortGroundFogAlbedoBands =
        hasLocalGroundFog ? interpolateRgbToShortBands(groundFogAlbedo) : float3(0.0);
    const float3 shortLowerThermalBands =
        hasThermalUnderglow ? resolveLowerThermalShortBands(optics, lowerThermalRadiance) : float3(0.0);
    const float3 longMieBands = interpolateRgbToLongBands(physicalMie);
    const float3 longAbsorptionBands = interpolateRgbToLongBands(physicalAbsorption);
    const float3 longMieAndAbsorptionBands = longMieBands + longAbsorptionBands;
    const float3 longGroundFogAlbedoBands =
        hasLocalGroundFog ? interpolateRgbToLongBands(groundFogAlbedo) : float3(0.0);
    const float3 longLowerThermalBands =
        hasThermalUnderglow ? resolveLowerThermalLongBands(optics, lowerThermalRadiance) : float3(0.0);

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float rayleighPhase = evaluateRayleighPhase(cosineScatteringAngle);
    const float miePhase = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, mieAsymmetry);
    const float fogForwardPhase = lerp(atmosphericInverseFourPi, min(miePhase, 5.0 * atmosphericInverseFourPi), 0.65);
    const float aureoleStrength = (0.32 + 0.28 * mieAsymmetry) *
        (cosineScatteringAngle > 1.0e-5 ? pow(cosineScatteringAngle, lerp(4.0, 2.2, multiScatterWeight)) : 0.0);

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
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

    float3 accumulatedShort = float3(0.0, 0.0, 0.0);
    float3 accumulatedLong = float3(0.0, 0.0, 0.0);
    float3 transmittanceShort = float3(1.0, 1.0, 1.0);
    float3 transmittanceLong = float3(1.0, 1.0, 1.0);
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
        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleDistanceMeters;
        const float inverseSampleRadius = 1.0 / max(sampleRadiusMeters, 1.0);
        const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseSampleRadius;
        const float smoothUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));

        float4 solarColumnsAndVisibility = float4(0.0, 0.0, 0.0, 0.0);
        float sampleSolarZenith = 0.0;
        float multiScatterScale = 0.0;
        float thinFogFillScale = 0.0;
        float3 tintWarmthRgb = float3(1.0, 1.0, 1.0);
        if (hasSolarContribution) {
            const float lunarSolarVisibility = enableLunarEclipse
                ? evaluateLunarSolarVisibilityAtRadii(samplePosition * inversePlanetRadiusMeters, eclipseGeometry)
                : 1.0;
            solarColumnsAndVisibility = integrateAtmosphericSunColumns(
                samplePosition, sampleRadiusSquared, rayleighDensity, mieDensity, sunDirectionUnit,
                solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
                mieScaleHeightRatio, includeMieColumn, true, sunGroundFogExtinctionPerMeter, groundFogScaleHeightMeters
            );
            solarColumnsAndVisibility.w *= lunarSolarVisibility;
            sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseSampleRadius;
            const float diffuseSolarVisibility = smoothstep(-0.18, 0.28, sampleSolarZenith) * lunarSolarVisibility;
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
        const float3 shortRayleighExtinction = spectralRayleighCrossSectionShort * rayleighExtinctionScale;
        const float3 shortMieExtinction = shortMieBands * mieScale;
        const float3 shortExtinction = shortRayleighExtinction + shortMieAndAbsorptionBands * mieScale +
            float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float3 shortSource = evaluateThreeBandSampleSource(
            spectralRayleighCrossSectionShort, rayleighOpticalDepth550, shortMieBands, shortAbsorptionBands,
            shortMieAndAbsorptionBands, interpolateRgbToShortBands(tintWarmthRgb), shortGroundFogAlbedoBands,
            shortLowerThermalBands, shortRayleighExtinction, shortMieExtinction, shortExtinction,
            groundFogVerticalOpticalDepth, mieAsymmetry, multiScatterWeight, rayleighDensity, mieDensity, fogDensity,
            fogExtinctionSample, hasLocalGroundFog, hasSolarContribution, solarColumnsAndVisibility,
            solarLuminosityScale, sampleSolarZenith, rayleighPhase, miePhase, fogForwardPhase, multiScatterScale,
            thinFogFillScale, hasThermalUnderglow, thermalScale
        );
        const float3 longRayleighExtinction = spectralRayleighCrossSectionLong * rayleighExtinctionScale;
        const float3 longMieExtinction = longMieBands * mieScale;
        const float3 longExtinction = longRayleighExtinction + longMieAndAbsorptionBands * mieScale +
            float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float3 longSource = evaluateThreeBandSampleSource(
            spectralRayleighCrossSectionLong, rayleighOpticalDepth550, longMieBands, longAbsorptionBands,
            longMieAndAbsorptionBands, interpolateRgbToLongBands(tintWarmthRgb), longGroundFogAlbedoBands,
            longLowerThermalBands, longRayleighExtinction, longMieExtinction, longExtinction,
            groundFogVerticalOpticalDepth, mieAsymmetry, multiScatterWeight, rayleighDensity, mieDensity, fogDensity,
            fogExtinctionSample, hasLocalGroundFog, hasSolarContribution, solarColumnsAndVisibility,
            solarLuminosityScale, sampleSolarZenith, rayleighPhase, miePhase, fogForwardPhase, multiScatterScale,
            thinFogFillScale, hasThermalUnderglow, thermalScale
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
        accumulateThreeBandStep(shortExtinction, shortSource, remainingMeters, accumulatedShort, transmittanceShort);
        accumulateThreeBandStep(longExtinction, longSource, remainingMeters, accumulatedLong, transmittanceLong);

        layer0Applied = layer0Applied || applyLayer0Here;
        layer1Applied = layer1Applied || applyLayer1Here;
        leftMeters = rightMeters;

        const float3 maximumPair = max(transmittanceShort, transmittanceLong);
        if (max(maximumPair.x, max(maximumPair.y, maximumPair.z)) < 1.0e-7) {
            break;
        }
    }

    segmentTotalTransmittance = projectSpectralBandSixTransmittanceToRgb(transmittanceShort, transmittanceLong);
    return projectSpectralBandSixRadianceToRgb(accumulatedShort, accumulatedLong) + accumulatedCloudRgb;
}
