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
    const float3 initialMieAndAbsorption = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0)) +
        max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0));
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
    const bool hasThermalUnderglow =
        max(optics.lowerBoundaryThermalRadianceAndFogExtinction.x,
            max(optics.lowerBoundaryThermalRadianceAndFogExtinction.y,
                optics.lowerBoundaryThermalRadianceAndFogExtinction.z)) > 1.0e-5;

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
    const float eclipseUmbraTransportWeight = (enableLunarEclipse && solarLuminosityScale > 0.0)
        ? evaluateEclipseUmbraHorizontalTransportWeight(
              eclipseGeometry, planetRadiusMeters, safeScaleHeightMeters, solarLuminosityScale, true
          )
        : 0.0;

    const float lowestRayMeters = clamp(0.0, segmentStartMeters, segmentEndMeters);
    const float safeSpacingScaleMeters = max(spacingScaleMeters, 15000.0);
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

    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float leftMeters = (sampleIndex == 0)
            ? segmentStartMeters
            : (lowestRayMeters + 0.5 * safeSpacingScaleMeters * (positiveExponential - negativeExponential));
        positiveExponential *= stepPositiveExponential;
        negativeExponential *= stepNegativeExponential;
        const float rightMeters = (sampleIndex == sampleCount - 1)
            ? segmentEndMeters
            : (lowestRayMeters + 0.5 * safeSpacingScaleMeters * (positiveExponential - negativeExponential));

        const float stepMeters = max(0.0, rightMeters - leftMeters);
        const float sampleDistanceMeters = 0.5 * (leftMeters + rightMeters);
        const float sampleRadiusSquared = impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters;
        const float sampleRadiusMeters = sqrt(sampleRadiusSquared);
        const float sampleAltitudeMeters = max(0.0, sampleRadiusMeters - planetRadiusMeters);
        const float rayleighDensity = exp(-sampleAltitudeMeters * inverseScaleHeight);
        const float mieDensity = exp(-sampleAltitudeMeters * inverseMieScaleHeight);
        const float fogDensity =
            (hasLocalGroundFog || sunGroundFogExtinctionPerMeter > 1.0e-9)
                ? exp(-sampleAltitudeMeters / groundFogScaleHeightMeters)
                : 0.0;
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
        const bool hasSolarContribution = solarLuminosityScale > 0.0;
        if (hasSolarContribution) {
            const float lunarSolarVisibility = enableLunarEclipse
                ? evaluateLunarSolarVisibilityAtRadii(samplePosition / max(planetRadiusMeters, 1.0), eclipseGeometry)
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
            multiScatterScale = multiScatterWeight * 0.45 *
                (diffuseSolarVisibility * eddingtonGradient + solarAureole) * referenceSolarIrradianceOverPi;
            thinFogFillScale =
                (1.0 - multiScatterWeight) * 0.16 * diffuseSolarVisibility * referenceSolarIrradianceOverPi;
            tintWarmthRgb = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0)) *
                evaluateDenseTwilightWarmth(sampleSolarZenith, multiScatterWeight);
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
        const bool isFinalSample = (sampleIndex == sampleCount - 1);
        const bool applyLayer0Here = layer0.active && !layer0Applied &&
            (layer0.splitRayMeters <= rightMeters || isFinalSample);
        const bool applyLayer1Here = layer1.active && !layer1Applied &&
            (layer1.splitRayMeters <= rightMeters || isFinalSample);

        const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0));
        const float3 physicalAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0));
        const float3 groundFogAlbedo = max(optics.groundFogAlbedoAndScaleHeightMeters.xyz, float3(0.0));
        const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0));

        const float3 shortMieBands = interpolateRgbToShortBands(physicalMie);
        const float3 shortAbsorptionBands = interpolateRgbToShortBands(physicalAbsorption);
        const float3 shortMieAndAbsorptionBands = shortMieBands + shortAbsorptionBands;
        const float3 shortRayleighExtinction =
            spectralRayleighCrossSectionShort * (rayleighOpticalDepth550 * rayleighScale);
        const float3 shortMieExtinction = shortMieBands * mieScale;
        const float3 shortExtinction = shortRayleighExtinction + shortMieAndAbsorptionBands * mieScale +
            float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float3 shortSource = evaluateThreeBandSampleSource(
            spectralRayleighCrossSectionShort, rayleighOpticalDepth550, shortMieBands, shortAbsorptionBands,
            shortMieAndAbsorptionBands, interpolateRgbToShortBands(tintWarmthRgb),
            hasLocalGroundFog ? interpolateRgbToShortBands(groundFogAlbedo) : float3(0.0),
            hasThermalUnderglow ? resolveLowerThermalShortBands(optics, lowerThermalRadiance) : float3(0.0),
            shortRayleighExtinction, shortMieExtinction, shortExtinction, groundFogVerticalOpticalDepth, mieAsymmetry,
            multiScatterWeight, rayleighDensity, mieDensity, fogDensity, fogExtinctionSample, hasLocalGroundFog,
            hasSolarContribution, solarColumnsAndVisibility, solarLuminosityScale, sampleSolarZenith, rayleighPhase,
            miePhase, fogForwardPhase, multiScatterScale, thinFogFillScale, hasThermalUnderglow, thermalScale
        );
        const float3 longMieBands = interpolateRgbToLongBands(physicalMie);
        const float3 longAbsorptionBands = interpolateRgbToLongBands(physicalAbsorption);
        const float3 longMieAndAbsorptionBands = longMieBands + longAbsorptionBands;
        const float3 longRayleighExtinction =
            spectralRayleighCrossSectionLong * (rayleighOpticalDepth550 * rayleighScale);
        const float3 longMieExtinction = longMieBands * mieScale;
        const float3 longExtinction = longRayleighExtinction + longMieAndAbsorptionBands * mieScale +
            float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float3 longSource = evaluateThreeBandSampleSource(
            spectralRayleighCrossSectionLong, rayleighOpticalDepth550, longMieBands, longAbsorptionBands,
            longMieAndAbsorptionBands, interpolateRgbToLongBands(tintWarmthRgb),
            hasLocalGroundFog ? interpolateRgbToLongBands(groundFogAlbedo) : float3(0.0),
            hasThermalUnderglow ? resolveLowerThermalLongBands(optics, lowerThermalRadiance) : float3(0.0),
            longRayleighExtinction, longMieExtinction, longExtinction, groundFogVerticalOpticalDepth, mieAsymmetry,
            multiScatterWeight, rayleighDensity, mieDensity, fogDensity, fogExtinctionSample, hasLocalGroundFog,
            hasSolarContribution, solarColumnsAndVisibility, solarLuminosityScale, sampleSolarZenith, rayleighPhase,
            miePhase, fogForwardPhase, multiScatterScale, thinFogFillScale, hasThermalUnderglow, thermalScale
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

        const float3 maximumPair = max(transmittanceShort, transmittanceLong);
        if (max(maximumPair.x, max(maximumPair.y, maximumPair.z)) < 1.0e-7) {
            break;
        }
    }

    segmentTotalTransmittance = projectSpectralBandSixTransmittanceToRgb(transmittanceShort, transmittanceLong);
    return projectSpectralBandSixRadianceToRgb(accumulatedShort, accumulatedLong) + accumulatedCloudRgb;
}
