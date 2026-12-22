// Hyperbolic-sine density-aware atmospheric shell segment quadrature with two-scale-height Rayleigh/Mie
// stratification, distance-ordered three-layer cloud compositing, co-located anisotropic ground fog,
// Eddington zenith-horizon gradients, two-stream downward penetration, and magma-ocean underglow.
// References: Bruneton & Neyret (2008); Hillaire (2020); Chandrasekhar (1960); Eddington (1916);
// Meador & Weaver (1980); van de Hulst (1980) (docs/credits.md).
#pragma once

#include "world/AtmosphericCloudCompositing.slang"
#include "world/AtmosphericScatteringCommon.slang"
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
    float3 cloudRadiance = float3(0.0, 0.0, 0.0), float cloudTransmittance = 1.0, float cloudSplitRayMeters = -1.0e30,
    float3 nearHighCloudRadiance = float3(0.0, 0.0, 0.0), float nearHighCloudTransmittance = 1.0,
    float nearHighCloudSplitRayMeters = -1.0e30,
    float3 farHighCloudRadiance = float3(0.0, 0.0, 0.0), float farHighCloudTransmittance = 1.0,
    float farHighCloudSplitRayMeters = -1.0e30
) {
    segmentTotalTransmittance = float3(1.0, 1.0, 1.0);
    if (segmentEndMeters <= segmentStartMeters || sampleCount <= 0) {
        return float3(0.0, 0.0, 0.0);
    }

    AtmosphericOrderedCloudLayer layer0 =
        buildAtmosphericOrderedCloudLayer(cloudRadiance, cloudTransmittance, cloudSplitRayMeters, segmentStartMeters);
    AtmosphericOrderedCloudLayer layer1 = buildAtmosphericOrderedCloudLayer(
        nearHighCloudRadiance, nearHighCloudTransmittance, nearHighCloudSplitRayMeters, segmentStartMeters
    );
    AtmosphericOrderedCloudLayer layer2 = buildAtmosphericOrderedCloudLayer(
        farHighCloudRadiance, farHighCloudTransmittance, farHighCloudSplitRayMeters, segmentStartMeters
    );

    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float3 physicalExtinction = unpackedOptics.physicalRayleigh + unpackedOptics.physicalMieAndAbsorption;
    const float fogExtinctionPerMeter = enableLocalGroundFog ? unpackedOptics.groundFogExtinctionPerMeter : 0.0;
    const bool hasLocalGroundFog = fogExtinctionPerMeter > 1.0e-9;
    if (max(physicalExtinction.x, max(physicalExtinction.y, physicalExtinction.z)) <= 1.0e-7 && !hasLocalGroundFog) {
        return compositeThreeOrderedCloudLayersOnly(layer0, layer1, layer2, segmentTotalTransmittance);
    }

    sortThreeOrderedCloudLayers(layer0, layer1, layer2);

    const bool hasThermalUnderglow =
        max(unpackedOptics.lowerThermalRadiance.x,
            max(unpackedOptics.lowerThermalRadiance.y, unpackedOptics.lowerThermalRadiance.z)) > 1.0e-5;
    const float inverseFogScaleHeight = 1.0 / unpackedOptics.groundFogScaleHeightMeters;
    const float sunGroundFogExtinctionPerMeter = unpackedOptics.groundFogExtinctionPerMeter;

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    // Strictly 4*pi-normalized scattering phase functions (spherical integral == 1.0) paired with physical
    // collimated solar irradiance E_sun = referenceSolarIrradianceScale = 1.15 * pi.
    const float rayleighPhase = evaluateRayleighPhase(cosineScatteringAngle);
    const float miePhase = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, unpackedOptics.mieAsymmetry);
    const float fogForwardPhase = lerp(atmosphericInverseFourPi, min(miePhase, 5.0 * atmosphericInverseFourPi), 0.65);

    // Broad forward-peaked diffuse solar aureole for optically thick skies (van de Hulst 1980), strictly zero at >= 90 deg.
    const float aureoleExponent = lerp(4.0, 2.2, unpackedOptics.multiScatterWeight);
    const float diffuseAureoleShape = pow(max(0.0, cosineScatteringAngle), aureoleExponent);
    const float aureoleStrength = (0.32 + 0.28 * unpackedOptics.mieAsymmetry) * diffuseAureoleShape;

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float inverseMieScaleHeight = inverseScaleHeight / unpackedOptics.mieScaleHeightRatio;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float inversePlanetRadius = 1.0 / max(planetRadiusMeters, 1.0);
    const float multiScatterGain = 0.45;

    // C0-continuous hyperbolic-sine quadrature centered at the lowest-altitude ray point s_low = clamp(0, start, end):
    // automatically concentrates samples where density peaks and remains uniform on short rays with zero jump at pitch == 0.
    const float lowestRayMeters = clamp(0.0, segmentStartMeters, segmentEndMeters);
    const float safeSpacingScaleMeters = max(spacingScaleMeters, 15000.0);
    const float inverseSpacingScale = 1.0 / safeSpacingScaleMeters;
    const float hyperbolicStart =
        safeAtmosphericInverseHyperbolicSine((segmentStartMeters - lowestRayMeters) * inverseSpacingScale);
    const float hyperbolicEnd =
        safeAtmosphericInverseHyperbolicSine((segmentEndMeters - lowestRayMeters) * inverseSpacingScale);
    const float hyperbolicStep = (hyperbolicEnd - hyperbolicStart) / float(sampleCount);
    float positiveExponential = exp(hyperbolicStart);
    float negativeExponential = 1.0 / max(positiveExponential, 1.0e-30);
    const float stepPositiveExponential = exp(hyperbolicStep);
    const float stepNegativeExponential = 1.0 / stepPositiveExponential;

    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    bool layer0Applied = false;
    bool layer1Applied = false;
    bool layer2Applied = false;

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
        const float3 rayleighExtinctionPerMeter = unpackedOptics.physicalRayleigh * (rayleighDensity * inverseScaleHeight);
        const float3 mieExtinctionPerMeter = unpackedOptics.physicalMie * (mieDensity * inverseMieScaleHeight);
        const float3 absorptionExtinctionPerMeter =
            unpackedOptics.physicalAbsorption * (mieDensity * inverseMieScaleHeight);
        const float3 airExtinctionPerMeter =
            rayleighExtinctionPerMeter + mieExtinctionPerMeter + absorptionExtinctionPerMeter;
        const float fogDensity =
            (hasLocalGroundFog || sunGroundFogExtinctionPerMeter > 1.0e-9)
                ? exp(-sampleAltitudeMeters * inverseFogScaleHeight)
                : 0.0;
        const float fogExtinctionSample = hasLocalGroundFog ? (fogExtinctionPerMeter * fogDensity) : 0.0;
        const float3 totalExtinctionPerMeter =
            airExtinctionPerMeter + float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float3 safeTotalExtinction = max(totalExtinctionPerMeter, float3(1.0e-12, 1.0e-12, 1.0e-12));
        // True air single-scattering albedo share (excludes pure absorption so absorbing aerosols never emit multi-scatter).
        const float3 localAirSingleScatter =
            (rayleighExtinctionPerMeter + mieExtinctionPerMeter) / safeTotalExtinction;
        const float3 fogShare = hasLocalGroundFog
            ? (float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample) / safeTotalExtinction)
            : float3(0.0, 0.0, 0.0);

        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleDistanceMeters;
        const float inverseSampleRadius = 1.0 / max(sampleRadiusMeters, 1.0);
        const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseSampleRadius;
        const float smoothUpward = 0.5 * (viewUpCosine + sqrt(viewUpCosine * viewUpCosine + 0.02));

        float3 combinedSourceRadiance = float3(0.0, 0.0, 0.0);
        if (solarLuminosityScale > 0.0) {
            const float lunarSolarVisibility = enableLunarEclipse
                ? evaluateLunarSolarVisibilityAtRadii(samplePosition * inversePlanetRadius, eclipseGeometry)
                : 1.0;
            const float3 sunlight = lunarSolarVisibility * atmosphericShellSunTransmittance(
                samplePosition, sampleRadiusSquared, rayleighDensity, mieDensity, sunDirectionUnit,
                solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters,
                unpackedOptics.mieScaleHeightRatio, unpackedOptics.physicalRayleigh,
                unpackedOptics.physicalMieAndAbsorption, true, sunGroundFogExtinctionPerMeter,
                unpackedOptics.groundFogScaleHeightMeters
            );
            const float sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseSampleRadius;
            const float diffuseSolarVisibility = smoothstep(-0.18, 0.28, sampleSolarZenith) * lunarSolarVisibility;
            // C-infinity monotonic Chandrasekhar (1960) / Eddington (1916) zenith-to-horizon diffuse brightness plus
            // true two-stream downward penetration T_diff(lambda).
            const float eddingtonGradient = lerp(1.0, 0.54 + 0.86 * smoothUpward, unpackedOptics.multiScatterWeight);
            const float3 transportAbove =
                evaluateAtmosphericTransportColumn(unpackedOptics, rayleighDensity, mieDensity, fogDensity);
            const float3 topDownPenetration = evaluateAtmosphericTopDownPenetration(
                transportAbove, unpackedOptics.multiScatterWeight, max(sampleSolarZenith, 0.0)
            );
            const float3 denseTwilightWarmth =
                evaluateDenseTwilightWarmth(sampleSolarZenith, unpackedOptics.multiScatterWeight);
            const float solarAureole =
                aureoleStrength * smoothstep(-0.08, 0.22, sampleSolarZenith) * lunarSolarVisibility;

            const float3 singleScatter =
                ((rayleighExtinctionPerMeter * rayleighPhase + mieExtinctionPerMeter * miePhase) /
                 safeTotalExtinction) * (sunlight * referenceSolarIrradianceScale);
            const float3 multiScatter = unpackedOptics.multiScatterTint * denseTwilightWarmth *
                (unpackedOptics.multiScatterWeight * multiScatterGain *
                 (diffuseSolarVisibility * eddingtonGradient + solarAureole) * topDownPenetration *
                 referenceSolarIrradianceOverPi);
            const float3 fogSolarSource = unpackedOptics.groundFogAlbedo * (
                sunlight * (fogForwardPhase * referenceSolarIrradianceScale) + multiScatter +
                unpackedOptics.multiScatterTint * denseTwilightWarmth *
                    ((1.0 - unpackedOptics.multiScatterWeight) * 0.16 * diffuseSolarVisibility *
                     referenceSolarIrradianceOverPi)
            );
            combinedSourceRadiance += (singleScatter + localAirSingleScatter * multiScatter + fogShare * fogSolarSource) *
                solarLuminosityScale;
        }
        if (hasThermalUnderglow) {
            const float belowRayleighFraction = saturate(1.0 - rayleighDensity);
            const float belowMieFraction = saturate(1.0 - mieDensity);
            const float belowFogFraction = saturate(1.0 - fogDensity);
            const float3 transportBelow = evaluateAtmosphericTransportColumn(
                unpackedOptics, belowRayleighFraction, belowMieFraction, belowFogFraction
            );
            const float3 upwardDiffuseTransmittance =
                exp(-1.66 * unpackedOptics.physicalAbsorption * belowMieFraction) /
                (float3(1.0, 1.0, 1.0) + 0.75 * transportBelow);
            const float thermalHorizonFactor = lerp(1.0, 1.22 - 0.64 * smoothUpward, unpackedOptics.multiScatterWeight);
            const float3 thermalBase =
                unpackedOptics.lowerThermalRadiance * (0.45 * thermalHorizonFactor * upwardDiffuseTransmittance);
            combinedSourceRadiance +=
                localAirSingleScatter * thermalBase + fogShare * (thermalBase * unpackedOptics.groundFogAlbedo);
        }

        const bool applyLayer0Here =
            layer0.active && !layer0Applied && (layer0.splitRayMeters <= rightMeters || sampleIndex == sampleCount - 1);
        const bool applyLayer1Here =
            layer1.active && !layer1Applied && (layer1.splitRayMeters <= rightMeters || sampleIndex == sampleCount - 1);
        const bool applyLayer2Here =
            layer2.active && !layer2Applied && (layer2.splitRayMeters <= rightMeters || sampleIndex == sampleCount - 1);
        if (applyLayer0Here || applyLayer1Here || applyLayer2Here) {
            float cursorMeters = leftMeters;
            if (applyLayer0Here) {
                advanceAtmosphericStepAcrossCloudLayer(
                    layer0, rightMeters, totalExtinctionPerMeter, combinedSourceRadiance,
                    cursorMeters, accumulatedRadiance, segmentTotalTransmittance
                );
                layer0Applied = true;
            }
            if (applyLayer1Here) {
                advanceAtmosphericStepAcrossCloudLayer(
                    layer1, rightMeters, totalExtinctionPerMeter, combinedSourceRadiance,
                    cursorMeters, accumulatedRadiance, segmentTotalTransmittance
                );
                layer1Applied = true;
            }
            if (applyLayer2Here) {
                advanceAtmosphericStepAcrossCloudLayer(
                    layer2, rightMeters, totalExtinctionPerMeter, combinedSourceRadiance,
                    cursorMeters, accumulatedRadiance, segmentTotalTransmittance
                );
                layer2Applied = true;
            }
            const float remainingMeters = max(0.0, rightMeters - cursorMeters);
            const float3 remainingTransmittance = exp(-totalExtinctionPerMeter * remainingMeters);
            accumulatedRadiance +=
                segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - remainingTransmittance) * combinedSourceRadiance;
            segmentTotalTransmittance *= remainingTransmittance;
        } else {
            const float3 segmentTransmittance = exp(-totalExtinctionPerMeter * stepMeters);
            accumulatedRadiance +=
                segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentTransmittance) * combinedSourceRadiance;
            segmentTotalTransmittance *= segmentTransmittance;
        }
        if (max(segmentTotalTransmittance.x, max(segmentTotalTransmittance.y, segmentTotalTransmittance.z)) < 1.0e-7) {
            break;
        }
    }

    return accumulatedRadiance;
}
