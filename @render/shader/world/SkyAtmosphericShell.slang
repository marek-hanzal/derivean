// Cohesive spherical atmospheric scattering, Delta-Eddington magma-ocean underglow, Eddington zenith gradient,
// diffuse solar aureole, and overflow-free exponential volumetric ground fog (~359 lines).
// References: Bruneton & Neyret (2008); Hillaire (2020); Chandrasekhar (1960); Eddington (1916); van de Hulst (1980)
// (docs/credits.md).
#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"
#include "world/AtmosphericOpticalUniforms.slang"

static const float atmosphereTopInScaleHeights = 12.0;

float atmosphericDensityAt(
    float distanceFromCenterSquared, float planetRadiusMeters, float inverseDensityScaleHeight
) {
    const float altitudeMeters = max(0.0, sqrt(distanceFromCenterSquared) - planetRadiusMeters);
    return exp(-altitudeMeters * inverseDensityScaleHeight);
}

// Integrate on one side of closest approach. Quadratic spacing puts more samples where the air is densest.
float integrateAtmosphericHalfColumn(
    float impactDistanceSquared, float startMeters, float endMeters,
    float planetRadiusMeters, float inverseDensityScaleHeight
) {
    static const int sampleCount = 6;
    const float intervalMeters = endMeters - startMeters;
    float normalizedColumn = 0.0;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float fractionAtStart = float(sampleIndex) / float(sampleCount);
        const float fractionAtEnd = float(sampleIndex + 1) / float(sampleCount);
        const float leftMeters = startMeters + intervalMeters * fractionAtStart * fractionAtStart;
        const float rightMeters = startMeters + intervalMeters * fractionAtEnd * fractionAtEnd;
        const float sampleDistanceMeters = (leftMeters + rightMeters) * 0.5;
        normalizedColumn += (rightMeters - leftMeters) * atmosphericDensityAt(
            impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters,
            planetRadiusMeters, inverseDensityScaleHeight
        );
    }
    return normalizedColumn * inverseDensityScaleHeight;
}

float3 atmosphericShellSunTransmittance(
    float3 samplePositionMeters, float sampleRadiusSquared, float sampleDensity, float3 sunDirectionUnit,
    float solarAngularRadiusRadians, float planetRadiusMeters, float atmosphereRadiusMeters,
    float densityScaleHeightMeters, float3 surfaceExtinctionOpticalDepth
) {
    const float sampleRadiusMeters = sqrt(sampleRadiusSquared);
    const float solarZenithCosine = clamp(dot(samplePositionMeters, sunDirectionUnit) / sampleRadiusMeters, -1.0, 1.0);
    const float radiusRatio = planetRadiusMeters / sampleRadiusMeters;
    const float horizonZenithCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));
    const float transitionHalfWidth = radiusRatio * solarAngularRadiusRadians;
    const float visibleSolarFraction = smoothstep(
        horizonZenithCosine - transitionHalfWidth, horizonZenithCosine + transitionHalfWidth, solarZenithCosine
    );
    if (visibleSolarFraction <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }

    const float solarProjectionMeters = max(solarZenithCosine, horizonZenithCosine) * sampleRadiusMeters;
    const float solarProjectionSquared = solarProjectionMeters * solarProjectionMeters;
    const float impactDistanceSquared = max(0.0, sampleRadiusSquared - solarProjectionSquared);
    const float exitDiscriminant = (atmosphereRadiusMeters * atmosphereRadiusMeters - sampleRadiusSquared) +
        solarProjectionSquared;
    const float exitMeters = sqrt(max(0.0, exitDiscriminant));

    float steepRayWeight = 0.0;
    float steepRayColumn = 0.0;
    if (solarProjectionMeters > 0.0 && exitMeters > solarProjectionMeters) {
        const float cosineAtStart = solarProjectionMeters / sampleRadiusMeters;
        const float cosineAtExit = exitMeters / atmosphereRadiusMeters;
        const float relativeCosineChange = 1.0 - cosineAtStart / max(cosineAtExit, cosineAtStart);
        steepRayWeight = 1.0 - smoothstep(0.01, 0.02, relativeCosineChange);
        if (steepRayWeight > 0.0) {
            const float verticalColumn = max(0.0, sampleDensity - exp(-atmosphereTopInScaleHeights));
            steepRayColumn = verticalColumn * 0.5 * (1.0 / cosineAtStart + 1.0 / cosineAtExit);
            if (steepRayWeight >= 1.0) {
                return visibleSolarFraction * exp(-surfaceExtinctionOpticalDepth * steepRayColumn);
            }
        }
    }

    const float inverseScaleHeight = 1.0 / max(densityScaleHeightMeters, 1.0);
    float normalizedColumn = integrateAtmosphericHalfColumn(
        impactDistanceSquared, max(0.0, solarProjectionMeters), max(solarProjectionMeters, exitMeters),
        planetRadiusMeters, inverseScaleHeight
    );
    if (solarProjectionMeters < 0.0) {
        normalizedColumn += integrateAtmosphericHalfColumn(
            impactDistanceSquared, 0.0, -solarProjectionMeters,
            planetRadiusMeters, inverseScaleHeight
        );
    }
    return visibleSolarFraction * exp(
        -surfaceExtinctionOpticalDepth * lerp(normalizedColumn, steepRayColumn, steepRayWeight)
    );
}

// Integrates a bounded ray segment [segmentStartMeters, segmentEndMeters] (in closest-point ray coordinates) with
// quadratic density-aware spacing, early transmittance termination, Chandrasekhar/Eddington zenith-horizon gradient,
// forward diffuse solar aureole, and day/night Delta-Eddington magma-ocean underglow.
float3 evaluateAtmosphericShellSegment(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 closestPointMeters, float impactDistanceSquared, float segmentStartMeters, float segmentEndMeters,
    float planetRadiusMeters, float densityScaleHeightMeters, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, int sampleCount, bool useQuadraticSpacing,
    out float3 segmentTotalTransmittance, out float meanSolarVisibilityOut, out float3 meanSunlightOut,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false
) {
    segmentTotalTransmittance = float3(1.0, 1.0, 1.0);
    meanSolarVisibilityOut = 0.0;
    meanSunlightOut = float3(0.0, 0.0, 0.0);
    if (segmentEndMeters <= segmentStartMeters || sampleCount <= 0) {
        return float3(0.0, 0.0, 0.0);
    }

    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalExtinction = physicalRayleigh + physicalMie + physicalAbsorption;
    if (max(physicalExtinction.x, max(physicalExtinction.y, physicalExtinction.z)) <= 1.0e-7) {
        return float3(0.0, 0.0, 0.0);
    }

    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float3 multiScatterTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    const bool hasThermalUnderglow =
        max(lowerThermalRadiance.x, max(lowerThermalRadiance.y, lowerThermalRadiance.z)) > 1.0e-5;

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float rayleighPhase = 0.75 * (1.0 + cosineScatteringAngle * cosineScatteringAngle);
    const float mieAsymmetrySquared = mieAsymmetry * mieAsymmetry;
    const float miePhase = (1.0 - mieAsymmetrySquared) /
        pow(max(1.0 + mieAsymmetrySquared - 2.0 * mieAsymmetry * cosineScatteringAngle, 1.0e-4), 1.5);
    const float3 safeExtinction = max(physicalExtinction, float3(1.0e-6, 1.0e-6, 1.0e-6));
    const float3 scatteringFraction = (physicalRayleigh * rayleighPhase + physicalMie * miePhase) / safeExtinction;
    const float3 singleScatterAlbedo = (physicalRayleigh + physicalMie) / safeExtinction;
    const float3 transportExtinction = physicalRayleigh + physicalMie * (1.0 - mieAsymmetry);

    // Broad forward-peaked diffuse solar aureole (van de Hulst 1980), strictly zero at >= 90 deg from the Sun.
    const float aureoleExponent = lerp(4.0, 2.2, multiScatterWeight);
    const float diffuseAureoleShape = pow(max(0.0, cosineScatteringAngle), aureoleExponent);
    const float aureoleStrength = (0.32 + 0.28 * mieAsymmetry) * diffuseAureoleShape;

    const float inverseScaleHeight = 1.0 / max(densityScaleHeightMeters, 1.0);
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * densityScaleHeightMeters;
    const float inversePlanetRadius = 1.0 / max(planetRadiusMeters, 1.0);
    const float multiScatterGain = 0.42;
    const float segmentSpanMeters = segmentEndMeters - segmentStartMeters;
    const bool spansClosestApproach = useQuadraticSpacing && segmentStartMeters < 0.0 && segmentEndMeters > 0.0;
    const bool packTowardEnd = useQuadraticSpacing && segmentEndMeters <= 0.0;
    const float inverseSampleCount = 1.0 / float(sampleCount);

    float3 solarRadiance = float3(0.0, 0.0, 0.0);
    float3 thermalRadiance = float3(0.0, 0.0, 0.0);
    float solarVisibilityAccumulator = 0.0;
    float3 sunlightAccumulator = float3(0.0, 0.0, 0.0);
    int executedSamples = 0;

    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float startFraction = float(sampleIndex) * inverseSampleCount;
        const float endFraction = float(sampleIndex + 1) * inverseSampleCount;
        float leftMeters = segmentStartMeters + segmentSpanMeters * startFraction;
        float rightMeters = segmentStartMeters + segmentSpanMeters * endFraction;
        if (spansClosestApproach) {
            const float signedStart = startFraction * 2.0 - 1.0;
            const float signedEnd = endFraction * 2.0 - 1.0;
            leftMeters = signedStart < 0.0 ? (segmentStartMeters * (signedStart * signedStart))
                                           : (segmentEndMeters * (signedStart * signedStart));
            rightMeters = signedEnd < 0.0 ? (segmentStartMeters * (signedEnd * signedEnd))
                                          : (segmentEndMeters * (signedEnd * signedEnd));
        } else if (packTowardEnd) {
            const float reverseStartFraction = 1.0 - startFraction;
            const float reverseEndFraction = 1.0 - endFraction;
            leftMeters = segmentEndMeters - segmentSpanMeters * (reverseStartFraction * reverseStartFraction);
            rightMeters = segmentEndMeters - segmentSpanMeters * (reverseEndFraction * reverseEndFraction);
        } else if (useQuadraticSpacing) {
            leftMeters = segmentStartMeters + segmentSpanMeters * (startFraction * startFraction);
            rightMeters = segmentStartMeters + segmentSpanMeters * (endFraction * endFraction);
        }
        const float stepMeters = max(0.0, rightMeters - leftMeters);
        const float sampleDistanceMeters = 0.5 * (leftMeters + rightMeters);
        const float sampleRadiusSquared = impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters;
        const float sampleRadiusMeters = sqrt(sampleRadiusSquared);
        const float sampleDensity = exp(-max(0.0, sampleRadiusMeters - planetRadiusMeters) * inverseScaleHeight);
        const float3 segmentTransmittance = exp(-physicalExtinction * (sampleDensity * stepMeters * inverseScaleHeight));
        const float3 scatteringWeight = segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentTransmittance);

        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleDistanceMeters;
        const float inverseSampleRadius = 1.0 / max(sampleRadiusMeters, 1.0);
        const float viewUpCosine = dot(viewDirectionUnit, samplePosition) * inverseSampleRadius;

        if (solarLuminosityScale > 0.0) {
            float lunarSolarVisibility = 1.0;
            if (enableLunarEclipse) {
                const float3 samplePointInRadii = samplePosition * inversePlanetRadius;
                lunarSolarVisibility = evaluateVisibleSolarDiscFraction(
                    eclipseGeometry.sunCenterAndRadius.xyz - samplePointInRadii,
                    eclipseGeometry.sunCenterAndRadius.w,
                    eclipseGeometry.moonCenterAndRadius.xyz - samplePointInRadii,
                    eclipseGeometry.moonCenterAndRadius.w
                );
            }
            const float3 sunlight = lunarSolarVisibility * atmosphericShellSunTransmittance(
                samplePosition, sampleRadiusSquared, sampleDensity, sunDirectionUnit, solarAngularRadiusRadians,
                planetRadiusMeters, atmosphereRadiusMeters, densityScaleHeightMeters, physicalExtinction
            );
            const float sampleSolarZenith = dot(samplePosition, sunDirectionUnit) * inverseSampleRadius;
            const float diffuseSolarVisibility = smoothstep(-0.18, 0.28, sampleSolarZenith) * lunarSolarVisibility;
            // Chandrasekhar (1960) / Eddington zenith-to-horizon brightness gradient + top-down diffuse penetration.
            const float eddingtonGradient = viewUpCosine >= 0.0
                ? lerp(1.0, 0.42 + 0.98 * pow(saturate(viewUpCosine), 0.72), multiScatterWeight)
                : lerp(1.0, 0.78 + 0.34 * saturate(-viewUpCosine), multiScatterWeight);
            const float3 transportAbove = transportExtinction * sampleDensity;
            const float meanTransportAbove = (transportAbove.x + transportAbove.y + transportAbove.z) * (1.0 / 3.0);
            const float topDownPenetration = lerp(1.0, 1.35 / (1.0 + 0.12 * meanTransportAbove), multiScatterWeight);
            const float solarAureole =
                aureoleStrength * smoothstep(-0.08, 0.22, sampleSolarZenith) * lunarSolarVisibility;

            const float3 singleScatter = scatteringFraction * sunlight;
            const float3 multiScatter = multiScatterTint *
                (multiScatterWeight * multiScatterGain *
                 (diffuseSolarVisibility * eddingtonGradient * topDownPenetration + solarAureole));
            solarRadiance += scatteringWeight * (singleScatter + multiScatter);
            solarVisibilityAccumulator += diffuseSolarVisibility;
            sunlightAccumulator += sunlight;
        }
        if (hasThermalUnderglow) {
            const float belowFraction = saturate(1.0 - sampleDensity);
            const float3 upwardDiffuseTransmittance =
                exp(-1.66 * physicalAbsorption * belowFraction) /
                (float3(1.0, 1.0, 1.0) + 0.75 * transportExtinction * belowFraction);
            // Eddington bottom-lit horizon-bright / zenith-darker angular profile for incandescent magma oceans.
            const float thermalHorizonFactor = viewUpCosine >= 0.0
                ? lerp(1.0, 1.22 - 0.64 * pow(saturate(viewUpCosine), 0.75), multiScatterWeight)
                : 1.0;
            thermalRadiance += scatteringWeight *
                (lowerThermalRadiance * singleScatterAlbedo * (0.45 * thermalHorizonFactor * upwardDiffuseTransmittance));
        }
        segmentTotalTransmittance *= segmentTransmittance;
        ++executedSamples;
        if (max(segmentTotalTransmittance.x, max(segmentTotalTransmittance.y, segmentTotalTransmittance.z)) < 1.0e-7) {
            break;
        }
    }

    if (executedSamples > 0) {
        const float inverseExecuted = 1.0 / float(executedSamples);
        meanSolarVisibilityOut = solarVisibilityAccumulator * inverseExecuted;
        meanSunlightOut = sunlightAccumulator * inverseExecuted;
    }
    return solarRadiance * solarLuminosityScale + thermalRadiance;
}

float3 evaluateAtmosphericShellRadiance(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float surfacePressureScale, float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics,
    out float3 viewTransmittance, float visibleSurfaceDistanceMeters = -1.0,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    bool enableLocalGroundFog = true
) {
    viewTransmittance = float3(1.0, 1.0, 1.0);
    if (surfacePressureScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * densityScaleHeightMeters;
    const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
    const float impactDistanceSquared = dot(closestPointMeters, closestPointMeters);
    const float atmosphereDiscriminant = atmosphereRadiusMeters * atmosphereRadiusMeters - impactDistanceSquared;
    if (atmosphereDiscriminant <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }

    const float atmosphereHalfChordMeters = sqrt(atmosphereDiscriminant);
    const float startMeters = max(observerProjectionMeters, -atmosphereHalfChordMeters);
    float endMeters = atmosphereHalfChordMeters;
    if (visibleSurfaceDistanceMeters >= 0.0) {
        endMeters = min(endMeters, observerProjectionMeters + visibleSurfaceDistanceMeters);
    } else {
        const float surfaceDiscriminant = planetRadiusMeters * planetRadiusMeters - impactDistanceSquared;
        if (observerProjectionMeters < 0.0 && surfaceDiscriminant > 0.0) {
            endMeters = -sqrt(surfaceDiscriminant);
        }
    }
    if (endMeters <= startMeters) {
        return float3(0.0, 0.0, 0.0);
    }

    int sampleCount = 8;
    bool useQuadraticSpacing = true;
    if (visibleSurfaceDistanceMeters >= 0.0) {
        useQuadraticSpacing = false;
        if (visibleSurfaceDistanceMeters < 2000.0) {
            sampleCount = 1;
        } else if (visibleSurfaceDistanceMeters < 40000.0) {
            sampleCount = enableLunarEclipse && visibleSurfaceDistanceMeters > 20000.0 ? 8 : 3;
        } else if (visibleSurfaceDistanceMeters < 250000.0) {
            sampleCount = enableLunarEclipse ? 8 : 6;
        }
    }

    float meanSolarVisibility = 0.0;
    float3 meanSunlight = float3(0.0, 0.0, 0.0);
    float3 radiance = evaluateAtmosphericShellSegment(
        viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, closestPointMeters, impactDistanceSquared,
        startMeters, endMeters, planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians, optics,
        sampleCount, useQuadraticSpacing, viewTransmittance, meanSolarVisibility, meanSunlight, eclipseGeometry,
        enableLunarEclipse
    );

    // Overflow-free closed-form exponential volumetric ground fog for local in-atmosphere terrain rays (strictly 0 in
    // vacuum, dry air, or space-to-ground orbital views). Evaluates endpoints on the already-clamped in-atmosphere ray
    // segment [startMeters, endMeters] and factors out minimumNormalizedHeight so all exp() arguments remain <= +0.5
    // (zero float32 +Inf/NaN and C0-continuous across the 12 * H atmosphere top throughout the 0..600 km flight range).
    const float fogExtinctionPerMeter = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    if (enableLocalGroundFog && visibleSurfaceDistanceMeters >= 0.0 && fogExtinctionPerMeter > 1.0e-9) {
        const float fogScaleHeightMeters = max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);
        const float observerAltitudeMeters =
            max(length(observerPositionMeters) - planetRadiusMeters, -0.5 * fogScaleHeightMeters);
        const float3 segmentStartPointMeters =
            observerPositionMeters + viewDirectionUnit * (startMeters - observerProjectionMeters);
        const float3 segmentEndPointMeters =
            observerPositionMeters + viewDirectionUnit * (endMeters - observerProjectionMeters);
        const float startAltitudeMeters =
            max(length(segmentStartPointMeters) - planetRadiusMeters, -0.5 * fogScaleHeightMeters);
        const float endAltitudeMeters =
            max(length(segmentEndPointMeters) - planetRadiusMeters, -0.5 * fogScaleHeightMeters);
        const float startNormalizedHeight = startAltitudeMeters / fogScaleHeightMeters;
        const float endNormalizedHeight = endAltitudeMeters / fogScaleHeightMeters;
        const float minimumNormalizedHeight = min(startNormalizedHeight, endNormalizedHeight);
        const float absoluteDeltaHeight = abs(endNormalizedHeight - startNormalizedHeight);
        const float heightIntegralFactor = absoluteDeltaHeight > 1.0e-3
            ? ((1.0 - exp(-absoluteDeltaHeight)) / absoluteDeltaHeight)
            : (1.0 - 0.5 * absoluteDeltaHeight + (1.0 / 6.0) * absoluteDeltaHeight * absoluteDeltaHeight);
        const float inAtmospherePathMeters = max(0.0, endMeters - startMeters);
        const float fogOpticalDepth = fogExtinctionPerMeter * inAtmospherePathMeters *
            exp(-minimumNormalizedHeight) * max(heightIntegralFactor, 0.0);
        const float fogTransmittance = exp(-min(fogOpticalDepth, 40.0));
        const float3 fogAlbedo = max(optics.groundFogAlbedoAndScaleHeightMeters.xyz, float3(0.0, 0.0, 0.0));
        const float3 skyTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
        const float3 lowerThermalRadiance =
            max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
        const float lowestFogAltitude = max(0.0, min(startAltitudeMeters, endAltitudeMeters));
        const float3 fogSource = fogAlbedo * (
            meanSunlight * (0.45 * solarLuminosityScale) +
            skyTint * (0.34 * meanSolarVisibility * solarLuminosityScale) +
            lowerThermalRadiance * (0.45 * exp(-0.5 * lowestFogAltitude / fogScaleHeightMeters))
        );
        const float aboveFogWeight =
            smoothstep(2.0 * fogScaleHeightMeters, 6.0 * fogScaleHeightMeters, observerAltitudeMeters);
        const float3 inLayerRadiance =
            radiance * fogTransmittance + sqrt(viewTransmittance) * ((1.0 - fogTransmittance) * fogSource);
        const float3 topDownRadiance =
            radiance + viewTransmittance * ((1.0 - fogTransmittance) * fogSource);
        radiance = lerp(inLayerRadiance, topDownRadiance, aboveFogWeight);
        viewTransmittance *= fogTransmittance;
    }
    return radiance;
}
