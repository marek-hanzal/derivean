// Cohesive spherical atmospheric scattering, Delta-Eddington magma-ocean underglow, Eddington zenith gradient,
// diffuse solar aureole, and co-located exponential volumetric ground fog (~330 lines).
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
// quadratic density-aware spacing, co-located exponential volumetric ground fog (strictly C0-seamless between horizon
// terrain and sky, overflow-free across 0..600 km), early transmittance termination, C0-continuous Chandrasekhar /
// Eddington zenith-horizon gradient, spectral downward diffuse penetration, forward diffuse solar aureole, and
// day/night Delta-Eddington magma-ocean underglow.
float3 evaluateAtmosphericShellSegment(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 closestPointMeters, float impactDistanceSquared, float segmentStartMeters, float segmentEndMeters,
    float planetRadiusMeters, float densityScaleHeightMeters, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics, int sampleCount, bool useQuadraticSpacing,
    out float3 segmentTotalTransmittance,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    bool enableLocalGroundFog = true
) {
    segmentTotalTransmittance = float3(1.0, 1.0, 1.0);
    if (segmentEndMeters <= segmentStartMeters || sampleCount <= 0) {
        return float3(0.0, 0.0, 0.0);
    }

    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalAbsorption = max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalExtinction = physicalRayleigh + physicalMie + physicalAbsorption;
    const float fogExtinctionPerMeter =
        enableLocalGroundFog ? max(optics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0) : 0.0;
    const bool hasLocalGroundFog = fogExtinctionPerMeter > 1.0e-9;
    if (max(physicalExtinction.x, max(physicalExtinction.y, physicalExtinction.z)) <= 1.0e-7 && !hasLocalGroundFog) {
        return float3(0.0, 0.0, 0.0);
    }

    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float3 multiScatterTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    const bool hasThermalUnderglow =
        max(lowerThermalRadiance.x, max(lowerThermalRadiance.y, lowerThermalRadiance.z)) > 1.0e-5;
    const float3 fogAlbedo = max(optics.groundFogAlbedoAndScaleHeightMeters.xyz, float3(0.0, 0.0, 0.0));
    const float inverseFogScaleHeight = 1.0 / max(optics.groundFogAlbedoAndScaleHeightMeters.w, 250.0);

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
        const float sampleAltitudeMeters = max(0.0, sampleRadiusMeters - planetRadiusMeters);
        const float sampleDensity = exp(-sampleAltitudeMeters * inverseScaleHeight);
        const float3 airExtinctionPerMeter = physicalExtinction * (sampleDensity * inverseScaleHeight);
        const float fogExtinctionSample =
            hasLocalGroundFog ? (fogExtinctionPerMeter * exp(-sampleAltitudeMeters * inverseFogScaleHeight)) : 0.0;
        const float3 totalExtinctionPerMeter =
            airExtinctionPerMeter + float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample);
        const float3 segmentTransmittance = exp(-totalExtinctionPerMeter * stepMeters);
        const float3 scatteringWeight = segmentTotalTransmittance * (float3(1.0, 1.0, 1.0) - segmentTransmittance);
        const float3 safeTotalExtinction = max(totalExtinctionPerMeter, float3(1.0e-12, 1.0e-12, 1.0e-12));
        const float3 airShare = airExtinctionPerMeter / safeTotalExtinction;
        const float3 fogShare = hasLocalGroundFog
            ? (float3(fogExtinctionSample, fogExtinctionSample, fogExtinctionSample) / safeTotalExtinction)
            : float3(0.0, 0.0, 0.0);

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
            // C0-continuous Chandrasekhar (1960) / Eddington zenith-to-horizon gradient (meets cleanly at 0.50 on
            // viewUpCosine == 0.0 so elevated flight never exhibits a horizontal brightness step) plus spectral
            // downward diffuse transmission T_diff(lambda) preventing spurious blue haze under dense >20 bar skies.
            const float eddingtonGradient = viewUpCosine >= 0.0
                ? lerp(1.0, 0.50 + 0.90 * pow(saturate(viewUpCosine), 0.72), multiScatterWeight)
                : lerp(1.0, 0.50 + 0.62 * pow(saturate(-viewUpCosine), 0.72), multiScatterWeight);
            const float3 transportAbove = transportExtinction * sampleDensity;
            const float3 topDownPenetration = lerp(
                float3(1.0, 1.0, 1.0),
                1.35 / (float3(1.0, 1.0, 1.0) + 0.09 * transportAbove),
                multiScatterWeight
            );
            const float solarAureole =
                aureoleStrength * smoothstep(-0.08, 0.22, sampleSolarZenith) * lunarSolarVisibility;

            const float3 singleScatter = scatteringFraction * sunlight;
            const float3 multiScatter = multiScatterTint *
                (multiScatterWeight * multiScatterGain *
                 (diffuseSolarVisibility * eddingtonGradient * topDownPenetration +
                  float3(solarAureole, solarAureole, solarAureole)));
            const float3 airSolarSource = singleScatter + multiScatter;
            const float3 fogSolarSource = fogAlbedo * (
                sunlight * 0.45 + multiScatter +
                multiScatterTint * ((1.0 - multiScatterWeight) * 0.16 * diffuseSolarVisibility)
            );
            solarRadiance += scatteringWeight * (airShare * airSolarSource + fogShare * fogSolarSource);
        }
        if (hasThermalUnderglow) {
            const float belowFraction = saturate(1.0 - sampleDensity);
            const float3 upwardDiffuseTransmittance =
                exp(-1.66 * physicalAbsorption * belowFraction) /
                (float3(1.0, 1.0, 1.0) + 0.75 * transportExtinction * belowFraction);
            // C0-continuous Eddington bottom-lit horizon-bright / zenith-darker angular profile for incandescent magma
            // oceans (meets cleanly at 1.22 across viewUpCosine == 0.0 so elevated flight has zero horizon step).
            const float thermalHorizonFactor = viewUpCosine >= 0.0
                ? lerp(1.0, 1.22 - 0.64 * pow(saturate(viewUpCosine), 0.75), multiScatterWeight)
                : lerp(1.0, 1.22 - 0.22 * pow(saturate(-viewUpCosine), 0.75), multiScatterWeight);
            const float3 thermalBase =
                lowerThermalRadiance * (0.45 * thermalHorizonFactor * upwardDiffuseTransmittance);
            thermalRadiance += scatteringWeight *
                (airShare * (thermalBase * singleScatterAlbedo) + fogShare * (thermalBase * fogAlbedo));
        }
        segmentTotalTransmittance *= segmentTransmittance;
        if (max(segmentTotalTransmittance.x, max(segmentTotalTransmittance.y, segmentTotalTransmittance.z)) < 1.0e-7) {
            break;
        }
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
        useQuadraticSpacing = visibleSurfaceDistanceMeters > 20000.0;
        if (visibleSurfaceDistanceMeters < 2000.0) {
            sampleCount = 1;
        } else if (visibleSurfaceDistanceMeters < 40000.0) {
            sampleCount = enableLunarEclipse && visibleSurfaceDistanceMeters > 20000.0 ? 8 : 3;
        } else if (visibleSurfaceDistanceMeters < 250000.0) {
            sampleCount = enableLunarEclipse ? 8 : 6;
        }
    }

    return evaluateAtmosphericShellSegment(
        viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, closestPointMeters, impactDistanceSquared,
        startMeters, endMeters, planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians, optics,
        sampleCount, useQuadraticSpacing, viewTransmittance, eclipseGeometry, enableLunarEclipse,
        enableLocalGroundFog
    );
}
