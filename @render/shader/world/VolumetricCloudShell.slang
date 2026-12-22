// Cohesive seamless 3D spherical volumetric cloud shell (513 lines): shares band-limited 4-octave Coriolis-sheared
// macro/meso/micro cloud fields across Day-Time sky raymarching (uniform 10-step midpoint march with longitudinal
// Nyquist footprint filtering, monotonic micro-erosion, 2-point altitude-stratified two-scale-height solar
// transmittance for real sunset alpenglow & Earth's shadow progression, Wrenninge dual-octave Henyey-Greenstein
// silver lining, 1-tap Beer-Powder self-shadowing, dual-crossing shell intersection for high-altitude limb flight, and
// magma-ocean belly underglow) and orbital 3D globe cloud deck & parallax cloud shadows, strictly driven by
// authoritative H2O / silicate condensate uniforms (strictly 0.0 in vacuum or dry air).
// References: Henyey & Greenstein (1941); Wrenninge (2012, 2013); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"
#include "world/AtmosphericOpticalUniforms.slang"
#include "world/SkyAtmosphericShell.slang"

struct VolumetricCloudSample {
    float3 radiance;
    float transmittance;
    float meanHitDistanceMeters;
    bool hitCloudDeck;
};

struct OrbitalCloudDeckSample {
    float3 radiance;
    float opacity;
};

float cloudHash31(float3 latticePoint) {
    const float dotValue = dot(latticePoint, float3(127.1, 311.7, 74.7));
    return frac(sin(dotValue) * 43758.5453123);
}

float evaluateCloudValueNoise3D(float3 coordinates) {
    const float3 cellIndex = floor(coordinates);
    const float3 localFraction = coordinates - cellIndex;
    const float3 smoothFraction = localFraction * localFraction * (3.0 - 2.0 * localFraction);

    const float corner000 = cloudHash31(cellIndex + float3(0.0, 0.0, 0.0));
    const float corner100 = cloudHash31(cellIndex + float3(1.0, 0.0, 0.0));
    const float corner010 = cloudHash31(cellIndex + float3(0.0, 1.0, 0.0));
    const float corner110 = cloudHash31(cellIndex + float3(1.0, 1.0, 0.0));
    const float corner001 = cloudHash31(cellIndex + float3(0.0, 0.0, 1.0));
    const float corner101 = cloudHash31(cellIndex + float3(1.0, 0.0, 1.0));
    const float corner011 = cloudHash31(cellIndex + float3(0.0, 1.0, 1.0));
    const float corner111 = cloudHash31(cellIndex + float3(1.0, 1.0, 1.0));

    const float mixX00 = lerp(corner000, corner100, smoothFraction.x);
    const float mixX10 = lerp(corner010, corner110, smoothFraction.x);
    const float mixX01 = lerp(corner001, corner101, smoothFraction.x);
    const float mixX11 = lerp(corner011, corner111, smoothFraction.x);
    const float mixY0 = lerp(mixX00, mixX10, smoothFraction.y);
    const float mixY1 = lerp(mixX01, mixX11, smoothFraction.y);
    return lerp(mixY0, mixY1, smoothFraction.z);
}

// Gentle Coriolis zonal wind shear around the planetary spin axis (+Y) with zero pole singularity.
float3 applyCloudCoriolisShear(float3 unitSphereDirection) {
    const float shearAngle = 0.16 * sin(unitSphereDirection.y * 5.2);
    const float cosineShear = cos(shearAngle);
    const float sineShear = sin(shearAngle);
    return float3(
        unitSphereDirection.x * cosineShear - unitSphereDirection.z * sineShear,
        unitSphereDirection.y,
        unitSphereDirection.x * sineShear + unitSphereDirection.z * cosineShear
    );
}

// Seamless orbit-to-surface coherent 2-octave macro planetary weather field (cyclones + regional storm fronts).
float sampleCloudMacroField(float3 shearedDirection) {
    const float macroCyclone = evaluateCloudValueNoise3D(shearedDirection * 6.5 + float3(1.7, 3.1, 2.3));
    const float3 warpOffset = float3(macroCyclone - 0.5, 0.5 - macroCyclone, macroCyclone * 0.6);
    const float regionalFront = evaluateCloudValueNoise3D((shearedDirection + 0.045 * warpOffset) * 24.0 + float3(7.3, 1.9, 5.1));
    return 0.62 * macroCyclone + 0.38 * regionalFront;
}

float evaluateCloudVerticalProfile(float heightFraction) {
    return smoothstep(0.0, 0.16, heightFraction) * (1.0 - smoothstep(0.58, 1.0, heightFraction));
}

// Band-limited 4-octave 3D volumetric cloud density at a world-space point inside the spherical cloud shell.
// Effective footprint includes longitudinal raymarch step size (Nyquist filtering along grazing rays), and micro
// erosion applies monotonically for all density > 0.0 so no un-eroded outer halo ring can ever form around clouds.
float evaluateVolumetricCloudDensity(
    float3 unitSphereDirection, float heightFraction, float cloudCoverage, float effectiveFootprintMeters,
    bool includeMicroDetail
) {
    const float verticalWeight = evaluateCloudVerticalProfile(heightFraction);
    if (verticalWeight <= 1.0e-4) {
        return 0.0;
    }
    const float3 sheared = applyCloudCoriolisShear(unitSphereDirection);
    const float macroField = sampleCloudMacroField(sheared);
    const float mesoscaleWeight = 1.0 - smoothstep(2600.0, 8000.0, effectiveFootprintMeters);
    float combinedField = macroField;
    if (mesoscaleWeight > 0.01) {
        const float mesoscaleStreets = evaluateCloudValueNoise3D(
            sheared * 1400.0 + float3(0.0, heightFraction * 1.4, 0.0)
        );
        combinedField = lerp(macroField, 0.54 * macroField + 0.46 * mesoscaleStreets, mesoscaleWeight);
    }
    const float coverageThreshold = lerp(0.86, 0.18, saturate(cloudCoverage));
    float density = saturate((combinedField - coverageThreshold) / max(1.0 - coverageThreshold, 0.12)) * verticalWeight;
    if (includeMicroDetail && density > 0.0 && effectiveFootprintMeters < 1400.0) {
        const float microWeight = 1.0 - smoothstep(350.0, 1400.0, effectiveFootprintMeters);
        const float cumulusBillow = evaluateCloudValueNoise3D(
            sheared * 9500.0 + float3(heightFraction * 2.2, heightFraction * 3.1, 0.0)
        );
        const float erosionStrength = lerp(0.42, 0.24, saturate(cloudCoverage)) * microWeight;
        density = saturate(density - erosionStrength * (1.0 - cumulusBillow) * (0.45 + 0.55 * heightFraction));
    }
    return density;
}

bool intersectConcentricSphereShell(
    float observerProjectionMeters, float impactDistanceSquared, float innerRadiusMeters, float outerRadiusMeters,
    out float firstEntryMeters, out float firstExitMeters, out float secondEntryMeters, out float secondExitMeters
) {
    firstEntryMeters = 0.0;
    firstExitMeters = 0.0;
    secondEntryMeters = 0.0;
    secondExitMeters = 0.0;
    const float outerDiscriminant = outerRadiusMeters * outerRadiusMeters - impactDistanceSquared;
    if (outerDiscriminant <= 0.0) {
        return false;
    }
    const float outerHalfChord = sqrt(outerDiscriminant);
    const float innerDiscriminant = innerRadiusMeters * innerRadiusMeters - impactDistanceSquared;
    const float observerRadiusSquared = impactDistanceSquared + observerProjectionMeters * observerProjectionMeters;
    const float innerRadiusSquared = innerRadiusMeters * innerRadiusMeters;
    const float outerRadiusSquared = outerRadiusMeters * outerRadiusMeters;

    if (observerRadiusSquared < innerRadiusSquared) {
        if (innerDiscriminant <= 0.0) {
            return false;
        }
        firstEntryMeters = max(observerProjectionMeters, sqrt(innerDiscriminant));
        firstExitMeters = outerHalfChord;
    } else if (observerRadiusSquared <= outerRadiusSquared) {
        firstEntryMeters = observerProjectionMeters;
        if (observerProjectionMeters < 0.0 && innerDiscriminant > 0.0) {
            const float innerHalfChord = sqrt(innerDiscriminant);
            firstExitMeters = -innerHalfChord;
            secondEntryMeters = innerHalfChord;
            secondExitMeters = outerHalfChord;
        } else {
            firstExitMeters = outerHalfChord;
        }
    } else {
        firstEntryMeters = max(observerProjectionMeters, -outerHalfChord);
        if (observerProjectionMeters < 0.0 && innerDiscriminant > 0.0) {
            const float innerHalfChord = sqrt(innerDiscriminant);
            firstExitMeters = -innerHalfChord;
            secondEntryMeters = innerHalfChord;
            secondExitMeters = outerHalfChord;
        } else {
            firstExitMeters = outerHalfChord;
        }
    }
    if (firstExitMeters <= firstEntryMeters && secondExitMeters > secondEntryMeters) {
        firstEntryMeters = secondEntryMeters;
        firstExitMeters = secondExitMeters;
        secondEntryMeters = 0.0;
        secondExitMeters = 0.0;
    }
    return firstExitMeters > firstEntryMeters;
}

// Uniform 10-step midpoint 3D sky volumetric cloud raymarch with longitudinal Nyquist band-limiting, dual-lobe
// Henyey-Greenstein phase, 1-tap Beer-Powder self-shadowing (Schneider & Vos 2015; Wrenninge 2013), sky-dome ambient
// fill, and magma-ocean belly underglow.
VolumetricCloudSample evaluateVolumetricCloudDeck3D(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false
) {
    VolumetricCloudSample result;
    result.radiance = float3(0.0, 0.0, 0.0);
    result.transmittance = 1.0;
    result.meanHitDistanceMeters = -1.0;
    result.hitCloudDeck = false;

    const float cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float peakExtinctionPerMeter = max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0);
    if (cloudCoverage <= 1.0e-4 || cloudThicknessMeters <= 1.0 || peakExtinctionPerMeter <= 1.0e-8) {
        return result;
    }

    const float observerProjectionMeters = dot(observerPositionMeters, viewDirectionUnit);
    const float3 closestPointMeters = observerPositionMeters - observerProjectionMeters * viewDirectionUnit;
    const float impactDistanceSquared = dot(closestPointMeters, closestPointMeters);
    const float observerRadiusMeters = length(observerPositionMeters);
    const float effectiveOccluderRadiusMeters =
        min(planetRadiusMeters, max(observerRadiusMeters - 10000.0, 1.0));
    const float planetDiscriminant =
        effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters - impactDistanceSquared;
    const float innerRadiusMeters = planetRadiusMeters + cloudBaseAltitudeMeters;
    const float outerRadiusMeters = innerRadiusMeters + cloudThicknessMeters;

    float entryMeters = 0.0;
    float exitMeters = 0.0;
    float secondEntryMeters = 0.0;
    float secondExitMeters = 0.0;
    if (!intersectConcentricSphereShell(
            observerProjectionMeters, impactDistanceSquared, innerRadiusMeters, outerRadiusMeters,
            entryMeters, exitMeters, secondEntryMeters, secondExitMeters)) {
        return result;
    }
    if (observerProjectionMeters < 0.0 && planetDiscriminant > 0.0) {
        exitMeters = min(exitMeters, -sqrt(planetDiscriminant));
        secondEntryMeters = 0.0;
        secondExitMeters = 0.0;
    }
    // Extend cloud reach past the limb-to-cloud-base tangent distance (~224-385 km at 0.5-3 km altitude) so overcast
    // decks meet the geometric horizon continuously without carving a horizontal cloud-free slit above the limb.
    const float maximumCloudDistanceMeters = 480000.0;
    const float maximumRayMeters = observerProjectionMeters + maximumCloudDistanceMeters;
    const float clampedExitMeters = min(exitMeters, maximumRayMeters);
    if (clampedExitMeters <= entryMeters) {
        return result;
    }
    const float clampedSecondEntryMeters = max(secondEntryMeters, clampedExitMeters);
    const float clampedSecondExitMeters = min(secondExitMeters, maximumRayMeters);
    const float firstSpanMeters = clampedExitMeters - entryMeters;
    const float secondSpanMeters = max(0.0, clampedSecondExitMeters - clampedSecondEntryMeters);
    const float totalMarchLengthMeters = firstSpanMeters + secondSpanMeters;

    const float entryDistanceFromObserver = max(0.0, entryMeters - observerProjectionMeters);
    if (entryDistanceFromObserver >= 460000.0) {
        return result;
    }

    // Uniform 10-step midpoint raymarch avoids both view-angle step-count seams and diagonal IGN striping without TAA,
    // while longitudinal Nyquist footprint filtering keeps grazing horizon clouds silky smooth.
    static const int stepCount = 10;
    const float stepMeters = totalMarchLengthMeters / float(stepCount);
    const float longitudinalFootprintMeters = stepMeters * 0.65;

    // Map entry, midpoint, and exit through the exact piecewise march-offset parametrization so all four shell
    // boundaries (inner/outer tangents and observer crossing inner/outer radius) stay strictly C0-continuous.
    const float entryOffsetMeters = 0.5 * stepMeters;
    const float midpointOffsetMeters = 0.5 * totalMarchLengthMeters;
    const float exitOffsetMeters = max(entryOffsetMeters, totalMarchLengthMeters - 0.5 * stepMeters);
    const float entrySampleRayMeters = entryOffsetMeters <= firstSpanMeters
        ? (entryMeters + entryOffsetMeters)
        : (clampedSecondEntryMeters + (entryOffsetMeters - firstSpanMeters));
    const float midpointRayMeters = midpointOffsetMeters <= firstSpanMeters
        ? (entryMeters + midpointOffsetMeters)
        : (clampedSecondEntryMeters + (midpointOffsetMeters - firstSpanMeters));
    const float exitSampleRayMeters = exitOffsetMeters <= firstSpanMeters
        ? (entryMeters + exitOffsetMeters)
        : (clampedSecondEntryMeters + (exitOffsetMeters - firstSpanMeters));
    const float midpointDistanceFromObserver = max(0.0, midpointRayMeters - observerProjectionMeters);

    // Evaluate 2-point (entry vs far exit) two-scale-height solar transmittance so cloud tops and sunward limbs catch
    // true golden-crimson alpenglow while lower bases and anti-solar decks fall naturally into Earth's twilight shadow.
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMie = max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMieAndAbsorption =
        physicalMie + max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float mieAsymmetry = clamp(optics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0, 0.90);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float inverseMieScaleHeight = inverseScaleHeight / mieScaleHeightRatio;

    const float3 entryPosition = closestPointMeters + viewDirectionUnit * entrySampleRayMeters;
    const float entryRadiusSquared = dot(entryPosition, entryPosition);
    const float entryAltitudeMeters = max(0.0, sqrt(entryRadiusSquared) - planetRadiusMeters);
    const float3 exitPosition = closestPointMeters + viewDirectionUnit * exitSampleRayMeters;
    const float exitRadiusSquared = dot(exitPosition, exitPosition);
    const float exitAltitudeMeters = max(0.0, sqrt(exitRadiusSquared) - planetRadiusMeters);
    const float3 midpointPosition = closestPointMeters + viewDirectionUnit * midpointRayMeters;
    const float midpointRadiusMeters = length(midpointPosition);
    const float midpointAltitudeMeters = max(0.0, midpointRadiusMeters - planetRadiusMeters);
    const float midpointRayleighDensity = exp(-midpointAltitudeMeters * inverseScaleHeight);
    const float midpointMieDensity = exp(-midpointAltitudeMeters * inverseMieScaleHeight);
    const float3 cloudTransportAbove =
        physicalRayleigh * midpointRayleighDensity + physicalMie * ((1.0 - mieAsymmetry) * midpointMieDensity);
    const float3 cloudTopDownPenetration =
        evaluateAtmosphericTopDownPenetration(cloudTransportAbove, multiScatterWeight);

    float lunarSolarVisibility = 1.0;
    if (enableLunarEclipse && solarLuminosityScale > 0.0) {
        const float3 midpointInRadii = midpointPosition / max(planetRadiusMeters, 1.0);
        lunarSolarVisibility = evaluateVisibleSolarDiscFraction(
            eclipseGeometry.sunCenterAndRadius.xyz - midpointInRadii,
            eclipseGeometry.sunCenterAndRadius.w,
            eclipseGeometry.moonCenterAndRadius.xyz - midpointInRadii,
            eclipseGeometry.moonCenterAndRadius.w
        );
    }
    float3 entrySunlight = float3(0.0, 0.0, 0.0);
    float3 exitSunlight = float3(0.0, 0.0, 0.0);
    if (solarLuminosityScale > 0.0 && lunarSolarVisibility > 0.0) {
        const float solarGain = solarLuminosityScale * lunarSolarVisibility;
        entrySunlight = solarGain * atmosphericShellSunTransmittance(
            entryPosition, entryRadiusSquared, exp(-entryAltitudeMeters * inverseScaleHeight),
            exp(-entryAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh,
            physicalMieAndAbsorption
        );
        exitSunlight = solarGain * atmosphericShellSunTransmittance(
            exitPosition, exitRadiusSquared, exp(-exitAltitudeMeters * inverseScaleHeight),
            exp(-exitAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh,
            physicalMieAndAbsorption
        );
    }

    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    const float forwardAsymmetry = clamp(optics.cloudAlbedoAndPhaseAsymmetry.w, 0.45, 0.84);
    const float forwardSquared = forwardAsymmetry * forwardAsymmetry;
    const float forwardLobe = (1.0 - forwardSquared) /
        (4.0 * 3.14159265 * pow(max(1.0 + forwardSquared - 2.0 * forwardAsymmetry * cosineScatteringAngle, 1.0e-3), 1.5));
    const float backAsymmetry = -0.25;
    const float backSquared = backAsymmetry * backAsymmetry;
    const float backLobe = (1.0 - backSquared) /
        (4.0 * 3.14159265 * pow(max(1.0 + backSquared - 2.0 * backAsymmetry * cosineScatteringAngle, 1.0e-3), 1.5));
    // Properly 4*pi-normalized Wrenninge (2013) multi-octave cloud phase: crisp anisotropic silver/gold lining on
    // 1st scatter, soft multi-scattered volume on 2nd scatter, and conservative deep-scatter energy (omega_0 ~ 1)
    // so sunset/sunrise crimson light ignites overhead and eastern clouds cleanly into cervanky.
    const float primaryPhase = min(lerp(backLobe, forwardLobe, 0.76) * 12.5663706, 5.8);
    const float secondaryPhase = lerp(0.85, 1.35, 0.5 + 0.5 * cosineScatteringAngle);

    const float midpointSolarZenith = dot(midpointPosition, sunDirectionUnit) / max(midpointRadiusMeters, 1.0);
    const float lowSunUndersideFactor = 1.0 - smoothstep(0.0, 0.20, midpointSolarZenith);
    const float diffuseSolarVisibility = smoothstep(-0.14, 0.24, midpointSolarZenith) * lunarSolarVisibility;
    // Keep thin-atmosphere cloud bellies cool twilight Rayleigh blue so fiery sunset rims pop in true warm/cool
    // contrast; warm dense >20 bar overcast clouds continuously to match the amber-brown Chandrasekhar sky.
    const float3 cloudTwilightWarmth = lerp(
        lerp(float3(0.76, 0.88, 1.12), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.16, midpointSolarZenith)),
        lerp(float3(1.0, 0.80, 0.56), float3(1.0, 1.0, 1.0), smoothstep(-0.08, 0.22, midpointSolarZenith)),
        multiScatterWeight
    );
    const float3 cloudAlbedo = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 skyAmbientTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    const bool hasThermalUnderglow =
        max(lowerThermalRadiance.x, max(lowerThermalRadiance.y, lowerThermalRadiance.z)) > 1.0e-5;
    const float shadowStepMeters = 0.32 * cloudThicknessMeters;
    const float inverseThickness = 1.0 / cloudThicknessMeters;
    const float inverseTotalMarchLength = 1.0 / max(totalMarchLengthMeters, 1.0);

    float transmittance = 1.0;
    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float weightedDistanceSum = 0.0;
    float weightSum = 0.0;

    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const float marchOffsetMeters = (float(stepIndex) + 0.5) * stepMeters;
        const float sampleRayMeters = marchOffsetMeters <= firstSpanMeters
            ? (entryMeters + marchOffsetMeters)
            : (clampedSecondEntryMeters + (marchOffsetMeters - firstSpanMeters));
        const float distanceFromObserver = max(1.0, sampleRayMeters - observerProjectionMeters);
        const float sampleHorizonFade = 1.0 - smoothstep(240000.0, 460000.0, distanceFromObserver);
        if (sampleHorizonFade <= 1.0e-4) {
            continue;
        }
        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleRayMeters;
        const float sampleRadiusMeters = length(samplePosition);
        const float heightFraction = saturate((sampleRadiusMeters - innerRadiusMeters) * inverseThickness);
        const float pixelFootprintMeters = distanceFromObserver * 0.0012;
        const float effectiveFootprintMeters = max(pixelFootprintMeters, longitudinalFootprintMeters);
        const float3 sampleUnitDirection = samplePosition / max(sampleRadiusMeters, 1.0);

        const float localDensity = evaluateVolumetricCloudDensity(
            sampleUnitDirection, heightFraction, cloudCoverage, effectiveFootprintMeters, true
        );
        if (localDensity <= 0.002) {
            continue;
        }

        const float segmentOpticalDepth = localDensity * peakExtinctionPerMeter * stepMeters * sampleHorizonFade;
        const float segmentTransmittance = exp(-segmentOpticalDepth);
        const float segmentWeight = transmittance * (1.0 - segmentTransmittance);

        // 1-tap sun-direction self-shadowing + Wrenninge (2013) multi-octave scatter + Schneider-Vos powder edge.
        const float3 shadowPosition = samplePosition + sunDirectionUnit * shadowStepMeters;
        const float shadowRadiusMeters = length(shadowPosition);
        const float shadowHeight = saturate((shadowRadiusMeters - innerRadiusMeters) * inverseThickness);
        const float shadowDensity = evaluateVolumetricCloudDensity(
            shadowPosition / max(shadowRadiusMeters, 1.0), shadowHeight, cloudCoverage,
            max(pixelFootprintMeters * 2.5, longitudinalFootprintMeters), false
        );
        const float undersideShadowRelief = lerp(1.0, lerp(0.45, 1.0, smoothstep(0.0, 0.35, heightFraction)), lowSunUndersideFactor);
        const float shadowOpticalDepth =
            shadowDensity * peakExtinctionPerMeter * shadowStepMeters * 1.4 * undersideShadowRelief;
        const float powderFactor = 1.0 - 0.65 * exp(-2.0 * segmentOpticalDepth);
        const float primaryScatter = exp(-shadowOpticalDepth) * powderFactor * primaryPhase;
        const float secondaryScatter = 0.52 * exp(-0.26 * shadowOpticalDepth) * secondaryPhase;
        const float deepConservativeScatter = 0.22 * exp(-0.07 * shadowOpticalDepth);
        const float3 stepDirectSunlight = lerp(
            entrySunlight, exitSunlight, saturate(marchOffsetMeters * inverseTotalMarchLength)
        );

        float3 localScattering = stepDirectSunlight * (primaryScatter + secondaryScatter + deepConservativeScatter) +
            (skyAmbientTint * cloudTopDownPenetration * cloudTwilightWarmth) *
                ((0.14 + 0.22 * heightFraction) * diffuseSolarVisibility * solarLuminosityScale);
        if (hasThermalUnderglow) {
            localScattering += lowerThermalRadiance * (0.42 * (1.0 - 0.65 * heightFraction) * exp(-1.2 * heightFraction));
        }

        accumulatedRadiance += segmentWeight * (cloudAlbedo * localScattering);
        weightedDistanceSum += segmentWeight * distanceFromObserver;
        weightSum += segmentWeight;
        transmittance *= segmentTransmittance;
        if (transmittance < 1.0e-7) {
            break;
        }
    }

    result.radiance = accumulatedRadiance;
    result.transmittance = transmittance;
    result.hitCloudDeck = (weightSum > 1.0e-4);
    result.meanHitDistanceMeters = result.hitCloudDeck
        ? (weightedDistanceSum / weightSum)
        : midpointDistanceFromObserver;
    return result;
}

// Parallax surface cloud shadow factor [0.28, 1.0] for the 3D orbital globe (strictly 1.0 when clouds are absent).
float evaluateOrbitalGlobeCloudShadow(
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float planetRadiusMeters, AtmosphericOpticalUniforms optics
) {
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    if (cloudCoverage <= 1.0e-4) {
        return 1.0;
    }
    const float sunCosine = dot(surfaceNormalUnit, sunDirectionUnit);
    if (sunCosine <= 0.0) {
        return 1.0;
    }
    const float cloudMidpointAltitudeMeters =
        optics.cloudDeckAltitudeCoverageAndExtinction.x + 0.5 * optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float shadowDistanceMeters =
        min(cloudMidpointAltitudeMeters / max(sunCosine, 0.15), 8.0 * cloudMidpointAltitudeMeters);
    const float3 cloudHitDirection = normalize(surfaceNormalUnit * planetRadiusMeters + sunDirectionUnit * shadowDistanceMeters);
    const float macroField = sampleCloudMacroField(applyCloudCoriolisShear(cloudHitDirection));
    const float threshold = lerp(0.86, 0.18, cloudCoverage);
    const float shadowDensity = saturate((macroField - threshold) / max(1.0 - threshold, 0.12));
    return lerp(1.0, 0.30, shadowDensity * smoothstep(0.0, 0.20, sunCosine));
}

// Fast 3-octave planetary cloud deck with 1-tap sun bump relief & magma underglow for the 3D orbital globe.
OrbitalCloudDeckSample evaluateOrbitalGlobeCloudDeck(
    float3 surfaceNormalUnit, float3 sunDirectionUnit, float solarLuminosityScale, float eclipseVisibility,
    float planetRadiusMeters, float densityScaleHeightMeters, float solarAngularRadiusRadians,
    AtmosphericOpticalUniforms optics
) {
    OrbitalCloudDeckSample result;
    result.radiance = float3(0.0, 0.0, 0.0);
    result.opacity = 0.0;

    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    if (cloudCoverage <= 1.0e-4) {
        return result;
    }
    const float3 sheared = applyCloudCoriolisShear(surfaceNormalUnit);
    const float macroField = sampleCloudMacroField(sheared);
    const float orbitalDetail = evaluateCloudValueNoise3D(sheared * 92.0 + float3(4.1, 2.7, 8.9));
    const float combinedField = 0.78 * macroField + 0.22 * orbitalDetail;
    const float threshold = lerp(0.86, 0.18, cloudCoverage);
    const float rawDensity = saturate((combinedField - threshold) / max(1.0 - threshold, 0.12));
    if (rawDensity <= 0.005) {
        return result;
    }

    const float opacity = saturate(pow(rawDensity, 0.72) * lerp(0.68, 0.94, cloudCoverage));
    const float sunZenith = dot(surfaceNormalUnit, sunDirectionUnit);
    const float horizonMask = smoothstep(-0.08, 0.10, sunZenith);
    // 1-tap sun-direction bump/self-shadow relief gives cloud tops crisp three-dimensional embossing near terminator.
    const float3 bumpedDirection = normalize(surfaceNormalUnit + sunDirectionUnit * 0.0045);
    const float bumpedField = sampleCloudMacroField(applyCloudCoriolisShear(bumpedDirection));
    const float bumpRelief = clamp(1.0 + 1.6 * (macroField - bumpedField), 0.55, 1.30);

    const float cloudAltitudeMeters =
        optics.cloudDeckAltitudeCoverageAndExtinction.x + 0.5 * optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudRadiusMeters = planetRadiusMeters + cloudAltitudeMeters;
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float multiScatterWeight = saturate(optics.mieOpticalDepthAndMultiScatterWeight.w);
    const float mieScaleHeightRatio = atmosphericMieScaleHeightRatio(multiScatterWeight);
    const float cloudRayleighDensity = exp(-cloudAltitudeMeters / safeScaleHeightMeters);
    const float cloudMieDensity = exp(-cloudAltitudeMeters / (safeScaleHeightMeters * mieScaleHeightRatio));
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const float3 physicalRayleigh = max(optics.rayleighOpticalDepthAndMieAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 physicalMieAndAbsorption =
        max(optics.mieOpticalDepthAndMultiScatterWeight.xyz, float3(0.0, 0.0, 0.0)) +
        max(optics.absorptionOpticalDepthAndSkyIrradianceBoost.xyz, float3(0.0, 0.0, 0.0));
    const float3 sunTransmittance = (horizonMask > 0.0 && solarLuminosityScale > 0.0)
        ? atmosphericShellSunTransmittance(
              surfaceNormalUnit * cloudRadiusMeters, cloudRadiusMeters * cloudRadiusMeters, cloudRayleighDensity,
              cloudMieDensity, sunDirectionUnit, solarAngularRadiusRadians, planetRadiusMeters, atmosphereRadiusMeters,
              safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh, physicalMieAndAbsorption)
        : float3(0.0, 0.0, 0.0);

    const float3 cloudAlbedo = max(optics.cloudAlbedoAndPhaseAsymmetry.xyz, float3(0.0, 0.0, 0.0));
    const float3 skyTint = max(optics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.0, 0.0, 0.0));
    const float3 lowerThermalRadiance = max(optics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0));
    const float diffuseVisibility = smoothstep(-0.14, 0.22, sunZenith) * eclipseVisibility;

    const float3 sunlitIrradiance =
        1.10 * horizonMask * saturate(sunZenith) * eclipseVisibility * bumpRelief * solarLuminosityScale * sunTransmittance +
        skyTint * (0.28 * diffuseVisibility * solarLuminosityScale) +
        lowerThermalRadiance * (0.38 * (1.0 - 0.35 * opacity));

    result.radiance = cloudAlbedo * sunlitIrradiance;
    result.opacity = opacity;
    return result;
}
