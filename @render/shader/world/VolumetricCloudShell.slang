// Cohesive seamless 3D spherical volumetric cloud shell (787 lines): shares band-limited 5-octave Coriolis-sheared
// macro/mesoscale-bank/cluster/billow cloud fields (height offsets strictly along the sheared radial axis with 0 deg
// mid-latitude tilt) across Day-Time sky raymarching (24-step geometric-spaced march with per-span 3-point pre-loop
// macro weather & shear caching, pure-FMA vectorized Hoskins detail noise, isotropic spatial hash dither, per-step
// longitudinal Nyquist footprint filtering, monotonic micro-erosion, 2-tap volumetric self-shadowing reusing the
// 32 km mesoscale base, full Beer-Lambert transmittance down to 1e-7, per-span 2-point altitude-stratified
// two-scale-height solar transmittance for real sunset alpenglow & Earth's shadow progression, Wrenninge dual-octave
// Henyey-Greenstein silver lining, dual-crossing shell intersection for high-altitude limb flight, and magma-ocean
// belly underglow) and orbital 3D globe cloud deck & parallax cloud shadows, strictly driven by authoritative H2O /
// silicate condensate uniforms (0.0 in vacuum/dry air).
// References: Henyey & Greenstein (1941); Wrenninge (2012, 2013); Hoskins (2014); Schneider & Vos (2015)
// (docs/credits.md).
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

struct ActiveCloudSpanState {
    float2 startShearRotation;
    float2 endShearRotation;
    float macroStart;
    float macroMidpoint;
    float macroEnd;
    float3 startSunlight;
    float3 endSunlight;
    bool hasPossibleClouds;
};

float cloudHash31(float3 latticePoint) {
    const float dotValue = dot(latticePoint, float3(127.1, 311.7, 74.7));
    return frac(sin(dotValue) * 43758.5453123);
}

// Macro-scale / cirrus 3D cubic value noise (evaluated only 2-4x per pixel, preserving orbit-to-surface & cirrus map).
float evaluateCloudValueNoise3D(float3 coordinates) {
    const float3 cellIndex = floor(coordinates);
    const float3 localFraction = coordinates - cellIndex;
    const float3 smoothFraction = localFraction * localFraction * (3.0 - 2.0 * localFraction);

    const float4 cornersLowZ = float4(
        cloudHash31(cellIndex + float3(0.0, 0.0, 0.0)),
        cloudHash31(cellIndex + float3(1.0, 0.0, 0.0)),
        cloudHash31(cellIndex + float3(0.0, 1.0, 0.0)),
        cloudHash31(cellIndex + float3(1.0, 1.0, 0.0))
    );
    const float4 cornersHighZ = float4(
        cloudHash31(cellIndex + float3(0.0, 0.0, 1.0)),
        cloudHash31(cellIndex + float3(1.0, 0.0, 1.0)),
        cloudHash31(cellIndex + float3(0.0, 1.0, 1.0)),
        cloudHash31(cellIndex + float3(1.0, 1.0, 1.0))
    );
    const float4 interpolatedZ = lerp(cornersLowZ, cornersHighZ, smoothFraction.z);
    const float2 interpolatedY = lerp(interpolatedZ.xy, interpolatedZ.zw, smoothFraction.y);
    return lerp(interpolatedY.x, interpolatedY.y, smoothFraction.x);
}

// Pure-FMA vectorized 4-corner lattice hash (Hoskins 2014; zero transcendental sin() calls, precision-stable on high
// detail octaves up to 7600x) returning values strictly in [0, 1).
float4 evaluateCloudCornerHash4(float4 latticeX, float4 latticeY, float4 latticeZ) {
    float4 stateX = frac(latticeX * 0.1031);
    float4 stateY = frac(latticeY * 0.1030);
    float4 stateZ = frac(latticeZ * 0.0973);
    const float4 dotOffset = stateX * (stateY + 33.33) + stateY * (stateZ + 33.33) + stateZ * (stateX + 33.33);
    stateX += dotOffset;
    stateY += dotOffset;
    stateZ += dotOffset;
    return frac((stateX + stateY) * stateZ);
}

float evaluateFastCloudValueNoise3D(float3 coordinates) {
    const float3 cellIndex = floor(coordinates);
    const float3 localFraction = coordinates - cellIndex;
    const float3 smoothFraction = localFraction * localFraction * (3.0 - 2.0 * localFraction);

    const float4 cornerX = float4(cellIndex.x, cellIndex.x + 1.0, cellIndex.x, cellIndex.x + 1.0);
    const float4 cornerY = float4(cellIndex.y, cellIndex.y, cellIndex.y + 1.0, cellIndex.y + 1.0);
    const float4 cornersLowZ = evaluateCloudCornerHash4(cornerX, cornerY, float4(cellIndex.z));
    const float4 cornersHighZ = evaluateCloudCornerHash4(cornerX, cornerY, float4(cellIndex.z + 1.0));

    const float4 interpolatedZ = lerp(cornersLowZ, cornersHighZ, smoothFraction.z);
    const float2 interpolatedY = lerp(interpolatedZ.xy, interpolatedZ.zw, smoothFraction.y);
    return lerp(interpolatedY.x, interpolatedY.y, smoothFraction.x);
}

// Keep standard cumulus coverage curve on [0, 0.90] and smoothly close residual clear-sky pinholes toward 0.0
// as planetary overcast approaches 100% (1.0), shared identically across surface and orbital cloud decks.
float evaluateCloudCoverageThreshold(float cloudCoverage) {
    const float clampedCoverage = saturate(cloudCoverage);
    return lerp(0.86, 0.18, clampedCoverage) - 0.18 * smoothstep(0.90, 1.0, clampedCoverage);
}

// Gentle Coriolis zonal wind shear around the planetary spin axis (+Y) with zero pole singularity.
float3 rotateDirectionAroundSpinAxis(float3 unitSphereDirection, float cosineShear, float sineShear) {
    return float3(
        unitSphereDirection.x * cosineShear - unitSphereDirection.z * sineShear,
        unitSphereDirection.y,
        unitSphereDirection.x * sineShear + unitSphereDirection.z * cosineShear
    );
}

float3 applyCloudCoriolisShear(float3 unitSphereDirection) {
    const float shearAngle = 0.16 * sin(unitSphereDirection.y * 5.2);
    return rotateDirectionAroundSpinAxis(unitSphereDirection, cos(shearAngle), sin(shearAngle));
}

// Seamless orbit-to-surface coherent 2-octave macro planetary weather field (cyclones + regional storm fronts).
float sampleCloudMacroField(float3 shearedDirection) {
    const float macroCyclone = evaluateCloudValueNoise3D(shearedDirection * 6.5 + float3(1.7, 3.1, 2.3));
    const float3 warpOffset = float3(macroCyclone - 0.5, 0.5 - macroCyclone, macroCyclone * 0.6);
    const float regionalFront = evaluateCloudValueNoise3D((shearedDirection + 0.045 * warpOffset) * 24.0 + float3(7.3, 1.9, 5.1));
    return 0.62 * macroCyclone + 0.38 * regionalFront;
}

float evaluateCloudVerticalProfile(float heightFraction, float macroField) {
    // Crisp cumulus condensation base with natural variable-height crowns driven by macro weather strength.
    const float crownTopFraction = lerp(0.56, 0.98, saturate(macroField));
    return smoothstep(0.0, 0.12, heightFraction) *
        (1.0 - smoothstep(crownTopFraction * 0.54, crownTopFraction, heightFraction));
}

// Isotropic high-frequency screen-space hash (Hoskins 2014; zero diagonal IGN striping) for volumetric step dithering.
float evaluateIsotropicCloudDither(float2 clipPositionPixels) {
    const float2 pixelCoordinate = floor(clipPositionPixels);
    float3 hashState = frac(
        float3(pixelCoordinate.x, pixelCoordinate.y, pixelCoordinate.x + pixelCoordinate.y * 0.5) *
        float3(0.1031, 0.1030, 0.0973)
    );
    hashState += dot(hashState, hashState.yzx + 33.33);
    return frac((hashState.x + hashState.y) * hashState.z);
}

// Band-limited 5-octave C1-smooth 3D volumetric cloud density inside the spherical cloud shell.
// Uses smooth domain-warped cubic value noise (zero sharp V-crease harmonics, zero coverage bias), shifts height
// coordinates strictly along the sheared radial axis (0 deg tilt at every latitude), enforces per-step longitudinal
// Nyquist filtering so isotropic dither produces zero grain and zero wood-grain slicing, uses exact macro and
// post-mesoscale early-out on clear air, and applies micro-erosion monotonically for all density > 0.0 (zero halo).
float evaluateVolumetricCloudDensityFromMacro(
    float3 sheared, float macroField, float heightFraction, float cloudCoverage, float coverageThreshold,
    float effectiveFootprintMeters, bool includeMicroDetail, out float mesoscaleCombinedField
) {
    mesoscaleCombinedField = macroField;
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const float verticalWeight = evaluateCloudVerticalProfile(heightFraction, macroField);
    if (verticalWeight <= 1.0e-4) {
        return 0.0;
    }

    const float mesoscaleBankWeight = 1.0 - smoothstep(10000.0, 26000.0, effectiveFootprintMeters);
    const float clusterWeight = 1.0 - smoothstep(2000.0, 5200.0, effectiveFootprintMeters);
    // Exact upper bound with mesoscaleBank <= 1.0 and cumulusCluster <= 1.0 skips detail noise on clear-sky steps.
    const float maximumMesoscaleField = lerp(macroField, 0.74 * macroField + 0.26, mesoscaleBankWeight);
    const float maximumPossibleField = lerp(maximumMesoscaleField, 0.62 * maximumMesoscaleField + 0.38, clusterWeight);
    if (maximumPossibleField <= coverageThreshold) {
        return 0.0;
    }

    float combinedField = macroField;
    if (mesoscaleBankWeight > 0.01) {
        const float mesoscaleBank = evaluateFastCloudValueNoise3D(
            sheared * (200.0 + heightFraction * 0.65) + float3(3.7, 1.9, 5.3)
        );
        combinedField = lerp(macroField, 0.74 * macroField + 0.26 * mesoscaleBank, mesoscaleBankWeight);
    }
    mesoscaleCombinedField = combinedField;
    if (clusterWeight > 0.01) {
        // Exact post-mesoscale upper bound skips cumulusCluster on borderline clear-sky steps.
        const float maximumAfterMesoscale = lerp(combinedField, 0.62 * combinedField + 0.38, clusterWeight);
        if (maximumAfterMesoscale <= coverageThreshold) {
            return 0.0;
        }
        const float warpOffset = (combinedField - 0.5) * 0.0028;
        const float cumulusCluster = evaluateFastCloudValueNoise3D(
            (sheared + float3(warpOffset, -warpOffset, warpOffset)) * 850.0 +
            sheared * (heightFraction * 1.65) + float3(8.2, 4.1, 2.6)
        );
        combinedField = lerp(combinedField, 0.62 * combinedField + 0.38 * cumulusCluster, clusterWeight);
    }

    float density = saturate((combinedField - coverageThreshold) / max(1.0 - coverageThreshold, 0.12)) * verticalWeight;
    if (includeMicroDetail && density > 0.0 && effectiveFootprintMeters < 1800.0) {
        const float microWeight = 1.0 - smoothstep(600.0, 1800.0, effectiveFootprintMeters);
        const float cumulusBillow = evaluateFastCloudValueNoise3D(
            sheared * (2800.0 + heightFraction * 3.2) + float3(1.3, 6.7, 4.9)
        );
        float erosionPattern = 1.0 - cumulusBillow;
        if (effectiveFootprintMeters < 480.0) {
            const float fineWispWeight = 1.0 - smoothstep(140.0, 480.0, effectiveFootprintMeters);
            const float fineWisp = evaluateFastCloudValueNoise3D(
                sheared * (7600.0 + heightFraction * 6.5) + float3(5.1, 2.4, 7.3)
            );
            erosionPattern = lerp(erosionPattern, 0.65 * erosionPattern + 0.35 * (1.0 - fineWisp), fineWispWeight);
        }
        const float erosionStrength = lerp(0.42, 0.24, saturate(cloudCoverage)) * microWeight;
        density = saturate(density - erosionStrength * erosionPattern * (0.38 + 0.62 * heightFraction));
    }
    return density;
}

// Fast sun-direction shadow density reusing the 32 km mesoscale base computed at the primary step (changes < 2% over
// a 0.67-2.2 km shadow offset) while resolving exact vertical crown profile and 7.5 km cumulus cluster creases.
float evaluateCloudShadowDensityFromMesoscale(
    float3 shadowSheared, float macroField, float mesoscaleCombinedField, float heightFraction,
    float coverageThreshold, float effectiveFootprintMeters
) {
    if (heightFraction <= 1.0e-4 || heightFraction >= 0.9999) {
        return 0.0;
    }
    const float verticalWeight = evaluateCloudVerticalProfile(heightFraction, macroField);
    if (verticalWeight <= 1.0e-4) {
        return 0.0;
    }
    const float clusterWeight = 1.0 - smoothstep(2000.0, 5200.0, effectiveFootprintMeters);
    float combinedField = mesoscaleCombinedField;
    if (clusterWeight > 0.01) {
        const float maximumAfterMesoscale = lerp(combinedField, 0.62 * combinedField + 0.38, clusterWeight);
        if (maximumAfterMesoscale <= coverageThreshold) {
            return 0.0;
        }
        const float warpOffset = (combinedField - 0.5) * 0.0028;
        const float cumulusCluster = evaluateFastCloudValueNoise3D(
            (shadowSheared + float3(warpOffset, -warpOffset, warpOffset)) * 850.0 +
            shadowSheared * (heightFraction * 1.65) + float3(8.2, 4.1, 2.6)
        );
        combinedField = lerp(combinedField, 0.62 * combinedField + 0.38 * cumulusCluster, clusterWeight);
    }
    return saturate((combinedField - coverageThreshold) / max(1.0 - coverageThreshold, 0.12)) * verticalWeight;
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

// Pre-samples the 265-980 km macro weather field, Coriolis shear rotation, and 2-point solar transmittance for one
// continuous ray span [spanEntryRayMeters, spanExitRayMeters] in a compact register-friendly payload.
ActiveCloudSpanState buildActiveCloudSpanState(
    float3 closestPointMeters, float3 viewDirectionUnit, float spanEntryRayMeters, float spanExitRayMeters,
    float planetRadiusMeters, float rayCoverageThreshold, float solarGain, float3 sunDirectionUnit,
    float solarAngularRadiusRadians, float atmosphereRadiusMeters, float safeScaleHeightMeters,
    float inverseScaleHeight, float mieScaleHeightRatio, float inverseMieScaleHeight,
    float3 physicalRayleigh, float3 physicalMieAndAbsorption
) {
    ActiveCloudSpanState spanState;
    spanState.startSunlight = float3(0.0, 0.0, 0.0);
    spanState.endSunlight = float3(0.0, 0.0, 0.0);

    const float spanMidpointRayMeters = 0.5 * (spanEntryRayMeters + spanExitRayMeters);
    const float3 startPosition = closestPointMeters + viewDirectionUnit * spanEntryRayMeters;
    const float3 midpointPosition = closestPointMeters + viewDirectionUnit * spanMidpointRayMeters;
    const float3 endPosition = closestPointMeters + viewDirectionUnit * spanExitRayMeters;

    const float startRadiusSquared = dot(startPosition, startPosition);
    const float startRadiusMeters = sqrt(startRadiusSquared);
    const float midpointRadiusMeters = length(midpointPosition);
    const float endRadiusSquared = dot(endPosition, endPosition);
    const float endRadiusMeters = sqrt(endRadiusSquared);

    const float3 startUnitDirection = startPosition / max(startRadiusMeters, 1.0);
    const float3 midpointUnitDirection = midpointPosition / max(midpointRadiusMeters, 1.0);
    const float3 endUnitDirection = endPosition / max(endRadiusMeters, 1.0);
    const float startShearAngle = 0.16 * sin(startUnitDirection.y * 5.2);
    const float endShearAngle = 0.16 * sin(endUnitDirection.y * 5.2);
    spanState.startShearRotation = float2(cos(startShearAngle), sin(startShearAngle));
    spanState.endShearRotation = float2(cos(endShearAngle), sin(endShearAngle));
    const float2 midpointShearRotation = normalize(spanState.startShearRotation + spanState.endShearRotation);
    spanState.macroStart = sampleCloudMacroField(
        rotateDirectionAroundSpinAxis(startUnitDirection, spanState.startShearRotation.x, spanState.startShearRotation.y)
    );
    spanState.macroMidpoint = sampleCloudMacroField(
        rotateDirectionAroundSpinAxis(midpointUnitDirection, midpointShearRotation.x, midpointShearRotation.y)
    );
    spanState.macroEnd = sampleCloudMacroField(
        rotateDirectionAroundSpinAxis(endUnitDirection, spanState.endShearRotation.x, spanState.endShearRotation.y)
    );
    const float maximumMacroField = max(max(spanState.macroStart, spanState.macroMidpoint), spanState.macroEnd);
    // Exact upper bound (mesoscaleBank <= 1.0, cumulusCluster <= 1.0 -> max combinedField <= 0.4588 * macro + 0.5412).
    spanState.hasPossibleClouds = (0.4588 * maximumMacroField + 0.5412 > rayCoverageThreshold);

    if (spanState.hasPossibleClouds && solarGain > 0.0) {
        const float startAltitudeMeters = max(0.0, startRadiusMeters - planetRadiusMeters);
        const float endAltitudeMeters = max(0.0, endRadiusMeters - planetRadiusMeters);
        spanState.startSunlight = solarGain * atmosphericShellSunTransmittance(
            startPosition, startRadiusSquared, exp(-startAltitudeMeters * inverseScaleHeight),
            exp(-startAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh,
            physicalMieAndAbsorption
        );
        spanState.endSunlight = solarGain * atmosphericShellSunTransmittance(
            endPosition, endRadiusSquared, exp(-endAltitudeMeters * inverseScaleHeight),
            exp(-endAltitudeMeters * inverseMieScaleHeight), sunDirectionUnit, solarAngularRadiusRadians,
            planetRadiusMeters, atmosphereRadiusMeters, safeScaleHeightMeters, mieScaleHeightRatio, physicalRayleigh,
            physicalMieAndAbsorption
        );
    }
    return spanState;
}

// 24-step geometrically-spaced 3D sky volumetric cloud raymarch with isotropic hash dither (Hoskins 2014),
// longitudinal Nyquist band-limiting, 2-tap self-shadowing, dual-lobe Henyey-Greenstein phase (Schneider & Vos 2015;
// Wrenninge 2013), sky-dome ambient fill, and magma-ocean belly underglow.
VolumetricCloudSample evaluateVolumetricCloudDeck3D(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, float2 clipPositionPixels,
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
    // Extend cloud reach past the limb-to-cloud-base tangent distance (~224-385 km at 0.5-3 km altitude) and match
    // sampleHorizonFade's exact 460 km zero cutoff so invisible far fragments never spawn spurious second spans.
    const float maximumCloudDistanceMeters = 460000.0;
    const float maximumRayMeters = observerProjectionMeters + maximumCloudDistanceMeters;
    float clampedExitMeters = min(exitMeters, maximumRayMeters);
    if (clampedExitMeters <= entryMeters) {
        return result;
    }
    float clampedSecondEntryMeters = max(secondEntryMeters, clampedExitMeters);
    float clampedSecondExitMeters = min(secondExitMeters, maximumRayMeters);
    // Split any single U-shaped span straddling closest approach (s = 0) into contiguous descent [entry, 0] and
    // ascent [0, clampedExit] spans so sunlight, macro weather, shear rotation, and ambient reference stay strictly
    // C0-continuous across the inner cloud-base tangent (d = R_inner) and sample true low-altitude twilight light.
    if (clampedSecondExitMeters <= clampedSecondEntryMeters && entryMeters < 0.0 && clampedExitMeters > 0.0) {
        clampedSecondEntryMeters = 0.0;
        clampedSecondExitMeters = clampedExitMeters;
        clampedExitMeters = 0.0;
    }
    const float firstSpanMeters = clampedExitMeters - entryMeters;
    const float secondSpanMeters = max(0.0, clampedSecondExitMeters - clampedSecondEntryMeters);
    const float totalMarchLengthMeters = firstSpanMeters + secondSpanMeters;
    const bool hasSecondSpan = (secondSpanMeters > 0.0);

    const float entryDistanceFromObserver = max(0.0, entryMeters - observerProjectionMeters);
    if (entryDistanceFromObserver >= maximumCloudDistanceMeters) {
        return result;
    }

    // Geometrically-spaced 24-step march concentrates fine steps in near/mid clouds and stretches smoothly toward the
    // far horizon (C-infinity across all four shell boundaries), paired with isotropic hash dither (Hoskins 2014)
    // damped to midpoint beyond 55..135 km (zero wood-grain slicing, zero diagonal IGN stripes, zero limb sparkle).
    static const int stepCount = 24;
    const float stretchRate = clamp(totalMarchLengthMeters / 30000.0, 0.01, 2.4);
    const float inverseExponentialSpan = 1.0 / (exp(stretchRate) - 1.0);
    const float stepRatio = exp(stretchRate / float(stepCount));
    const float ditherFraction = evaluateIsotropicCloudDither(clipPositionPixels);

    // Evaluate atmospheric optical parameters and span-length-weighted ambient reference (strictly C0-continuous
    // across all four concentric shell boundaries; identical to Span 1 midpoint on single-span sky rays).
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
    const float rayCoverageThreshold = evaluateCloudCoverageThreshold(cloudCoverage);

    const float firstSpanMidpointRayMeters = 0.5 * (entryMeters + clampedExitMeters);
    const float3 firstSpanMidpointPosition = closestPointMeters + viewDirectionUnit * firstSpanMidpointRayMeters;
    float midpointRadiusMeters = length(firstSpanMidpointPosition);
    float3 midpointPosition = firstSpanMidpointPosition;
    float midpointDistanceFromObserver = max(0.0, firstSpanMidpointRayMeters - observerProjectionMeters);
    if (hasSecondSpan) {
        const float secondSpanWeight = secondSpanMeters / max(totalMarchLengthMeters, 1.0e-3);
        const float secondSpanMidpointRayMeters = 0.5 * (clampedSecondEntryMeters + clampedSecondExitMeters);
        const float3 secondSpanMidpointPosition = closestPointMeters + viewDirectionUnit * secondSpanMidpointRayMeters;
        const float secondSpanMidpointRadiusMeters = length(secondSpanMidpointPosition);
        const float3 firstMidpointUnit = firstSpanMidpointPosition / max(midpointRadiusMeters, 1.0);
        const float3 secondMidpointUnit = secondSpanMidpointPosition / max(secondSpanMidpointRadiusMeters, 1.0);
        midpointRadiusMeters = lerp(midpointRadiusMeters, secondSpanMidpointRadiusMeters, secondSpanWeight);
        midpointPosition = normalize(lerp(firstMidpointUnit, secondMidpointUnit, secondSpanWeight)) * midpointRadiusMeters;
        midpointDistanceFromObserver = max(
            0.0, lerp(firstSpanMidpointRayMeters, secondSpanMidpointRayMeters, secondSpanWeight) - observerProjectionMeters
        );
    }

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
    const float solarGain = solarLuminosityScale * lunarSolarVisibility;

    // Hold ONLY one active span payload across the 24-step loop to preserve full Metal SIMD occupancy (zero extra
    // live registers on single-span rays; dual-span rays reload Span 2 in place upon crossing firstSpanMeters).
    ActiveCloudSpanState activeSpan = buildActiveCloudSpanState(
        closestPointMeters, viewDirectionUnit, entryMeters, clampedExitMeters, planetRadiusMeters,
        rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians, atmosphereRadiusMeters,
        safeScaleHeightMeters, inverseScaleHeight, mieScaleHeightRatio, inverseMieScaleHeight, physicalRayleigh,
        physicalMieAndAbsorption
    );
    if (!hasSecondSpan && !activeSpan.hasPossibleClouds) {
        return result;
    }

    const float midpointAltitudeMeters = max(0.0, midpointRadiusMeters - planetRadiusMeters);
    const float midpointRayleighDensity = exp(-midpointAltitudeMeters * inverseScaleHeight);
    const float midpointMieDensity = exp(-midpointAltitudeMeters * inverseMieScaleHeight);
    const float3 cloudTransportAbove =
        physicalRayleigh * midpointRayleighDensity + physicalMie * ((1.0 - mieAsymmetry) * midpointMieDensity);
    const float3 cloudTopDownPenetration =
        evaluateAtmosphericTopDownPenetration(cloudTransportAbove, multiScatterWeight);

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
    const float shadowStepShortMeters = 0.28 * cloudThicknessMeters;
    const float shadowStepLongMeters = 0.92 * cloudThicknessMeters;
    const float inverseThickness = 1.0 / cloudThicknessMeters;
    const float inverseFirstSpanMeters = 1.0 / max(firstSpanMeters, 1.0e-3);
    const float inverseSecondSpanMeters = 1.0 / max(secondSpanMeters, 1.0e-3);

    float transmittance = 1.0;
    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float weightedDistanceSum = 0.0;
    float weightSum = 0.0;

    float exponentialEdge = 1.0;
    float offsetStartMeters = 0.0;
    bool loadedSecondSpan = false;
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        exponentialEdge *= stepRatio;
        const float offsetEndMeters = (stepIndex == stepCount - 1)
            ? totalMarchLengthMeters
            : (totalMarchLengthMeters * (exponentialEdge - 1.0) * inverseExponentialSpan);
        const float localStepMeters = max(0.0, offsetEndMeters - offsetStartMeters);
        const float midpointOffsetStepMeters = offsetStartMeters + 0.5 * localStepMeters;
        const float midpointStepRayMeters = midpointOffsetStepMeters <= firstSpanMeters
            ? (entryMeters + midpointOffsetStepMeters)
            : (clampedSecondEntryMeters + (midpointOffsetStepMeters - firstSpanMeters));
        const float approximateDistanceMeters = max(1.0, midpointStepRayMeters - observerProjectionMeters);
        // Full isotropic dither across each C1-smooth Nyquist-filtered step eliminates wood-grain slicing completely
        // with sub-LSB noise variance, smoothly damping toward midpoint beyond 55..135 km for clean far-horizon edges.
        const float ditherAmplitude = 1.0 - smoothstep(55000.0, 135000.0, approximateDistanceMeters);
        const float localDitherFraction = 0.5 + ditherAmplitude * (ditherFraction - 0.5);
        const float marchOffsetMeters = offsetStartMeters + localDitherFraction * localStepMeters;
        offsetStartMeters = offsetEndMeters;
        if (localStepMeters <= 1.0e-3) {
            continue;
        }
        const bool inSecondSpan = hasSecondSpan && (marchOffsetMeters > firstSpanMeters);
        if (inSecondSpan && !loadedSecondSpan) {
            loadedSecondSpan = true;
            activeSpan = buildActiveCloudSpanState(
                closestPointMeters, viewDirectionUnit, clampedSecondEntryMeters, clampedSecondExitMeters,
                planetRadiusMeters, rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians,
                atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, mieScaleHeightRatio,
                inverseMieScaleHeight, physicalRayleigh, physicalMieAndAbsorption
            );
            if (!activeSpan.hasPossibleClouds) {
                break;
            }
        }
        if (!activeSpan.hasPossibleClouds) {
            continue;
        }
        const float sampleRayMeters = inSecondSpan
            ? (clampedSecondEntryMeters + (marchOffsetMeters - firstSpanMeters))
            : (entryMeters + marchOffsetMeters);
        const float distanceFromObserver = max(1.0, sampleRayMeters - observerProjectionMeters);
        const float sampleHorizonFade = 1.0 - smoothstep(240000.0, 460000.0, distanceFromObserver);
        if (sampleHorizonFade <= 1.0e-4) {
            continue;
        }
        const float3 samplePosition = closestPointMeters + viewDirectionUnit * sampleRayMeters;
        const float sampleRadiusMeters = length(samplePosition);
        const float heightFraction = saturate((sampleRadiusMeters - innerRadiusMeters) * inverseThickness);
        const float pixelFootprintMeters = distanceFromObserver * 0.0012;
        const float effectiveFootprintMeters = max(pixelFootprintMeters, localStepMeters * 0.88);
        const float3 sampleUnitDirection = samplePosition / max(sampleRadiusMeters, 1.0);
        const float spanFraction = inSecondSpan
            ? saturate((marchOffsetMeters - firstSpanMeters) * inverseSecondSpanMeters)
            : saturate(marchOffsetMeters * inverseFirstSpanMeters);
        const float2 interpolatedShearRotation =
            normalize(lerp(activeSpan.startShearRotation, activeSpan.endShearRotation, spanFraction));
        const float cosineShear = interpolatedShearRotation.x;
        const float sineShear = interpolatedShearRotation.y;
        const float3 sampleShearedDirection =
            rotateDirectionAroundSpinAxis(sampleUnitDirection, cosineShear, sineShear);
        const float sampleMacroField = spanFraction < 0.5
            ? lerp(activeSpan.macroStart, activeSpan.macroMidpoint, spanFraction * 2.0)
            : lerp(activeSpan.macroMidpoint, activeSpan.macroEnd, (spanFraction - 0.5) * 2.0);

        float mesoscaleCombinedField = sampleMacroField;
        const float localDensity = evaluateVolumetricCloudDensityFromMacro(
            sampleShearedDirection, sampleMacroField, heightFraction, cloudCoverage, rayCoverageThreshold,
            effectiveFootprintMeters, transmittance >= 0.004, mesoscaleCombinedField
        );
        if (localDensity <= 0.002) {
            continue;
        }

        const float segmentOpticalDepth = localDensity * peakExtinctionPerMeter * localStepMeters * sampleHorizonFade;
        const float segmentTransmittance = exp(-segmentOpticalDepth);
        // Once transmittance drops below 0.004, further in-scattered radiance is strictly sub-LSB (< 0.4% weight);
        // skip the 2-tap shadow + lighting work while continuing exact Beer-Lambert extinction down to 1e-7 so opaque
        // storm clouds fully block the daytime Solar disc and nighttime 1st-magnitude stars.
        if (transmittance >= 0.004) {
            const float segmentWeight = transmittance * (1.0 - segmentTransmittance);

            // 2-tap sun-direction self-shadowing (near crease + deep core) reusing the 265-980 km macro field, 32 km
            // mesoscale base, and local Coriolis rotation across the 0.67-2.2 km shadow offsets + Wrenninge (2013)
            // multi-octave scatter + step-length-independent Schneider-Vos (2015) Beer-Powder edge.
            const float3 shortShadowPosition = samplePosition + sunDirectionUnit * shadowStepShortMeters;
            const float shortShadowRadiusMeters = length(shortShadowPosition);
            const float shortShadowHeight = saturate((shortShadowRadiusMeters - innerRadiusMeters) * inverseThickness);
            const float3 shortShadowSheared = rotateDirectionAroundSpinAxis(
                shortShadowPosition / max(shortShadowRadiusMeters, 1.0), cosineShear, sineShear
            );
            const float shortShadowDensity = evaluateCloudShadowDensityFromMesoscale(
                shortShadowSheared, sampleMacroField, mesoscaleCombinedField, shortShadowHeight,
                rayCoverageThreshold, max(pixelFootprintMeters * 2.5, localStepMeters * 0.90)
            );
            const float3 longShadowPosition = samplePosition + sunDirectionUnit * shadowStepLongMeters;
            const float longShadowRadiusMeters = length(longShadowPosition);
            const float longShadowHeight = saturate((longShadowRadiusMeters - innerRadiusMeters) * inverseThickness);
            const float longShadowDensity = evaluateCloudShadowDensityFromMesoscale(
                sampleShearedDirection, sampleMacroField, mesoscaleCombinedField, longShadowHeight,
                rayCoverageThreshold, 5500.0
            );
            const float undersideShadowRelief =
                lerp(1.0, lerp(0.45, 1.0, smoothstep(0.0, 0.35, heightFraction)), lowSunUndersideFactor);
            const float shadowOpticalDepth =
                (shortShadowDensity * shadowStepShortMeters * 1.35 + longShadowDensity * shadowStepLongMeters * 0.65) *
                peakExtinctionPerMeter * undersideShadowRelief;
            const float characteristicOpticalDepth =
                localDensity * peakExtinctionPerMeter * (0.12 * cloudThicknessMeters) + 0.5 * shadowOpticalDepth;
            const float powderFactor = 1.0 - 0.68 * exp(-2.2 * characteristicOpticalDepth);
            const float primaryScatter = exp(-shadowOpticalDepth) * powderFactor * primaryPhase;
            const float secondaryScatter = 0.50 * exp(-0.26 * shadowOpticalDepth) * secondaryPhase;
            const float deepConservativeScatter = 0.20 * exp(-0.07 * shadowOpticalDepth);
            const float3 stepDirectSunlight = lerp(activeSpan.startSunlight, activeSpan.endSunlight, spanFraction);

            const float heightAmbientFactor = 0.09 + 0.28 * pow(heightFraction, 0.80);
            float3 localScattering =
                stepDirectSunlight * (primaryScatter + secondaryScatter + deepConservativeScatter) +
                (skyAmbientTint * cloudTopDownPenetration * cloudTwilightWarmth) *
                    (heightAmbientFactor * diffuseSolarVisibility * solarLuminosityScale);
            if (hasThermalUnderglow) {
                localScattering +=
                    lowerThermalRadiance * (0.42 * (1.0 - 0.65 * heightFraction) * exp(-1.2 * heightFraction));
            }

            accumulatedRadiance += segmentWeight * (cloudAlbedo * localScattering);
            weightedDistanceSum += segmentWeight * distanceFromObserver;
            weightSum += segmentWeight;
        }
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
    const float threshold = evaluateCloudCoverageThreshold(cloudCoverage);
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
    const float threshold = evaluateCloudCoverageThreshold(cloudCoverage);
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
