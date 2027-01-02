#pragma once

#include "eclipse-light/ClippedDiscOverlap.slang"

struct EclipseGeometry {
    float4 sunCenterAndRadius;
    float4 moonCenterAndRadius;
};

// Angular disk intersection used by ComputeSolarDiscOccultation.cpp (see docs/credits.md).
// A radial horizon, when supplied, clips both the illuminated and occulted portions of the same disk.
float evaluateVisibleSolarDiscFraction(float3 toSun, float sunRadius, float3 toOcculter, float occulterRadius,
    float3 horizonUp = float3(0.0)) {
    const float sunDistance = length(toSun);
    const float occulterDistance = length(toOcculter);
    if (sunRadius <= 0.0 || occulterRadius <= 0.0 || sunDistance <= sunRadius || occulterDistance <= occulterRadius ||
        occulterDistance >= sunDistance || dot(toSun, toOcculter) <= 0.0) return 1.0;
    const float solarSineRadius = clamp(sunRadius / sunDistance, 0.0, 1.0);
    const float occulterSineRadius = clamp(occulterRadius / occulterDistance, 0.0, 1.0);
    const float3 solarDirection = toSun / sunDistance;
    const float3 occulterDirection = toOcculter / occulterDistance;
    const float3 sineSeparationVector = cross(solarDirection, occulterDirection);
    const float sineSeparation = length(sineSeparationVector);
    if (sineSeparation >= solarSineRadius + occulterSineRadius) return 1.0;

    const float solarRadiusRadians = asin(solarSineRadius);
    const float occulterRadiusRadians = asin(occulterSineRadius);
    const float separationRadians = asin(clamp(sineSeparation, 0.0, 1.0));
    if (solarRadiusRadians <= 1.0e-7 || separationRadians >= solarRadiusRadians + occulterRadiusRadians) return 1.0;
    if (occulterRadiusRadians >= separationRadians + solarRadiusRadians) return 0.0;
    const float scaledOcculterRadius = occulterRadiusRadians / solarRadiusRadians;
    const float solarAltitudeSine = clamp(dot(horizonUp, solarDirection), -1.0, 1.0);
    const bool horizonCutsSun = any(horizonUp != 0.0) && solarAltitudeSine < solarSineRadius;
    const float minimumSolarHeight = horizonCutsSun ?
        clamp(-asin(solarAltitudeSine) / solarRadiusRadians, -1.0, 1.0) : -1.0;
    if (minimumSolarHeight >= 1.0) return 1.0;
    const float visibleSolarArea = horizonCutsSun ? circularSegmentArea(1.0, minimumSolarHeight) : 3.14159265358979323846;
    if (visibleSolarArea <= 1.0e-7) return 1.0;
    float2 occulterCenter = float2(0.0);
    if (horizonCutsSun && sineSeparation > 1.0e-7) {
        const float3 rawProjectedUp = horizonUp - solarDirection * solarAltitudeSine;
        const float projectedUpLengthSquared = dot(rawProjectedUp, rawProjectedUp);
        if (projectedUpLengthSquared > 1.0e-12) {
            const float3 projectedUp = rawProjectedUp * rsqrt(projectedUpLengthSquared);
            const float3 right = cross(solarDirection, projectedUp);
            occulterCenter = float2(dot(occulterDirection, right), dot(occulterDirection, projectedUp)) *
                (separationRadians / max(solarRadiusRadians * sineSeparation, 1.0e-12));
        }
    }
    if (solarRadiusRadians >= separationRadians + occulterRadiusRadians) {
        const float coveredArea = circularSegmentArea(scaledOcculterRadius, minimumSolarHeight - occulterCenter.y);
        return saturate(1.0 - coveredArea / visibleSolarArea);
    }

    const float scaledSeparation = separationRadians / solarRadiusRadians;
    if (scaledSeparation <= 1.0e-7) {
        const float concentricRadius = min(1.0, scaledOcculterRadius);
        const float coveredArea = horizonCutsSun
            ? circularSegmentArea(concentricRadius, minimumSolarHeight)
            : (3.14159265358979323846 * concentricRadius * concentricRadius);
        return saturate(1.0 - coveredArea / visibleSolarArea);
    }
    const float solarChord = 0.5 * (scaledSeparation +
        (1.0 - scaledOcculterRadius * scaledOcculterRadius) / scaledSeparation);
    const float coveredArea = horizonCutsSun ?
        evaluateClippedDiscOverlap(occulterCenter, scaledOcculterRadius, solarChord, scaledSeparation, minimumSolarHeight) :
        circularSegmentArea(1.0, solarChord) + circularSegmentArea(scaledOcculterRadius, scaledSeparation - solarChord);
    return saturate(1.0 - coveredArea / visibleSolarArea);
}

// Exact unoccluded fraction [0, 1] of the solar disc above the local spherical horizon.
float evaluateSolarDiscHorizonFraction(float3 toSun, float sunRadius, float3 radialUp) {
    const float sunDistance = length(toSun);
    if (sunDistance <= 0.0) return 0.0;
    const float solarAltitudeSine = clamp(dot(radialUp, toSun / sunDistance), -1.0, 1.0);
    if (sunRadius <= 0.0 || sunRadius >= sunDistance) return solarAltitudeSine > 0.0 ? 1.0 : 0.0;
    const float solarSineRadius = clamp(sunRadius / sunDistance, 0.0, 1.0);
    if (solarAltitudeSine >= solarSineRadius) return 1.0;
    if (solarAltitudeSine <= -solarSineRadius) return 0.0;
    const float solarRadiusRadians = asin(solarSineRadius);
    if (solarRadiusRadians <= 1.0e-7) return solarAltitudeSine > 0.0 ? 1.0 : 0.0;
    const float minimumSolarHeight = clamp(-asin(solarAltitudeSine) / solarRadiusRadians, -1.0, 1.0);
    return saturate(circularSegmentArea(1.0, minimumSolarHeight) / 3.14159265358979323846);
}

float evaluatePlanetSolarVisibility(float3 point, float3 radialUp, EclipseGeometry geometry) {
    return evaluateVisibleSolarDiscFraction(geometry.sunCenterAndRadius.xyz - point, geometry.sunCenterAndRadius.w,
        geometry.moonCenterAndRadius.xyz - point, geometry.moonCenterAndRadius.w, radialUp);
}
