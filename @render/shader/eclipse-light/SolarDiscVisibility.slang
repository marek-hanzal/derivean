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
    if (sunDistance <= sunRadius || occulterDistance <= occulterRadius ||
        occulterDistance >= sunDistance || dot(toSun, toOcculter) <= 0.0) return 1.0;
    const float solarSineRadius = sunRadius / sunDistance;
    const float occulterSineRadius = occulterRadius / occulterDistance;
    const float3 solarDirection = toSun / sunDistance;
    const float3 occulterDirection = toOcculter / occulterDistance;
    const float3 sineSeparationVector = cross(solarDirection, occulterDirection);
    const float sineSeparation = length(sineSeparationVector);
    if (sineSeparation >= solarSineRadius + occulterSineRadius) return 1.0;

    const float solarRadiusRadians = asin(solarSineRadius);
    const float occulterRadiusRadians = asin(occulterSineRadius);
    const float separationRadians = asin(min(sineSeparation, 1.0));
    if (separationRadians >= solarRadiusRadians + occulterRadiusRadians) return 1.0;
    if (occulterRadiusRadians >= separationRadians + solarRadiusRadians) return 0.0;
    const float scaledOcculterRadius = occulterRadiusRadians / solarRadiusRadians;
    const float solarAltitudeSine = dot(horizonUp, solarDirection);
    const bool horizonCutsSun = any(horizonUp != 0.0) && solarAltitudeSine < solarSineRadius;
    const float minimumSolarHeight = horizonCutsSun ?
        clamp(-asin(solarAltitudeSine) / solarRadiusRadians, -1.0, 1.0) : -1.0;
    if (minimumSolarHeight >= 1.0) return 1.0;
    const float visibleSolarArea = horizonCutsSun ? circularSegmentArea(1.0, minimumSolarHeight) : 3.14159265358979323846;
    float2 occulterCenter = float2(0.0);
    if (horizonCutsSun && sineSeparation > 0.0) {
        const float3 projectedUp = normalize(horizonUp - solarDirection * solarAltitudeSine);
        const float3 right = cross(solarDirection, projectedUp);
        occulterCenter = float2(dot(occulterDirection, right), dot(occulterDirection, projectedUp)) *
            (separationRadians / (solarRadiusRadians * sineSeparation));
    }
    if (solarRadiusRadians >= separationRadians + occulterRadiusRadians) {
        const float coveredArea = circularSegmentArea(scaledOcculterRadius, minimumSolarHeight - occulterCenter.y);
        return saturate(1.0 - coveredArea / visibleSolarArea);
    }

    const float scaledSeparation = separationRadians / solarRadiusRadians;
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
    const float solarAltitudeSine = dot(radialUp, toSun / sunDistance);
    if (sunRadius <= 0.0 || sunRadius >= sunDistance) return solarAltitudeSine > 0.0 ? 1.0 : 0.0;
    const float solarSineRadius = sunRadius / sunDistance;
    if (solarAltitudeSine >= solarSineRadius) return 1.0;
    if (solarAltitudeSine <= -solarSineRadius) return 0.0;
    const float solarRadiusRadians = asin(solarSineRadius);
    const float minimumSolarHeight = clamp(-asin(solarAltitudeSine) / solarRadiusRadians, -1.0, 1.0);
    return saturate(circularSegmentArea(1.0, minimumSolarHeight) / 3.14159265358979323846);
}

float evaluatePlanetSolarVisibility(float3 point, float3 radialUp, EclipseGeometry geometry) {
    return evaluateVisibleSolarDiscFraction(geometry.sunCenterAndRadius.xyz - point, geometry.sunCenterAndRadius.w,
        geometry.moonCenterAndRadius.xyz - point, geometry.moonCenterAndRadius.w, radialUp);
}
