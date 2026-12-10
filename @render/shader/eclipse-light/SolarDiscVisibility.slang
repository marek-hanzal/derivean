#pragma once

struct EclipseGeometry {
    float4 sunCenterAndRadius;
    float4 moonCenterAndRadius;
};

float circularSegmentArea(float radius, float chordOffset) {
    const float cosineHalfAngle = clamp(chordOffset / radius, -1.0, 1.0);
    return radius * radius * (acos(cosineHalfAngle) -
        sqrt(max(0.0, 1.0 - cosineHalfAngle * cosineHalfAngle)) * cosineHalfAngle);
}

// Angular disk intersection used by ComputeSolarDiscOccultation.cpp (see docs/credits.md).
float evaluateVisibleSolarDiscFraction(float3 toSun, float sunRadius, float3 toOcculter, float occulterRadius) {
    const float sunDistance = length(toSun);
    const float occulterDistance = length(toOcculter);
    if (sunDistance <= sunRadius || occulterDistance <= occulterRadius ||
        occulterDistance >= sunDistance || dot(toSun, toOcculter) <= 0.0) return 1.0;
    const float solarSineRadius = sunRadius / sunDistance;
    const float occulterSineRadius = occulterRadius / occulterDistance;
    const float3 sineSeparationVector = cross(toSun / sunDistance, toOcculter / occulterDistance);
    const float sineSeparation = length(sineSeparationVector);
    if (sineSeparation >= solarSineRadius + occulterSineRadius) return 1.0;

    const float solarRadiusRadians = asin(solarSineRadius);
    const float occulterRadiusRadians = asin(occulterSineRadius);
    const float separationRadians = asin(min(sineSeparation, 1.0));
    if (separationRadians >= solarRadiusRadians + occulterRadiusRadians) return 1.0;
    if (occulterRadiusRadians >= separationRadians + solarRadiusRadians) return 0.0;
    const float scaledOcculterRadius = occulterRadiusRadians / solarRadiusRadians;
    if (solarRadiusRadians >= separationRadians + occulterRadiusRadians) {
        return 1.0 - scaledOcculterRadius * scaledOcculterRadius;
    }

    const float scaledSeparation = separationRadians / solarRadiusRadians;
    const float solarChord = 0.5 * (scaledSeparation +
        (1.0 - scaledOcculterRadius * scaledOcculterRadius) / scaledSeparation);
    return saturate(1.0 - (circularSegmentArea(1.0, solarChord) +
        circularSegmentArea(scaledOcculterRadius, scaledSeparation - solarChord)) / 3.14159265358979323846);
}

float evaluatePlanetSolarVisibility(float3 point, EclipseGeometry geometry) {
    return evaluateVisibleSolarDiscFraction(geometry.sunCenterAndRadius.xyz - point, geometry.sunCenterAndRadius.w,
        geometry.moonCenterAndRadius.xyz - point, geometry.moonCenterAndRadius.w);
}
