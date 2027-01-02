// Asymmetric velocity- and view-predictive ellipsoid scoring for Sparse Virtual Terrain Texturing allocation and
// physical-page LRU eviction (mirrors @engine/src/predictive-streaming/fn/PredictStreamingFocus.cpp). <= 100 lines.
#pragma once

#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"

struct VirtualTerrainPredictiveEllipsoid {
    float2 travelAxisUnit;
    float forwardSemiAxisScale;
    float trailingSemiAxisScale;
    float lateralSemiAxisScale;
    float safetyBubbleFraction;
};

VirtualTerrainPredictiveEllipsoid unpackVirtualTerrainPredictiveEllipsoid(VirtualTerrainTexturingUniforms uniforms) {
    const float2 rawTravelAxis = float2(asfloat(uniforms.clipmapMinimumPageAndReserved[0u].z),
                                        asfloat(uniforms.clipmapMinimumPageAndReserved[0u].w));
    const float rawForwardScale = asfloat(uniforms.clipmapMinimumPageAndReserved[1u].z);
    const float rawTrailingScale = asfloat(uniforms.clipmapMinimumPageAndReserved[1u].w);
    const float rawLateralScale = asfloat(uniforms.clipmapMinimumPageAndReserved[2u].z);
    const float rawSafetyFraction = asfloat(uniforms.clipmapMinimumPageAndReserved[2u].w);

    const float axisSquaredLength = dot(rawTravelAxis, rawTravelAxis);
    const float2 travelAxisUnit =
        (axisSquaredLength > 1.0e-6) ? (rawTravelAxis * rsqrt(axisSquaredLength)) : float2(1.0, 0.0);
    const bool validScales = (rawForwardScale > 1.0e-3) && (rawTrailingScale > 1.0e-3) && (rawLateralScale > 1.0e-3);

    VirtualTerrainPredictiveEllipsoid ellipsoid;
    ellipsoid.travelAxisUnit = travelAxisUnit;
    ellipsoid.forwardSemiAxisScale = validScales ? max(rawForwardScale, 0.25) : 1.0;
    ellipsoid.trailingSemiAxisScale = validScales ? max(rawTrailingScale, 0.10) : 1.0;
    ellipsoid.lateralSemiAxisScale = validScales ? max(rawLateralScale, 0.10) : 1.0;
    ellipsoid.safetyBubbleFraction = validScales ? clamp(rawSafetyFraction, 0.0, 1.0) : 0.25;
    return ellipsoid;
}

float2 computeVirtualTerrainPageCenterChartMeters(int2 globalPageCoordinate, float pageWorldSizeMeters) {
    return (float2(globalPageCoordinate) + float2(0.5, 0.5)) * pageWorldSizeMeters;
}

// Lower cost means higher baking priority: safety-bubble pages around the observer return [-2, -1], forward-path pages
// return small positive values, and trailing behind-camera pages return large positive values.
float evaluateVirtualTerrainPredictivePriorityCost(VirtualTerrainPredictiveEllipsoid ellipsoid,
                                                   float2 observerChartEastSouthMeters,
                                                   float2 pageCenterChartEastSouthMeters, float levelHalfSpanMeters) {
    const float2 offsetMeters = pageCenterChartEastSouthMeters - observerChartEastSouthMeters;
    const float radialSquaredMeters = max(dot(offsetMeters, offsetMeters), 0.0);
    const float radialDistanceMeters = sqrt(radialSquaredMeters);
    const float safeHalfSpanMeters = max(levelHalfSpanMeters, 1.0e-3);
    const float safetyRadiusMeters = safeHalfSpanMeters * ellipsoid.safetyBubbleFraction;
    if (safetyRadiusMeters > 1.0e-4 && radialDistanceMeters <= safetyRadiusMeters) {
        return -(2.0 - saturate(radialDistanceMeters / safetyRadiusMeters));
    }

    const float longitudinalOffsetMeters = dot(offsetMeters, ellipsoid.travelAxisUnit);
    const float lateralSquaredMeters =
        max(radialSquaredMeters - longitudinalOffsetMeters * longitudinalOffsetMeters, 0.0);
    const float longitudinalSemiAxisMeters = max(
        safeHalfSpanMeters *
            ((longitudinalOffsetMeters >= 0.0) ? ellipsoid.forwardSemiAxisScale : ellipsoid.trailingSemiAxisScale),
        1.0e-3);
    const float lateralSemiAxisMeters = max(safeHalfSpanMeters * ellipsoid.lateralSemiAxisScale, 1.0e-3);
    const float normalizedLongitudinal = longitudinalOffsetMeters / longitudinalSemiAxisMeters;
    return normalizedLongitudinal * normalizedLongitudinal +
           lateralSquaredMeters / (lateralSemiAxisMeters * lateralSemiAxisMeters);
}

// Higher urgency means evict sooner: safety-bubble pages are strongly shielded (0.05), forward-path pages receive low
// urgency, and trailing behind-camera pages receive 2x-4.5x higher eviction urgency.
float evaluateVirtualTerrainPredictiveEvictionUrgency(VirtualTerrainPredictiveEllipsoid ellipsoid,
                                                      float2 observerChartEastSouthMeters,
                                                      float2 pageCenterChartEastSouthMeters,
                                                      float levelHalfSpanMeters) {
    const float2 offsetMeters = pageCenterChartEastSouthMeters - observerChartEastSouthMeters;
    const float radialSquaredMeters = max(dot(offsetMeters, offsetMeters), 0.0);
    const float radialDistanceMeters = sqrt(radialSquaredMeters);
    const float safeHalfSpanMeters = max(levelHalfSpanMeters, 1.0e-3);
    const float safetyRadiusMeters = safeHalfSpanMeters * ellipsoid.safetyBubbleFraction;
    if (safetyRadiusMeters > 1.0e-4 && radialDistanceMeters <= safetyRadiusMeters) {
        return 0.05;
    }

    const float longitudinalOffsetMeters = dot(offsetMeters, ellipsoid.travelAxisUnit);
    const float lateralSquaredMeters =
        max(radialSquaredMeters - longitudinalOffsetMeters * longitudinalOffsetMeters, 0.0);
    const float longitudinalSemiAxisMeters = max(
        safeHalfSpanMeters *
            ((longitudinalOffsetMeters >= 0.0) ? ellipsoid.forwardSemiAxisScale : ellipsoid.trailingSemiAxisScale),
        1.0e-3);
    const float lateralSemiAxisMeters = max(safeHalfSpanMeters * ellipsoid.lateralSemiAxisScale, 1.0e-3);
    const float normalizedLongitudinal = longitudinalOffsetMeters / longitudinalSemiAxisMeters;
    const float normalizedEllipsoidDistance = sqrt(max(
        normalizedLongitudinal * normalizedLongitudinal +
            lateralSquaredMeters / (lateralSemiAxisMeters * lateralSemiAxisMeters),
        0.0));
    return 0.25 + normalizedEllipsoidDistance;
}
