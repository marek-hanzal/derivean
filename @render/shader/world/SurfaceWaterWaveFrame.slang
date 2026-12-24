// Pure unit-sphere chord projection, wind chart-basis projection, and quintic Hermite SWE disk blend helpers
// shared across far-field JONSWAP wave normal evaluation and clipmap upwind terrain wave sheltering.
#pragma once

#include "world/OceanWaveFieldUniforms.slang"

// Quintic Hermite fade matching SampleDynamicFlowCell.cpp edgeBlendMargin identically for a 0.000 m seam.
float evaluateQuinticHermiteFade(float edgeStartMeters, float edgeEndMeters, float radialDistanceMeters) {
    if (edgeEndMeters <= 0.0 || radialDistanceMeters >= edgeEndMeters) {
        return 0.0;
    }
    if (edgeEndMeters <= edgeStartMeters || radialDistanceMeters <= edgeStartMeters) {
        return 1.0;
    }
    const float normalizedClearance =
        saturate((edgeEndMeters - radialDistanceMeters) / (edgeEndMeters - edgeStartMeters));
    return normalizedClearance * normalizedClearance * normalizedClearance *
           (10.0 - 15.0 * normalizedClearance + 6.0 * normalizedClearance * normalizedClearance);
}

float2 rotateTwoDimensionalVector(float2 vector, float cosineAngle, float sineAngle) {
    return float2(
        vector.x * cosineAngle - vector.y * sineAngle,
        vector.x * sineAngle + vector.y * cosineAngle
    );
}

float2 resolveDominantWindChartUnit(OceanWaveFieldUniforms waveField, float3 chartEastWorldUnit,
                                    float3 chartSouthWorldUnit) {
    const float3 dominantWindWorld = waveField.dominantWindWorldAndFadeEndMeters.xyz;
    const float2 rawWindChart = float2(dot(dominantWindWorld, chartEastWorldUnit),
                                       dot(dominantWindWorld, chartSouthWorldUnit));
    const float windLengthSquared = dot(rawWindChart, rawWindChart);
    return windLengthSquared > 1.0e-6 ? (rawWindChart * rsqrt(windLengthSquared)) : float2(1.0, 0.0);
}

// Exact elevation-invariant unit-sphere chord displacement relative to explorer.up (sub-millimeter float32 precision
// at any ocean basin or highland sea elevation h != 0, eliminating (h / R) * d phase drift and rebase jumps).
float3 computeOceanWaveUnitSphereChordDisplacement(float3 surfacePointChartMeters, float safePlanetRadiusMeters,
                                                   float3 chartEastWorldUnit, float3 chartUpWorldUnit,
                                                   float3 chartSouthWorldUnit, float3 originWorldUnit) {
    const float3 pointWorldMeters = surfacePointChartMeters.x * chartEastWorldUnit +
                                    surfacePointChartMeters.y * chartUpWorldUnit +
                                    surfacePointChartMeters.z * chartSouthWorldUnit;
    const float radialOffsetMeters = dot(pointWorldMeters, originWorldUnit);
    const float3 rawTangentMeters = pointWorldMeters - radialOffsetMeters * originWorldUnit;
    const float scaledRadial = 1.0 + radialOffsetMeters / safePlanetRadiusMeters;
    const float scaledTangent = length(rawTangentMeters) / safePlanetRadiusMeters;
    const float inverseRadiusScale = rsqrt(max(scaledRadial * scaledRadial + scaledTangent * scaledTangent, 1.0e-6));
    const float3 tangentDisplacementMeters = rawTangentMeters * inverseRadiusScale;
    const float tangentLengthSquared = dot(tangentDisplacementMeters, tangentDisplacementMeters);
    const float normalizedTangentSquared =
        min(tangentLengthSquared / (safePlanetRadiusMeters * safePlanetRadiusMeters), 0.25);
    const float radialSagMeters =
        tangentLengthSquared / (safePlanetRadiusMeters * (1.0 + sqrt(max(1.0 - normalizedTangentSquared, 1.0e-4))));
    return tangentDisplacementMeters - radialSagMeters * originWorldUnit;
}

float evaluateOceanWaveCpuMeshBlend(OceanWaveFieldUniforms waveField, float3 chordDisplacementMeters,
                                    float3 chartEastWorldUnit, float3 chartUpWorldUnit, float3 chartSouthWorldUnit) {
    const float3 referenceSurfaceChartMeters = float3(
        dot(chordDisplacementMeters, chartEastWorldUnit),
        dot(chordDisplacementMeters, chartUpWorldUnit),
        dot(chordDisplacementMeters, chartSouthWorldUnit));
    const float localFlowDistanceMeters =
        length(referenceSurfaceChartMeters - waveField.localFlowCenterChartAndFadeStartMeters.xyz);
    const float localFlowSuppressionScale = saturate(2.0 - waveField.elapsedSecondsWaveHeightIceDampingAndActive.w);
    return evaluateQuinticHermiteFade(waveField.localFlowCenterChartAndFadeStartMeters.w,
                                      waveField.dominantWindWorldAndFadeEndMeters.w, localFlowDistanceMeters) *
           localFlowSuppressionScale;
}

float evaluateOceanWaveFarFieldWeightFactor(OceanWaveFieldUniforms waveField, float3 surfacePointChartMeters,
                                            float planetRadiusMeters, float3 chartEastWorldUnit,
                                            float3 chartUpWorldUnit, float3 chartSouthWorldUnit) {
    const float safePlanetRadiusMeters = max(planetRadiusMeters, 1.0);
    const float3 originWorldUnit = normalize(chartUpWorldUnit);
    const float3 chordDisplacementMeters = computeOceanWaveUnitSphereChordDisplacement(
        surfacePointChartMeters, safePlanetRadiusMeters, chartEastWorldUnit, chartUpWorldUnit, chartSouthWorldUnit,
        originWorldUnit);
    return 1.0 - evaluateOceanWaveCpuMeshBlend(waveField, chordDisplacementMeters, chartEastWorldUnit,
                                               chartUpWorldUnit, chartSouthWorldUnit);
}
