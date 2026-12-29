// Shared vertex-to-fragment payloads and cancellation-free spherical gnomonic chart projection used identically by
// Band B breakline-aligned meshlets (3..65.5 km) and Band C curved horizon rings (65.5..262.1 km).
#pragma once

struct BreaklineMeshletBatchUniforms {
    uint baseVertexOffset;
    uint shellBlockIndex;
    uint reservedZero;
    uint reservedOne;
};

struct BreaklineMeshletVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldCurvedNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    float3 planetCenteredPosition : TEXCOORD3;
    float4 linearAlbedoAndSteepShellWeight : TEXCOORD4;
    float4 opticalChannelsAndTemperature : TEXCOORD5;
    float3 chartUnitNormal : TEXCOORD6;
    float3 tangentEastUnit : TEXCOORD7;
    float3 tangentSouthUnit : TEXCOORD8;
    nointerpolation uint shellBlockIndex : TEXCOORD9;
    float moltenPlateFlag : TEXCOORD10;
};

struct HorizonRingVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldCurvedNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    float3 planetCenteredPosition : TEXCOORD3;
    float4 linearAlbedoAndDistantShadowVisibility : TEXCOORD4;
    float4 opticalChannelsAndTemperature : TEXCOORD5;
    float moltenPlateFlag : TEXCOORD6;
};

struct GnomonicCurvedSurfaceProjection {
    float3 eyeRelativePointMeters;
    float3 projectedPointMeters;
    float3 eastTangentUnit;
    float3 outwardUnit;
    float3 southTangentUnit;
};

// Cancellation-free planetary gnomonic projection matching VolumetricTerrain.vert.slang bit-for-bit across all seams.
GnomonicCurvedSurfaceProjection evaluateGnomonicCurvedSurfaceProjection(float2 chartMeters, float elevationMeters,
                                                                        float4 eyeMetersAndRadius) {
    const float planetRadiusMeters = max(eyeMetersAndRadius.w, 1.0);
    const float2 scaledChart = chartMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    const float3 outwardUnit = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    const float3 eyeRelativePointMeters = float3(
        (chartMeters.x + scaledChart.x * elevationMeters) * inverseLengthFactor - eyeMetersAndRadius.x,
        (elevationMeters - eyeMetersAndRadius.y) - (planetRadiusMeters + elevationMeters) * radialDropFactor,
        (chartMeters.y + scaledChart.y * elevationMeters) * inverseLengthFactor - eyeMetersAndRadius.z);
    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - outwardUnit * outwardUnit.x);
    const float3 southTangentUnit = normalize(cross(eastTangentUnit, outwardUnit));

    GnomonicCurvedSurfaceProjection result;
    result.eyeRelativePointMeters = eyeRelativePointMeters;
    result.projectedPointMeters = eyeRelativePointMeters + eyeMetersAndRadius.xyz;
    result.eastTangentUnit = eastTangentUnit;
    result.outwardUnit = outwardUnit;
    result.southTangentUnit = southTangentUnit;
    return result;
}
