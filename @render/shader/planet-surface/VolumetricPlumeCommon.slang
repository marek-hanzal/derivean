#pragma once

#include "eclipse-light/SolarDiscVisibility.slang"
#include "world/AtmosphericOpticalUniforms.slang"

// Matches VolumetricPlumeFrameUniforms in VolumetricPlumeUniforms.hpp byte-for-byte (352 bytes).
struct VolumetricPlumeFrameUniforms {
    float4x4 viewProjection;
    // xyz: camera look unit direction in chart space, w: reserved.
    float4 cameraLookAndReserved;
    // xyz: local Sun unit direction in chart space, w: solar irradiance scale.
    float4 localSunDirectionAndIrradiance;
    // x: nearPlaneMeters, y: farPlaneMeters, z: cameraExposureScale, w: daylightEnabled (>0.5).
    float4 projectionNearFarExposureDaylight;
    // xy: viewport origin in depth texture pixels, zw: inverse depth texture dimensions (1/W, 1/H).
    float4 depthViewportOriginAndInverseSize;
    // x: atmosphericPressureScale, y: lunarIrradianceScale, z: linearHdrOutput (>0.5), w: reserved.
    float4 atmosphereLunarAndHdrOutput;
    // xyz: observer position relative to planet center in chart axes (m), w: solar angular radius (rad).
    float4 localObserverAndSolarRadiusRadians;
    // x: planetRadiusMeters, y: atmosphericScaleHeightMeters, z: lunar eclipse possible (>0.5), w: reserved.
    float4 planetRadiusScaleHeightAndEclipseFlag;
    EclipseGeometry localEclipseGeometry;
    AtmosphericOpticalUniforms atmosphericOptics;
};

struct VolumetricPlumeInstanceBlock {
    float4 words[112];
};

struct VolumetricPlumeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 eyeRelativePositionMeters : TEXCOORD0;
    nointerpolation float4 centerAndRadiusMeters : TEXCOORD1;
    nointerpolation float4 localEastAndHeightMeters : TEXCOORD2;
    nointerpolation float4 localUpAndAgeSeconds : TEXCOORD3;
    nointerpolation float4 localSouthAndLifetimeSeconds : TEXCOORD4;
    nointerpolation float4 thermalGravityAndAtmosphere : TEXCOORD5;
    nointerpolation float4 dustAlbedoAndDensityScale : TEXCOORD6;
    nointerpolation uint2 kindAndSeed : TEXCOORD7;
};

void computeVolumetricPlumeLocalBoxBounds(uint plumeKind, float radiusMeters, float heightMeters, float ageSeconds,
                                          float lifetimeSeconds, out float3 boxMinimumMeters,
                                          out float3 boxMaximumMeters) {
    const float normalizedAge = saturate(ageSeconds / max(lifetimeSeconds, 0.1));
    const float sqrtAge = sqrt(normalizedAge);
    if (plumeKind == 2u) {
        const float halfEast = max(radiusMeters * (1.25 + 0.20 * normalizedAge), 3.5);
        const float halfSouth = max(max(0.26 * radiusMeters, 2.0) * (0.85 + 1.25 * sqrtAge), 3.5);
        const float topHeight = max(heightMeters * (0.45 + 0.92 * sqrtAge), 3.5);
        boxMinimumMeters = float3(-halfEast, -0.28 * heightMeters, -halfSouth);
        boxMaximumMeters = float3(halfEast, topHeight, halfSouth);
    } else if (plumeKind == 1u) {
        const float halfHorizontal = max(radiusMeters * (0.75 + 1.45 * sqrtAge), 3.5);
        const float topHeight = max(heightMeters * (0.55 + 0.98 * sqrtAge), 3.5);
        boxMinimumMeters = float3(-halfHorizontal, -0.30 * heightMeters, -halfHorizontal);
        boxMaximumMeters = float3(halfHorizontal, topHeight, halfHorizontal);
    } else {
        // Generously enclose (>= 1.45x) the 45-degree Maxwell cone, billowing lobes, base surge, and plasma core.
        const float halfHorizontal =
            max(radiusMeters * (1.55 + 2.25 * sqrtAge) + heightMeters * (0.55 + 0.85 * sqrtAge), 6.0);
        const float topHeight = max(heightMeters * (0.95 + 1.15 * sqrtAge), radiusMeters * 2.0);
        boxMinimumMeters = float3(-halfHorizontal, -0.25 * heightMeters, -halfHorizontal);
        boxMaximumMeters = float3(halfHorizontal, topHeight, halfHorizontal);
    }
}

// Fast C-infinity 3-octave non-periodic 3D trigonometric turbulence (zero grid artifacts, rich billowing lobes).
float sampleVolumetricTurbulence3D(float3 coordinates, float seedOffset) {
    const float3 phase = float3(seedOffset * 17.3, seedOffset * 29.1, seedOffset * 43.7);
    const float3 firstOctaveCoordinates = coordinates + phase;
    const float3 firstOctaveSine = sin(firstOctaveCoordinates);
    const float3 firstOctaveCosine = cos(firstOctaveCoordinates.yzx * 1.13 + float3(1.7, 3.1, 0.9));
    const float firstOctave = dot(firstOctaveSine, firstOctaveCosine) * (1.0 / 3.0);

    const float3 secondOctaveCoordinates = float3(
        firstOctaveCoordinates.x * 1.62 + firstOctaveCoordinates.y * 1.18 - firstOctaveCoordinates.z * 0.74,
        -firstOctaveCoordinates.x * 0.91 + firstOctaveCoordinates.y * 1.54 + firstOctaveCoordinates.z * 1.29,
        firstOctaveCoordinates.x * 1.12 - firstOctaveCoordinates.y * 0.86 + firstOctaveCoordinates.z * 1.68) +
        firstOctaveSine * 0.82;
    const float3 secondOctaveSine = sin(secondOctaveCoordinates);
    const float secondOctave =
        dot(secondOctaveSine, cos(secondOctaveCoordinates.zxy * 1.07 + float3(2.3, 0.5, 4.1))) * (1.0 / 3.0);

    const float3 thirdOctaveCoordinates =
        secondOctaveCoordinates * 1.94 + float3(-1.9, 2.7, 1.3) + secondOctaveSine * 0.55;
    const float thirdOctave =
        dot(sin(thirdOctaveCoordinates), cos(thirdOctaveCoordinates.yzx * 1.11 + float3(0.4, 3.7, 1.9))) * (1.0 / 3.0);
    return saturate(0.5 + 0.34 * firstOctave + 0.24 * secondOctave + 0.14 * thirdOctave);
}

float evaluateHenyeyGreensteinPhase(float cosineTheta, float asymmetryFactor) {
    const float asymmetrySquared = asymmetryFactor * asymmetryFactor;
    const float denominator = max(1.0 + asymmetrySquared - 2.0 * asymmetryFactor * cosineTheta, 0.05);
    return (1.0 - asymmetrySquared) / (4.0 * atmosphericPi * denominator * sqrt(denominator));
}
