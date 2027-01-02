// Shared constants, 16-byte std140 C++/Slang uniform layouts, horizon-concentrated hyperbolic-sine elevation
// parameterization, and exact reversed-Z depth conversion for the 50-250 km Horizon Panoramic Cache (<= 250 lines).
// References: Max (1988); Bruneton & Neyret (2008); Hillaire (2020) (docs/credits.md).
#pragma once

#include "terrain-bounce/TerrainBounceShared.slang"

static const uint horizonPanoramaWidthTexels = 2048u;
static const uint horizonPanoramaHeightTexels = 192u;
static const uint horizonPanoramaSliceCount = 12u;
static const uint horizonPanoramaMarchStepCount = 96u;
static const uint horizonPanoramaSweepThreadGroupSize = 32u;
static const uint horizonPanoramaShadeThreadGroupWidth = 8u;
static const uint horizonPanoramaShadeThreadGroupHeight = 8u;
static const float horizonPanoramaTwoPi = 6.28318530717958647692;
static const float horizonPanoramaInverseTwoPi = 0.15915494309189533577;
static const float horizonPanoramaMaximumHalfFloatRadiance = 65000.0;
// C-infinity horizon-concentrated elevation warp: k = 3.0 concentrates ~3.3x angular density near the geometric
// horizon (~0.050 deg/row -> ~130 m/row at 150 km) while retaining +-16 deg full alpine/stratospheric coverage.
static const float horizonPanoramaElevationWarpStrength = 3.0;
static const float horizonPanoramaInverseElevationWarpStrength = 0.3333333333333333;
static const float horizonPanoramaSinhElevationWarp = 10.017874927409901;
static const float horizonPanoramaInverseSinhElevationWarp = 0.09982156966882273;

// Exact 176-byte mirror of HorizonPanoramaUpdateUniforms in HorizonPanoramaUniforms.hpp.
struct HorizonPanoramaUpdateUniforms {
    // xyz: observer tangent east unit vector in chart space, w: minimum elevation angle [radians].
    float4 basisEastAndMinimumElevationRadians;
    // xyz: observer radial outward up unit vector in chart space, w: maximum elevation angle [radians].
    float4 basisUpAndMaximumElevationRadians;
    // xyz: observer tangent south unit vector in chart space, w: inverse elevation span [1 / radians].
    float4 basisSouthAndInverseElevationSpan;
    // xy: observer chart position [meters], z: inner march start [meters], w: outer march end [meters].
    float4 observerChartAndDistanceRangeMeters;
    // xyz: cached observer eye position in projected anchor meters, w: planet radius [meters].
    float4 eyeProjectedAndPlanetRadiusMeters;
    // xyz: cached observer position from planet center [meters], w: outer sky-dissolve fade start [meters].
    float4 observerFromCenterAndFadeStartMeters;
    // x: first azimuth column index, y: exclusive end column index, z: width texels, w: height texels.
    uint4 sliceColumnRangeAndDimensions;
    // Shared 64x64 Terrain-to-Cloud Bounce Radiance Map sampling parameters matching PlanetSurfaceSky identically.
    TerrainBounceSamplingUniforms terrainBounce;
};

// Exact 96-byte mirror of HorizonPanoramaCompositeUniforms in HorizonPanoramaUniforms.hpp.
struct HorizonPanoramaCompositeUniforms {
    // xyz: cached panorama tangent east unit vector in chart space, w: minimum elevation angle [radians].
    float4 basisEastAndMinimumElevationRadians;
    // xyz: cached panorama radial up unit vector in chart space, w: maximum elevation angle [radians].
    float4 basisUpAndMaximumElevationRadians;
    // xyz: cached panorama tangent south unit vector in chart space, w: inverse elevation span [1 / radians].
    float4 basisSouthAndInverseElevationSpan;
    // x: near handoff start [meters], y: near handoff end [meters], z: outer fade start [meters], w: outer end [meters].
    float4 blendRangeAndFadeMeters;
    // xyz: current camera look unit direction in chart space, w: live visibility depth buffer active (> 0.5).
    float4 cameraLookAndFlags;
    // x: width texels, y: height texels, z: reserved, w: reserved.
    uint4 panoramaDimensionsAndReserved;
};

float evaluateCancellationFreeInverseHyperbolicSine(float argumentValue) {
    const float absoluteArgument = abs(argumentValue);
    const float magnitude = log(absoluteArgument + sqrt(absoluteArgument * absoluteArgument + 1.0));
    return (argumentValue >= 0.0) ? magnitude : -magnitude;
}

float evaluateHorizonPanoramaRowCenterElevationRadians(uint rowIndex, uint heightTexels,
                                                       float minimumElevationRadians, float maximumElevationRadians) {
    const float verticalCoordinate = (float(rowIndex) + 0.5) / float(max(heightTexels, 1u));
    const float signedWarpedCoordinate = 1.0 - 2.0 * verticalCoordinate;
    const float centerElevationRadians = 0.5 * (minimumElevationRadians + maximumElevationRadians);
    const float halfElevationSpanRadians = 0.5 * (maximumElevationRadians - minimumElevationRadians);
    const float normalizedElevation =
        sinh(horizonPanoramaElevationWarpStrength * signedWarpedCoordinate) * horizonPanoramaInverseSinhElevationWarp;
    return centerElevationRadians + halfElevationSpanRadians * normalizedElevation;
}

float convertElevationRadiansToHorizonPanoramaVerticalCoordinate(float elevationRadians, float minimumElevationRadians,
                                                                 float maximumElevationRadians,
                                                                 float inverseElevationSpan) {
    const float centerElevationRadians = 0.5 * (minimumElevationRadians + maximumElevationRadians);
    const float normalizedElevation =
        clamp((elevationRadians - centerElevationRadians) * (2.0 * inverseElevationSpan), -1.0, 1.0);
    const float signedWarpedCoordinate =
        evaluateCancellationFreeInverseHyperbolicSine(normalizedElevation * horizonPanoramaSinhElevationWarp) *
        horizonPanoramaInverseElevationWarpStrength;
    return saturate(0.5 * (1.0 - signedWarpedCoordinate));
}

float convertElevationRadiansToHorizonPanoramaRowFloat(float elevationRadians, float minimumElevationRadians,
                                                       float maximumElevationRadians, float inverseElevationSpan,
                                                       uint heightTexels) {
    const float verticalCoordinate = convertElevationRadiansToHorizonPanoramaVerticalCoordinate(
        elevationRadians, minimumElevationRadians, maximumElevationRadians, inverseElevationSpan);
    return verticalCoordinate * float(max(heightTexels, 1u)) - 0.5;
}

bool projectRayDirectionToHorizonPanoramaCoordinate(float3 rayDirectionUnit, float3 basisEastUnit, float3 basisUpUnit,
                                                    float3 basisSouthUnit, float minimumElevationRadians,
                                                    float maximumElevationRadians, float inverseElevationSpan,
                                                    out float2 textureCoordinateOut) {
    const float upComponent = clamp(dot(rayDirectionUnit, basisUpUnit), -1.0, 1.0);
    const float elevationRadians = asin(upComponent);
    if (elevationRadians < minimumElevationRadians || elevationRadians > maximumElevationRadians) {
        textureCoordinateOut = float2(0.0, 0.0);
        return false;
    }
    const float eastComponent = dot(rayDirectionUnit, basisEastUnit);
    const float southComponent = dot(rayDirectionUnit, basisSouthUnit);
    const float azimuthRadians = atan2(southComponent, eastComponent);
    const float horizontalCoordinate = frac(azimuthRadians * horizonPanoramaInverseTwoPi);
    const float verticalCoordinate = convertElevationRadiansToHorizonPanoramaVerticalCoordinate(
        elevationRadians, minimumElevationRadians, maximumElevationRadians, inverseElevationSpan);
    textureCoordinateOut = float2(horizontalCoordinate, verticalCoordinate);
    return true;
}

// Exact inverse of convertVisibilityDepthToLinearMeters in VisibilityBufferCommon.slang (reversed-Z: near -> 1, far -> 0).
float convertLinearViewDepthMetersToReversedZ(float linearViewDepthMeters, float nearPlaneMeters,
                                              float farPlaneMeters) {
    const float safeDepthMeters = clamp(linearViewDepthMeters, nearPlaneMeters, farPlaneMeters);
    const float planeSpanMeters = max(farPlaneMeters - nearPlaneMeters, 1.0e-5);
    return saturate((nearPlaneMeters * (farPlaneMeters - safeDepthMeters)) / (safeDepthMeters * planeSpanMeters));
}
