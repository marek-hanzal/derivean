// VolumeStack Pass 4b fast embedded megablock cache: captures zero-hash megablock descriptors ONCE at the hit point
// so Pass 1c-B analytical normal taps evaluate in ~15 FLOPs with zero search loops, zero hashes, and zero anchor math.
#pragma once

#include "sparse-sdf/VolumeStackPrismaticAndMegablocks.slang"

struct CachedMegablockDescriptor {
    bool active;
    float3 centerLocalOffsetMeters;
    float3 primaryAxisUnit;
    float3 obliqueNormalOne;
    float3 obliqueNormalTwo;
    float3 spallNormal;
    float3 spallNormalTwo;
    float3 halfExtentsMeters;
    float spallLimitMeters;
    float spallLimitTwoMeters;
    float bevelMeters;
    float cosineSlope;
};

CachedMegablockDescriptor buildCachedMegablockDescriptor(int2 cellCoordinate, float2 centerPlaneUnits,
                                                         float cellSpacingMeters, float centerHeightAboveGround,
                                                         float cosineSlope, float minimumRadiusMeters,
                                                         float maximumRadiusMeters, float edgeBevelMeters,
                                                         uint seedSalt) {
    CachedMegablockDescriptor descriptor = (CachedMegablockDescriptor)0;
    descriptor.active = true;
    const float2 centerUnits = computeSurfaceStaggeredHexagonalCenterUnits(cellCoordinate, seedSalt);
    const float2 horizontalOffsetMeters = (centerPlaneUnits - centerUnits) * cellSpacingMeters;
    const float sizeHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 43, cellCoordinate.y), seedSalt ^ 0x33u);
    const float safeSizePower = sizeHash <= 1.0e-7 ? 0.0 : pow(max(sizeHash, 1.0e-7), 1.15);
    const float radiusMeters =
        min(lerp(minimumRadiusMeters, maximumRadiusMeters, safeSizePower), cellSpacingMeters * 0.44);
    const float verticalHalfExtentMeters = clamp(radiusMeters * 0.68, 1.08, 2.15);
    const float embedHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 47, cellCoordinate.y), seedSalt ^ 0x34u);
    const float centerElevationOffsetMeters = lerp(-0.14, 0.20, embedHash) * verticalHalfExtentMeters;
    descriptor.centerLocalOffsetMeters =
        float3(horizontalOffsetMeters.x, centerHeightAboveGround - centerElevationOffsetMeters, horizontalOffsetMeters.y);

    float3 primaryAxisUnit;
    float3 secondaryAxisUnit;
    float3 tertiaryAxisUnit;
    float aspectHash;
    computeMegablockOrientationFrame(cellCoordinate, seedSalt, primaryAxisUnit, secondaryAxisUnit, tertiaryAxisUnit,
                                     aspectHash);

    descriptor.primaryAxisUnit = primaryAxisUnit;
    descriptor.obliqueNormalOne = normalize(secondaryAxisUnit + 0.32 * primaryAxisUnit);
    descriptor.obliqueNormalTwo = normalize(tertiaryAxisUnit - 0.26 * primaryAxisUnit + 0.24 * secondaryAxisUnit);
    descriptor.spallNormal = normalize(primaryAxisUnit * 0.62 + secondaryAxisUnit * 0.54 + tertiaryAxisUnit * 0.57);
    descriptor.spallNormalTwo =
        normalize(primaryAxisUnit * 0.58 - secondaryAxisUnit * 0.56 + tertiaryAxisUnit * 0.48);
    descriptor.halfExtentsMeters = float3(verticalHalfExtentMeters, radiusMeters * lerp(0.84, 1.04, aspectHash),
                                          radiusMeters * lerp(0.68, 0.92, 1.0 - aspectHash));
    const float primarySpallScale = lerp(
        0.86, 1.08, hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 73, cellCoordinate.y), seedSalt ^ 0x39u));
    const float secondarySpallScale = lerp(
        0.88, 1.12, hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 79, cellCoordinate.y), seedSalt ^ 0x3Au));
    descriptor.spallLimitMeters = dot(descriptor.halfExtentsMeters, float3(0.34, 0.32, 0.30)) * primarySpallScale;
    descriptor.spallLimitTwoMeters =
        dot(descriptor.halfExtentsMeters, float3(0.36, 0.30, 0.32)) * secondarySpallScale;
    descriptor.bevelMeters = clamp(edgeBevelMeters * 0.72 + 0.045, 0.055, 0.14);
    descriptor.cosineSlope = cosineSlope;
    return descriptor;
}

// Zero-hash, zero-pow, zero-sincos, zero-normalize tap evaluation (~18 FLOPs!).
float evaluateCachedMegablockDescriptorMeters(CachedMegablockDescriptor descriptor,
                                              float3 tapDeltaRelativeToGroundMeters) {
    const float3 localPoint = descriptor.centerLocalOffsetMeters + tapDeltaRelativeToGroundMeters;
    float signedDistanceMeters = polynomialSmoothMax(
        abs(dot(localPoint, descriptor.primaryAxisUnit)) - descriptor.halfExtentsMeters.x,
        abs(dot(localPoint, descriptor.obliqueNormalOne)) - descriptor.halfExtentsMeters.y, descriptor.bevelMeters);
    signedDistanceMeters =
        polynomialSmoothMax(signedDistanceMeters,
                            abs(dot(localPoint, descriptor.obliqueNormalTwo)) - descriptor.halfExtentsMeters.z,
                            descriptor.bevelMeters);
    signedDistanceMeters = polynomialSmoothMax(signedDistanceMeters,
                                               dot(localPoint, descriptor.spallNormal) - descriptor.spallLimitMeters,
                                               descriptor.bevelMeters);
    signedDistanceMeters =
        polynomialSmoothMax(signedDistanceMeters,
                            dot(localPoint, descriptor.spallNormalTwo) - descriptor.spallLimitTwoMeters,
                            descriptor.bevelMeters);
    return signedDistanceMeters * descriptor.cosineSlope;
}
