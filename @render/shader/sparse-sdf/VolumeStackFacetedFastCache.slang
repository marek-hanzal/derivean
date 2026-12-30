// Cohesive Pass 4b fast faceted cliff & megablock cache (284 lines): captures XOR-culled top-2 faceted cliff
// polyhedron descriptors and zero-hash megablock descriptors ONCE at the hit point so Pass 1c-B normal taps evaluate
// with zero 2x2x2 search loops, zero hashes, and zero world-anchor operations.
#pragma once

#include "sparse-sdf/VolumeStackPrismaticAndMegablocks.slang"

struct CachedFacetedBlockDescriptor {
    int3 cellCoordinate;
    bool hasSpallPlane;
    float3 spallSignsScaled;
    float spallLimitMeters;
    float blockFrontOffsetMeters;
};

struct CachedMegablockDescriptor {
    bool active;
    float3 centerLocalOffsetMeters;
    float3 primaryAxisUnit;
    float3 obliqueNormalOne;
    float3 obliqueNormalTwo;
    float3 spallNormal;
    float3 halfExtentsMeters;
    float spallLimitMeters;
    float bevelMeters;
    float cosineSlope;
};

struct FacetedCliffTetrahedronCache {
    bool active;
    float blockScaleMeters;
    float edgeBevelMeters;
    float rockPatchModulation;
    float3 centerCleavageCoordinate;
    float3 cleavageStepPerChartMeterX;
    float3 cleavageStepPerChartMeterY;
    float3 cleavageStepPerChartMeterZ;
    CachedFacetedBlockDescriptor primaryBlock;
    CachedFacetedBlockDescriptor secondaryBlock;
    bool hasSecondaryBlockCell;
};

CachedFacetedBlockDescriptor buildCachedFacetedBlockDescriptor(int3 cellCoordinate, float3 spacingMeters,
                                                               float blockDepthRangeMeters, uint planetSeed) {
    CachedFacetedBlockDescriptor descriptor;
    descriptor.cellCoordinate = cellCoordinate;
    const uint cellHashBits = hashSparseSdfInteger(
        uint(cellCoordinate.x) ^ (uint(cellCoordinate.y) * 374761393u) ^
        (uint(cellCoordinate.z) * 668265263u) ^ planetSeed ^ 0x46414331u);
    const float spallUnit = float(cellHashBits & 0xFFFFu) * (1.0 / 65535.0);
    descriptor.hasSpallPlane = spallUnit > 0.22;
    descriptor.spallSignsScaled = float3((cellHashBits & 0x10000u) != 0u ? 0.57735027 : -0.57735027,
                                         (cellHashBits & 0x20000u) != 0u ? 0.57735027 : -0.57735027,
                                         (cellHashBits & 0x40000u) != 0u ? 0.57735027 : -0.57735027);
    descriptor.spallLimitMeters =
        (spacingMeters.x + spacingMeters.y + spacingMeters.z) * 0.165 * lerp(0.84, 1.14, spallUnit);
    const float detachHash = hashPrismaticCellUnitFloat(cellCoordinate, planetSeed ^ 0x46414332u);
    descriptor.blockFrontOffsetMeters = lerp(0.55, -0.92, detachHash) * blockDepthRangeMeters;
    return descriptor;
}

float evaluateCachedFacetedBlockDescriptorMeters(CachedFacetedBlockDescriptor descriptor, float3 cleavageCoordinate,
                                                 float3 spacingMeters, float currentSignedDistanceMeters,
                                                 float jointHalfWidthMeters, float safeBevelMeters) {
    const float3 cellOffsetUnits = cleavageCoordinate - (float3(descriptor.cellCoordinate) + float3(0.5, 0.5, 0.5));
    const float3 localOffsetMeters = cellOffsetUnits * spacingMeters;
    const float3 faceDistancesMeters =
        (abs(cellOffsetUnits) - float3(0.5, 0.5, 0.5)) * spacingMeters + jointHalfWidthMeters;
    const float3 exteriorFaces = max(faceDistancesMeters, float3(0.0, 0.0, 0.0));
    const float maximumInteriorFace = max(faceDistancesMeters.x, max(faceDistancesMeters.y, faceDistancesMeters.z));
    float polyhedronMeters = length(exteriorFaces) + min(maximumInteriorFace, 0.0);
    if (descriptor.hasSpallPlane) {
        const float spallProjectionMeters = dot(descriptor.spallSignsScaled, localOffsetMeters);
        polyhedronMeters =
            polynomialSmoothMax(polyhedronMeters, spallProjectionMeters - descriptor.spallLimitMeters, safeBevelMeters);
    }
    return polynomialSmoothMax(polyhedronMeters, currentSignedDistanceMeters + descriptor.blockFrontOffsetMeters,
                               safeBevelMeters);
}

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
    const float radiusMeters =
        min(lerp(minimumRadiusMeters, maximumRadiusMeters, pow(sizeHash, 1.15)), cellSpacingMeters * 0.44);
    const float verticalHalfExtentMeters = clamp(radiusMeters * 0.88, 1.25, 3.25);
    const float embedHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 47, cellCoordinate.y), seedSalt ^ 0x34u);
    const float centerElevationOffsetMeters = lerp(-0.10, 0.30, embedHash) * verticalHalfExtentMeters;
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
    descriptor.halfExtentsMeters = float3(verticalHalfExtentMeters, radiusMeters * lerp(0.84, 1.04, aspectHash),
                                          radiusMeters * lerp(0.68, 0.92, 1.0 - aspectHash));
    descriptor.spallLimitMeters = dot(descriptor.halfExtentsMeters, float3(0.34, 0.32, 0.30)) * 1.02;
    descriptor.bevelMeters = clamp(edgeBevelMeters * 0.22, 0.008, 0.036);
    descriptor.cosineSlope = cosineSlope;
    return descriptor;
}

// Zero-hash, zero-pow, zero-sincos, zero-normalize tap evaluation (~15 FLOPs!).
float evaluateCachedMegablockDescriptorMeters(CachedMegablockDescriptor descriptor,
                                              float3 tapDeltaRelativeToGroundMeters) {
    const float3 localPoint = descriptor.centerLocalOffsetMeters + tapDeltaRelativeToGroundMeters;
    float signedDistanceMeters =
        max(abs(dot(localPoint, descriptor.primaryAxisUnit)) - descriptor.halfExtentsMeters.x,
            abs(dot(localPoint, descriptor.obliqueNormalOne)) - descriptor.halfExtentsMeters.y);
    signedDistanceMeters =
        polynomialSmoothMax(signedDistanceMeters,
                            abs(dot(localPoint, descriptor.obliqueNormalTwo)) - descriptor.halfExtentsMeters.z,
                            descriptor.bevelMeters);
    signedDistanceMeters = polynomialSmoothMax(signedDistanceMeters,
                                               dot(localPoint, descriptor.spallNormal) - descriptor.spallLimitMeters,
                                               descriptor.bevelMeters);
    return signedDistanceMeters * descriptor.cosineSlope;
}

float captureFacetedCliffTetrahedronCache(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                          float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                          float blockScaleMeters, float edgeBevelMeters, float facetedGate,
                                          uint planetSeed, FacetedCliffBlockCache cleavage,
                                          out FacetedCliffTetrahedronCache tetrahedronCacheOut,
                                          inout float creviceProximityInOut, inout float exposedRockMaskInOut,
                                          inout float blockAlbedoModulationInOut,
                                          inout float blockMineralTintBiasInOut) {
    tetrahedronCacheOut = (FacetedCliffTetrahedronCache)0;
    tetrahedronCacheOut.active = false;
    if (facetedGate <= 1.0e-3 || abs(currentSignedDistanceMeters) >= 6.5) {
        return currentSignedDistanceMeters;
    }
    const float3 spacingMeters =
        float3(cleavage.axisZero.spacingMeters, cleavage.axisOne.spacingMeters, cleavage.axisTwo.spacingMeters);
    const float3 cleavageCoordinate = computeFacetedCleavageCoordinateUnits(grid, chartPointMeters, cleavage);
    const int3 cornerCell = int3(floor(cleavageCoordinate - float3(0.5, 0.5, 0.5)));
    const float minimumHalfSpacingMeters = 0.5 * min(spacingMeters.x, min(spacingMeters.y, spacingMeters.z));
    const float blockDepthRangeMeters = min(minimumHalfSpacingMeters * 0.68, 1.10);
    const float jointHalfWidthMeters = 0.024;
    const float safeBevelMeters = clamp(edgeBevelMeters * 0.24, 0.010, 0.040);

    const float3 localFraction = cleavageCoordinate - (float3(cornerCell) + float3(0.5, 0.5, 0.5));
    const int3 nearestCornerBit = int3(localFraction.x >= 0.5 ? 1 : 0, localFraction.y >= 0.5 ? 1 : 0,
                                       localFraction.z >= 0.5 ? 1 : 0);
    const float3 neighborFaceLowerBoundMeters =
        abs(localFraction - float3(0.5, 0.5, 0.5)) * spacingMeters + jointHalfWidthMeters;

    float primaryDistanceMeters = 1.0e6;
    float secondaryDistanceMeters = 1.0e6;
    float winningFaceClearanceMeters = 1.0e6;
    int3 primaryCell = cornerCell + nearestCornerBit;
    int3 secondaryCell = primaryCell;
    // Evaluate containing cell first (XOR 0), then cull any neighbor whose exact box-face lower bound cannot enter
    // the top-2 window (skips 5..7 of 8 polyhedron cell hashes & SDF evaluations with bit-exact results!).
    [loop]
    for (int offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        [loop]
        for (int offsetY = 0; offsetY <= 1; ++offsetY) {
            [loop]
            for (int offsetX = 0; offsetX <= 1; ++offsetX) {
                if ((offsetX | offsetY | offsetZ) != 0) {
                    const float3 lowerBoundVector = float3(
                        offsetX != 0 ? neighborFaceLowerBoundMeters.x : 0.0,
                        offsetY != 0 ? neighborFaceLowerBoundMeters.y : 0.0,
                        offsetZ != 0 ? neighborFaceLowerBoundMeters.z : 0.0);
                    if (length(lowerBoundVector) >= min(secondaryDistanceMeters, primaryDistanceMeters + 0.26)) {
                        continue;
                    }
                }
                const int3 cellCoordinate =
                    cornerCell + int3(nearestCornerBit.x ^ offsetX, nearestCornerBit.y ^ offsetY,
                                      nearestCornerBit.z ^ offsetZ);
                float maximumInteriorFace = 1.0e6;
                const float blockDistanceMeters = evaluateSingleFacetedCliffBlockCellMeters(
                    cellCoordinate, cleavageCoordinate, spacingMeters, currentSignedDistanceMeters,
                    blockDepthRangeMeters, jointHalfWidthMeters, safeBevelMeters, planetSeed, maximumInteriorFace);
                if (blockDistanceMeters < primaryDistanceMeters) {
                    secondaryDistanceMeters = primaryDistanceMeters;
                    secondaryCell = primaryCell;
                    primaryDistanceMeters = blockDistanceMeters;
                    primaryCell = cellCoordinate;
                } else if (blockDistanceMeters < secondaryDistanceMeters) {
                    secondaryDistanceMeters = blockDistanceMeters;
                    secondaryCell = cellCoordinate;
                }
                if (maximumInteriorFace <= jointHalfWidthMeters) {
                    winningFaceClearanceMeters = min(winningFaceClearanceMeters, abs(maximumInteriorFace));
                }
            }
        }
    }

    const float nearSurfaceFade = 1.0 - smoothstep(4.0, 8.5, abs(currentSignedDistanceMeters));
    const float rockPatchModulation =
        0.58 + 0.42 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 26.0, 0x46414359u);
    const float effectiveGate = facetedGate * nearSurfaceFade * rockPatchModulation;
    const float watertightBlocksMeters = min(primaryDistanceMeters, currentSignedDistanceMeters + 1.35);

    const float3 eastAxis = grid.chartEastWorldAndRadius.xyz;
    const float3 upAxis = grid.chartUpWorldAndBandACutout.xyz;
    const float3 southAxis = grid.chartSouthWorldAndBandAOuter.xyz;
    tetrahedronCacheOut.active = true;
    tetrahedronCacheOut.blockScaleMeters = blockScaleMeters;
    tetrahedronCacheOut.edgeBevelMeters = edgeBevelMeters;
    tetrahedronCacheOut.rockPatchModulation = rockPatchModulation;
    tetrahedronCacheOut.centerCleavageCoordinate = cleavageCoordinate;
    tetrahedronCacheOut.cleavageStepPerChartMeterX = float3(
        dot(eastAxis, cleavage.axisZero.worldNormalUnit) * cleavage.axisZero.inverseSpacingMeters,
        dot(eastAxis, cleavage.axisOne.worldNormalUnit) * cleavage.axisOne.inverseSpacingMeters,
        dot(eastAxis, cleavage.axisTwo.worldNormalUnit) * cleavage.axisTwo.inverseSpacingMeters);
    tetrahedronCacheOut.cleavageStepPerChartMeterY = float3(
        dot(upAxis, cleavage.axisZero.worldNormalUnit) * cleavage.axisZero.inverseSpacingMeters,
        dot(upAxis, cleavage.axisOne.worldNormalUnit) * cleavage.axisOne.inverseSpacingMeters,
        dot(upAxis, cleavage.axisTwo.worldNormalUnit) * cleavage.axisTwo.inverseSpacingMeters);
    tetrahedronCacheOut.cleavageStepPerChartMeterZ = float3(
        dot(southAxis, cleavage.axisZero.worldNormalUnit) * cleavage.axisZero.inverseSpacingMeters,
        dot(southAxis, cleavage.axisOne.worldNormalUnit) * cleavage.axisOne.inverseSpacingMeters,
        dot(southAxis, cleavage.axisTwo.worldNormalUnit) * cleavage.axisTwo.inverseSpacingMeters);
    tetrahedronCacheOut.primaryBlock =
        buildCachedFacetedBlockDescriptor(primaryCell, spacingMeters, blockDepthRangeMeters, planetSeed);
    tetrahedronCacheOut.hasSecondaryBlockCell = (secondaryDistanceMeters - primaryDistanceMeters) < 0.25;
    if (tetrahedronCacheOut.hasSecondaryBlockCell) {
        tetrahedronCacheOut.secondaryBlock =
            buildCachedFacetedBlockDescriptor(secondaryCell, spacingMeters, blockDepthRangeMeters, planetSeed);
    }

    creviceProximityInOut = max(
        creviceProximityInOut,
        (1.0 - smoothstep(0.0, jointHalfWidthMeters * 2.6, winningFaceClearanceMeters)) * effectiveGate * 0.50);
    exposedRockMaskInOut = max(exposedRockMaskInOut, effectiveGate * 0.85);
    const float blockHash = hashPrismaticCellUnitFloat(primaryCell, planetSeed ^ 0x46414335u);
    blockAlbedoModulationInOut = lerp(blockAlbedoModulationInOut, lerp(0.88, 1.14, blockHash), effectiveGate);
    blockMineralTintBiasInOut = lerp(blockMineralTintBiasInOut, lerp(-0.28, 0.28, blockHash), effectiveGate);
    return lerp(currentSignedDistanceMeters, watertightBlocksMeters, effectiveGate);
}

// Zero-anchor, zero-noise, zero-hash 1-or-2-cell faceted distance tap from precomputed descriptors.
float evaluateFacetedCliffDistanceFromTetrahedronCache(float3 offsetFromCenterMeters, float currentSignedDistanceMeters,
                                                       float facetedGate, FacetedCliffBlockCache cleavage,
                                                       FacetedCliffTetrahedronCache cache) {
    if (!cache.active || facetedGate <= 1.0e-3 || abs(currentSignedDistanceMeters) >= 6.5) {
        return currentSignedDistanceMeters;
    }
    const float3 spacingMeters =
        float3(cleavage.axisZero.spacingMeters, cleavage.axisOne.spacingMeters, cleavage.axisTwo.spacingMeters);
    const float3 cleavageCoordinate = cache.centerCleavageCoordinate +
                                      offsetFromCenterMeters.x * cache.cleavageStepPerChartMeterX +
                                      offsetFromCenterMeters.y * cache.cleavageStepPerChartMeterY +
                                      offsetFromCenterMeters.z * cache.cleavageStepPerChartMeterZ;
    const float jointHalfWidthMeters = 0.024;
    const float safeBevelMeters = clamp(cache.edgeBevelMeters * 0.24, 0.010, 0.040);

    float minimumBlockDistanceMeters = evaluateCachedFacetedBlockDescriptorMeters(
        cache.primaryBlock, cleavageCoordinate, spacingMeters, currentSignedDistanceMeters, jointHalfWidthMeters,
        safeBevelMeters);
    if (cache.hasSecondaryBlockCell) {
        minimumBlockDistanceMeters = min(
            minimumBlockDistanceMeters,
            evaluateCachedFacetedBlockDescriptorMeters(
                cache.secondaryBlock, cleavageCoordinate, spacingMeters, currentSignedDistanceMeters,
                jointHalfWidthMeters, safeBevelMeters));
    }
    const float effectiveGate =
        facetedGate * (1.0 - smoothstep(4.0, 8.5, abs(currentSignedDistanceMeters))) * cache.rockPatchModulation;
    const float watertightBlocksMeters = min(minimumBlockDistanceMeters, currentSignedDistanceMeters + 1.35);
    return lerp(currentSignedDistanceMeters, watertightBlocksMeters, effectiveGate);
}
