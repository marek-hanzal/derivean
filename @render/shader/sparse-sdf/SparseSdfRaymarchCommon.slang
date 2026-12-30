// Cohesive Band A Sparse SDF lookup & slab-exit header (282 lines): cascaded 4-ring power-of-two indirection clipmap
// lookup with last-brick cache, C^0 hardware trilinear 9x9x9 R16_FLOAT brick pool sampling, and smooth 1.5-brick
// cross-ring border blending eliminating vertical cascade-seam depth steps.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct SparseSdfRingQuery {
    bool valid;
    bool canCacheInterior;
    uint ringIndex;
    uint slotIndex;
    float signedDistanceMeters;
    float brickEdgeMeters;
    float voxelSizeMeters;
    int3 brickCoordinate;
};

struct SparseSdfIndirectionCache {
    bool valid;
    uint ringIndex;
    int3 brickCoordinate;
    uint slotIndex;
    float brickEdgeMeters;
};

SparseSdfIndirectionCache makeEmptySparseSdfIndirectionCache() {
    SparseSdfIndirectionCache cache;
    cache.valid = false;
    cache.ringIndex = 0u;
    cache.brickCoordinate = int3(0, 0, 0);
    cache.slotIndex = sparseSdfBrickEmptyAirSentinel;
    cache.brickEdgeMeters = 1.0;
    return cache;
}

int3 wrapSparseSdfIndirectionCoordinatePowerOfTwo(int3 brickCoordinate, uint ringIndex) {
    const int horizontalMask = (ringIndex == 3u) ? 63 : 31;
    return int3(brickCoordinate.x & horizontalMask, brickCoordinate.y & 31, brickCoordinate.z & horizontalMask);
}

uint resolveFirstCandidateSparseSdfRing(SparseSdfGridUniforms grid, float3 chartPointMeters) {
    const float horizontalOffset = max(abs(chartPointMeters.x - grid.observerChartAndElapsedSeconds.x),
                                       abs(chartPointMeters.z - grid.observerChartAndElapsedSeconds.z));
    if (horizontalOffset > 70.0) {
        return 3u;
    }
    if (horizontalOffset > 35.0) {
        return 2u;
    }
    if (horizontalOffset > 17.5) {
        return 1u;
    }
    const float ringZeroEdgeMeters = asfloat(grid.ringBrickOrigin0AndEdge.w);
    const float ringZeroMinimumY = float(grid.ringBrickOrigin0AndEdge.y) * ringZeroEdgeMeters;
    const float ringZeroMaximumY = ringZeroMinimumY + float(grid.ringGridDimensions01.y) * ringZeroEdgeMeters;
    if (chartPointMeters.y < ringZeroMinimumY || chartPointMeters.y >= ringZeroMaximumY) {
        return 1u;
    }
    return 0u;
}

void fetchSparseSdfRingDescriptor(SparseSdfGridUniforms grid, uint ringIndex, out int3 brickOriginOut,
                                  out uint3 gridDimensionsOut, out float brickEdgeMetersOut) {
    if (ringIndex == 0u) {
        brickOriginOut = grid.ringBrickOrigin0AndEdge.xyz;
        brickEdgeMetersOut = asfloat(grid.ringBrickOrigin0AndEdge.w);
        gridDimensionsOut = uint3(grid.ringGridDimensions01.x, grid.ringGridDimensions01.y, grid.ringGridDimensions01.x);
    } else if (ringIndex == 1u) {
        brickOriginOut = grid.ringBrickOrigin1AndEdge.xyz;
        brickEdgeMetersOut = asfloat(grid.ringBrickOrigin1AndEdge.w);
        gridDimensionsOut = uint3(grid.ringGridDimensions01.z, grid.ringGridDimensions01.w, grid.ringGridDimensions01.z);
    } else if (ringIndex == 2u) {
        brickOriginOut = grid.ringBrickOrigin2AndEdge.xyz;
        brickEdgeMetersOut = asfloat(grid.ringBrickOrigin2AndEdge.w);
        gridDimensionsOut = uint3(grid.ringGridDimensions23.x, grid.ringGridDimensions23.y, grid.ringGridDimensions23.x);
    } else {
        brickOriginOut = grid.ringBrickOrigin3AndEdge.xyz;
        brickEdgeMetersOut = asfloat(grid.ringBrickOrigin3AndEdge.w);
        gridDimensionsOut = uint3(grid.ringGridDimensions23.z, grid.ringGridDimensions23.w, grid.ringGridDimensions23.z);
    }
}

bool trySampleCoarseSparseSdfRingDistanceMeters(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                                uint startRingIndex, out float coarseSignedDistanceMetersOut) {
    coarseSignedDistanceMetersOut = 0.0;
    for (uint coarseRing = startRingIndex; coarseRing < sparseSdfRingCount; ++coarseRing) {
        int3 coarseOrigin;
        uint3 coarseDimensions;
        float coarseEdgeMeters;
        fetchSparseSdfRingDescriptor(grid, coarseRing, coarseOrigin, coarseDimensions, coarseEdgeMeters);
        const float3 coarseBrickSpace = chartPointMeters * (1.0 / max(coarseEdgeMeters, 0.25));
        const int3 coarseBrick = int3(floor(coarseBrickSpace));
        const int3 coarseLocal = coarseBrick - coarseOrigin;
        if (coarseLocal.x < 0 || coarseLocal.y < 0 || coarseLocal.z < 0 ||
            coarseLocal.x >= int(coarseDimensions.x) || coarseLocal.y >= int(coarseDimensions.y) ||
            coarseLocal.z >= int(coarseDimensions.z)) {
            continue;
        }
        const int3 coarseWrapped = wrapSparseSdfIndirectionCoordinatePowerOfTwo(coarseBrick, coarseRing);
        const int coarseWrappedZ = coarseWrapped.z + int(coarseRing * grid.atlasGridDimensionsAndReserved.w);
        const uint coarseSlot = indirectionClipmap.Load(int4(coarseWrapped.x, coarseWrapped.y, coarseWrappedZ, 0));
        if (coarseSlot == sparseSdfBrickFallbackCoarserSentinel) {
            continue;
        }
        if (coarseSlot >= sparseSdfTotalBrickSlotCapacity) {
            return false;
        }
        const float3 coarseLocalCell = (coarseBrickSpace - float3(coarseBrick)) * 8.0;
        const float3 coarseAtlasTextureCoordinates =
            computeSparseSdfAtlasTextureCoordinates(coarseSlot, coarseLocalCell);
        coarseSignedDistanceMetersOut = brickAtlas.SampleLevel(coarseAtlasTextureCoordinates, 0.0).r;
        return true;
    }
    return false;
}

SparseSdfRingQuery sampleSparseSdfBrickPool(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                            Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                            uint minimumRingIndex) {
    SparseSdfRingQuery result;
    result.valid = false;
    result.canCacheInterior = false;
    result.ringIndex = sparseSdfRingCount - 1u;
    result.slotIndex = sparseSdfBrickEmptyAirSentinel;
    result.signedDistanceMeters = 8.0;
    result.brickEdgeMeters = 8.0;
    result.voxelSizeMeters = 1.0;
    result.brickCoordinate = int3(0, 0, 0);

    for (uint ringIndex = minimumRingIndex; ringIndex < sparseSdfRingCount; ++ringIndex) {
        int3 ringOrigin;
        uint3 ringDimensions;
        float brickEdgeMeters;
        fetchSparseSdfRingDescriptor(grid, ringIndex, ringOrigin, ringDimensions, brickEdgeMeters);
        const float inverseBrickEdge = 1.0 / max(brickEdgeMeters, 0.25);
        const float3 brickSpacePosition = chartPointMeters * inverseBrickEdge;
        const int3 brickCoordinate = int3(floor(brickSpacePosition));
        const int3 localBrick = brickCoordinate - ringOrigin;
        if (localBrick.x < 0 || localBrick.y < 0 || localBrick.z < 0 ||
            localBrick.x >= int(ringDimensions.x) || localBrick.y >= int(ringDimensions.y) ||
            localBrick.z >= int(ringDimensions.z)) {
            continue;
        }
        const int3 wrapped = wrapSparseSdfIndirectionCoordinatePowerOfTwo(brickCoordinate, ringIndex);
        const int wrappedZ = wrapped.z + int(ringIndex * grid.atlasGridDimensionsAndReserved.w);
        const uint slotValue = indirectionClipmap.Load(int4(wrapped.x, wrapped.y, wrappedZ, 0));
        if (slotValue == sparseSdfBrickFallbackCoarserSentinel) {
            continue;
        }

        result.valid = true;
        result.ringIndex = ringIndex;
        result.slotIndex = slotValue;
        result.brickEdgeMeters = brickEdgeMeters;
        result.voxelSizeMeters = brickEdgeMeters * 0.125;
        result.brickCoordinate = brickCoordinate;
        if (slotValue == sparseSdfBrickEmptyAirSentinel) {
            result.signedDistanceMeters = brickEdgeMeters * 0.75;
            return result;
        }
        if (slotValue == sparseSdfBrickSolidInteriorSentinel) {
            result.signedDistanceMeters = -brickEdgeMeters * 0.50;
            return result;
        }
        if (slotValue == sparseSdfBrickUnbakedHeightfieldSentinel || slotValue >= sparseSdfTotalBrickSlotCapacity) {
            result.signedDistanceMeters = brickEdgeMeters * 0.50;
            return result;
        }
        const float3 localCellCoordinate = (brickSpacePosition - float3(brickCoordinate)) * 8.0;
        const float3 atlasTextureCoordinates =
            computeSparseSdfAtlasTextureCoordinates(slotValue, localCellCoordinate);
        float sampledSignedDistanceMeters = brickAtlas.SampleLevel(atlasTextureCoordinates, 0.0).r;
        const bool isOutermostRing = (ringIndex + 1u == sparseSdfRingCount);
        result.canCacheInterior =
            isOutermostRing ||
            (localBrick.x >= 2 && localBrick.y >= 2 && localBrick.z >= 2 &&
             localBrick.x + 2 < int(ringDimensions.x) && localBrick.y + 2 < int(ringDimensions.y) &&
             localBrick.z + 2 < int(ringDimensions.z));
        if (!isOutermostRing && !result.canCacheInterior) {
            // Smoothly blend across the outer 1.5-brick border of Ring r into Ring r + 1 so trilinear discretization
            // differences never produce 1px vertical GTAO seams at +-16 / +-32 / +-64 m cascade boundaries.
            const float3 localContinuousBrick = brickSpacePosition - float3(ringOrigin);
            const float3 maximumFaceBricks = float3(ringDimensions) - localContinuousBrick;
            const float edgeDistanceBricks = min(
                min(min(localContinuousBrick.x, localContinuousBrick.y), localContinuousBrick.z),
                min(min(maximumFaceBricks.x, maximumFaceBricks.y), maximumFaceBricks.z));
            if (edgeDistanceBricks < 1.5) {
                float coarseSignedDistanceMeters = 0.0;
                if (trySampleCoarseSparseSdfRingDistanceMeters(grid, brickAtlas, indirectionClipmap, chartPointMeters,
                                                               ringIndex + 1u, coarseSignedDistanceMeters)) {
                    const float coarseBlendWeight = 1.0 - smoothstep(0.15, 1.5, edgeDistanceBricks);
                    sampledSignedDistanceMeters =
                        lerp(sampledSignedDistanceMeters, coarseSignedDistanceMeters, coarseBlendWeight);
                }
            }
        }
        result.signedDistanceMeters = sampledSignedDistanceMeters;
        return result;
    }
    return result;
}

SparseSdfRingQuery sampleSparseSdfBrickPoolCached(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                  Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                                  uint minimumRingIndex, inout SparseSdfIndirectionCache cacheInOut) {
    if (cacheInOut.valid && cacheInOut.ringIndex == minimumRingIndex) {
        const float inverseBrickEdge = 1.0 / max(cacheInOut.brickEdgeMeters, 0.25);
        const float3 brickSpacePosition = chartPointMeters * inverseBrickEdge;
        const int3 brickCoordinate = int3(floor(brickSpacePosition));
        if (all(brickCoordinate == cacheInOut.brickCoordinate)) {
            SparseSdfRingQuery cachedResult;
            cachedResult.valid = true;
            cachedResult.canCacheInterior = true;
            cachedResult.ringIndex = cacheInOut.ringIndex;
            cachedResult.slotIndex = cacheInOut.slotIndex;
            cachedResult.brickEdgeMeters = cacheInOut.brickEdgeMeters;
            cachedResult.voxelSizeMeters = cacheInOut.brickEdgeMeters * 0.125;
            cachedResult.brickCoordinate = brickCoordinate;
            const float3 localCellCoordinate = (brickSpacePosition - float3(brickCoordinate)) * 8.0;
            const float3 atlasTextureCoordinates =
                computeSparseSdfAtlasTextureCoordinates(cacheInOut.slotIndex, localCellCoordinate);
            cachedResult.signedDistanceMeters = brickAtlas.SampleLevel(atlasTextureCoordinates, 0.0).r;
            return cachedResult;
        }
    }
    const SparseSdfRingQuery query =
        sampleSparseSdfBrickPool(grid, brickAtlas, indirectionClipmap, chartPointMeters, minimumRingIndex);
    if (query.valid && query.canCacheInterior && query.slotIndex < sparseSdfTotalBrickSlotCapacity) {
        cacheInOut.valid = true;
        cacheInOut.ringIndex = query.ringIndex;
        cacheInOut.brickCoordinate = query.brickCoordinate;
        cacheInOut.slotIndex = query.slotIndex;
        cacheInOut.brickEdgeMeters = query.brickEdgeMeters;
    }
    return query;
}

float3 computeSafeInverseRayDirection(float3 rayDirectionUnit) {
    const float3 rayDirectionSign = float3(
        rayDirectionUnit.x >= 0.0 ? 1.0 : -1.0,
        rayDirectionUnit.y >= 0.0 ? 1.0 : -1.0,
        rayDirectionUnit.z >= 0.0 ? 1.0 : -1.0);
    return float3(
        abs(rayDirectionUnit.x) > 1.0e-5 ? (1.0 / rayDirectionUnit.x) : (rayDirectionSign.x * 1.0e6),
        abs(rayDirectionUnit.y) > 1.0e-5 ? (1.0 / rayDirectionUnit.y) : (rayDirectionSign.y * 1.0e6),
        abs(rayDirectionUnit.z) > 1.0e-5 ? (1.0 / rayDirectionUnit.z) : (rayDirectionSign.z * 1.0e6));
}

float computeBrickSlabExitDistanceMetersFast(float3 chartPointMeters, float3 rayDirectionChartUnit,
                                             float3 inverseRayDirection, int3 brickCoordinate,
                                             float brickEdgeMeters) {
    const float3 brickMinimum = float3(brickCoordinate) * brickEdgeMeters;
    const float3 brickMaximum = brickMinimum + float3(brickEdgeMeters, brickEdgeMeters, brickEdgeMeters);
    const float3 exitPlanes = float3(
        rayDirectionChartUnit.x > 0.0 ? brickMaximum.x : brickMinimum.x,
        rayDirectionChartUnit.y > 0.0 ? brickMaximum.y : brickMinimum.y,
        rayDirectionChartUnit.z > 0.0 ? brickMaximum.z : brickMinimum.z);
    const float3 slabDistances = max((exitPlanes - chartPointMeters) * inverseRayDirection, float3(0.0, 0.0, 0.0));
    float exitDistance = 1.0e6;
    if (abs(rayDirectionChartUnit.x) > 1.0e-5) {
        exitDistance = min(exitDistance, slabDistances.x);
    }
    if (abs(rayDirectionChartUnit.y) > 1.0e-5) {
        exitDistance = min(exitDistance, slabDistances.y);
    }
    if (abs(rayDirectionChartUnit.z) > 1.0e-5) {
        exitDistance = min(exitDistance, slabDistances.z);
    }
    if (exitDistance > 1.0e5) {
        exitDistance = brickEdgeMeters;
    }
    return max(exitDistance, 0.002) + 0.004;
}

float computeBrickSlabExitDistanceMeters(float3 chartPointMeters, float3 rayDirectionChartUnit, int3 brickCoordinate,
                                         float brickEdgeMeters) {
    return computeBrickSlabExitDistanceMetersFast(
        chartPointMeters, rayDirectionChartUnit, computeSafeInverseRayDirection(rayDirectionChartUnit),
        brickCoordinate, brickEdgeMeters);
}
