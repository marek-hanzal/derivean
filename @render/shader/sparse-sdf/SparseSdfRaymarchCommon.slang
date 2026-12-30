// Band A Sparse SDF lookup & slab-exit header: cascaded 4-ring power-of-two indirection clipmap lookup with
// last-brick cache and C^0 hardware trilinear 9x9x9 R16_FLOAT brick pool sampling.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct SparseSdfRingQuery {
    bool valid;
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

SparseSdfRingQuery sampleSparseSdfBrickPool(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                            Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                            uint minimumRingIndex) {
    SparseSdfRingQuery result;
    result.valid = false;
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
        result.signedDistanceMeters = brickAtlas.SampleLevel(atlasTextureCoordinates, 0.0).r;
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
    if (query.valid && query.slotIndex < sparseSdfTotalBrickSlotCapacity) {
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
