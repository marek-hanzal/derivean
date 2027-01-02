// Cohesive Band A Sparse SDF lookup, slab-exit & brick-atlas normal/curvature header (667 lines): cascaded 4-ring
// power-of-two indirection clipmap lookup with cached brick-origin texture coordinates, hardware trilinear 9x9x9
// R16_FLOAT brick pool sampling, smooth cross-ring border blending, bottom-up empty-air skip, and 5-tap curvature.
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
    uint queriedMinimumRingIndex;
    int3 brickCoordinate;
    uint slotIndex;
    float brickEdgeMeters;
    float inverseBrickEdgeMeters;
    float3 brickOriginTextureCoordinate;
};

SparseSdfIndirectionCache makeEmptySparseSdfIndirectionCache() {
    SparseSdfIndirectionCache cache;
    cache.valid = false;
    cache.ringIndex = 0u;
    cache.queriedMinimumRingIndex = 0u;
    cache.brickCoordinate = int3(0, 0, 0);
    cache.slotIndex = sparseSdfBrickEmptyAirSentinel;
    cache.brickEdgeMeters = 1.0;
    cache.inverseBrickEdgeMeters = 1.0;
    cache.brickOriginTextureCoordinate = float3(0.0, 0.0, 0.0);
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

bool trySampleCachedSparseSdfBrick(Sampler3D brickAtlas, float3 chartPointMeters, SparseSdfIndirectionCache cache,
                                   out SparseSdfRingQuery cachedResultOut) {
    cachedResultOut = (SparseSdfRingQuery)0;
    const float3 brickSpacePosition = chartPointMeters * cache.inverseBrickEdgeMeters;
    const int3 brickCoordinate = int3(floor(brickSpacePosition));
    if (!all(brickCoordinate == cache.brickCoordinate)) {
        return false;
    }
    cachedResultOut.valid = true;
    cachedResultOut.canCacheInterior = true;
    cachedResultOut.ringIndex = cache.ringIndex;
    cachedResultOut.slotIndex = cache.slotIndex;
    cachedResultOut.brickEdgeMeters = cache.brickEdgeMeters;
    cachedResultOut.voxelSizeMeters = cache.brickEdgeMeters * 0.125;
    cachedResultOut.brickCoordinate = brickCoordinate;
    const float3 localCellCoordinate = (brickSpacePosition - float3(brickCoordinate)) * 8.0;
    const float3 atlasTextureCoordinates = computeSparseSdfAtlasTextureCoordinatesFromOrigin(
        cache.brickOriginTextureCoordinate, localCellCoordinate);
    cachedResultOut.signedDistanceMeters = brickAtlas.SampleLevel(atlasTextureCoordinates, 0.0).r;
    return true;
}

void storeSparseSdfIndirectionCacheEntry(SparseSdfRingQuery query, uint minimumRingIndex,
                                         float3 brickOriginTextureCoordinate,
                                         inout SparseSdfIndirectionCache cacheInOut) {
    cacheInOut.valid = true;
    cacheInOut.ringIndex = query.ringIndex;
    cacheInOut.queriedMinimumRingIndex = minimumRingIndex;
    cacheInOut.brickCoordinate = query.brickCoordinate;
    cacheInOut.slotIndex = query.slotIndex;
    cacheInOut.brickEdgeMeters = query.brickEdgeMeters;
    cacheInOut.inverseBrickEdgeMeters = 1.0 / max(query.brickEdgeMeters, 0.25);
    cacheInOut.brickOriginTextureCoordinate = brickOriginTextureCoordinate;
}

SparseSdfRingQuery sampleSparseSdfBrickPoolInternal(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                    Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                                    uint minimumRingIndex, bool enableCrossRingBorderBlend,
                                                    out float3 brickOriginTextureCoordinateOut) {
    brickOriginTextureCoordinateOut = float3(0.0, 0.0, 0.0);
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
        if (slotValue >= sparseSdfTotalBrickSlotCapacity) {
            result.signedDistanceMeters =
                slotValue == sparseSdfBrickSolidInteriorSentinel
                    ? (-brickEdgeMeters * 0.50)
                    : (slotValue == sparseSdfBrickEmptyAirSentinel ? (brickEdgeMeters * 0.75)
                                                                   : (brickEdgeMeters * 0.50));
            return result;
        }

        const float3 localCellCoordinate = (brickSpacePosition - float3(brickCoordinate)) * 8.0;
        brickOriginTextureCoordinateOut = computeSparseSdfBrickOriginTextureCoordinate(slotValue);
        float sampledSignedDistanceMeters =
            brickAtlas
                .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(brickOriginTextureCoordinateOut,
                                                                               localCellCoordinate),
                             0.0)
                .r;
        const bool isOutermostRing = (ringIndex + 1u == sparseSdfRingCount);
        const bool strictlyInteriorBrick =
            isOutermostRing ||
            (localBrick.x >= 2 && localBrick.y >= 2 && localBrick.z >= 2 &&
             localBrick.x + 2 < int(ringDimensions.x) && localBrick.y + 2 < int(ringDimensions.y) &&
             localBrick.z + 2 < int(ringDimensions.z));
        if (enableCrossRingBorderBlend && !strictlyInteriorBrick &&
            abs(sampledSignedDistanceMeters) < result.voxelSizeMeters * 1.25) {
            // Smoothly blend across the outer 1.5-brick border of Ring r into Ring r + 1 near the surface so
            // trilinear discretization differences never produce 1px vertical GTAO seams at ring boundaries.
            const float3 localContinuousBrick = brickSpacePosition - float3(ringOrigin);
            const float3 maximumFaceBricks = float3(ringDimensions) - localContinuousBrick;
            const float edgeDistanceBricks = min(
                min(min(localContinuousBrick.x, localContinuousBrick.y), localContinuousBrick.z),
                min(min(maximumFaceBricks.x, maximumFaceBricks.y), maximumFaceBricks.z));
            if (edgeDistanceBricks < 1.5) {
                float coarseSignedDistanceMeters = 0.0;
                if (trySampleCoarseSparseSdfRingDistanceMeters(grid, brickAtlas, indirectionClipmap,
                                                               chartPointMeters, ringIndex + 1u,
                                                               coarseSignedDistanceMeters)) {
                    const float coarseBlendWeight = 1.0 - smoothstep(0.15, 1.5, edgeDistanceBricks);
                    sampledSignedDistanceMeters =
                        lerp(sampledSignedDistanceMeters, coarseSignedDistanceMeters, coarseBlendWeight);
                }
            }
        }
        result.canCacheInterior = !enableCrossRingBorderBlend || strictlyInteriorBrick;
        result.signedDistanceMeters = sampledSignedDistanceMeters;
        return result;
    }
    return result;
}

SparseSdfRingQuery sampleSparseSdfBrickPool(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                            Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                            uint minimumRingIndex) {
    float3 unusedOriginCoordinate;
    return sampleSparseSdfBrickPoolInternal(grid, brickAtlas, indirectionClipmap, chartPointMeters, minimumRingIndex,
                                            true, unusedOriginCoordinate);
}

SparseSdfRingQuery sampleSparseSdfBrickPoolCached(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                  Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                                  uint minimumRingIndex, inout SparseSdfIndirectionCache cacheInOut) {
    if (cacheInOut.valid &&
        (cacheInOut.ringIndex == minimumRingIndex || cacheInOut.queriedMinimumRingIndex == minimumRingIndex)) {
        SparseSdfRingQuery cachedResult;
        if (trySampleCachedSparseSdfBrick(brickAtlas, chartPointMeters, cacheInOut, cachedResult)) {
            return cachedResult;
        }
    }
    float3 brickOriginTextureCoordinate;
    const SparseSdfRingQuery query = sampleSparseSdfBrickPoolInternal(
        grid, brickAtlas, indirectionClipmap, chartPointMeters, minimumRingIndex, true, brickOriginTextureCoordinate);
    if (query.valid && query.canCacheInterior && query.slotIndex < sparseSdfTotalBrickSlotCapacity) {
        storeSparseSdfIndirectionCacheEntry(query, minimumRingIndex, brickOriginTextureCoordinate, cacheInOut);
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

float computeClampedSecantMidpointMeters(float lowDistanceMeters, float highDistanceMeters, float lowValueMeters,
                                         float highValueMeters) {
    const float denominator = lowValueMeters - highValueMeters;
    const float fraction = denominator > 1.0e-5 ? clamp(lowValueMeters / denominator, 0.15, 0.85) : 0.5;
    return lerp(lowDistanceMeters, highDistanceMeters, fraction);
}

// Final root interpolation without [0.15, 0.85] clamping so consecutive sphere-tracing step contours stay C^0 smooth.
float computeUnclampedSecantRootMeters(float lowDistanceMeters, float highDistanceMeters, float lowValueMeters,
                                       float highValueMeters) {
    const float denominator = lowValueMeters - highValueMeters;
    const float fraction = denominator > 1.0e-5 ? saturate(lowValueMeters / denominator) : 0.5;
    return lerp(lowDistanceMeters, highDistanceMeters, fraction);
}

void updateRootBracketInterval(float sampleDistanceMeters, float sampleValueMeters, inout float lowDistanceInOut,
                               inout float lowValueInOut, inout float highDistanceInOut, inout float highValueInOut) {
    if (sampleValueMeters > 0.0) {
        lowDistanceInOut = sampleDistanceMeters;
        lowValueInOut = sampleValueMeters;
    } else {
        highDistanceInOut = sampleDistanceMeters;
        highValueInOut = sampleValueMeters;
    }
}

bool hasSharpBlockVolumeStackRecipe(GpuGeologicalStackRecipe recipe) {
    return recipe.pass4ColumnarCooling.x > 0.05 || recipe.pass4FacetedAndMegablocks.x > 0.05 ||
           recipe.pass4FacetedAndMegablocks.z > 0.05;
}

float sampleSparseSdfBrickAtlasDistanceForGradient(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                   Texture3D<uint> indirectionClipmap, float3 chartPointMeters,
                                                   inout SparseSdfIndirectionCache indirectionCacheInOut,
                                                   inout bool allTapsValidInOut) {
    const uint firstRing = resolveFirstCandidateSparseSdfRing(grid, chartPointMeters);
    const SparseSdfRingQuery query = sampleSparseSdfBrickPoolCached(
        grid, brickAtlas, indirectionClipmap, chartPointMeters, firstRing, indirectionCacheInOut);
    if (!query.valid || query.slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        allTapsValidInOut = false;
        return 0.0;
    }
    return query.signedDistanceMeters;
}

// Shared Band A horizontal cylindrical reach + vertical active-brick slab [slabMinimumY, slabMaximumY] ray clipping.
bool computeBandACylinderAndSlabRayBounds(SparseSdfGridUniforms grid, float3 rayOriginChartMeters,
                                          float3 rayDirectionChartUnit, float3 inverseRayDirection,
                                          float nearPlaneMeters, float farPlaneMeters,
                                          float externalMaximumDistanceMeters, out float startDistanceMetersOut,
                                          out float maximumRayDistanceMetersOut) {
    startDistanceMetersOut = nearPlaneMeters;
    maximumRayDistanceMetersOut = 0.0;
    const float bandAOuterRadiusMeters = max(grid.chartSouthWorldAndBandAOuter.w, 142.0);
    const float2 horizontalOriginOffsetMeters = rayOriginChartMeters.xz - grid.observerChartAndElapsedSeconds.xz;
    const float horizontalDirectionSquared = dot(rayDirectionChartUnit.xz, rayDirectionChartUnit.xz);
    float cylinderExitDistanceMeters = farPlaneMeters;
    if (horizontalDirectionSquared > 1.0e-5) {
        const float radialProjection = dot(horizontalOriginOffsetMeters, rayDirectionChartUnit.xz);
        const float radialConstant = dot(horizontalOriginOffsetMeters, horizontalOriginOffsetMeters) -
                                     bandAOuterRadiusMeters * bandAOuterRadiusMeters;
        const float discriminant = radialProjection * radialProjection - horizontalDirectionSquared * radialConstant;
        if (discriminant <= 0.0) {
            return false;
        }
        cylinderExitDistanceMeters = (-radialProjection + sqrt(discriminant)) / horizontalDirectionSquared;
    } else if (dot(horizontalOriginOffsetMeters, horizontalOriginOffsetMeters) >=
               bandAOuterRadiusMeters * bandAOuterRadiusMeters) {
        return false;
    }
    float maximumDistance = min(min(cylinderExitDistanceMeters, farPlaneMeters), externalMaximumDistanceMeters);
    if (maximumDistance <= nearPlaneMeters) {
        return false;
    }
    float startDistance = nearPlaneMeters;
    if (grid.activeBrickVerticalBoundsAndLapseRate.z > 0.5) {
        const float slabMinimumY = grid.activeBrickVerticalBoundsAndLapseRate.x;
        const float slabMaximumY = grid.activeBrickVerticalBoundsAndLapseRate.y;
        if (rayOriginChartMeters.y > slabMaximumY) {
            if (rayDirectionChartUnit.y >= -1.0e-5) {
                return false;
            }
            const float entryDistance = (slabMaximumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            if (entryDistance > maximumDistance) {
                return false;
            }
            startDistance = max(startDistance, entryDistance);
        } else if (rayDirectionChartUnit.y > 1.0e-5) {
            const float skyExitDistance = (slabMaximumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            maximumDistance = min(maximumDistance, max(skyExitDistance, nearPlaneMeters));
        }
        if (rayOriginChartMeters.y < slabMinimumY) {
            if (rayDirectionChartUnit.y <= 1.0e-5) {
                return false;
            }
            const float floorEntryDistance = (slabMinimumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            if (floorEntryDistance > maximumDistance) {
                return false;
            }
            startDistance = max(startDistance, floorEntryDistance);
        } else if (rayDirectionChartUnit.y < -1.0e-5) {
            const float floorExitDistance = (slabMinimumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            maximumDistance = min(maximumDistance, max(floorExitDistance, nearPlaneMeters));
        }
        if (maximumDistance <= startDistance) {
            return false;
        }
    }
    startDistanceMetersOut = startDistance;
    maximumRayDistanceMetersOut = maximumDistance;
    return true;
}

uint resolveHierarchicalOpenAirCandidateRing(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                             float previousSignedDistanceMeters, out uint naturalRingOut) {
    naturalRingOut = resolveFirstCandidateSparseSdfRing(grid, chartPointMeters);
    uint distanceRing = 0u;
    if (previousSignedDistanceMeters > 7.0) {
        distanceRing = 3u;
    } else if (previousSignedDistanceMeters > 3.5) {
        distanceRing = 2u;
    } else if (previousSignedDistanceMeters > 1.8) {
        distanceRing = 1u;
    }
    return max(naturalRingOut, distanceRing);
}

// Bottom-up hierarchical empty-air super-skip: escalates innerRing+1 -> 3 and stops on the FIRST non-empty ring
// (1 indirection load near geometry instead of 3 wasted top-down loads; identical 8 m skips in open air!).
float computeEmptyAirSkipDistanceAndBrickMeters(SparseSdfGridUniforms grid, Texture3D<uint> indirectionClipmap,
                                                float3 chartPointMeters, float3 rayDirectionChartUnit,
                                                float3 inverseRayDirection, SparseSdfRingQuery innerEmptyQuery,
                                                out uint emptyRingIndexOut, out int3 emptyBrickCoordinateOut,
                                                out float emptyBrickEdgeMetersOut) {
    uint bestRingIndex = innerEmptyQuery.ringIndex;
    int3 bestBrickCoordinate = innerEmptyQuery.brickCoordinate;
    float bestBrickEdgeMeters = innerEmptyQuery.brickEdgeMeters;
    [loop]
    for (uint coarseRing = innerEmptyQuery.ringIndex + 1u; coarseRing < sparseSdfRingCount; ++coarseRing) {
        int3 ringOrigin;
        uint3 ringDimensions;
        float brickEdgeMeters;
        fetchSparseSdfRingDescriptor(grid, coarseRing, ringOrigin, ringDimensions, brickEdgeMeters);
        const float3 brickSpace = chartPointMeters * (1.0 / max(brickEdgeMeters, 0.25));
        const int3 brickCoordinate = int3(floor(brickSpace));
        const int3 localBrick = brickCoordinate - ringOrigin;
        if (localBrick.x < 0 || localBrick.y < 0 || localBrick.z < 0 ||
            localBrick.x >= int(ringDimensions.x) || localBrick.y >= int(ringDimensions.y) ||
            localBrick.z >= int(ringDimensions.z)) {
            break;
        }
        const int3 wrapped = wrapSparseSdfIndirectionCoordinatePowerOfTwo(brickCoordinate, coarseRing);
        const int wrappedZ = wrapped.z + int(coarseRing * grid.atlasGridDimensionsAndReserved.w);
        const uint coarseSlot = indirectionClipmap.Load(int4(wrapped.x, wrapped.y, wrappedZ, 0));
        if (coarseSlot != sparseSdfBrickEmptyAirSentinel) {
            break;
        }
        bestRingIndex = coarseRing;
        bestBrickCoordinate = brickCoordinate;
        bestBrickEdgeMeters = brickEdgeMeters;
    }
    emptyRingIndexOut = bestRingIndex;
    emptyBrickCoordinateOut = bestBrickCoordinate;
    emptyBrickEdgeMetersOut = bestBrickEdgeMeters;
    return computeBrickSlabExitDistanceMetersFast(
        chartPointMeters, rayDirectionChartUnit, inverseRayDirection, bestBrickCoordinate, bestBrickEdgeMeters);
}

float computeEmptyAirSkipDistanceMeters(SparseSdfGridUniforms grid, Texture3D<uint> indirectionClipmap,
                                        float3 chartPointMeters, float3 rayDirectionChartUnit,
                                        float3 inverseRayDirection, SparseSdfRingQuery innerEmptyQuery) {
    uint unusedRingIndex = 0u;
    int3 unusedBrickCoordinate = int3(0, 0, 0);
    float unusedBrickEdgeMeters = 1.0;
    return computeEmptyAirSkipDistanceAndBrickMeters(
        grid, indirectionClipmap, chartPointMeters, rayDirectionChartUnit, inverseRayDirection, innerEmptyQuery,
        unusedRingIndex, unusedBrickCoordinate, unusedBrickEdgeMeters);
}

// Fast single-ring brick pool lookup without cross-ring border blending (ideal for pretrace, shadows, and cone AO).
SparseSdfRingQuery sampleSparseSdfBrickPoolFastNoBorderBlend(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                             Texture3D<uint> indirectionClipmap,
                                                             float3 chartPointMeters, uint minimumRingIndex,
                                                             inout SparseSdfIndirectionCache cacheInOut) {
    if (cacheInOut.valid &&
        (cacheInOut.ringIndex == minimumRingIndex || cacheInOut.queriedMinimumRingIndex == minimumRingIndex)) {
        SparseSdfRingQuery cachedResult;
        if (trySampleCachedSparseSdfBrick(brickAtlas, chartPointMeters, cacheInOut, cachedResult)) {
            return cachedResult;
        }
    }
    float3 brickOriginTextureCoordinate;
    const SparseSdfRingQuery query = sampleSparseSdfBrickPoolInternal(
        grid, brickAtlas, indirectionClipmap, chartPointMeters, minimumRingIndex, false, brickOriginTextureCoordinate);
    if (query.valid && query.slotIndex < sparseSdfTotalBrickSlotCapacity) {
        storeSparseSdfIndirectionCacheEntry(query, minimumRingIndex, brickOriginTextureCoordinate, cacheInOut);
    }
    return query;
}

// Fast hardware-trilinear 4-tap tetrahedron normal + 3D SDF discrete Laplacian mean curvature directly from the
// baked 9x9x9 R16_FLOAT Sparse SDF Brick Pool (reuses centerQuery + 4 tetrahedron taps -> zero extra texture reads!).
float3 evaluateSparseSdfBrickAtlasNormalAndCurvatureChart(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                          Texture3D<uint> indirectionClipmap,
                                                          float3 hitChartPointMeters, uint hitRingIndex,
                                                          float pixelConeRadiusMeters, float3 macroNormalChartUnit,
                                                          float macroCurvature, float bandACarvingEnvelope,
                                                          out float resolvedCurvatureOut) {
    resolvedCurvatureOut = macroCurvature;
    if (bandACarvingEnvelope <= 1.0e-3) {
        return macroNormalChartUnit;
    }
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();
    const uint firstRing = min(resolveFirstCandidateSparseSdfRing(grid, hitChartPointMeters),
                               min(hitRingIndex, sparseSdfRingCount - 1u));
    const SparseSdfRingQuery centerQuery = sampleSparseSdfBrickPoolCached(
        grid, brickAtlas, indirectionClipmap, hitChartPointMeters, firstRing, indirectionCache);
    if (!centerQuery.valid || centerQuery.slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return macroNormalChartUnit;
    }

    const float voxelSizeMeters = centerQuery.voxelSizeMeters;
    const float gradientStepMeters = clamp(max(voxelSizeMeters * 0.55, pixelConeRadiusMeters * 0.65), 0.06, 0.75);
    const float3 tetrahedronOffsetZero = float3(1.0, -1.0, -1.0);
    const float3 tetrahedronOffsetOne = float3(-1.0, -1.0, 1.0);
    const float3 tetrahedronOffsetTwo = float3(-1.0, 1.0, -1.0);
    const float3 tetrahedronOffsetThree = float3(1.0, 1.0, 1.0);

    const float inverseVoxelSize = 1.0 / max(voxelSizeMeters, 0.03125);
    const float3 centerLocalCell =
        (hitChartPointMeters * (1.0 / max(centerQuery.brickEdgeMeters, 0.25)) - float3(centerQuery.brickCoordinate)) *
        8.0;
    const float stepCells = gradientStepMeters * inverseVoxelSize;
    float distanceZero = 0.0;
    float distanceOne = 0.0;
    float distanceTwo = 0.0;
    float distanceThree = 0.0;

    // Fast single-brick interior path (~85% of pixels): restricted to strictly interior ring bricks so outer 1.5-brick
    // ring transitions stay C^0-smooth via cross-ring border-blended taps!
    if (centerQuery.canCacheInterior && all(centerLocalCell >= float3(stepCells, stepCells, stepCells)) &&
        all(centerLocalCell <= float3(8.0 - stepCells, 8.0 - stepCells, 8.0 - stepCells))) {
        const float3 brickOriginTextureCoordinate = computeSparseSdfBrickOriginTextureCoordinate(centerQuery.slotIndex);
        distanceZero =
            brickAtlas
                .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                 brickOriginTextureCoordinate, centerLocalCell + tetrahedronOffsetZero * stepCells),
                             0.0)
                .r;
        distanceOne =
            brickAtlas
                .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                 brickOriginTextureCoordinate, centerLocalCell + tetrahedronOffsetOne * stepCells),
                             0.0)
                .r;
        distanceTwo =
            brickAtlas
                .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                 brickOriginTextureCoordinate, centerLocalCell + tetrahedronOffsetTwo * stepCells),
                             0.0)
                .r;
        distanceThree =
            brickAtlas
                .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                 brickOriginTextureCoordinate, centerLocalCell + tetrahedronOffsetThree * stepCells),
                             0.0)
                .r;
    } else {
        bool allTapsValid = true;
        distanceZero = sampleSparseSdfBrickAtlasDistanceForGradient(
            grid, brickAtlas, indirectionClipmap, hitChartPointMeters + tetrahedronOffsetZero * gradientStepMeters,
            indirectionCache, allTapsValid);
        distanceOne = sampleSparseSdfBrickAtlasDistanceForGradient(
            grid, brickAtlas, indirectionClipmap, hitChartPointMeters + tetrahedronOffsetOne * gradientStepMeters,
            indirectionCache, allTapsValid);
        distanceTwo = sampleSparseSdfBrickAtlasDistanceForGradient(
            grid, brickAtlas, indirectionClipmap, hitChartPointMeters + tetrahedronOffsetTwo * gradientStepMeters,
            indirectionCache, allTapsValid);
        distanceThree = sampleSparseSdfBrickAtlasDistanceForGradient(
            grid, brickAtlas, indirectionClipmap, hitChartPointMeters + tetrahedronOffsetThree * gradientStepMeters,
            indirectionCache, allTapsValid);
        if (!allTapsValid) {
            // Stay inside the valid allocated center brick rather than snapping abruptly to 2.5D macroNormalChartUnit
            // on 3D overhang undersides or tower rims bordering EmptyAir / SolidInterior bricks!
            const float clampedStepCells = min(stepCells, 3.5);
            const float3 safeCenterCell = clamp(
                centerLocalCell, float3(clampedStepCells, clampedStepCells, clampedStepCells),
                float3(8.0 - clampedStepCells, 8.0 - clampedStepCells, 8.0 - clampedStepCells));
            const float3 brickOriginTextureCoordinate = computeSparseSdfBrickOriginTextureCoordinate(centerQuery.slotIndex);
            distanceZero =
                brickAtlas
                    .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                     brickOriginTextureCoordinate, safeCenterCell + tetrahedronOffsetZero * clampedStepCells),
                                 0.0)
                    .r;
            distanceOne =
                brickAtlas
                    .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                     brickOriginTextureCoordinate, safeCenterCell + tetrahedronOffsetOne * clampedStepCells),
                                 0.0)
                    .r;
            distanceTwo =
                brickAtlas
                    .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                     brickOriginTextureCoordinate, safeCenterCell + tetrahedronOffsetTwo * clampedStepCells),
                                 0.0)
                    .r;
            distanceThree =
                brickAtlas
                    .SampleLevel(computeSparseSdfAtlasTextureCoordinatesFromOrigin(
                                     brickOriginTextureCoordinate, safeCenterCell + tetrahedronOffsetThree * clampedStepCells),
                                 0.0)
                    .r;
        }
    }

    const float3 rawNormalChart = tetrahedronOffsetZero * distanceZero + tetrahedronOffsetOne * distanceOne +
                                  tetrahedronOffsetTwo * distanceTwo + tetrahedronOffsetThree * distanceThree;
    const float normalLength = length(rawNormalChart);
    if (normalLength <= 1.0e-5) {
        return macroNormalChartUnit;
    }
    // Scale-normalized discrete 3D SDF Laplacian: positive on convex rock ridges/edges, negative in concave corners.
    const float averageNeighborDistanceMeters = 0.25 * (distanceZero + distanceOne + distanceTwo + distanceThree);
    const float brickScaledCurvature = clamp(
        ((averageNeighborDistanceMeters - centerQuery.signedDistanceMeters) / max(gradientStepMeters, 0.08)) * 1.85,
        -1.5, 1.5);
    resolvedCurvatureOut =
        bandACarvingEnvelope >= 0.999 ? brickScaledCurvature : lerp(macroCurvature, brickScaledCurvature, bandACarvingEnvelope);
    const float3 brickNormalUnit = rawNormalChart / normalLength;
    return bandACarvingEnvelope >= 0.999
               ? brickNormalUnit
               : normalize(lerp(macroNormalChartUnit, brickNormalUnit, bandACarvingEnvelope));
}

float3 evaluateSparseSdfBrickAtlasNormalChartUnit(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                                  Texture3D<uint> indirectionClipmap, float3 hitChartPointMeters,
                                                  uint hitRingIndex, float pixelConeRadiusMeters,
                                                  float2 terrainGradientXZ, float bandACarvingEnvelope) {
    const float3 heightfieldNormalUnit = normalize(float3(-terrainGradientXZ.x, 1.0, -terrainGradientXZ.y));
    float unusedCurvature = 0.0;
    return evaluateSparseSdfBrickAtlasNormalAndCurvatureChart(
        grid, brickAtlas, indirectionClipmap, hitChartPointMeters, hitRingIndex, pixelConeRadiusMeters,
        heightfieldNormalUnit, 0.0, bandACarvingEnvelope, unusedCurvature);
}
