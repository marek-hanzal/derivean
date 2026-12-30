// Cohesive Band A Sparse SDF lookup & cone-tracing header (284 lines): cascaded 4-ring power-of-two indirection
// clipmap lookup, C^0 hardware trilinear 9x9x9 R16_FLOAT brick pool sampling, and 3D SDF Cone-Traced Soft Contact
// Shadows (Aaltonen 2018) & Deep Crevice AO (Evans 2015; docs/credits.md).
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
    return horizontalOffset > 17.5 ? 1u : 0u;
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
        const float3 localCellCoordinate = (brickSpacePosition - float3(brickCoordinate)) * 8.0;
        const float3 atlasTextureCoordinates =
            computeSparseSdfAtlasTextureCoordinates(slotValue, localCellCoordinate);
        result.signedDistanceMeters = brickAtlas.SampleLevel(atlasTextureCoordinates, 0.0).r;
        return result;
    }
    return result;
}

float3 computeSafeInverseRayDirection(float3 rayDirectionUnit) {
    const float3 signDir = float3(
        rayDirectionUnit.x >= 0.0 ? 1.0 : -1.0,
        rayDirectionUnit.y >= 0.0 ? 1.0 : -1.0,
        rayDirectionUnit.z >= 0.0 ? 1.0 : -1.0);
    return float3(
        abs(rayDirectionUnit.x) > 1.0e-5 ? (1.0 / rayDirectionUnit.x) : (signDir.x * 1.0e6),
        abs(rayDirectionUnit.y) > 1.0e-5 ? (1.0 / rayDirectionUnit.y) : (signDir.y * 1.0e6),
        abs(rayDirectionUnit.z) > 1.0e-5 ? (1.0 / rayDirectionUnit.z) : (signDir.z * 1.0e6));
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
    const float3 slabT = max((exitPlanes - chartPointMeters) * inverseRayDirection, float3(0.0, 0.0, 0.0));
    float exitDistance = 1.0e6;
    if (abs(rayDirectionChartUnit.x) > 1.0e-5) {
        exitDistance = min(exitDistance, slabT.x);
    }
    if (abs(rayDirectionChartUnit.y) > 1.0e-5) {
        exitDistance = min(exitDistance, slabT.y);
    }
    if (abs(rayDirectionChartUnit.z) > 1.0e-5) {
        exitDistance = min(exitDistance, slabT.z);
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

// Hybrid 3D SDF Cone-Traced Soft Contact Shadows for Band A (0..120 m) capturing true 3D overhangs, arches, and ledges.
// Uses Aaltonen (2018) improved triangle-intersection penumbra estimator (docs/credits.md).
float evaluateSparseSdfConeSoftShadow(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                      Texture3D<uint> indirectionClipmap, float3 hitChartPointMeters,
                                      float3 hitChartNormalUnit, float3 sunDirectionChartUnit,
                                      float eyeDistanceMeters) {
    if ((grid.clipmapDimensionsAndCounts.w & 1u) == 0u || eyeDistanceMeters > 125.0 ||
        sunDirectionChartUnit.y <= 0.01) {
        return 1.0;
    }
    const float distanceFade = 1.0 - smoothstep(100.0, 125.0, eyeDistanceMeters);
    if (distanceFade <= 1.0e-3) {
        return 1.0;
    }

    const float3 origin = hitChartPointMeters + hitChartNormalUnit * clamp(0.32 + 0.006 * eyeDistanceMeters, 0.32, 1.05);
    const float3 inverseSunDirection = computeSafeInverseRayDirection(sunDirectionChartUnit);
    const float penumbraSharpness = 10.0;
    float visibility = 1.0;
    float previousDistance = 1.0e4;
    float rayDistance = 0.45;
    const float maximumShadowDistance = 64.0;

    const bool hasBrickVerticalBounds = grid.activeBrickVerticalBoundsAndReserved.z > 0.5;
    const float maximumActiveBrickY = grid.activeBrickVerticalBoundsAndReserved.y;

    [loop]
    for (uint stepIndex = 0u; stepIndex < 22u; ++stepIndex) {
        if (rayDistance >= maximumShadowDistance) {
            break;
        }
        const float3 samplePoint = origin + sunDirectionChartUnit * rayDistance;
        if (hasBrickVerticalBounds && samplePoint.y > maximumActiveBrickY) {
            break;
        }
        const uint coneScaleRing = rayDistance > 16.0 ? 3u : (rayDistance > 6.0 ? 2u : (rayDistance > 2.0 ? 1u : 0u));
        const uint minimumRing = max(resolveFirstCandidateSparseSdfRing(grid, samplePoint), coneScaleRing);
        const SparseSdfRingQuery query =
            sampleSparseSdfBrickPool(grid, brickAtlas, indirectionClipmap, samplePoint, minimumRing);
        if (!query.valid) {
            break;
        }
        if (query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            const float slabExit =
                computeBrickSlabExitDistanceMetersFast(samplePoint, sunDirectionChartUnit, inverseSunDirection,
                                                       query.brickCoordinate, query.brickEdgeMeters);
            previousDistance = 1.0e4;
            rayDistance += max(slabExit, 0.35);
            continue;
        }
        const float sdfMeters = query.signedDistanceMeters;
        if (sdfMeters < 0.01) {
            if (stepIndex == 0u) {
                // Skip self-intersection when voxel quantization places the first probe slightly grazing the surface.
                previousDistance = 1.0e4;
                rayDistance += max(query.voxelSizeMeters * 1.5, 0.35);
                continue;
            }
            visibility = 0.0;
            break;
        }
        // Aaltonen (2018) triangle penumbra estimator is valid only when sdfMeters < 2*previousDistance (ray not
        // diverging faster than 1-Lipschitz across ring transitions); fall back to exact sphere cone otherwise!
        float closestDistance = sdfMeters;
        float closestOffset = 0.0;
        if (sdfMeters < 1.85 * previousDistance) {
            const float penumbraProjectionOffsetMeters = (sdfMeters * sdfMeters) / max(2.0 * previousDistance, 1.0e-4);
            if (penumbraProjectionOffsetMeters < sdfMeters) {
                closestDistance =
                    sqrt(max(sdfMeters * sdfMeters - penumbraProjectionOffsetMeters * penumbraProjectionOffsetMeters, 0.0));
                closestOffset = penumbraProjectionOffsetMeters;
            }
        }
        visibility = min(visibility, penumbraSharpness * closestDistance / max(rayDistance - closestOffset, 0.05));
        if (visibility <= 0.02) {
            visibility = 0.0;
            break;
        }
        previousDistance = sdfMeters;
        rayDistance += clamp(sdfMeters * 0.90, 0.18, 4.0);
    }
    return lerp(1.0, saturate(visibility), distanceFade);
}

// Multi-scale 3D SDF Cone-Traced Deep Crevice Ambient Occlusion (Evans 2015; docs/credits.md) complementing GTAO inside
// occluded overhangs, arches, and fractures where screen-space depth has zero back-face information.
float evaluateSparseSdfConeAmbientOcclusion(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                            Texture3D<uint> indirectionClipmap, float3 hitChartPointMeters,
                                            float3 hitChartNormalUnit, float eyeDistanceMeters) {
    if ((grid.clipmapDimensionsAndCounts.w & 1u) == 0u || eyeDistanceMeters > 125.0) {
        return 1.0;
    }
    const float distanceFade = 1.0 - smoothstep(100.0, 125.0, eyeDistanceMeters);
    if (distanceFade <= 1.0e-3) {
        return 1.0;
    }

    const float3 probeOrigin = hitChartPointMeters + hitChartNormalUnit * 0.16;
    const float3 coneDirectionA = hitChartNormalUnit;
    const float3 coneDirectionB = normalize(hitChartNormalUnit + float3(0.0, 0.65, 0.0));
    const float sampleRadii[5] = {0.45, 1.15, 2.40, 5.00, 9.50};
    const float sampleWeights[5] = {0.34, 0.28, 0.20, 0.12, 0.06};

    const bool hasBrickVerticalBounds = grid.activeBrickVerticalBoundsAndReserved.z > 0.5;
    const float maximumActiveBrickY = grid.activeBrickVerticalBoundsAndReserved.y;

    float occlusionAccumulation = 0.0;
    [unroll]
    for (uint tapIndex = 0u; tapIndex < 5u; ++tapIndex) {
        const float radius = sampleRadii[tapIndex];
        const float3 probeDirection = (tapIndex & 1u) == 0u ? coneDirectionA : coneDirectionB;
        const float3 probePoint = probeOrigin + probeDirection * radius;
        if (hasBrickVerticalBounds && probePoint.y > maximumActiveBrickY) {
            continue;
        }
        const uint tapMinimumRing = tapIndex == 0u ? 0u : (tapIndex == 1u ? 1u : (tapIndex <= 3u ? 2u : 3u));
        const uint minimumRing = max(resolveFirstCandidateSparseSdfRing(grid, probePoint), tapMinimumRing);
        const SparseSdfRingQuery query =
            sampleSparseSdfBrickPool(grid, brickAtlas, indirectionClipmap, probePoint, minimumRing);
        if (!query.valid || query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            continue;
        }
        const float deficit = saturate((radius - max(query.signedDistanceMeters, 0.0)) / radius);
        occlusionAccumulation += deficit * sampleWeights[tapIndex];
    }
    // Preserve 18% multi-bounce indirect radiance floor inside deep overhangs and arches (never crush to 0.0).
    const float coneVisibility = lerp(0.18, 1.0, saturate(1.0 - occlusionAccumulation * 1.10));
    return lerp(1.0, coneVisibility, distanceFade);
}
