// Band A 3D SDF Cone-Traced Soft Contact Shadows (Aaltonen 2018) and 4-Tap Deep Crevice Ambient Occlusion
// (Evans 2015; docs/credits.md) evaluated against the cascaded 4-ring Sparse SDF Brick Pool.
#pragma once

#include "sparse-sdf/SparseSdfRaymarchCommon.slang"

// Hybrid 3D SDF Cone-Traced Soft Contact Shadows for Band A (0..120 m) capturing true 3D overhangs, arches, and ledges.
// Uses Aaltonen (2018) improved triangle-intersection penumbra estimator (docs/credits.md).
float evaluateSparseSdfConeSoftShadow(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                      Texture3D<uint> indirectionClipmap, float3 hitChartPointMeters,
                                      float3 hitChartNormalUnit, float3 sunDirectionChartUnit,
                                      float eyeDistanceMeters) {
    if ((grid.clipmapDimensionsAndCounts.w & 1u) == 0u || eyeDistanceMeters > 128.0 ||
        sunDirectionChartUnit.y <= 0.01) {
        return 1.0;
    }
    const float distanceFade = 1.0 - smoothstep(95.0, 128.0, eyeDistanceMeters);
    if (distanceFade <= 1.0e-3) {
        return 1.0;
    }

    const uint originRingIndex = resolveFirstCandidateSparseSdfRing(grid, hitChartPointMeters);
    int3 unusedOriginBrick;
    uint3 unusedOriginDimensions;
    float originBrickEdgeMeters = 1.0;
    fetchSparseSdfRingDescriptor(grid, originRingIndex, unusedOriginBrick, unusedOriginDimensions,
                                 originBrickEdgeMeters);
    const float firstVoxelSizeMeters = originBrickEdgeMeters * 0.125;
    const float sunAlignment = saturate(dot(hitChartNormalUnit, sunDirectionChartUnit));
    // Scale normal bias by local brick voxel size + grazing-sun lift so convex hilltops never self-occlude against
    // coarse Ring 2/3 trilinear shells.
    const float grazingLiftMeters = lerp(0.45 * firstVoxelSizeMeters, 0.0, smoothstep(0.05, 0.35, sunAlignment));
    const float originNormalBiasMeters =
        max(0.35 + 0.006 * eyeDistanceMeters, 1.35 * firstVoxelSizeMeters) + grazingLiftMeters;
    const float3 origin = hitChartPointMeters + hitChartNormalUnit * clamp(originNormalBiasMeters, 0.35, 2.20);
    const float3 inverseSunDirection = computeSafeInverseRayDirection(sunDirectionChartUnit);
    const float penumbraSharpness = 7.5;
    float visibility = 1.0;
    float previousDistance = 1.0e4;
    float rayDistance = max(0.65, 1.25 * firstVoxelSizeMeters);
    const float maximumShadowDistance = 64.0;

    const bool hasBrickVerticalBounds = grid.activeBrickVerticalBoundsAndLapseRate.z > 0.5;
    const float maximumActiveBrickY = grid.activeBrickVerticalBoundsAndLapseRate.y;
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();

    [loop]
    for (uint stepIndex = 0u; stepIndex < 14u; ++stepIndex) {
        if (rayDistance >= maximumShadowDistance) {
            break;
        }
        const float3 samplePoint = origin + sunDirectionChartUnit * rayDistance;
        if (hasBrickVerticalBounds && samplePoint.y > maximumActiveBrickY) {
            break;
        }
        const uint coneScaleRing = rayDistance > 16.0 ? 3u : (rayDistance > 6.0 ? 2u : (rayDistance > 2.0 ? 1u : 0u));
        const uint minimumRing = max(resolveFirstCandidateSparseSdfRing(grid, samplePoint), coneScaleRing);
        const SparseSdfRingQuery query = sampleSparseSdfBrickPoolCached(
            grid, brickAtlas, indirectionClipmap, samplePoint, minimumRing, indirectionCache);
        if (!query.valid) {
            break;
        }
        if (query.slotIndex == sparseSdfBrickEmptyAirSentinel ||
            query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel) {
            const float slabExit =
                computeBrickSlabExitDistanceMetersFast(samplePoint, sunDirectionChartUnit, inverseSunDirection,
                                                       query.brickCoordinate, query.brickEdgeMeters);
            previousDistance = 1.0e4;
            rayDistance += max(slabExit, 0.35);
            continue;
        }
        const float sdfMeters = query.signedDistanceMeters;
        if (sdfMeters < 0.01) {
            if (stepIndex == 0u || rayDistance < 1.85 * query.voxelSizeMeters) {
                // Skip coarse voxel-shell grazing self-intersection near convex hilltops and sharp polygon surfaces.
                previousDistance = 1.0e4;
                rayDistance += max(query.voxelSizeMeters * 1.6, 0.40);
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
        const float selfOcclusionGuardWeight =
            smoothstep(query.voxelSizeMeters * 1.15, query.voxelSizeMeters * 2.25, rayDistance);
        const float candidateVisibility =
            lerp(1.0, saturate(penumbraSharpness * closestDistance / max(rayDistance - closestOffset, 0.05)),
                 selfOcclusionGuardWeight);
        visibility = min(visibility, candidateVisibility);
        if (visibility < 0.02) {
            visibility = 0.0;
            break;
        }
        previousDistance = sdfMeters;
        const float adaptiveMinimumStep = clamp(0.18 + rayDistance * 0.012, 0.18, 0.45);
        const float adaptiveMaximumStep = clamp(4.0 + rayDistance * 0.15, 4.0, 10.0);
        rayDistance += clamp(sdfMeters * 0.92, adaptiveMinimumStep, adaptiveMaximumStep);
    }
    return lerp(1.0, saturate(visibility), distanceFade);
}

// Multi-scale 4-tap 3D SDF Cone-Traced Deep Crevice Ambient Occlusion (Evans 2015; docs/credits.md) complementing GTAO
// inside occluded overhangs, arches, and fractures where screen-space depth has zero back-face information.
float evaluateSparseSdfConeAmbientOcclusion(SparseSdfGridUniforms grid, Sampler3D brickAtlas,
                                            Texture3D<uint> indirectionClipmap, float3 hitChartPointMeters,
                                            float3 hitChartNormalUnit, float eyeDistanceMeters) {
    if ((grid.clipmapDimensionsAndCounts.w & 1u) == 0u || eyeDistanceMeters > 128.0) {
        return 1.0;
    }
    const float distanceFade = 1.0 - smoothstep(95.0, 128.0, eyeDistanceMeters);
    if (distanceFade <= 1.0e-3) {
        return 1.0;
    }

    const float3 probeOrigin = hitChartPointMeters + hitChartNormalUnit * 0.16;
    const float3 coneDirectionA = hitChartNormalUnit;
    const float3 coneDirectionB = normalize(hitChartNormalUnit + float3(0.0, 0.65, 0.0));
    const float sampleRadii[4] = {0.48, 1.30, 3.10, 7.20};
    const float sampleWeights[4] = {0.36, 0.32, 0.22, 0.10};

    const bool hasBrickVerticalBounds = grid.activeBrickVerticalBoundsAndLapseRate.z > 0.5;
    const float maximumActiveBrickY = grid.activeBrickVerticalBoundsAndLapseRate.y;

    float occlusionAccumulation = 0.0;
    [unroll]
    for (uint tapIndex = 0u; tapIndex < 4u; ++tapIndex) {
        const float radius = sampleRadii[tapIndex];
        const float3 probeDirection = (tapIndex & 1u) == 0u ? coneDirectionA : coneDirectionB;
        const float3 probePoint = probeOrigin + probeDirection * radius;
        if (hasBrickVerticalBounds && probePoint.y > maximumActiveBrickY) {
            continue;
        }
        const uint minimumRing = max(resolveFirstCandidateSparseSdfRing(grid, probePoint), tapIndex);
        const SparseSdfRingQuery query =
            sampleSparseSdfBrickPool(grid, brickAtlas, indirectionClipmap, probePoint, minimumRing);
        if (!query.valid || query.slotIndex == sparseSdfBrickEmptyAirSentinel ||
            query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel) {
            continue;
        }
        const float deficit = saturate((radius - max(query.signedDistanceMeters, 0.0)) / radius);
        occlusionAccumulation += deficit * sampleWeights[tapIndex];
    }
    // Preserve 18% multi-bounce indirect radiance floor inside deep overhangs and arches (never crush to 0.0).
    const float coneVisibility = lerp(0.18, 1.0, saturate(1.0 - occlusionAccumulation * 1.10));
    return lerp(1.0, coneVisibility, distanceFade);
}
