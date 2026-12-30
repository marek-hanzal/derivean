// Cohesive Band A (0..142 m) GPU Sparse 3D SDF Compute Raymarcher Pass 1 (316 lines) into Unified Visibility Channel 6:
// decoupled 224-step brick-atlas sphere-tracer (zero VolumeStack code inside the outer loop) with upward sky-slab
// early-out, last-brick indirection cache, first-candidate-ring DDA empty-brick skipping, analytical heightfield SDF
// fallback on unbaked/vertical-exit/solid-interior bricks, single post-hit full 5-pass analytical refinement (< 48 m)
// with smooth [40..48 m] crossfade into 5-step coarse brick-secant refinement and bracket-preserving graze retry.
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfAnalyticalRefine.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
ByteAddressBuffer columnContextClipmap : register(t2, space0);
ByteAddressBuffer stackRecipes : register(t3, space0);
ByteAddressBuffer stratigraphyRecords : register(t4, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u1, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
RWStructuredBuffer<uint> visibilityDepthBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

struct CoarseRaymarchHitState {
    bool foundHit;
    bool hitUsedHeightfieldFallback;
    uint hitRingIndex;
    float rayDistanceMeters;
    float previousRayDistanceMeters;
    float previousSignedDistanceMeters;
    float hitToleranceAtBreakMeters;
    float hitVoxelSizeMeters;
};

float evaluateAnalyticalHeightfieldSdfMeters(float3 chartPointMeters) {
    const float2 elevationAndSlope =
        sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartPointMeters.xz);
    const float slopeGradient = max(elevationAndSlope.y, 0.0);
    return (chartPointMeters.y - elevationAndSlope.x) * rsqrt(1.0 + slopeGradient * slopeGradient);
}

float blendBrickSdfWithBandAConvergence(float3 chartPointMeters, float brickSignedDistanceMeters) {
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, chartPointMeters);
    if (carvingEnvelope >= 0.9999) {
        return brickSignedDistanceMeters;
    }
    const float baseHeightfieldDistanceMeters = evaluateAnalyticalHeightfieldSdfMeters(chartPointMeters);
    return lerp(baseHeightfieldDistanceMeters, brickSignedDistanceMeters, carvingEnvelope);
}

float evaluateRaymarchDistanceScalar(float3 chartPointMeters, float rayDistanceMeters, bool forceAnalyticalHeightfield,
                                     inout SparseSdfIndirectionCache indirectionCache) {
    if (forceAnalyticalHeightfield) {
        return evaluateAnalyticalHeightfieldSdfMeters(chartPointMeters);
    }
    const uint firstRing = resolveFirstCandidateSparseSdfRing(gridUniforms, chartPointMeters);
    const SparseSdfRingQuery query = sampleSparseSdfBrickPoolCached(
        gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, firstRing, indirectionCache);
    if (!query.valid || query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel ||
        query.slotIndex == sparseSdfBrickSolidInteriorSentinel) {
        return evaluateAnalyticalHeightfieldSdfMeters(chartPointMeters);
    }
    return rayDistanceMeters > 96.0
               ? blendBrickSdfWithBandAConvergence(chartPointMeters, query.signedDistanceMeters)
               : query.signedDistanceMeters;
}

void traceCoarseSparseSdfRay(float3 rayOriginChartMeters, float3 rayDirectionChartUnit, float3 inverseRayDirection,
                             float maximumRayDistanceMeters, uint maximumSteps, bool allowInitialInsideEscape,
                             inout CoarseRaymarchHitState hitStateInOut,
                             inout SparseSdfIndirectionCache indirectionCacheInOut) {
    [loop]
    for (uint stepIndex = 0u; stepIndex < maximumSteps && hitStateInOut.rayDistanceMeters < maximumRayDistanceMeters;
         ++stepIndex) {
        const float3 samplePoint = rayOriginChartMeters + rayDirectionChartUnit * hitStateInOut.rayDistanceMeters;
        const SparseSdfRingQuery query = sampleSparseSdfBrickPoolCached(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, samplePoint,
            resolveFirstCandidateSparseSdfRing(gridUniforms, samplePoint), indirectionCacheInOut);
        const bool useAnalyticalFallback =
            !query.valid || query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel ||
            query.slotIndex == sparseSdfBrickSolidInteriorSentinel;
        if (!useAnalyticalFallback && query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            hitStateInOut.previousRayDistanceMeters = hitStateInOut.rayDistanceMeters;
            hitStateInOut.previousSignedDistanceMeters = max(query.brickEdgeMeters * 0.5, 0.25);
            hitStateInOut.rayDistanceMeters += computeBrickSlabExitDistanceMetersFast(
                samplePoint, rayDirectionChartUnit, inverseRayDirection, query.brickCoordinate, query.brickEdgeMeters);
            continue;
        }

        const float signedDistanceMeters =
            useAnalyticalFallback
                ? evaluateAnalyticalHeightfieldSdfMeters(samplePoint)
                : (hitStateInOut.rayDistanceMeters > 96.0
                       ? blendBrickSdfWithBandAConvergence(samplePoint, query.signedDistanceMeters)
                       : query.signedDistanceMeters);
        const float hitToleranceMeters = 0.002 + 0.00075 * hitStateInOut.rayDistanceMeters;
        if (signedDistanceMeters <= hitToleranceMeters) {
            if (allowInitialInsideEscape && stepIndex == 0u && signedDistanceMeters < -0.25) {
                hitStateInOut.rayDistanceMeters += max(useAnalyticalFallback ? 0.25 : query.voxelSizeMeters, 0.25);
                continue;
            }
            hitStateInOut.foundHit = true;
            hitStateInOut.hitUsedHeightfieldFallback = useAnalyticalFallback;
            hitStateInOut.hitRingIndex = query.valid ? query.ringIndex : (sparseSdfRingCount - 1u);
            hitStateInOut.hitToleranceAtBreakMeters = hitToleranceMeters;
            hitStateInOut.hitVoxelSizeMeters = useAnalyticalFallback ? 0.5 : query.voxelSizeMeters;
            break;
        }
        hitStateInOut.previousRayDistanceMeters = hitStateInOut.rayDistanceMeters;
        hitStateInOut.previousSignedDistanceMeters = signedDistanceMeters;
        const float voxelSizeMeters = useAnalyticalFallback ? 0.5 : query.voxelSizeMeters;
        const float minimumStep = max(voxelSizeMeters * 0.18, 0.015 * (1.0 + 0.02 * hitStateInOut.rayDistanceMeters));
        hitStateInOut.rayDistanceMeters += max(signedDistanceMeters * 0.62, minimumStep);
    }
}

float refineCoarseBrickHitSecantMeters(float3 rayOriginChartMeters, float3 rayDirectionChartUnit,
                                       float maximumRayDistanceMeters, CoarseRaymarchHitState hitState,
                                       inout SparseSdfIndirectionCache indirectionCacheInOut) {
    float lowDistanceMeters = hitState.previousRayDistanceMeters;
    float highDistanceMeters = hitState.rayDistanceMeters;
    float lowSignedDistanceMeters = max(hitState.previousSignedDistanceMeters, 0.0);
    float highSignedDistanceMeters = evaluateRaymarchDistanceScalar(
        rayOriginChartMeters + rayDirectionChartUnit * highDistanceMeters, highDistanceMeters,
        hitState.hitUsedHeightfieldFallback, indirectionCacheInOut);
    if (highSignedDistanceMeters >= 0.0) {
        const float probeDistanceMeters =
            min(highDistanceMeters + max(hitState.hitToleranceAtBreakMeters * 1.5, 0.01), maximumRayDistanceMeters);
        const float probeSignedDistanceMeters = evaluateRaymarchDistanceScalar(
            rayOriginChartMeters + rayDirectionChartUnit * probeDistanceMeters, probeDistanceMeters,
            hitState.hitUsedHeightfieldFallback, indirectionCacheInOut);
        if (probeSignedDistanceMeters < highSignedDistanceMeters) {
            lowDistanceMeters = highDistanceMeters;
            lowSignedDistanceMeters = highSignedDistanceMeters;
            highDistanceMeters = probeDistanceMeters;
            highSignedDistanceMeters = probeSignedDistanceMeters;
        }
    }
    if (highSignedDistanceMeters < 0.0 && lowSignedDistanceMeters > 0.0) {
        [unroll]
        for (uint refineIndex = 0u; refineIndex < 5u; ++refineIndex) {
            const float midpointDistanceMeters = computeClampedSecantMidpointMeters(
                lowDistanceMeters, highDistanceMeters, lowSignedDistanceMeters, highSignedDistanceMeters);
            const float midpointSignedDistanceMeters = evaluateRaymarchDistanceScalar(
                rayOriginChartMeters + rayDirectionChartUnit * midpointDistanceMeters, midpointDistanceMeters,
                hitState.hitUsedHeightfieldFallback, indirectionCacheInOut);
            updateRootBracketInterval(midpointDistanceMeters, midpointSignedDistanceMeters, lowDistanceMeters,
                                      lowSignedDistanceMeters, highDistanceMeters, highSignedDistanceMeters);
        }
        return 0.5 * (lowDistanceMeters + highDistanceMeters);
    }
    return hitState.rayDistanceMeters;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if ((gridUniforms.clipmapDimensionsAndCounts.w & 1u) == 0u) {
        return;
    }
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    if (threadIdentifier.x >= viewportExtent.x || threadIdentifier.y >= viewportExtent.y) {
        return;
    }
    const uint2 pixelCoordinate = threadIdentifier.xy + cameraFrame.targetAndViewportDimensions.zw;
    const uint targetWidth = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeight = cameraFrame.targetAndViewportDimensions.y;
    if (pixelCoordinate.x >= targetWidth || pixelCoordinate.y >= targetHeight) {
        return;
    }

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    float3 rayOriginChartMeters;
    float3 rayDirectionChartUnit;
    computeBandAChartRayOriginAndDirection(rayFrame, surfaceUniforms.eyeMetersAndRadius, rayOriginChartMeters,
                                           rayDirectionChartUnit);

    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const float bandAOuterRadiusMeters = max(gridUniforms.chartSouthWorldAndBandAOuter.w, 142.0);

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
    const uint existingDepthBits = visibilityDepthBuffer[pixelLinearIndex];
    float maximumRayDistanceMeters = bandAOuterRadiusMeters;
    if (existingDepthBits != 0u) {
        const float existingLinearDepthMeters =
            convertVisibilityDepthToLinearMeters(asfloat(existingDepthBits), nearPlaneMeters, farPlaneMeters);
        maximumRayDistanceMeters =
            min(maximumRayDistanceMeters, existingLinearDepthMeters * length(rayFrame.centerRay) + 0.02);
    }
    if (maximumRayDistanceMeters <= nearPlaneMeters) {
        return;
    }

    const float3 inverseRayDirection = computeSafeInverseRayDirection(rayDirectionChartUnit);
    float startDistanceMeters = nearPlaneMeters;
    if (gridUniforms.activeBrickVerticalBoundsAndLapseRate.z > 0.5) {
        const float slabMaximumY = gridUniforms.activeBrickVerticalBoundsAndLapseRate.y;
        if (rayOriginChartMeters.y > slabMaximumY) {
            if (rayDirectionChartUnit.y >= -1.0e-5) {
                return;
            }
            const float entryDistance = (slabMaximumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            if (entryDistance > maximumRayDistanceMeters) {
                return;
            }
            startDistanceMeters = max(startDistanceMeters, entryDistance);
        }
    }

    CoarseRaymarchHitState hitState;
    hitState.foundHit = false;
    hitState.hitUsedHeightfieldFallback = false;
    hitState.hitRingIndex = 0u;
    hitState.rayDistanceMeters = startDistanceMeters;
    hitState.previousRayDistanceMeters = startDistanceMeters;
    hitState.previousSignedDistanceMeters = 1.0;
    hitState.hitToleranceAtBreakMeters = 0.004;
    hitState.hitVoxelSizeMeters = 0.5;
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();

    traceCoarseSparseSdfRay(rayOriginChartMeters, rayDirectionChartUnit, inverseRayDirection, maximumRayDistanceMeters,
                            224u, true, hitState, indirectionCache);

    float refinedRayDistanceMeters = hitState.rayDistanceMeters;
    float refineCrossfadeWeight = 1.0;
    bool hasAnalyticallyRefinedHit = false;
    if (hitState.foundHit && !hitState.hitUsedHeightfieldFallback && hitState.rayDistanceMeters < 48.0) {
        const float coarseRayDistanceMeters = hitState.rayDistanceMeters;
        float candidateRefinedDistance = coarseRayDistanceMeters;
        float resumeDistance = coarseRayDistanceMeters;
        bool hadSharpBlocks = false;
        if (tryRefineSharpVolumeStackRayHit(gridUniforms, columnContextClipmap, stackRecipes, stratigraphyRecords,
                                            rayOriginChartMeters, rayDirectionChartUnit, nearPlaneMeters,
                                            maximumRayDistanceMeters, coarseRayDistanceMeters,
                                            hitState.hitVoxelSizeMeters, candidateRefinedDistance, resumeDistance,
                                            hadSharpBlocks)) {
            if (hadSharpBlocks) {
                refinedRayDistanceMeters = candidateRefinedDistance;
                refineCrossfadeWeight = smoothstep(40.0, 48.0, coarseRayDistanceMeters);
                hasAnalyticallyRefinedHit = true;
            }
        } else {
            // Keep previousRayDistanceMeters strictly prior to coarseRayDistanceMeters so secant bracketing never
            // collapses inside a negative solid brick if the graze continuation hits immediately.
            hitState.foundHit = false;
            hitState.rayDistanceMeters = resumeDistance;
            traceCoarseSparseSdfRay(rayOriginChartMeters, rayDirectionChartUnit, inverseRayDirection,
                                    maximumRayDistanceMeters, 128u, false, hitState, indirectionCache);
        }
    }

    if (!hitState.foundHit && hitState.rayDistanceMeters < maximumRayDistanceMeters) {
        const float rescueStep = max((maximumRayDistanceMeters - hitState.rayDistanceMeters) * (1.0 / 16.0), 0.25);
        [loop]
        for (uint rescueIndex = 0u; rescueIndex < 16u && hitState.rayDistanceMeters < maximumRayDistanceMeters;
             ++rescueIndex) {
            const float rescueSignedDistance = evaluateAnalyticalHeightfieldSdfMeters(
                rayOriginChartMeters + rayDirectionChartUnit * hitState.rayDistanceMeters);
            const float rescueTolerance = 0.02 + 0.001 * hitState.rayDistanceMeters;
            if (rescueSignedDistance <= rescueTolerance) {
                hitState.foundHit = true;
                hitState.hitUsedHeightfieldFallback = true;
                hitState.hitRingIndex = sparseSdfRingCount - 1u;
                hitState.hitToleranceAtBreakMeters = rescueTolerance;
                break;
            }
            hitState.previousRayDistanceMeters = hitState.rayDistanceMeters;
            hitState.previousSignedDistanceMeters = rescueSignedDistance;
            hitState.rayDistanceMeters += max(rescueSignedDistance * 0.62, rescueStep);
        }
    }
    if (!hitState.foundHit) {
        return;
    }

    float finalRayDistanceMeters = refinedRayDistanceMeters;
    if (!hasAnalyticallyRefinedHit || refineCrossfadeWeight > 1.0e-4) {
        const float coarseSecantDistanceMeters = refineCoarseBrickHitSecantMeters(
            rayOriginChartMeters, rayDirectionChartUnit, maximumRayDistanceMeters, hitState, indirectionCache);
        finalRayDistanceMeters =
            hasAnalyticallyRefinedHit
                ? lerp(refinedRayDistanceMeters, coarseSecantDistanceMeters, refineCrossfadeWeight)
                : coarseSecantDistanceMeters;
    }

    const float3 hitChartPointMeters = rayOriginChartMeters + rayDirectionChartUnit * finalRayDistanceMeters;
    float3 hitOutwardUnit;
    const float3 hitEyeRelativeMeters = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, hitChartPointMeters.xz, hitChartPointMeters.y, hitOutwardUnit);
    const float4 clipPosition = mul(surfaceUniforms.viewProjection, float4(hitEyeRelativeMeters, 1.0));
    const float hitDeviceDepth = clipPosition.w > 1.0e-5 ? (clipPosition.z / clipPosition.w) : 0.0;
    const uint hitDepthBits = asuint(hitDeviceDepth);
    if (hitDeviceDepth <= 0.0 || hitDepthBits <= existingDepthBits) {
        return;
    }

    visibilityDepthBuffer[pixelLinearIndex] = hitDepthBits;
    visibilityPayloadTexture.Store(
        pixelCoordinate,
        uint2((visibilityChannelSparseSignedDistanceField << visibilityChannelShiftBits) |
                  (hitState.hitRingIndex & 0xFFu),
              asuint(finalRayDistanceMeters)));
}
