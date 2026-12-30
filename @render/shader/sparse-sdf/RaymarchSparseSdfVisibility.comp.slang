// Cohesive Band A (0..142 m) GPU Sparse 3D SDF Compute Raymarcher Pass 1 (265 lines) into Unified Visibility Channel 6:
// decoupled low-register sphere-tracer (zero VolumeStack/stratigraphy register pressure -> maximum GPU occupancy)
// with upward sky-slab early-out, last-brick indirection cache, first-candidate-ring DDA empty-brick skipping,
// analytical heightfield SDF fallback on unbaked/vertical-exit/solid-interior bricks (zero sky holes or cube faces),
// conservative 0.62x sphere tracing, [100..130 m] Band A<->B convergence, and bracketed 5-step secant refinement.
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
RWStructuredBuffer<uint> visibilityDepthBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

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
        maximumRayDistanceMeters = min(maximumRayDistanceMeters, existingLinearDepthMeters * length(rayFrame.centerRay) + 0.02);
    }
    if (maximumRayDistanceMeters <= nearPlaneMeters) {
        return;
    }

    const float3 inverseRayDirection = computeSafeInverseRayDirection(rayDirectionChartUnit);
    float rayDistanceMeters = nearPlaneMeters;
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
            rayDistanceMeters = max(rayDistanceMeters, entryDistance);
        }
    }

    float previousRayDistanceMeters = rayDistanceMeters;
    float previousSdfMeters = 1.0;
    bool foundHit = false;
    bool hitUsedHeightfieldFallback = false;
    bool hitAnalyticallyRefined = false;
    uint hitRingIndex = 0u;
    uint grazeRetryCount = 0u;
    float hitToleranceAtBreakMeters = 0.004;
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();

    [loop]
    for (uint stepIndex = 0u; stepIndex < 224u && rayDistanceMeters < maximumRayDistanceMeters; ++stepIndex) {
        const float3 samplePoint = rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters;
        const SparseSdfRingQuery query = sampleSparseSdfBrickPoolCached(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, samplePoint,
            resolveFirstCandidateSparseSdfRing(gridUniforms, samplePoint), indirectionCache);
        const bool useAnalyticalFallback =
            !query.valid || query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel ||
            query.slotIndex == sparseSdfBrickSolidInteriorSentinel;
        if (!useAnalyticalFallback && query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            previousRayDistanceMeters = rayDistanceMeters;
            previousSdfMeters = max(query.brickEdgeMeters * 0.5, 0.25);
            rayDistanceMeters += computeBrickSlabExitDistanceMetersFast(
                samplePoint, rayDirectionChartUnit, inverseRayDirection, query.brickCoordinate, query.brickEdgeMeters);
            continue;
        }

        const float sdfMeters = useAnalyticalFallback
                                    ? evaluateAnalyticalHeightfieldSdfMeters(samplePoint)
                                    : (rayDistanceMeters > 96.0
                                           ? blendBrickSdfWithBandAConvergence(samplePoint, query.signedDistanceMeters)
                                           : query.signedDistanceMeters);
        const float hitToleranceMeters = 0.002 + 0.00075 * rayDistanceMeters;
        if (sdfMeters <= hitToleranceMeters) {
            if (stepIndex == 0u && sdfMeters < -0.25) {
                rayDistanceMeters += max(useAnalyticalFallback ? 0.25 : query.voxelSizeMeters, 0.25);
                continue;
            }
            if (!useAnalyticalFallback && rayDistanceMeters < 48.0 && grazeRetryCount < 1u) {
                float refinedDistance = rayDistanceMeters;
                float resumeDistance = rayDistanceMeters;
                bool hadSharpBlocks = false;
                if (tryRefineSharpVolumeStackRayHit(gridUniforms, columnContextClipmap, stackRecipes,
                                                    rayOriginChartMeters, rayDirectionChartUnit, nearPlaneMeters,
                                                    maximumRayDistanceMeters, rayDistanceMeters, query.voxelSizeMeters,
                                                    refinedDistance, resumeDistance, hadSharpBlocks)) {
                    if (hadSharpBlocks) {
                        rayDistanceMeters = refinedDistance;
                        hitAnalyticallyRefined = true;
                    }
                } else {
                    ++grazeRetryCount;
                    previousRayDistanceMeters = resumeDistance;
                    previousSdfMeters = 0.25;
                    rayDistanceMeters = resumeDistance;
                    continue;
                }
            }
            foundHit = true;
            hitUsedHeightfieldFallback = useAnalyticalFallback;
            hitRingIndex = query.valid ? query.ringIndex : (sparseSdfRingCount - 1u);
            hitToleranceAtBreakMeters = hitToleranceMeters;
            break;
        }
        previousRayDistanceMeters = rayDistanceMeters;
        previousSdfMeters = sdfMeters;
        const float voxelSizeMeters = useAnalyticalFallback ? 0.5 : query.voxelSizeMeters;
        const float minimumStep = max(voxelSizeMeters * 0.18, 0.015 * (1.0 + 0.02 * rayDistanceMeters));
        rayDistanceMeters += max(sdfMeters * 0.62, minimumStep);
    }

    if (!foundHit && rayDistanceMeters < maximumRayDistanceMeters) {
        const float rescueStep = max((maximumRayDistanceMeters - rayDistanceMeters) * (1.0 / 16.0), 0.25);
        [loop]
        for (uint rescueIndex = 0u; rescueIndex < 16u && rayDistanceMeters < maximumRayDistanceMeters; ++rescueIndex) {
            const float rescueSdf =
                evaluateAnalyticalHeightfieldSdfMeters(rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters);
            const float rescueTolerance = 0.02 + 0.001 * rayDistanceMeters;
            if (rescueSdf <= rescueTolerance) {
                foundHit = true;
                hitUsedHeightfieldFallback = true;
                hitRingIndex = sparseSdfRingCount - 1u;
                hitToleranceAtBreakMeters = rescueTolerance;
                break;
            }
            previousRayDistanceMeters = rayDistanceMeters;
            previousSdfMeters = rescueSdf;
            rayDistanceMeters += max(rescueSdf * 0.62, rescueStep);
        }
    }
    if (!foundHit) {
        return;
    }

    if (!hitAnalyticallyRefined) {
        float lowDistance = previousRayDistanceMeters;
        float highDistance = rayDistanceMeters;
        float lowValue = max(previousSdfMeters, 0.0);
        float highValue = evaluateRaymarchDistanceScalar(
            rayOriginChartMeters + rayDirectionChartUnit * highDistance, highDistance, hitUsedHeightfieldFallback,
            indirectionCache);
        if (highValue >= 0.0) {
            const float probeDistance =
                min(highDistance + max(hitToleranceAtBreakMeters * 1.5, 0.01), maximumRayDistanceMeters);
            const float probeValue = evaluateRaymarchDistanceScalar(
                rayOriginChartMeters + rayDirectionChartUnit * probeDistance, probeDistance, hitUsedHeightfieldFallback,
                indirectionCache);
            if (probeValue < highValue) {
                lowDistance = highDistance;
                lowValue = highValue;
                highDistance = probeDistance;
                highValue = probeValue;
            }
        }
        if (highValue < 0.0 && lowValue > 0.0) {
            [unroll]
            for (uint refineIndex = 0u; refineIndex < 5u; ++refineIndex) {
                const float midDistance =
                    computeClampedSecantMidpointMeters(lowDistance, highDistance, lowValue, highValue);
                const float midValue = evaluateRaymarchDistanceScalar(
                    rayOriginChartMeters + rayDirectionChartUnit * midDistance, midDistance, hitUsedHeightfieldFallback,
                    indirectionCache);
                updateRootBracketInterval(midDistance, midValue, lowDistance, lowValue, highDistance, highValue);
            }
            rayDistanceMeters = 0.5 * (lowDistance + highDistance);
        }
    }

    const float3 hitChartPointMeters = rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters;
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
        uint2((visibilityChannelSparseSignedDistanceField << visibilityChannelShiftBits) | (hitRingIndex & 0xFFu),
              asuint(rayDistanceMeters)));
}
