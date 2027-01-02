// Cohesive Band A (0..142 m cylindrical) GPU Sparse 3D SDF Compute Raymarcher Pass 1b (563 lines) into Unified
// Visibility Channel 6: ultra-thin pure-texture sphere-tracer (zero VolumeStack code linked -> zero register spill)
// accelerated by 1/4-res conservative 2x2-min cone pre-trace (8x8 px guard band), hierarchical coarse-ring open-air
// stepping, bottom-up empty-air skips, cached brick-origin coordinates, bounded grazing bracketing, 2-iteration
// unclamped secant root polish, slope-culled sharp-tile tagging, and wave-ballot split compaction.
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
Texture2D<float> conePretraceStartTexture : register(t2, space0);
ByteAddressBuffer columnContextClipmap : register(t3, space0);
ByteAddressBuffer stackRecipes : register(t4, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u1, space1);
RWStructuredBuffer<uint> sharpTileIndirectDispatchBuffer : register(u2, space1);
RWStructuredBuffer<SparseSdfSharpTileRecord> sharpTileRecordsBuffer : register(u3, space1);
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
RWStructuredBuffer<uint> sharpTileIndirectDispatchBuffer;
RWStructuredBuffer<SparseSdfSharpTileRecord> sharpTileRecordsBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
Texture2D<float> conePretraceStartTexture;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

groupshared uint sharedColumnarPixelMaskLow;
groupshared uint sharedColumnarPixelMaskHigh;
groupshared uint sharedFacetedPixelMaskLow;
groupshared uint sharedFacetedPixelMaskHigh;
groupshared float sharedConeStartMeters[16];

struct CoarseRaymarchHitState {
    bool foundHit;
    bool hitUsedHeightfieldFallback;
    uint hitRingIndex;
    float rayDistanceMeters;
    float hitSignedDistanceMeters;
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
    if (abs(brickSignedDistanceMeters) >= 14.0) {
        return brickSignedDistanceMeters;
    }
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
    const float horizontalRaySpeed = length(rayDirectionChartUnit.xz);
    const float inverseConservativeHorizontalSpeed = 1.0 / max(horizontalRaySpeed, 0.25);
    uint grazingProbeEvents = 0u;
    bool hasSeenPositiveSignedDistance = false;
    float previousOpenAirSignedDistanceMeters = 0.0;
    [loop]
    for (uint stepIndex = 0u; stepIndex < maximumSteps && hitStateInOut.rayDistanceMeters < maximumRayDistanceMeters;
         ++stepIndex) {
        const float3 samplePoint = rayOriginChartMeters + rayDirectionChartUnit * hitStateInOut.rayDistanceMeters;
        uint naturalRing = 0u;
        const uint candidateRing =
            stepIndex == 0u
                ? resolveFirstCandidateSparseSdfRing(gridUniforms, samplePoint)
                : resolveHierarchicalOpenAirCandidateRing(gridUniforms, samplePoint,
                                                          previousOpenAirSignedDistanceMeters, naturalRing);
        if (stepIndex == 0u) {
            naturalRing = candidateRing;
        }
        const SparseSdfRingQuery query = sampleSparseSdfBrickPoolFastNoBorderBlend(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, samplePoint, candidateRing,
            indirectionCacheInOut);
        const bool useAnalyticalFallback =
            !query.valid || query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel ||
            query.slotIndex == sparseSdfBrickSolidInteriorSentinel;
        if (!useAnalyticalFallback && query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            hasSeenPositiveSignedDistance = true;
            hitStateInOut.previousRayDistanceMeters = hitStateInOut.rayDistanceMeters;
            hitStateInOut.previousSignedDistanceMeters = max(query.brickEdgeMeters * 0.5, 0.25);
            previousOpenAirSignedDistanceMeters = hitStateInOut.previousSignedDistanceMeters;
            hitStateInOut.rayDistanceMeters += computeEmptyAirSkipDistanceMeters(
                gridUniforms, sparseSdfIndirectionClipmap, samplePoint, rayDirectionChartUnit, inverseRayDirection,
                query);
            continue;
        }

        const float signedDistanceMeters =
            useAnalyticalFallback
                ? evaluateAnalyticalHeightfieldSdfMeters(samplePoint)
                : (hitStateInOut.rayDistanceMeters > 96.0
                       ? blendBrickSdfWithBandAConvergence(samplePoint, query.signedDistanceMeters)
                       : query.signedDistanceMeters);

        const float hitToleranceMeters = 0.002 + 0.00075 * hitStateInOut.rayDistanceMeters;
        const float voxelSizeMeters = useAnalyticalFallback ? 0.5 : query.voxelSizeMeters;
        const float minimumStep = max(voxelSizeMeters * 0.30, 0.022 + 0.0010 * hitStateInOut.rayDistanceMeters);

        if (signedDistanceMeters <= hitToleranceMeters) {
            if (allowInitialInsideEscape && !hasSeenPositiveSignedDistance && stepIndex < 8u &&
                signedDistanceMeters < -0.05) {
                hitStateInOut.rayDistanceMeters += max(abs(signedDistanceMeters) * 0.85, max(voxelSizeMeters, 0.25));
                continue;
            }
            float recordedHitSignedDistanceMeters = signedDistanceMeters;
            if (signedDistanceMeters > 0.0) {
                const bool alreadyDiverging =
                    stepIndex > 0u && signedDistanceMeters > hitStateInOut.previousSignedDistanceMeters + 1.0e-4;
                if (alreadyDiverging || grazingProbeEvents >= 2u) {
                    hitStateInOut.previousRayDistanceMeters = hitStateInOut.rayDistanceMeters;
                    hitStateInOut.previousSignedDistanceMeters = signedDistanceMeters;
                    previousOpenAirSignedDistanceMeters = signedDistanceMeters;
                    hitStateInOut.rayDistanceMeters += max(signedDistanceMeters * 0.85, minimumStep);
                    continue;
                }
                ++grazingProbeEvents;

                float bestRayDistanceMeters = hitStateInOut.rayDistanceMeters;
                float bestSignedDistanceMeters = signedDistanceMeters;
                float grazingDistanceMeters = hitStateInOut.rayDistanceMeters;
                const float grazingStepMeters =
                    clamp(max(hitToleranceMeters * 2.5, voxelSizeMeters * 0.16), 0.015, 0.32);
                bool crossedZero = false;
                bool divergedPastSilhouette = false;
                [loop]
                for (uint grazeStepIndex = 0u;
                     grazeStepIndex < 3u && grazingDistanceMeters < maximumRayDistanceMeters; ++grazeStepIndex) {
                    const float stepIncrementMeters =
                        min(grazingStepMeters * (1.0 + 0.55 * float(grazeStepIndex)), max(voxelSizeMeters * 0.5, 0.04));
                    const float nextGrazingDistanceMeters =
                        min(grazingDistanceMeters + stepIncrementMeters, maximumRayDistanceMeters);
                    const float nextSignedDistanceMeters = evaluateRaymarchDistanceScalar(
                        rayOriginChartMeters + rayDirectionChartUnit * nextGrazingDistanceMeters,
                        nextGrazingDistanceMeters, useAnalyticalFallback, indirectionCacheInOut);
                    if (nextSignedDistanceMeters <= 0.0) {
                        hitStateInOut.previousRayDistanceMeters = bestRayDistanceMeters;
                        hitStateInOut.previousSignedDistanceMeters = bestSignedDistanceMeters;
                        hitStateInOut.rayDistanceMeters = nextGrazingDistanceMeters;
                        recordedHitSignedDistanceMeters = nextSignedDistanceMeters;
                        crossedZero = true;
                        break;
                    }
                    if (nextSignedDistanceMeters > bestSignedDistanceMeters + 1.0e-4) {
                        if (bestSignedDistanceMeters < hitToleranceMeters * 0.5) {
                            const float midpointGrazingDistanceMeters =
                                0.5 * (bestRayDistanceMeters + nextGrazingDistanceMeters);
                            const float midpointSignedDistanceMeters = evaluateRaymarchDistanceScalar(
                                rayOriginChartMeters + rayDirectionChartUnit * midpointGrazingDistanceMeters,
                                midpointGrazingDistanceMeters, useAnalyticalFallback, indirectionCacheInOut);
                            if (midpointSignedDistanceMeters <= 0.0) {
                                hitStateInOut.previousRayDistanceMeters = bestRayDistanceMeters;
                                hitStateInOut.previousSignedDistanceMeters = bestSignedDistanceMeters;
                                hitStateInOut.rayDistanceMeters = midpointGrazingDistanceMeters;
                                recordedHitSignedDistanceMeters = midpointSignedDistanceMeters;
                                crossedZero = true;
                                break;
                            }
                        }
                        hitStateInOut.previousRayDistanceMeters = bestRayDistanceMeters;
                        hitStateInOut.previousSignedDistanceMeters = bestSignedDistanceMeters;
                        hitStateInOut.rayDistanceMeters =
                            min(nextGrazingDistanceMeters + minimumStep * 0.5, maximumRayDistanceMeters);
                        divergedPastSilhouette = true;
                        break;
                    }
                    bestRayDistanceMeters = nextGrazingDistanceMeters;
                    bestSignedDistanceMeters = nextSignedDistanceMeters;
                    grazingDistanceMeters = nextGrazingDistanceMeters;
                }
                if (divergedPastSilhouette) {
                    previousOpenAirSignedDistanceMeters = hitStateInOut.previousSignedDistanceMeters;
                    continue;
                }
                if (!crossedZero) {
                    if (bestSignedDistanceMeters > hitToleranceMeters * 0.35 &&
                        grazingDistanceMeters < maximumRayDistanceMeters) {
                        hitStateInOut.previousRayDistanceMeters = bestRayDistanceMeters;
                        hitStateInOut.previousSignedDistanceMeters = bestSignedDistanceMeters;
                        previousOpenAirSignedDistanceMeters = bestSignedDistanceMeters;
                        hitStateInOut.rayDistanceMeters =
                            min(grazingDistanceMeters + minimumStep * 0.5, maximumRayDistanceMeters);
                        continue;
                    }
                    hitStateInOut.rayDistanceMeters = bestRayDistanceMeters;
                    recordedHitSignedDistanceMeters = bestSignedDistanceMeters;
                }
            }
            hitStateInOut.foundHit = true;
            hitStateInOut.hitUsedHeightfieldFallback = useAnalyticalFallback;
            hitStateInOut.hitRingIndex = query.valid ? query.ringIndex : (sparseSdfRingCount - 1u);
            hitStateInOut.hitSignedDistanceMeters = recordedHitSignedDistanceMeters;
            hitStateInOut.hitToleranceAtBreakMeters = hitToleranceMeters;
            hitStateInOut.hitVoxelSizeMeters = voxelSizeMeters;
            break;
        }

        hasSeenPositiveSignedDistance = true;
        const float stepFactor = signedDistanceMeters > voxelSizeMeters * 2.0 ? 0.94 : 0.82;
        float stepDistanceMeters = max(signedDistanceMeters * stepFactor, minimumStep);
        if (candidateRing > naturalRing) {
            stepDistanceMeters = min(stepDistanceMeters, max(signedDistanceMeters - voxelSizeMeters * 0.5, minimumStep));
        }
        // Inside any non-empty brick (baked ALLOC or UNBAKED_HF), column-projected 2.5D SDF values
        // (y - h(x, z)) / sqrt(1 + slope^2) can grossly overestimate horizontal distance to an adjacent sheer cliff
        // or spire wall. Cap horizontal travel per step so rays never tunnel through vertical rock massifs!
        const float nonEmptyHorizontalCapMeters =
            useAnalyticalFallback
                ? clamp(0.45 + 0.015 * hitStateInOut.rayDistanceMeters, 0.45, 1.75)
                : clamp(query.brickEdgeMeters * 0.35, 0.45, 1.75);
        const float maximumSafeNonEmptyStepMeters = nonEmptyHorizontalCapMeters * inverseConservativeHorizontalSpeed;
        stepDistanceMeters = min(stepDistanceMeters, max(maximumSafeNonEmptyStepMeters, minimumStep));
        hitStateInOut.previousRayDistanceMeters = hitStateInOut.rayDistanceMeters;
        hitStateInOut.previousSignedDistanceMeters = signedDistanceMeters;
        previousOpenAirSignedDistanceMeters = min(signedDistanceMeters, maximumSafeNonEmptyStepMeters);
        hitStateInOut.rayDistanceMeters += stepDistanceMeters;
    }
}

float refineCoarseBrickHitSecantMeters(float3 rayOriginChartMeters, float3 rayDirectionChartUnit,
                                       float maximumRayDistanceMeters, CoarseRaymarchHitState hitState,
                                       inout SparseSdfIndirectionCache indirectionCacheInOut) {
    float lowDistanceMeters = hitState.previousRayDistanceMeters;
    float highDistanceMeters = hitState.rayDistanceMeters;
    float lowSignedDistanceMeters = max(hitState.previousSignedDistanceMeters, 0.0);
    float highSignedDistanceMeters = hitState.hitSignedDistanceMeters;
    if (highSignedDistanceMeters >= 0.0) {
        const float probeStepMeters = max(hitState.hitToleranceAtBreakMeters * 2.0, 0.016);
        [loop]
        for (uint probeIndex = 0u;
             probeIndex < 3u && highSignedDistanceMeters >= 0.0 && highDistanceMeters < maximumRayDistanceMeters;
             ++probeIndex) {
            const float probeDistanceMeters =
                min(highDistanceMeters + probeStepMeters * float(probeIndex + 1u), maximumRayDistanceMeters);
            const float probeSignedDistanceMeters = evaluateRaymarchDistanceScalar(
                rayOriginChartMeters + rayDirectionChartUnit * probeDistanceMeters, probeDistanceMeters,
                hitState.hitUsedHeightfieldFallback, indirectionCacheInOut);
            if (probeSignedDistanceMeters < highSignedDistanceMeters) {
                lowDistanceMeters = highDistanceMeters;
                lowSignedDistanceMeters = highSignedDistanceMeters;
                highDistanceMeters = probeDistanceMeters;
                highSignedDistanceMeters = probeSignedDistanceMeters;
            } else {
                break;
            }
        }
    }
    if (highSignedDistanceMeters < 0.0 && lowSignedDistanceMeters > 0.0) {
        [loop]
        for (uint refineIndex = 0u; refineIndex < 2u; ++refineIndex) {
            const float midpointDistanceMeters = computeClampedSecantMidpointMeters(
                lowDistanceMeters, highDistanceMeters, lowSignedDistanceMeters, highSignedDistanceMeters);
            const float midpointSignedDistanceMeters = evaluateRaymarchDistanceScalar(
                rayOriginChartMeters + rayDirectionChartUnit * midpointDistanceMeters, midpointDistanceMeters,
                hitState.hitUsedHeightfieldFallback, indirectionCacheInOut);
            updateRootBracketInterval(midpointDistanceMeters, midpointSignedDistanceMeters, lowDistanceMeters,
                                      lowSignedDistanceMeters, highDistanceMeters, highSignedDistanceMeters);
        }
        return computeUnclampedSecantRootMeters(
            lowDistanceMeters, highDistanceMeters, lowSignedDistanceMeters, highSignedDistanceMeters);
    }
    return hitState.rayDistanceMeters;
}

uint traceAndWriteBandAPixel(uint2 pixelCoordinate, uint targetWidth, uint gridFlags, float coneSafeStartMeters) {
    if (coneSafeStartMeters >= sparseSdfConePretraceMissDistanceMeters * 0.5) {
        return 0u;
    }

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    float3 rayOriginChartMeters;
    float3 rayDirectionChartUnit;
    computeBandAChartRayOriginAndDirection(rayFrame, surfaceUniforms.eyeMetersAndRadius, rayOriginChartMeters,
                                           rayDirectionChartUnit);

    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const uint pixelLinearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
    const uint existingDepthBits = visibilityDepthBuffer[pixelLinearIndex];
    float externalMaximumDistanceMeters = farPlaneMeters;
    if (existingDepthBits != 0u) {
        const float existingLinearDepthMeters =
            convertVisibilityDepthToLinearMeters(asfloat(existingDepthBits), nearPlaneMeters, farPlaneMeters);
        externalMaximumDistanceMeters =
            min(externalMaximumDistanceMeters, existingLinearDepthMeters * length(rayFrame.centerRay) + 0.02);
    }

    const float3 inverseRayDirection = computeSafeInverseRayDirection(rayDirectionChartUnit);
    float startDistanceMeters = nearPlaneMeters;
    float maximumRayDistanceMeters = 0.0;
    if (!computeBandACylinderAndSlabRayBounds(gridUniforms, rayOriginChartMeters, rayDirectionChartUnit,
                                              inverseRayDirection, nearPlaneMeters, farPlaneMeters,
                                              externalMaximumDistanceMeters, startDistanceMeters,
                                              maximumRayDistanceMeters)) {
        return 0u;
    }

    startDistanceMeters = max(startDistanceMeters, coneSafeStartMeters);
    if (maximumRayDistanceMeters <= startDistanceMeters) {
        return 0u;
    }

    CoarseRaymarchHitState hitState;
    hitState.foundHit = false;
    hitState.hitUsedHeightfieldFallback = false;
    hitState.hitRingIndex = 0u;
    hitState.rayDistanceMeters = startDistanceMeters;
    hitState.hitSignedDistanceMeters = 0.0;
    hitState.previousRayDistanceMeters = startDistanceMeters;
    hitState.previousSignedDistanceMeters = 0.0;
    hitState.hitToleranceAtBreakMeters = 0.004;
    hitState.hitVoxelSizeMeters = 0.5;
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();

    traceCoarseSparseSdfRay(rayOriginChartMeters, rayDirectionChartUnit, inverseRayDirection, maximumRayDistanceMeters,
                            144u, true, hitState, indirectionCache);

    if (!hitState.foundHit && hitState.rayDistanceMeters < maximumRayDistanceMeters) {
        const float remainingSpanMeters = max(maximumRayDistanceMeters - hitState.rayDistanceMeters, 0.0);
        const float horizontalRescueCapMeters = 1.75 / max(length(rayDirectionChartUnit.xz), 0.25);
        const float maximumRescueStepMeters =
            min(max(3.5, remainingSpanMeters * (1.0 / 60.0)), max(horizontalRescueCapMeters, remainingSpanMeters * (1.0 / 60.0)));
        const float rescueStep = clamp(remainingSpanMeters * (1.0 / 64.0), 0.25, maximumRescueStepMeters);
        [loop]
        for (uint rescueIndex = 0u; rescueIndex < 64u && hitState.rayDistanceMeters < maximumRayDistanceMeters;
             ++rescueIndex) {
            const float rescueSignedDistance = evaluateAnalyticalHeightfieldSdfMeters(
                rayOriginChartMeters + rayDirectionChartUnit * hitState.rayDistanceMeters);
            const float rescueTolerance = 0.02 + 0.001 * hitState.rayDistanceMeters;
            if (rescueSignedDistance <= 0.0) {
                hitState.foundHit = true;
                hitState.hitUsedHeightfieldFallback = true;
                hitState.hitRingIndex = sparseSdfRingCount - 1u;
                hitState.hitSignedDistanceMeters = rescueSignedDistance;
                hitState.hitToleranceAtBreakMeters = rescueTolerance;
                hitState.hitVoxelSizeMeters = 0.5;
                break;
            }
            if (rescueSignedDistance <= rescueTolerance) {
                const float probeDistanceMeters = min(hitState.rayDistanceMeters + 0.35, maximumRayDistanceMeters);
                const float probeSignedDistance = evaluateAnalyticalHeightfieldSdfMeters(
                    rayOriginChartMeters + rayDirectionChartUnit * probeDistanceMeters);
                if (probeSignedDistance <= 0.0) {
                    hitState.previousRayDistanceMeters = hitState.rayDistanceMeters;
                    hitState.previousSignedDistanceMeters = rescueSignedDistance;
                    hitState.rayDistanceMeters = probeDistanceMeters;
                    hitState.hitSignedDistanceMeters = probeSignedDistance;
                    hitState.foundHit = true;
                    hitState.hitUsedHeightfieldFallback = true;
                    hitState.hitRingIndex = sparseSdfRingCount - 1u;
                    hitState.hitToleranceAtBreakMeters = rescueTolerance;
                    hitState.hitVoxelSizeMeters = 0.5;
                    break;
                }
            }
            hitState.previousRayDistanceMeters = hitState.rayDistanceMeters;
            hitState.previousSignedDistanceMeters = rescueSignedDistance;
            hitState.rayDistanceMeters += min(max(rescueSignedDistance * 0.68, rescueStep), maximumRescueStepMeters);
        }
    }
    if (!hitState.foundHit) {
        return 0u;
    }

    uint sharpFeatureKind = 0u;
    const bool anySharpRecipesEnabled =
        (gridFlags & (sparseSdfGridFlagHasColumnarRecipes | sparseSdfGridFlagHasFacetedRecipes)) != 0u;
    if (anySharpRecipesEnabled && !hitState.hitUsedHeightfieldFallback &&
        hitState.rayDistanceMeters < sparseSdfSharpAnalyticalCutoffMeters) {
        const float3 roughHitPointMeters = rayOriginChartMeters + rayDirectionChartUnit * hitState.rayDistanceMeters;
        float localSlopeGradient = 0.0;
        const uint packedMetadata = sampleNearestColumnMetadataAndSlopeCloseRange(
            gridUniforms, columnContextClipmap, roughHitPointMeters.xz, localSlopeGradient);
        sharpFeatureKind = loadRecipeSharpFeatureKindForSlope(stackRecipes, packedMetadata & 0x3FFu, localSlopeGradient);
        if ((sharpFeatureKind == 1u && (gridFlags & sparseSdfGridFlagHasColumnarRecipes) == 0u) ||
            (sharpFeatureKind == 2u && (gridFlags & sparseSdfGridFlagHasFacetedRecipes) == 0u)) {
            sharpFeatureKind = 0u;
        }
    }

    const float finalRayDistanceMeters = refineCoarseBrickHitSecantMeters(
        rayOriginChartMeters, rayDirectionChartUnit, maximumRayDistanceMeters, hitState, indirectionCache);
    if (finalRayDistanceMeters >= sparseSdfSharpAnalyticalCutoffMeters) {
        sharpFeatureKind = 0u;
    }

    const float3 hitChartPointMeters = rayOriginChartMeters + rayDirectionChartUnit * finalRayDistanceMeters;
    float3 hitOutwardUnit;
    const float3 hitEyeRelativeMeters = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, hitChartPointMeters.xz, hitChartPointMeters.y, hitOutwardUnit);
    const float4 clipPosition = mul(surfaceUniforms.viewProjection, float4(hitEyeRelativeMeters, 1.0));
    const float hitDeviceDepth = clipPosition.w > 1.0e-5 ? (clipPosition.z / clipPosition.w) : 0.0;
    const uint hitDepthBits = asuint(hitDeviceDepth);
    if (hitDeviceDepth <= 0.0 || hitDepthBits <= existingDepthBits) {
        return 0u;
    }

    uint payloadHeader = (visibilityChannelSparseSignedDistanceField << visibilityChannelShiftBits) |
                         (hitState.hitRingIndex & sparseSdfPayloadRingMask);
    if (hitState.hitUsedHeightfieldFallback) {
        payloadHeader |= sparseSdfPayloadHeightfieldFallbackFlag;
    }
    // Leave sparseSdfPayloadSharpAnalyticalFlag unset until Pass 1c writes a valid resolvedSurfaceBuffer record
    // so sharp-tile overflow or disabled sharp kinds never cause Pass 2 to read uninitialized memory.
    if (existingDepthBits == 0u) {
        payloadHeader |= sparseSdfPayloadBackgroundWasSkyFlag;
    }

    visibilityDepthBuffer[pixelLinearIndex] = hitDepthBits;
    visibilityPayloadTexture.Store(pixelCoordinate, uint2(payloadHeader, asuint(finalRayDistanceMeters)));
    return sharpFeatureKind;
}

void appendCompactedSharpTile(uint indirectCounterWordIndex, uint tileRecordBaseOffset, uint sharpTileCapacityPerKind,
                              uint2 groupIdentifier, uint maskLow, uint maskHigh, uint reservedFlagBit) {
    uint tileSlot = 0u;
    InterlockedAdd(sharpTileIndirectDispatchBuffer[indirectCounterWordIndex], 1u, tileSlot);
    if (tileSlot < sharpTileCapacityPerKind) {
        SparseSdfSharpTileRecord tileRecord;
        tileRecord.packedTileCoordinate = (groupIdentifier.y << 16u) | (groupIdentifier.x & 0xFFFFu);
        tileRecord.reservedFlags = reservedFlagBit;
        tileRecord.pixelMaskLow = maskLow;
        tileRecord.pixelMaskHigh = maskHigh;
        sharpTileRecordsBuffer[tileRecordBaseOffset + tileSlot] = tileRecord;
    }
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID, uint groupThreadIndex : SV_GroupIndex) {
    const uint gridFlags = gridUniforms.clipmapDimensionsAndCounts.w;
    if ((gridFlags & 1u) == 0u) {
        return;
    }
    const bool anySharpRecipesEnabled =
        (gridFlags & (sparseSdfGridFlagHasColumnarRecipes | sparseSdfGridFlagHasFacetedRecipes)) != 0u;
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    const int2 maximumPretraceCoordinate = int2(((viewportExtent + uint2(3u, 3u)) >> 2u) - uint2(1u, 1u));

    // Cooperatively load the 4x4 1/4-res pretrace neighborhood (2x2 interior + 1-tile apron for an 8x8 pixel group).
    if (groupThreadIndex < 16u) {
        const int localOffsetX = int(groupThreadIndex & 3u) - 1;
        const int localOffsetY = int(groupThreadIndex >> 2u) - 1;
        const int2 pretraceCoordinate =
            clamp(int2(groupIdentifier.xy * 2u) + int2(localOffsetX, localOffsetY), int2(0, 0),
                  maximumPretraceCoordinate);
        sharedConeStartMeters[groupThreadIndex] =
            conePretraceStartTexture.Load(int3(pretraceCoordinate.x, pretraceCoordinate.y, 0));
    }
    if (anySharpRecipesEnabled && groupThreadIndex == 0u) {
        sharedColumnarPixelMaskLow = 0u;
        sharedColumnarPixelMaskHigh = 0u;
        sharedFacetedPixelMaskLow = 0u;
        sharedFacetedPixelMaskHigh = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    // Quadrant-centered 2x2 1/4-res pretrace min (8x8 px = >= 2 px conservative guard band on every side).
    const uint quadrantX = (groupThreadIdentifier.x + 2u) >> 2u;
    const uint quadrantY = (groupThreadIdentifier.y + 2u) >> 2u;
    const uint firstRowIndex = quadrantY * 4u + quadrantX;
    const uint secondRowIndex = firstRowIndex + 4u;
    const float coneSafeStartMeters = min(
        min(sharedConeStartMeters[firstRowIndex], sharedConeStartMeters[firstRowIndex + 1u]),
        min(sharedConeStartMeters[secondRowIndex], sharedConeStartMeters[secondRowIndex + 1u]));

    const uint2 pixelCoordinate = threadIdentifier.xy + cameraFrame.targetAndViewportDimensions.zw;
    const uint targetWidth = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeight = cameraFrame.targetAndViewportDimensions.y;
    const bool pixelInBounds = threadIdentifier.x < viewportExtent.x && threadIdentifier.y < viewportExtent.y &&
                               pixelCoordinate.x < targetWidth && pixelCoordinate.y < targetHeight;

    uint sharpFeatureKind = 0u;
    if (pixelInBounds) {
        sharpFeatureKind = traceAndWriteBandAPixel(pixelCoordinate, targetWidth, gridFlags, coneSafeStartMeters);
    }

    if (anySharpRecipesEnabled) {
        const uint localBitIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
        const uint bitMask = 1u << (localBitIndex & 31u);
        const uint columnarLowBit = (sharpFeatureKind == 1u && localBitIndex < 32u) ? bitMask : 0u;
        const uint columnarHighBit = (sharpFeatureKind == 1u && localBitIndex >= 32u) ? bitMask : 0u;
        const uint facetedLowBit = (sharpFeatureKind == 2u && localBitIndex < 32u) ? bitMask : 0u;
        const uint facetedHighBit = (sharpFeatureKind == 2u && localBitIndex >= 32u) ? bitMask : 0u;
        // Wave-ballot reduction collapses up to 64 serialized shared atomics into at most 2 lane-0 ops per 8x8 tile!
        const uint waveColumnarLow = WaveActiveBitOr(columnarLowBit);
        const uint waveColumnarHigh = WaveActiveBitOr(columnarHighBit);
        const uint waveFacetedLow = WaveActiveBitOr(facetedLowBit);
        const uint waveFacetedHigh = WaveActiveBitOr(facetedHighBit);
        uint previousMaskValue = 0u;
        if (WaveIsFirstLane()) {
            if (waveColumnarLow != 0u) {
                InterlockedOr(sharedColumnarPixelMaskLow, waveColumnarLow, previousMaskValue);
            }
            if (waveColumnarHigh != 0u) {
                InterlockedOr(sharedColumnarPixelMaskHigh, waveColumnarHigh, previousMaskValue);
            }
            if (waveFacetedLow != 0u) {
                InterlockedOr(sharedFacetedPixelMaskLow, waveFacetedLow, previousMaskValue);
            }
            if (waveFacetedHigh != 0u) {
                InterlockedOr(sharedFacetedPixelMaskHigh, waveFacetedHigh, previousMaskValue);
            }
        }
        GroupMemoryBarrierWithGroupSync();
        if (groupThreadIndex == 0u) {
            const uint sharpTileCapacityPerKind = gridUniforms.clipmapDimensionsAndCounts.z;
            const uint reservedBit = previousMaskValue == 0xFFFFFFFFu ? 1u : 0u;
            if (sharedColumnarPixelMaskLow != 0u || sharedColumnarPixelMaskHigh != 0u) {
                appendCompactedSharpTile(0u, 0u, sharpTileCapacityPerKind, groupIdentifier.xy,
                                         sharedColumnarPixelMaskLow, sharedColumnarPixelMaskHigh, reservedBit);
            }
            if (sharedFacetedPixelMaskLow != 0u || sharedFacetedPixelMaskHigh != 0u) {
                appendCompactedSharpTile(4u, sharpTileCapacityPerKind, sharpTileCapacityPerKind, groupIdentifier.xy,
                                         sharedFacetedPixelMaskLow, sharedFacetedPixelMaskHigh, reservedBit);
            }
        }
    }
}
