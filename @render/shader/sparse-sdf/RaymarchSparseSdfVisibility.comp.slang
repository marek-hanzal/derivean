// Cohesive Band A (0..142 m cylindrical) GPU Sparse 3D SDF Compute Raymarcher Pass 1 (644 lines) into Unified
// Visibility Channel 6: decoupled 224-step brick-atlas sphere-tracer (zero VolumeStack code inside the outer loop) with
// horizontal cylinder outer reach, [slabMinY, slabMaxY] vertical slab exit clamping, last-brick indirection cache,
// first-candidate-ring DDA empty-brick skipping, sub-voxel Nyquist grazing-angle hit bracketing in both coarse and
// near-field analytical passes, analytical heightfield SDF fallback + 64-step adaptive rescue, and [40..48 m] crossfade.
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
            const float hitVoxelSizeMeters = useAnalyticalFallback ? 0.5 : query.voxelSizeMeters;
            if (signedDistanceMeters > 0.0) {
                // Grazing-angle hit bracketing: never halt on a positive SDF without crossing zero (prevents 0.05-0.18 m
                // discrete depth stair-steps and GTAO comb striping on rounded hilltops and gentle slopes). Take up to 6
                // short forward steps to bracket sdf <= 0 for exact secant refinement, or detect a rising grazing
                // minimum (clean silhouette miss) and continue marching past the foreground ridge/spire.
                float bestRayDistanceMeters = hitStateInOut.rayDistanceMeters;
                float bestSignedDistanceMeters = signedDistanceMeters;
                float grazingDistanceMeters = hitStateInOut.rayDistanceMeters;
                const float grazingStepMeters =
                    clamp(max(hitToleranceMeters * 2.5, hitVoxelSizeMeters * 0.16), 0.015, 0.32);
                bool crossedZero = false;
                bool divergedPastSilhouette = false;
                [loop]
                for (uint grazeStepIndex = 0u;
                     grazeStepIndex < 6u && grazingDistanceMeters < maximumRayDistanceMeters; ++grazeStepIndex) {
                    const float stepIncrementMeters =
                        min(grazingStepMeters * (1.0 + 0.35 * float(grazeStepIndex)), max(hitVoxelSizeMeters * 0.5, 0.04));
                    const float nextGrazingDistanceMeters =
                        min(grazingDistanceMeters + stepIncrementMeters, maximumRayDistanceMeters);
                    const float nextSignedDistanceMeters = evaluateRaymarchDistanceScalar(
                        rayOriginChartMeters + rayDirectionChartUnit * nextGrazingDistanceMeters,
                        nextGrazingDistanceMeters, useAnalyticalFallback, indirectionCacheInOut);
                    if (nextSignedDistanceMeters <= 0.0) {
                        hitStateInOut.previousRayDistanceMeters = bestRayDistanceMeters;
                        hitStateInOut.previousSignedDistanceMeters = bestSignedDistanceMeters;
                        hitStateInOut.rayDistanceMeters = nextGrazingDistanceMeters;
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
                                crossedZero = true;
                                break;
                            }
                        }
                        hitStateInOut.previousRayDistanceMeters = bestRayDistanceMeters;
                        hitStateInOut.previousSignedDistanceMeters = bestSignedDistanceMeters;
                        hitStateInOut.rayDistanceMeters = nextGrazingDistanceMeters;
                        divergedPastSilhouette = true;
                        break;
                    }
                    bestRayDistanceMeters = nextGrazingDistanceMeters;
                    bestSignedDistanceMeters = nextSignedDistanceMeters;
                    grazingDistanceMeters = nextGrazingDistanceMeters;
                }
                if (divergedPastSilhouette) {
                    continue;
                }
                if (!crossedZero) {
                    if (bestSignedDistanceMeters > hitToleranceMeters * 0.35 &&
                        grazingDistanceMeters < maximumRayDistanceMeters) {
                        hitStateInOut.previousRayDistanceMeters = bestRayDistanceMeters;
                        hitStateInOut.previousSignedDistanceMeters = bestSignedDistanceMeters;
                        hitStateInOut.rayDistanceMeters = grazingDistanceMeters;
                        continue;
                    }
                    hitStateInOut.rayDistanceMeters = bestRayDistanceMeters;
                }
            }
            hitStateInOut.foundHit = true;
            hitStateInOut.hitUsedHeightfieldFallback = useAnalyticalFallback;
            hitStateInOut.hitRingIndex = query.valid ? query.ringIndex : (sparseSdfRingCount - 1u);
            hitStateInOut.hitToleranceAtBreakMeters = hitToleranceMeters;
            hitStateInOut.hitVoxelSizeMeters = hitVoxelSizeMeters;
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
        const float probeStepMeters = max(hitState.hitToleranceAtBreakMeters * 2.0, 0.016);
        [loop]
        for (uint probeIndex = 0u;
             probeIndex < 4u && highSignedDistanceMeters >= 0.0 && highDistanceMeters < maximumRayDistanceMeters;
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

bool tryRefineAnalyticalSharpHitBracketed(float3 rayOriginChartMeters, float3 rayDirectionChartUnit,
                                          float nearPlaneMeters, float maximumRayDistanceMeters,
                                          float coarseRayDistanceMeters, float hitVoxelSizeMeters,
                                          out float refinedRayDistanceOut, out float resumeRayDistanceOut,
                                          out bool recipeHadSharpBlocksOut) {
    refinedRayDistanceOut = coarseRayDistanceMeters;
    resumeRayDistanceOut = coarseRayDistanceMeters;
    recipeHadSharpBlocksOut = false;
    if (coarseRayDistanceMeters >= 48.0) {
        return true;
    }

    const float3 coarseHitPoint = rayOriginChartMeters + rayDirectionChartUnit * coarseRayDistanceMeters;
    const GpuColumnContextCell baseContext = sampleColumnContextCell(gridUniforms, columnContextClipmap, coarseHitPoint.xz);
    const uint packedMetadata = baseContext.packedMetadata;
    const GpuGeologicalStackRecipe recipe =
        loadGeologicalStackRecipeFromBuffer(stackRecipes, packedMetadata & 0x3FFu);
    if (!hasSharpBlockVolumeStackRecipe(recipe)) {
        return true;
    }

    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, coarseHitPoint);
    if (carvingEnvelope <= 1.0e-3) {
        return true;
    }
    recipeHadSharpBlocksOut = true;

    const uint stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;
    const float canonicalFilterWidthMeters = 0.25;
    const float2 terrainGradientXZ = sampleColumnElevationGradientXZ(
        gridUniforms, columnContextClipmap, coarseHitPoint.xz, baseContext.elevationAndWater.x);
    StratigraphicHorizonSample unusedHorizonSample;
    const VolumeStackTetrahedronCache centerCache = prepareVolumeStackTetrahedronCache(
        gridUniforms, coarseHitPoint, baseContext, recipe, stratigraphyRecords, stratigraphyIndex,
        canonicalFilterWidthMeters, carvingEnvelope, unusedHorizonSample);

    const float backstepMeters = clamp(hitVoxelSizeMeters * 1.5, 0.20, 0.60);
    const float forwardReachMeters = clamp(hitVoxelSizeMeters * 4.5, 1.80, 3.00);
    const float minimumStepMeters = clamp(backstepMeters * 0.08, 0.018, 0.055);
    float currentDistanceMeters = max(nearPlaneMeters, coarseRayDistanceMeters - backstepMeters);
    const float maximumRefineDistanceMeters = min(maximumRayDistanceMeters, coarseRayDistanceMeters + forwardReachMeters);

    float currentSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
        gridUniforms, columnContextClipmap, stratigraphyRecords, stratigraphyIndex, baseContext, recipe, centerCache,
        coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * currentDistanceMeters,
        canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
    [loop]
    for (uint escapeIndex = 0u;
         escapeIndex < 3u && currentSignedDistanceMeters < -0.005 && currentDistanceMeters > nearPlaneMeters;
         ++escapeIndex) {
        currentDistanceMeters = max(nearPlaneMeters, currentDistanceMeters - 0.45);
        currentSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
            gridUniforms, columnContextClipmap, stratigraphyRecords, stratigraphyIndex, baseContext, recipe,
            centerCache, coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * currentDistanceMeters,
            canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
    }

    float previousDistanceMeters = currentDistanceMeters;
    float previousSignedDistanceMeters = max(currentSignedDistanceMeters, 1.0e-4);
    float minimumSeenSignedDistanceMeters = currentSignedDistanceMeters;
    float lastSignedDistanceMeters = currentSignedDistanceMeters;
    float hitSignedDistanceMeters = currentSignedDistanceMeters;
    bool hitAnalytical = false;

    [loop]
    for (uint stepIndex = 0u; stepIndex < 32u && currentDistanceMeters < maximumRefineDistanceMeters; ++stepIndex) {
        const float analyticalSignedDistanceMeters =
            (stepIndex == 0u)
                ? currentSignedDistanceMeters
                : evaluateCachedFivePassDistanceMeters(
                      gridUniforms, columnContextClipmap, stratigraphyRecords, stratigraphyIndex, baseContext, recipe,
                      centerCache, coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * currentDistanceMeters,
                      canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
        minimumSeenSignedDistanceMeters = min(minimumSeenSignedDistanceMeters, analyticalSignedDistanceMeters);
        lastSignedDistanceMeters = analyticalSignedDistanceMeters;
        const float hitToleranceMeters = 0.0015 + 0.00025 * currentDistanceMeters;
        if (analyticalSignedDistanceMeters <= 0.0) {
            if (stepIndex == 0u && analyticalSignedDistanceMeters < -0.02) {
                // Still inside solid after escape backsteps on a grazing ground slope: keep smooth coarse secant hit
                // rather than snapping backward into mid-air.
                refinedRayDistanceOut = coarseRayDistanceMeters;
                return true;
            }
            hitSignedDistanceMeters = analyticalSignedDistanceMeters;
            hitAnalytical = true;
            break;
        }
        if (analyticalSignedDistanceMeters <= hitToleranceMeters) {
            float bestDistanceMeters = currentDistanceMeters;
            float bestSignedDistanceMeters = analyticalSignedDistanceMeters;
            float grazeDistanceMeters = currentDistanceMeters;
            const float grazeStepMeters = clamp(hitToleranceMeters * 3.0, 0.012, 0.08);
            bool crossedZero = false;
            bool divergedPastSilhouette = false;
            [loop]
            for (uint grazeIndex = 0u;
                 grazeIndex < 6u && grazeDistanceMeters < maximumRefineDistanceMeters; ++grazeIndex) {
                const float stepIncrementMeters = min(grazeStepMeters * (1.0 + 0.35 * float(grazeIndex)), 0.06);
                const float probeDistanceMeters =
                    min(grazeDistanceMeters + stepIncrementMeters, maximumRefineDistanceMeters);
                const float probeSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
                    gridUniforms, columnContextClipmap, stratigraphyRecords, stratigraphyIndex, baseContext, recipe,
                    centerCache, coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * probeDistanceMeters,
                    canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
                if (probeSignedDistanceMeters <= 0.0) {
                    previousDistanceMeters = bestDistanceMeters;
                    previousSignedDistanceMeters = bestSignedDistanceMeters;
                    currentDistanceMeters = probeDistanceMeters;
                    hitSignedDistanceMeters = probeSignedDistanceMeters;
                    crossedZero = true;
                    break;
                }
                if (probeSignedDistanceMeters > bestSignedDistanceMeters + 1.0e-4) {
                    if (bestSignedDistanceMeters < hitToleranceMeters * 0.5) {
                        const float midpointProbeDistanceMeters = 0.5 * (bestDistanceMeters + probeDistanceMeters);
                        const float midpointSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
                            gridUniforms, columnContextClipmap, stratigraphyRecords, stratigraphyIndex, baseContext,
                            recipe, centerCache, coarseHitPoint,
                            rayOriginChartMeters + rayDirectionChartUnit * midpointProbeDistanceMeters,
                            canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
                        if (midpointSignedDistanceMeters <= 0.0) {
                            previousDistanceMeters = bestDistanceMeters;
                            previousSignedDistanceMeters = bestSignedDistanceMeters;
                            currentDistanceMeters = midpointProbeDistanceMeters;
                            hitSignedDistanceMeters = midpointSignedDistanceMeters;
                            crossedZero = true;
                            break;
                        }
                    }
                    previousDistanceMeters = bestDistanceMeters;
                    previousSignedDistanceMeters = bestSignedDistanceMeters;
                    currentDistanceMeters = probeDistanceMeters;
                    divergedPastSilhouette = true;
                    break;
                }
                bestDistanceMeters = probeDistanceMeters;
                bestSignedDistanceMeters = probeSignedDistanceMeters;
                grazeDistanceMeters = probeDistanceMeters;
            }
            if (divergedPastSilhouette) {
                continue;
            }
            if (crossedZero) {
                hitAnalytical = true;
                break;
            }
            previousDistanceMeters = bestDistanceMeters;
            previousSignedDistanceMeters = bestSignedDistanceMeters;
            currentDistanceMeters = max(grazeDistanceMeters, currentDistanceMeters + minimumStepMeters);
            continue;
        }
        previousDistanceMeters = currentDistanceMeters;
        previousSignedDistanceMeters = analyticalSignedDistanceMeters;
        currentDistanceMeters += max(analyticalSignedDistanceMeters * 0.78, minimumStepMeters);
    }

    if (!hitAnalytical) {
        if (minimumSeenSignedDistanceMeters <= 0.035 ||
            lastSignedDistanceMeters <= minimumSeenSignedDistanceMeters + 0.015) {
            refinedRayDistanceOut = coarseRayDistanceMeters;
            return true;
        }
        resumeRayDistanceOut =
            max(currentDistanceMeters, coarseRayDistanceMeters + max(hitVoxelSizeMeters * 0.5, 0.12));
        return false;
    }

    float lowDistanceMeters = previousDistanceMeters;
    float highDistanceMeters = currentDistanceMeters;
    float lowSignedDistanceMeters = max(previousSignedDistanceMeters, 0.0);
    float highSignedDistanceMeters = hitSignedDistanceMeters;
    if (highSignedDistanceMeters <= 0.0 && lowSignedDistanceMeters > 0.0 &&
        highDistanceMeters > lowDistanceMeters + 1.0e-5) {
        [loop]
        for (uint refineIndex = 0u; refineIndex < 5u; ++refineIndex) {
            const float midpointDistanceMeters = computeClampedSecantMidpointMeters(
                lowDistanceMeters, highDistanceMeters, lowSignedDistanceMeters, highSignedDistanceMeters);
            const float midpointSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
                gridUniforms, columnContextClipmap, stratigraphyRecords, stratigraphyIndex, baseContext, recipe,
                centerCache, coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * midpointDistanceMeters,
                canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
            updateRootBracketInterval(midpointDistanceMeters, midpointSignedDistanceMeters, lowDistanceMeters,
                                      lowSignedDistanceMeters, highDistanceMeters, highSignedDistanceMeters);
        }
        refinedRayDistanceOut = 0.5 * (lowDistanceMeters + highDistanceMeters);
    } else {
        refinedRayDistanceOut = highDistanceMeters;
    }
    return true;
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
    // Horizontal XZ cylindrical Band A outer reach matching the cylindrical Band B cutout so tall spires and steep
    // downward looks inside horizontal radius 135 m are covered across their entire height with zero sky gap.
    const float2 horizontalOriginOffsetMeters = rayOriginChartMeters.xz - gridUniforms.observerChartAndElapsedSeconds.xz;
    const float horizontalDirectionSquared = dot(rayDirectionChartUnit.xz, rayDirectionChartUnit.xz);
    float cylinderExitDistanceMeters = farPlaneMeters;
    if (horizontalDirectionSquared > 1.0e-5) {
        const float radialProjection = dot(horizontalOriginOffsetMeters, rayDirectionChartUnit.xz);
        const float radialConstant = dot(horizontalOriginOffsetMeters, horizontalOriginOffsetMeters) -
                                     bandAOuterRadiusMeters * bandAOuterRadiusMeters;
        const float discriminant = radialProjection * radialProjection - horizontalDirectionSquared * radialConstant;
        if (discriminant <= 0.0) {
            return;
        }
        cylinderExitDistanceMeters = (-radialProjection + sqrt(discriminant)) / horizontalDirectionSquared;
    } else if (dot(horizontalOriginOffsetMeters, horizontalOriginOffsetMeters) >=
               bandAOuterRadiusMeters * bandAOuterRadiusMeters) {
        return;
    }
    float maximumRayDistanceMeters = min(cylinderExitDistanceMeters, farPlaneMeters);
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
        const float slabMinimumY = gridUniforms.activeBrickVerticalBoundsAndLapseRate.x;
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
        } else if (rayDirectionChartUnit.y > 1.0e-5) {
            const float skyExitDistance = (slabMaximumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            maximumRayDistanceMeters = min(maximumRayDistanceMeters, max(skyExitDistance, nearPlaneMeters));
        }
        if (rayDirectionChartUnit.y < -1.0e-5 && rayOriginChartMeters.y >= slabMinimumY) {
            const float floorExitDistance = (slabMinimumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            maximumRayDistanceMeters = min(maximumRayDistanceMeters, max(floorExitDistance, nearPlaneMeters));
        }
        if (maximumRayDistanceMeters <= startDistanceMeters) {
            return;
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
    float precomputedCoarseSecantDistanceMeters = hitState.rayDistanceMeters;
    bool hasPrecomputedCoarseSecant = false;
    float refineCrossfadeWeight = 1.0;
    bool hasAnalyticallyRefinedHit = false;
    if (hitState.foundHit && !hitState.hitUsedHeightfieldFallback && hitState.rayDistanceMeters < 48.0) {
        // Secant-refine the coarse hit first so near-field analytical refinement starts from a smooth sub-millimeter
        // surface estimate rather than inheriting discrete coarse step jumps on grazing slopes.
        precomputedCoarseSecantDistanceMeters = refineCoarseBrickHitSecantMeters(
            rayOriginChartMeters, rayDirectionChartUnit, maximumRayDistanceMeters, hitState, indirectionCache);
        hasPrecomputedCoarseSecant = true;
        const float coarseRayDistanceMeters = precomputedCoarseSecantDistanceMeters;
        float candidateRefinedDistance = coarseRayDistanceMeters;
        float resumeDistance = coarseRayDistanceMeters;
        bool hadSharpBlocks = false;
        if (tryRefineAnalyticalSharpHitBracketed(rayOriginChartMeters, rayDirectionChartUnit, nearPlaneMeters,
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
            hasPrecomputedCoarseSecant = false;
            hitState.rayDistanceMeters = resumeDistance;
            traceCoarseSparseSdfRay(rayOriginChartMeters, rayDirectionChartUnit, inverseRayDirection,
                                    maximumRayDistanceMeters, 128u, false, hitState, indirectionCache);
        }
    }

    if (!hitState.foundHit && hitState.rayDistanceMeters < maximumRayDistanceMeters) {
        // Bounded-step analytical rescue with explicit sign-change bracketing and adaptive step span so rays
        // exhausting 224 steps while skimming a foreground spire cover the entire remaining cylindrical slab.
        const float remainingSpanMeters = max(maximumRayDistanceMeters - hitState.rayDistanceMeters, 0.0);
        const float maximumRescueStepMeters = max(3.5, remainingSpanMeters * (1.0 / 60.0));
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
            hitState.rayDistanceMeters += min(max(rescueSignedDistance * 0.62, rescueStep), maximumRescueStepMeters);
        }
    }
    if (!hitState.foundHit) {
        return;
    }

    float finalRayDistanceMeters = refinedRayDistanceMeters;
    if (!hasAnalyticallyRefinedHit || refineCrossfadeWeight > 1.0e-4) {
        const float coarseSecantDistanceMeters =
            hasPrecomputedCoarseSecant
                ? precomputedCoarseSecantDistanceMeters
                : refineCoarseBrickHitSecantMeters(rayOriginChartMeters, rayDirectionChartUnit,
                                                   maximumRayDistanceMeters, hitState, indirectionCache);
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
