// Cohesive Band A (0..150 m) GPU Sparse 3D SDF Compute Raymarcher Pass 1 (253 lines) into #614 Unified Visibility
// Buffer Channel 6: decoupled low-register sphere-tracer (zero VolumeStack/stratigraphy register pressure -> maximum
// GPU occupancy) with sky-slab early-out, last-brick indirection cache, first-candidate-ring DDA empty-brick skipping,
// HW trilinear sphere tracing (Hart 1996), field-only [125..148 m] Band A<->B convergence, and 5-step secant refinement.
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
ByteAddressBuffer columnContextClipmap : register(t2, space0);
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
RWStructuredBuffer<uint> visibilityDepthBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

float2 loadRaymarchElevationAndSlopeOnly(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    const float4 elevationAndWater = asfloat(columnContextClipmap.Load4(cellIndex * sparseSdfColumnContextCellByteStride));
#else
    const float4 elevationAndWater = columnContextClipmap[cellIndex].elevationAndWater;
#endif
    return float2(elevationAndWater.x, elevationAndWater.w);
}

float2 blendElevationAndSlopeCorners(SparseSdfToroidalCornerQuery corners) {
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    return loadRaymarchElevationAndSlopeOnly(corners.index00) * weight00 +
           loadRaymarchElevationAndSlopeOnly(corners.index10) * weight10 +
           loadRaymarchElevationAndSlopeOnly(corners.index01) * weight01 +
           loadRaymarchElevationAndSlopeOnly(corners.index11) * weight11;
}

float2 sampleRaymarchElevationAndSlopeOnly(SparseSdfGridUniforms grid, float2 chartXZ) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    float2 fineSample = blendElevationAndSlopeCorners(corners);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        fineSample = lerp(fineSample, blendElevationAndSlopeCorners(coarseCorners), corners.coarseRingBlendWeight);
    }
    return fineSample;
}

float blendBrickSdfWithBandAConvergence(float3 chartPointMeters, float brickSignedDistanceMeters) {
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, chartPointMeters);
    if (carvingEnvelope >= 0.9999) {
        return brickSignedDistanceMeters;
    }
    const float2 elevationAndSlope = sampleRaymarchElevationAndSlopeOnly(gridUniforms, chartPointMeters.xz);
    const float slopeGradient = max(elevationAndSlope.y, 0.0);
    const float baseHeightfieldDistanceMeters =
        (chartPointMeters.y - elevationAndSlope.x) * rsqrt(1.0 + slopeGradient * slopeGradient);
    return lerp(baseHeightfieldDistanceMeters, brickSignedDistanceMeters, carvingEnvelope);
}

float evaluatePoolDistanceScalar(float3 chartPointMeters, float rayDistanceMeters,
                                 inout SparseSdfIndirectionCache indirectionCache) {
    const uint firstRing = resolveFirstCandidateSparseSdfRing(gridUniforms, chartPointMeters);
    const SparseSdfRingQuery query = sampleSparseSdfBrickPoolCached(
        gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, firstRing, indirectionCache);
    return rayDistanceMeters > 124.0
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
    const float bandAOuterRadiusMeters = max(gridUniforms.chartSouthWorldAndBandAOuter.w, 150.0);

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
    const uint existingDepthBits = visibilityDepthBuffer[pixelLinearIndex];
    float maximumRayDistanceMeters = bandAOuterRadiusMeters;
    if (existingDepthBits != 0u) {
        const float existingLinearDepthMeters =
            convertVisibilityDepthToLinearMeters(asfloat(existingDepthBits), nearPlaneMeters, farPlaneMeters);
        const float existingRayDistanceMeters = existingLinearDepthMeters * length(rayFrame.centerRay);
        maximumRayDistanceMeters = min(maximumRayDistanceMeters, existingRayDistanceMeters + 0.02);
    }
    if (maximumRayDistanceMeters <= nearPlaneMeters) {
        return;
    }

    const float3 inverseRayDirection = computeSafeInverseRayDirection(rayDirectionChartUnit);
    float rayDistanceMeters = nearPlaneMeters;
    if (gridUniforms.activeBrickVerticalBoundsAndReserved.z > 0.5) {
        const float slabMinimumY = gridUniforms.activeBrickVerticalBoundsAndReserved.x;
        const float slabMaximumY = gridUniforms.activeBrickVerticalBoundsAndReserved.y;
        if (abs(rayDirectionChartUnit.y) < 1.0e-5) {
            if (rayOriginChartMeters.y < slabMinimumY || rayOriginChartMeters.y > slabMaximumY) {
                return;
            }
        } else {
            const float slabDistanceA = (slabMinimumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            const float slabDistanceB = (slabMaximumY - rayOriginChartMeters.y) * inverseRayDirection.y;
            const float slabEntryDistance = min(slabDistanceA, slabDistanceB);
            const float slabExitDistance = max(slabDistanceA, slabDistanceB);
            if (slabExitDistance < rayDistanceMeters || slabEntryDistance > maximumRayDistanceMeters) {
                return;
            }
            rayDistanceMeters = max(rayDistanceMeters, slabEntryDistance);
            maximumRayDistanceMeters = min(maximumRayDistanceMeters, slabExitDistance);
            if (rayDistanceMeters >= maximumRayDistanceMeters) {
                return;
            }
        }
    }

    // Hierarchical DDA brick skip + conservative sphere tracing across cascaded 4-ring Sparse SDF Brick Pool.
    float previousRayDistanceMeters = rayDistanceMeters;
    float previousSdfMeters = 1.0;
    bool foundHit = false;
    uint hitRingIndex = 0u;
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();

    [loop]
    for (uint stepIndex = 0u; stepIndex < 160u; ++stepIndex) {
        if (rayDistanceMeters >= maximumRayDistanceMeters) {
            break;
        }
        const float3 samplePoint = rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters;
        const uint firstRing = resolveFirstCandidateSparseSdfRing(gridUniforms, samplePoint);
        const SparseSdfRingQuery query = sampleSparseSdfBrickPoolCached(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, samplePoint, firstRing, indirectionCache);
        if (!query.valid) {
            break;
        }
        if (query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            const float exitStep = computeBrickSlabExitDistanceMetersFast(
                samplePoint, rayDirectionChartUnit, inverseRayDirection, query.brickCoordinate, query.brickEdgeMeters);
            previousRayDistanceMeters = rayDistanceMeters;
            previousSdfMeters = max(query.brickEdgeMeters * 0.5, 0.25);
            rayDistanceMeters += exitStep;
            continue;
        }
        if (query.slotIndex == sparseSdfBrickSolidInteriorSentinel) {
            if (stepIndex == 0u) {
                // Camera started inside a coarse solid-interior envelope; step forward instead of blanking the screen.
                rayDistanceMeters += max(query.voxelSizeMeters, 0.25);
                continue;
            }
            foundHit = true;
            hitRingIndex = query.ringIndex;
            break;
        }

        const float sdfMeters =
            rayDistanceMeters > 124.0
                ? blendBrickSdfWithBandAConvergence(samplePoint, query.signedDistanceMeters)
                : query.signedDistanceMeters;
        const float hitToleranceMeters = 0.002 + 0.00075 * rayDistanceMeters;
        if (sdfMeters <= hitToleranceMeters) {
            foundHit = true;
            hitRingIndex = query.ringIndex;
            break;
        }
        previousRayDistanceMeters = rayDistanceMeters;
        previousSdfMeters = sdfMeters;
        const float minimumStep = max(query.voxelSizeMeters * 0.22, 0.025);
        rayDistanceMeters += max(sdfMeters * 0.88, minimumStep);
    }

    if (!foundHit) {
        return;
    }

    // 5-step secant + bisection root refinement on hardware-trilinear R16_FLOAT brick pool.
    float lowDistance = previousRayDistanceMeters;
    float highDistance = rayDistanceMeters;
    float lowValue = max(previousSdfMeters, 0.0);
    float highValue = evaluatePoolDistanceScalar(rayOriginChartMeters + rayDirectionChartUnit * highDistance,
                                                 highDistance, indirectionCache);
    if (highValue < 0.0 && lowValue > 0.0) {
        [unroll]
        for (uint refineIndex = 0u; refineIndex < 5u; ++refineIndex) {
            const float denominator = lowValue - highValue;
            const float secantFraction = denominator > 1.0e-5 ? clamp(lowValue / denominator, 0.15, 0.85) : 0.5;
            const float midDistance = lerp(lowDistance, highDistance, secantFraction);
            const float midValue = evaluatePoolDistanceScalar(
                rayOriginChartMeters + rayDirectionChartUnit * midDistance, midDistance, indirectionCache);
            if (midValue > 0.0) {
                lowDistance = midDistance;
                lowValue = midValue;
            } else {
                highDistance = midDistance;
                highValue = midValue;
            }
        }
        rayDistanceMeters = 0.5 * (lowDistance + highDistance);
    }

    const float3 hitChartPointMeters = rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters;
    float3 hitOutwardUnit;
    const float3 hitEyeRelativeMeters = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, hitChartPointMeters.xz, hitChartPointMeters.y, hitOutwardUnit);
    const float4 clipPosition = mul(surfaceUniforms.viewProjection, float4(hitEyeRelativeMeters, 1.0));
    if (clipPosition.w <= 1.0e-5) {
        return;
    }
    const float hitDeviceDepth = clipPosition.z / clipPosition.w;
    if (hitDeviceDepth <= 0.0) {
        return;
    }
    const uint hitDepthBits = asuint(hitDeviceDepth);
    if (hitDepthBits <= existingDepthBits) {
        return;
    }

    visibilityDepthBuffer[pixelLinearIndex] = hitDepthBits;
    visibilityPayloadTexture.Store(
        pixelCoordinate,
        uint2((visibilityChannelSparseSignedDistanceField << visibilityChannelShiftBits) | (hitRingIndex & 0xFFu),
              asuint(rayDistanceMeters)));
}
