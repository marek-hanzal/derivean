// Cohesive Band A (0..150 m) GPU Sparse 3D SDF Compute Raymarcher into #614 Unified Visibility Buffer Channel 6
// (311 lines): DDA empty-brick skipping + HW trilinear sphere tracing (Hart 1996) + dynamic [125..148 m] Band A<->B
// heightfield convergence on world-locked bricks + secant/bisection refinement + 4-tap tetrahedron analytical
// VolumeStack normal & curvature + single-hit surface optics (zero ddx/ddy).
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
ByteAddressBuffer columnContextClipmap : register(t2, space0);
ByteAddressBuffer stackRecipes : register(t3, space0);
ByteAddressBuffer stratigraphyRecords : register(t4, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u1, space1);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u2, space1);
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
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

GpuColumnContextCell loadRaymarchClipmapCell(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return columnContextClipmap.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return columnContextClipmap[cellIndex];
#endif
}

GpuGeologicalStackRecipe loadRaymarchStackRecipe(uint index) {
#ifdef DERIVEAN_DXIL
    return stackRecipes.Load<GpuGeologicalStackRecipe>(index * 208u);
#else
    return stackRecipes[index];
#endif
}

GpuColumnStratigraphyRecord loadRaymarchStratigraphyRecord(uint index) {
#ifdef DERIVEAN_DXIL
    return stratigraphyRecords.Load<GpuColumnStratigraphyRecord>(index * 528u);
#else
    return stratigraphyRecords[index];
#endif
}

GpuColumnContextCell sampleRaymarchColumnContext(SparseSdfGridUniforms grid, float2 chartXZ) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    GpuColumnContextCell fineCell = blendColumnContextCells(
        loadRaymarchClipmapCell(corners.index00), loadRaymarchClipmapCell(corners.index10),
        loadRaymarchClipmapCell(corners.index01), loadRaymarchClipmapCell(corners.index11), corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell = blendColumnContextCells(
            loadRaymarchClipmapCell(coarseCorners.index00), loadRaymarchClipmapCell(coarseCorners.index10),
            loadRaymarchClipmapCell(coarseCorners.index01), loadRaymarchClipmapCell(coarseCorners.index11),
            coarseCorners.bilinearFraction);
        fineCell = lerpColumnContextCells(fineCell, coarseCell, corners.coarseRingBlendWeight);
    }
    return fineCell;
}

float evaluateRaymarchBaseHeightfieldDistanceMeters(float3 chartPointMeters, GpuColumnContextCell sampleColumnContext) {
    const float solidBedElevationMeters = sampleColumnContext.elevationAndWater.x;
    const float slopeGradient = max(sampleColumnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeNorm = rsqrt(1.0 + slopeGradient * slopeGradient);
    return (chartPointMeters.y - solidBedElevationMeters) * inverseSlopeNorm;
}

float blendBrickSdfWithBandAConvergence(float3 chartPointMeters, float brickSignedDistanceMeters) {
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, chartPointMeters);
    if (carvingEnvelope >= 0.9999) {
        return brickSignedDistanceMeters;
    }
    const GpuColumnContextCell sampleColumnContext = sampleRaymarchColumnContext(gridUniforms, chartPointMeters.xz);
    const float baseHeightfieldDistanceMeters =
        evaluateRaymarchBaseHeightfieldDistanceMeters(chartPointMeters, sampleColumnContext);
    return lerp(baseHeightfieldDistanceMeters, brickSignedDistanceMeters, carvingEnvelope);
}

float evaluatePoolDistanceScalar(float3 chartPointMeters) {
    const SparseSdfRingQuery query =
        sampleSparseSdfBrickPool(gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, 0u);
    return blendBrickSdfWithBandAConvergence(chartPointMeters, query.signedDistanceMeters);
}

float evaluateConvergedVolumeStackDistanceMeters(float3 samplePointMeters, GpuColumnContextCell sampleColumnContext,
                                                 GpuGeologicalStackRecipe recipe,
                                                 GpuColumnStratigraphyRecord stratigraphyRecord,
                                                 float filterWidthMeters, float bandACarvingEnvelope) {
    const float baseHeightfieldDistanceMeters =
        evaluateRaymarchBaseHeightfieldDistanceMeters(samplePointMeters, sampleColumnContext);
    if (bandACarvingEnvelope <= 1.0e-4) {
        return baseHeightfieldDistanceMeters;
    }
    const float worldLockedSignedDistanceMeters = evaluateVolumeStackSignedDistanceMeters(
        gridUniforms, samplePointMeters, sampleColumnContext, recipe, stratigraphyRecord, filterWidthMeters, 1.0);
    return lerp(baseHeightfieldDistanceMeters, worldLockedSignedDistanceMeters, bandACarvingEnvelope);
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
    const float3 rayOriginChartMeters =
        reconstructChartCoordinatesFromEyeRelative(float3(0.0, 0.0, 0.0), surfaceUniforms.eyeMetersAndRadius);
    const float3 farSampleChartMeters =
        reconstructChartCoordinatesFromEyeRelative(rayFrame.centerRay * 100.0, surfaceUniforms.eyeMetersAndRadius);
    const float3 chartRayDelta = farSampleChartMeters - rayOriginChartMeters;
    const float chartRayScale = max(length(chartRayDelta), 1.0e-5);
    const float3 rayDirectionChartUnit = chartRayDelta / chartRayScale;

    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const float bandAOuterRadiusMeters = max(gridUniforms.chartSouthWorldAndBandAOuter.w, 150.0);

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
    // Clear pre-resolved channel tag so Channel 7 3D Surfels never blend with stale memory on non-SDF pixels.
    resolvedSurfaceBuffer[pixelLinearIndex].word2.z = 0u;
    const uint existingDepthBits = visibilityDepthBuffer[pixelLinearIndex];
    float maximumRayDistanceMeters = bandAOuterRadiusMeters;
    if (existingDepthBits != 0u) {
        const float existingLinearDepthMeters =
            convertVisibilityDepthToLinearMeters(asfloat(existingDepthBits), nearPlaneMeters, farPlaneMeters);
        const float existingRayDistanceMeters = existingLinearDepthMeters * length(rayFrame.centerRay);
        maximumRayDistanceMeters = min(maximumRayDistanceMeters, existingRayDistanceMeters + 0.5);
    }
    if (maximumRayDistanceMeters <= nearPlaneMeters) {
        return;
    }

    // Hierarchical DDA brick skip + sphere tracing across cascaded 4-ring Sparse SDF Brick Pool.
    float rayDistanceMeters = nearPlaneMeters;
    float previousRayDistanceMeters = rayDistanceMeters;
    float previousSdfMeters = 1.0;
    bool foundHit = false;
    uint hitRingIndex = 0u;

    [loop]
    for (uint stepIndex = 0u; stepIndex < 160u; ++stepIndex) {
        if (rayDistanceMeters >= maximumRayDistanceMeters) {
            break;
        }
        const float3 samplePoint = rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters;
        const SparseSdfRingQuery query =
            sampleSparseSdfBrickPool(gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, samplePoint, 0u);
        if (!query.valid) {
            break;
        }
        if (query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            const float exitStep = computeBrickSlabExitDistanceMeters(
                samplePoint, rayDirectionChartUnit, query.brickCoordinate, query.brickEdgeMeters);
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

        const float sdfMeters = blendBrickSdfWithBandAConvergence(samplePoint, query.signedDistanceMeters);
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

    // Secant + bisection root refinement on hardware-trilinear R16_FLOAT brick pool.
    float lowDistance = previousRayDistanceMeters;
    float highDistance = rayDistanceMeters;
    float lowValue = max(previousSdfMeters, 0.0);
    float highValue = evaluatePoolDistanceScalar(rayOriginChartMeters + rayDirectionChartUnit * highDistance);
    if (highValue < 0.0 && lowValue > 0.0) {
        [unroll]
        for (uint refineIndex = 0u; refineIndex < 5u; ++refineIndex) {
            const float denominator = lowValue - highValue;
            const float secantFraction = denominator > 1.0e-5 ? clamp(lowValue / denominator, 0.15, 0.85) : 0.5;
            const float midDistance = lerp(lowDistance, highDistance, secantFraction);
            const float midValue = evaluatePoolDistanceScalar(rayOriginChartMeters + rayDirectionChartUnit * midDistance);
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

    // Analytical 4-tap tetrahedron gradient + Laplacian directly from continuous single-source VolumeStack SDF once
    // on hit: zero brick-boundary sentinel jumps, zero Ring 0..3 normal seams, zero screen-space ddx/ddy!
    const float eyeDistanceMeters = max(length(hitEyeRelativeMeters), 1.0e-4);
    const float raySpreadPerMeter =
        max(length(rayFrame.rayDerivativeX), length(rayFrame.rayDerivativeY)) / max(length(rayFrame.centerRay), 1.0e-5);
    const float pixelConeRadiusMeters = max(eyeDistanceMeters * raySpreadPerMeter, 1.0e-3);

    const GpuColumnContextCell columnContext = sampleRaymarchColumnContext(gridUniforms, hitChartPointMeters.xz);
    const uint packedMetadata = columnContext.packedMetadata;
    const GpuGeologicalStackRecipe recipe = loadRaymarchStackRecipe(packedMetadata & 0x3FFu);
    const GpuColumnStratigraphyRecord stratigraphyRecord =
        loadRaymarchStratigraphyRecord((packedMetadata >> 10u) & 0x3FFu);

    const float hitBandACarvingEnvelope = computeBandACarvingEnvelope(gridUniforms, hitChartPointMeters);
    const float gradientStepMeters = clamp(max(pixelConeRadiusMeters * 1.15, 0.04), 0.04, 0.45);
    const float3 tetraOffsetZero = float3(1.0, -1.0, -1.0);
    const float3 tetraOffsetOne = float3(-1.0, -1.0, 1.0);
    const float3 tetraOffsetTwo = float3(-1.0, 1.0, -1.0);
    const float3 tetraOffsetThree = float3(1.0, 1.0, 1.0);
    const float3 samplePointZero = hitChartPointMeters + tetraOffsetZero * gradientStepMeters;
    const float3 samplePointOne = hitChartPointMeters + tetraOffsetOne * gradientStepMeters;
    const float3 samplePointTwo = hitChartPointMeters + tetraOffsetTwo * gradientStepMeters;
    const float3 samplePointThree = hitChartPointMeters + tetraOffsetThree * gradientStepMeters;
    const float sampleDistanceZero = evaluateConvergedVolumeStackDistanceMeters(
        samplePointZero, sampleRaymarchColumnContext(gridUniforms, samplePointZero.xz), recipe, stratigraphyRecord,
        pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float sampleDistanceOne = evaluateConvergedVolumeStackDistanceMeters(
        samplePointOne, sampleRaymarchColumnContext(gridUniforms, samplePointOne.xz), recipe, stratigraphyRecord,
        pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float sampleDistanceTwo = evaluateConvergedVolumeStackDistanceMeters(
        samplePointTwo, sampleRaymarchColumnContext(gridUniforms, samplePointTwo.xz), recipe, stratigraphyRecord,
        pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float sampleDistanceThree = evaluateConvergedVolumeStackDistanceMeters(
        samplePointThree, sampleRaymarchColumnContext(gridUniforms, samplePointThree.xz), recipe, stratigraphyRecord,
        pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float3 rawNormalChart = tetraOffsetZero * sampleDistanceZero + tetraOffsetOne * sampleDistanceOne +
                                  tetraOffsetTwo * sampleDistanceTwo + tetraOffsetThree * sampleDistanceThree;
    const float normalLength = length(rawNormalChart);
    const float3 hitChartNormalUnit = normalLength > 1.0e-5 ? (rawNormalChart / normalLength) : float3(0.0, 1.0, 0.0);

    const float centerDistance = evaluateConvergedVolumeStackDistanceMeters(
        hitChartPointMeters, columnContext, recipe, stratigraphyRecord, pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float sdfLaplacian =
        (0.25 * (sampleDistanceZero + sampleDistanceOne + sampleDistanceTwo + sampleDistanceThree) - centerDistance) /
        max(gradientStepMeters * gradientStepMeters, 1.0e-4);
    const float analyticalScaledCurvature = clamp(-sdfLaplacian * 0.45, -1.5, 1.5);

    // Evaluate VolumeStack surface optics ONCE at exact hit point with identical dynamic Band A<->B convergence!
    const ResolvedSurfaceSample resolvedSample = evaluateVolumeStackSurfaceSample(
        surfaceUniforms, gridUniforms, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, eyeDistanceMeters,
        pixelConeRadiusMeters, analyticalScaledCurvature, columnContext, recipe, stratigraphyRecord,
        pixelConeRadiusMeters, hitBandACarvingEnvelope, visibilityChannelSparseSignedDistanceField);

    visibilityDepthBuffer[pixelLinearIndex] = hitDepthBits;
    visibilityPayloadTexture.Store(
        pixelCoordinate,
        uint2((visibilityChannelSparseSignedDistanceField << visibilityChannelShiftBits) | (hitRingIndex & 0xFFu),
              asuint(rayDistanceMeters)));
    resolvedSurfaceBuffer[pixelLinearIndex] = resolvedSample;
}
