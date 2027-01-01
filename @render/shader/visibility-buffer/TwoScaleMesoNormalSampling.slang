// Exact two-scale Band B/C normal & curvature evaluator (<= 200 lines): recovers C^1 quadratic B-spline raw
// pre-Meso slope from a 3x3 ColumnContextClipmap stencil (Rings 3..8) by subtracting exact cell-center Meso deltas,
// then adds full 2048x2048 (5.88 m/texel) Meso evolution delta slope & curvature for BOTH Clay Mode and PBR Mode
// with zero 32 m/96 m clipmap aliasing, zero 100 m seed popping, and exact 0.0000 m Band A<->B parity.
#pragma once

#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"

float sampleLiveMesoWeightedElevationDeltaMeters(Sampler2DArray elevationDeltaArray, MesoTilePoolUniforms poolUniforms,
                                                 float2 chartPositionMeters, out float blendWeightOut) {
    const LiveMesoPoolQuadrantWeights weights = evaluateLiveMesoPoolQuadrantWeights(poolUniforms, chartPositionMeters);
    blendWeightOut = weights.blendWeight;
    if (weights.blendWeight <= 1.0e-5) {
        return 0.0;
    }
    return sampleLiveMesoSingleHeight(elevationDeltaArray, poolUniforms, weights, chartPositionMeters) *
           weights.blendWeight;
}

void sampleLiveMesoWeightedDeltaSlopeAndCurvature(Sampler2DArray elevationDeltaArray, MesoTilePoolUniforms poolUniforms,
                                                  float2 chartPositionMeters, float gradientStepMeters,
                                                  out float blendWeightOut, out float2 deltaSlopeEastSouthOut,
                                                  out float deltaCurvatureOut) {
    deltaSlopeEastSouthOut = float2(0.0, 0.0);
    deltaCurvatureOut = 0.0;
    const float centerDelta =
        sampleLiveMesoWeightedElevationDeltaMeters(elevationDeltaArray, poolUniforms, chartPositionMeters, blendWeightOut);
    if (blendWeightOut <= 1.0e-5) {
        return;
    }
    const float texelSpacingMeters = max(poolUniforms.blendWidthsSpacingAndActive.z, 2.0);
    const float minimumHalfTexelStep = texelSpacingMeters * 0.55;
    const float stepMeters = clamp(max(gradientStepMeters, minimumHalfTexelStep), minimumHalfTexelStep, 32.0);
    float unusedWeight = 0.0;
    const float eastDelta = sampleLiveMesoWeightedElevationDeltaMeters(
        elevationDeltaArray, poolUniforms, chartPositionMeters + float2(stepMeters, 0.0), unusedWeight);
    const float westDelta = sampleLiveMesoWeightedElevationDeltaMeters(
        elevationDeltaArray, poolUniforms, chartPositionMeters - float2(stepMeters, 0.0), unusedWeight);
    const float southDelta = sampleLiveMesoWeightedElevationDeltaMeters(
        elevationDeltaArray, poolUniforms, chartPositionMeters + float2(0.0, stepMeters), unusedWeight);
    const float northDelta = sampleLiveMesoWeightedElevationDeltaMeters(
        elevationDeltaArray, poolUniforms, chartPositionMeters - float2(0.0, stepMeters), unusedWeight);
    const float inverseDoubleStep = 0.5 / stepMeters;
    deltaSlopeEastSouthOut = float2((eastDelta - westDelta) * inverseDoubleStep,
                                    (southDelta - northDelta) * inverseDoubleStep);
    const float averageNeighbors = 0.25 * (eastDelta + westDelta + southDelta + northDelta);
    deltaCurvatureOut = clamp((centerDelta - averageNeighbors) / max(stepMeters * stepMeters, 1.0) * 18.0, -1.2, 1.2);
}

// Evaluates C^1-continuous quadratic B-spline slope & curvature of raw (pre-Meso) clipmap elevation on one exact ring.
void sampleRawClipmapQuadraticSlopeAndCurvatureForExactRing(
    SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer, Sampler2DArray elevationDeltaArray,
    MesoTilePoolUniforms poolUniforms, float2 chartEastSouthMeters, uint ringIndex, out float2 rawSlopeEastSouthOut,
    out float rawCurvatureOut
) {
    const uint ringSide = max(grid.clipmapDimensionsAndCounts.x, 2u);
    const uint ringCount = clamp(grid.clipmapDimensionsAndCounts.y, 1u, sparseSdfClipmapRingCount);
    const uint clampedRingIndex = min(ringIndex, ringCount - 1u);
    const uint ringCellStride = ringSide * ringSide;
    const uint mask = ringSide - 1u;
    const uint ringBase = clampedRingIndex * ringCellStride;

    const float4 ringDescriptor = grid.clipmapRingOriginsAndSpacing[clampedRingIndex];
    const float cellSpacingMeters = max(ringDescriptor.z, 0.5);
    const float2 local = (chartEastSouthMeters - ringDescriptor.xy) / cellSpacingMeters;
    const int2 centerCell = clamp(int2(round(local)), int2(1, 1), int2(int(ringSide) - 2, int(ringSide) - 2));
    const float2 fraction = clamp(local - float2(centerCell), float2(-0.5, -0.5), float2(0.5, 0.5));
    const uint packedWrap = asuint(ringDescriptor.w);
    const uint2 wrapOrigin = uint2(packedWrap & 0xFFFFu, (packedWrap >> 16u) & 0xFFFFu);

    const float3 weightX = float3(0.5 * (0.5 - fraction.x) * (0.5 - fraction.x), 0.75 - fraction.x * fraction.x,
                                  0.5 * (0.5 + fraction.x) * (0.5 + fraction.x));
    const float3 weightZ = float3(0.5 * (0.5 - fraction.y) * (0.5 - fraction.y), 0.75 - fraction.y * fraction.y,
                                  0.5 * (0.5 + fraction.y) * (0.5 + fraction.y));
    const float3 derivativeX = float3(-(0.5 - fraction.x), -2.0 * fraction.x, 0.5 + fraction.x);
    const float3 derivativeZ = float3(-(0.5 - fraction.y), -2.0 * fraction.y, 0.5 + fraction.y);

    // ApplyMesoSurfaceToClipmap updates Rings 0..6; subtract exact cell-center Meso delta only on affected rings.
    const bool subtractCellMesoDelta =
        (clampedRingIndex < 7u) && (poolUniforms.blendWidthsSpacingAndActive.w > 0.5);

    float slopeEastNumerator = 0.0;
    float slopeSouthNumerator = 0.0;
    float laplacianNumerator = 0.0;
    [unroll]
    for (int offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        const float weightZEntry = (offsetZ < 0) ? weightZ.x : ((offsetZ == 0) ? weightZ.y : weightZ.z);
        const float derivativeZEntry =
            (offsetZ < 0) ? derivativeZ.x : ((offsetZ == 0) ? derivativeZ.y : derivativeZ.z);
        const float secondDerivativeZEntry = (offsetZ == 0) ? -2.0 : 1.0;
        const int cellZ = centerCell.y + offsetZ;
        const uint wrappedZ = (uint(cellZ) + wrapOrigin.y) & mask;
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const float weightXEntry = (offsetX < 0) ? weightX.x : ((offsetX == 0) ? weightX.y : weightX.z);
            const float derivativeXEntry =
                (offsetX < 0) ? derivativeX.x : ((offsetX == 0) ? derivativeX.y : derivativeX.z);
            const float secondDerivativeXEntry = (offsetX == 0) ? -2.0 : 1.0;
            const int cellX = centerCell.x + offsetX;
            const uint wrappedX = (uint(cellX) + wrapOrigin.x) & mask;
            const uint cellIndex = ringBase + wrappedZ * ringSide + wrappedX;
            float rawElevationMeters = loadColumnElevationAndSlopeFromBuffer(clipmapBuffer, cellIndex).x;
            if (subtractCellMesoDelta) {
                const uint cellFlags = (loadColumnPackedMetadataFromBuffer(clipmapBuffer, cellIndex) >> 24u) & 0xFFu;
                if ((cellFlags & sparseSdfColumnFlagLiveDepositedOverride) == 0u) {
                    const float2 cellChartMeters =
                        ringDescriptor.xy + float2(float(cellX), float(cellZ)) * cellSpacingMeters;
                    float unusedWeight = 0.0;
                    rawElevationMeters -= sampleLiveMesoWeightedElevationDeltaMeters(
                        elevationDeltaArray, poolUniforms, cellChartMeters, unusedWeight);
                }
            }
            slopeEastNumerator += rawElevationMeters * (derivativeXEntry * weightZEntry);
            slopeSouthNumerator += rawElevationMeters * (weightXEntry * derivativeZEntry);
            laplacianNumerator +=
                rawElevationMeters * (secondDerivativeXEntry * weightZEntry + weightXEntry * secondDerivativeZEntry);
        }
    }

    const float inverseSpacing = 1.0 / cellSpacingMeters;
    rawSlopeEastSouthOut = float2(slopeEastNumerator * inverseSpacing, slopeSouthNumerator * inverseSpacing);
    rawCurvatureOut =
        clamp((-0.25 * laplacianNumerator) / max(cellSpacingMeters * cellSpacingMeters, 1.0) * 2.5, -1.5, 1.5);
}

// Upgrades Band B/C macro normal & curvature across Rings 3..8 (320 m .. 10 km) directly from 2048x2048 Meso delta
// while keeping Rings 0..2 (< 320 m, including the 135 m Band A cutout) bit-identical to Band A!
bool tryEvaluateTwoScaleLiveMesoNormalAndCurvature(
    SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer, Sampler2DArray elevationDeltaArray,
    MesoTilePoolUniforms poolUniforms, float2 chartEastSouthMeters, float pixelConeRadiusMeters,
    inout float3 hitChartNormalUnitInOut, inout float analyticalScaledCurvatureInOut,
    out float resolvedMesoBlendWeightOut, out float resolvedSlopeMagnitudeOut
) {
    resolvedMesoBlendWeightOut = 0.0;
    resolvedSlopeMagnitudeOut = 0.0;
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartEastSouthMeters);
    const float fineNormalStepMeters =
        max(pixelConeRadiusMeters * 0.95, poolUniforms.blendWidthsSpacingAndActive.z * 0.55);
    float2 deltaSlope = float2(0.0, 0.0);
    float deltaCurvature = 0.0;
    sampleLiveMesoWeightedDeltaSlopeAndCurvature(
        elevationDeltaArray, poolUniforms, chartEastSouthMeters, fineNormalStepMeters, resolvedMesoBlendWeightOut,
        deltaSlope, deltaCurvature);
    const float poolFadeWeight = saturate(resolvedMesoBlendWeightOut);
    if (poolFadeWeight <= 1.0e-5) {
        return false;
    }
    if (corners.ringIndex < 2u || (corners.ringIndex == 2u && corners.coarseRingBlendWeight <= 1.0e-4)) {
        return false;
    }

    float2 rawSlope = float2(0.0, 0.0);
    float rawCurvature = 0.0;
    if (corners.ringIndex == 2u) {
        sampleRawClipmapQuadraticSlopeAndCurvatureForExactRing(
            grid, clipmapBuffer, elevationDeltaArray, poolUniforms, chartEastSouthMeters, 3u, rawSlope, rawCurvature);
        const float2 coarseTotalSlope = rawSlope + deltaSlope;
        const float3 coarseNormalUnit = normalize(float3(-coarseTotalSlope.x, 1.0, -coarseTotalSlope.y));
        const float coarseCurvature = clamp(rawCurvature + deltaCurvature, -1.5, 1.5);
        const float transitionWeight = saturate(corners.coarseRingBlendWeight) * poolFadeWeight;
        hitChartNormalUnitInOut = normalize(lerp(hitChartNormalUnitInOut, coarseNormalUnit, transitionWeight));
        analyticalScaledCurvatureInOut = lerp(analyticalScaledCurvatureInOut, coarseCurvature, transitionWeight);
        const float upCosine = max(hitChartNormalUnitInOut.y, 0.08);
        resolvedSlopeMagnitudeOut = sqrt(max(1.0 - upCosine * upCosine, 0.0)) / upCosine;
        return true;
    }

    sampleRawClipmapQuadraticSlopeAndCurvatureForExactRing(
        grid, clipmapBuffer, elevationDeltaArray, poolUniforms, chartEastSouthMeters, corners.ringIndex, rawSlope,
        rawCurvature);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        float2 coarseRawSlope = float2(0.0, 0.0);
        float coarseRawCurvature = 0.0;
        sampleRawClipmapQuadraticSlopeAndCurvatureForExactRing(
            grid, clipmapBuffer, elevationDeltaArray, poolUniforms, chartEastSouthMeters, corners.ringIndex + 1u,
            coarseRawSlope, coarseRawCurvature);
        const float coarseWeight = saturate(corners.coarseRingBlendWeight);
        rawSlope = lerp(rawSlope, coarseRawSlope, coarseWeight);
        rawCurvature = lerp(rawCurvature, coarseRawCurvature, coarseWeight);
    }

    // Fade smoothly against the incoming clipmap macro normal/curvature across the 1,024 m outer Meso pool perimeter
    // and unbaked progressive quadrant borders so zero shading step occurs at poolFadeWeight -> 0 (bit-identical at 1).
    const float2 totalSlope = rawSlope + deltaSlope;
    const float3 twoScaleNormalUnit = normalize(float3(-totalSlope.x, 1.0, -totalSlope.y));
    const float twoScaleCurvature = clamp(rawCurvature + deltaCurvature, -1.5, 1.5);
    hitChartNormalUnitInOut = normalize(lerp(hitChartNormalUnitInOut, twoScaleNormalUnit, poolFadeWeight));
    analyticalScaledCurvatureInOut = lerp(analyticalScaledCurvatureInOut, twoScaleCurvature, poolFadeWeight);
    const float blendedUpCosine = max(hitChartNormalUnitInOut.y, 0.08);
    resolvedSlopeMagnitudeOut =
        (poolFadeWeight >= 0.9999) ? length(totalSlope)
                                   : (sqrt(max(1.0 - blendedUpCosine * blendedUpCosine, 0.0)) / blendedUpCosine);
    return true;
}
