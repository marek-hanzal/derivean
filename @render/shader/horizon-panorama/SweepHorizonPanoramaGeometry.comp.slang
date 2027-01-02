// Pass 1 of amortized 1/12-azimuth Horizon Panoramic Cache update: exact monotonic front-to-back height-profile sweep
// per azimuth column over authoritative ColumnContextClipmap Rings 6-8 (44-250 km) with spherical curvature projection,
// writing camera-invariant radial hit distances (R32_FLOAT) and zero-atomic per-column active texel counts.
// References: Max (1988); Bruneton & Neyret (2008) (docs/credits.md).
#include "chart-projection/PlanetChartGeometry.slang"
#include "horizon-panorama/HorizonPanoramaClipmapSampling.slang"
#include "horizon-panorama/HorizonPanoramaShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
WTexture2D<float> panoramaRadialDistanceOutput : register(u0, space1);
RWStructuredBuffer<uint> columnActivePixelCounts : register(u1, space1);
ConstantBuffer<HorizonPanoramaUpdateUniforms> updateUniforms : register(b0, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b1, space2);
#else
// SDL's Metal compute ABI binds uniforms before storage buffers and writable storage textures separately.
[[vk::binding(0, 2)]] ConstantBuffer<HorizonPanoramaUpdateUniforms> updateUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(0, 1)]] WTexture2D<float> panoramaRadialDistanceOutput;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> columnActivePixelCounts;
#endif

struct HorizonPanoramaSweepClipmapContext {
    float2 fineOriginMeters;
    float fineInverseSpacingMeters;
    uint2 fineWrapOrigin;
    uint fineRingBaseOffset;
    float2 coarseOriginMeters;
    float coarseInverseSpacingMeters;
    uint2 coarseWrapOrigin;
    uint coarseRingBaseOffset;
    uint ringSide;
    uint ringMask;
    float maximumCellCoordinate;
    float clampMaximumCoordinate;
    bool hasCoarseRing;
};

HorizonPanoramaSweepClipmapContext buildHorizonPanoramaSweepClipmapContext(SparseSdfGridUniforms grid) {
    const uint ringSide = max(grid.clipmapDimensionsAndCounts.x, 2u);
    const uint ringCount = clamp(grid.clipmapDimensionsAndCounts.y, 1u, sparseSdfClipmapRingCount);
    const uint activeMinimumValidRing = (grid.clipmapDimensionsAndCounts.w >> 8u) & 0xFu;
    const uint fineRingIndex = min(max(7u, activeMinimumValidRing), ringCount - 1u);
    const bool hasCoarseRing = (fineRingIndex + 1u) < ringCount;
    const uint coarseRingIndex = hasCoarseRing ? (fineRingIndex + 1u) : fineRingIndex;
    const uint ringCellStride = ringSide * ringSide;
    const float4 fineDescriptor = grid.clipmapRingOriginsAndSpacing[fineRingIndex];
    const float4 coarseDescriptor = grid.clipmapRingOriginsAndSpacing[coarseRingIndex];
    const uint finePackedWrap = asuint(fineDescriptor.w);
    const uint coarsePackedWrap = asuint(coarseDescriptor.w);
    HorizonPanoramaSweepClipmapContext context;
    context.fineOriginMeters = fineDescriptor.xy;
    context.fineInverseSpacingMeters = 1.0 / max(fineDescriptor.z, 0.05);
    context.fineWrapOrigin = uint2(finePackedWrap & 0xFFFFu, (finePackedWrap >> 16u) & 0xFFFFu);
    context.fineRingBaseOffset = fineRingIndex * ringCellStride;
    context.coarseOriginMeters = coarseDescriptor.xy;
    context.coarseInverseSpacingMeters = 1.0 / max(coarseDescriptor.z, 0.05);
    context.coarseWrapOrigin = uint2(coarsePackedWrap & 0xFFFFu, (coarsePackedWrap >> 16u) & 0xFFFFu);
    context.coarseRingBaseOffset = coarseRingIndex * ringCellStride;
    context.ringSide = ringSide;
    context.ringMask = ringSide - 1u;
    context.maximumCellCoordinate = float(ringSide) - 1.0;
    context.clampMaximumCoordinate = float(ringSide) - 1.001;
    context.hasCoarseRing = hasCoarseRing;
    return context;
}

float sampleHorizonRingElevationFromLocalCoordinate(ColumnContextClipmapBuffer clipmap, float2 localCoordinate,
                                                    uint2 wrapOrigin, uint ringBaseOffset, uint ringSide, uint ringMask,
                                                    float clampMaximumCoordinate) {
    const float2 clampedLocal = clamp(localCoordinate, float2(0.0, 0.0), float2(clampMaximumCoordinate, clampMaximumCoordinate));
    const uint2 baseCell = uint2(clampedLocal);
    const float2 fraction = saturate(clampedLocal - float2(baseCell));
    const uint2 wrapped00 = (baseCell + wrapOrigin) & ringMask;
    const uint wrappedX1 = (wrapped00.x + 1u) & ringMask;
    const uint wrappedY1 = (wrapped00.y + 1u) & ringMask;
    const uint row0Offset = ringBaseOffset + wrapped00.y * ringSide;
    const uint row1Offset = ringBaseOffset + wrappedY1 * ringSide;
    const float elevation00 = loadHorizonClipmapSurfaceElevationMeters(clipmap, row0Offset + wrapped00.x);
    const float elevation10 = loadHorizonClipmapSurfaceElevationMeters(clipmap, row0Offset + wrappedX1);
    const float elevation01 = loadHorizonClipmapSurfaceElevationMeters(clipmap, row1Offset + wrapped00.x);
    const float elevation11 = loadHorizonClipmapSurfaceElevationMeters(clipmap, row1Offset + wrappedX1);
    return lerp(lerp(elevation00, elevation10, fraction.x), lerp(elevation01, elevation11, fraction.x), fraction.y);
}

// Bit-equivalent direct Ring 7/8 sampler for the 96-step sweep: avoids per-step 9-ring scan and duplicate divisions.
float sampleHorizonClipmapSweepElevationMeters(HorizonPanoramaSweepClipmapContext context,
                                               ColumnContextClipmapBuffer clipmap, float2 chartPositionMeters) {
    const float2 localFine = (chartPositionMeters - context.fineOriginMeters) * context.fineInverseSpacingMeters;
    if (!context.hasCoarseRing) {
        return sampleHorizonRingElevationFromLocalCoordinate(
            clipmap, localFine, context.fineWrapOrigin, context.fineRingBaseOffset, context.ringSide, context.ringMask,
            context.clampMaximumCoordinate);
    }
    const float edgeDistanceCells =
        min(min(localFine.x, localFine.y),
            min(context.maximumCellCoordinate - localFine.x, context.maximumCellCoordinate - localFine.y));
    if (edgeDistanceCells >= 9.5) {
        return sampleHorizonRingElevationFromLocalCoordinate(
            clipmap, localFine, context.fineWrapOrigin, context.fineRingBaseOffset, context.ringSide, context.ringMask,
            context.clampMaximumCoordinate);
    }
    const float2 localCoarse = (chartPositionMeters - context.coarseOriginMeters) * context.coarseInverseSpacingMeters;
    const float coarseElevationMeters = sampleHorizonRingElevationFromLocalCoordinate(
        clipmap, localCoarse, context.coarseWrapOrigin, context.coarseRingBaseOffset, context.ringSide,
        context.ringMask, context.clampMaximumCoordinate);
    if (edgeDistanceCells < 1.5) {
        return coarseElevationMeters;
    }
    const float fineElevationMeters = sampleHorizonRingElevationFromLocalCoordinate(
        clipmap, localFine, context.fineWrapOrigin, context.fineRingBaseOffset, context.ringSide, context.ringMask,
        context.clampMaximumCoordinate);
    return lerp(fineElevationMeters, coarseElevationMeters, 1.0 - smoothstep(1.5, 9.5, edgeDistanceCells));
}

[numthreads(32, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint startColumnIndex = updateUniforms.sliceColumnRangeAndDimensions.x;
    const uint endColumnIndex = updateUniforms.sliceColumnRangeAndDimensions.y;
    const uint widthTexels = updateUniforms.sliceColumnRangeAndDimensions.z;
    const uint heightTexels = updateUniforms.sliceColumnRangeAndDimensions.w;
    const uint columnIndex = startColumnIndex + threadIdentifier.x;
    if (columnIndex >= endColumnIndex || columnIndex >= widthTexels) {
        return;
    }

    const float3 basisEastUnit = updateUniforms.basisEastAndMinimumElevationRadians.xyz;
    const float minimumElevationRadians = updateUniforms.basisEastAndMinimumElevationRadians.w;
    const float3 basisUpUnit = updateUniforms.basisUpAndMaximumElevationRadians.xyz;
    const float maximumElevationRadians = updateUniforms.basisUpAndMaximumElevationRadians.w;
    const float3 basisSouthUnit = updateUniforms.basisSouthAndInverseElevationSpan.xyz;
    const float inverseElevationSpan = updateUniforms.basisSouthAndInverseElevationSpan.w;

    const float2 observerChartMeters = updateUniforms.observerChartAndDistanceRangeMeters.xy;
    const float innerStartMeters = max(updateUniforms.observerChartAndDistanceRangeMeters.z, 1000.0);
    const float outerEndMeters = max(updateUniforms.observerChartAndDistanceRangeMeters.w, innerStartMeters + 1000.0);
    const float3 eyeProjectedMeters = updateUniforms.eyeProjectedAndPlanetRadiusMeters.xyz;
    const float planetRadiusMeters = max(updateUniforms.eyeProjectedAndPlanetRadiusMeters.w, 1.0);
    const float outerFadeStartMeters = updateUniforms.observerFromCenterAndFadeStartMeters.w;

    const float azimuthRadians = (float(columnIndex) + 0.5) * (horizonPanoramaTwoPi / float(max(widthTexels, 1u)));
    const float3 tangentRayHorizontal = basisEastUnit * cos(azimuthRadians) + basisSouthUnit * sin(azimuthRadians);
    const float safeUpY = max(basisUpUnit.y, 0.05);
    const float inversePlanetRadius = 1.0 / planetRadiusMeters;
    const float2 chartStepPerMeter =
        (tangentRayHorizontal.xz - (observerChartMeters * inversePlanetRadius) * tangentRayHorizontal.y) / safeUpY;

    // Step 0 anchors the exact inner handoff boundary (44 km); rows strictly below elevation0 belong to near live
    // terrain (<44 km) and are deterministically cleared to 0.0 distance.
    const HorizonPanoramaSweepClipmapContext sweepClipmapContext =
        buildHorizonPanoramaSweepClipmapContext(gridUniforms);
    float2 previousChartMeters = observerChartMeters + chartStepPerMeter * innerStartMeters;
    float previousElevationHeightMeters = sampleHorizonClipmapSweepElevationMeters(
        sweepClipmapContext, columnContextClipmap, previousChartMeters);
    float3 previousOutwardUnit;
    const float3 previousAnchorMeters = projectPlanetChartPointToAnchorMeters(
        planetRadiusMeters, previousChartMeters, previousElevationHeightMeters, previousOutwardUnit);
    const float3 previousEyeToPointMeters = previousAnchorMeters - eyeProjectedMeters;
    const float previousInverseRadialDistance = rsqrt(max(dot(previousEyeToPointMeters, previousEyeToPointMeters), 1.0));
    float previousSineElevation = clamp(dot(previousEyeToPointMeters, basisUpUnit) * previousInverseRadialDistance, -1.0, 1.0);
    const float initialElevationRadians = asin(previousSineElevation);
    float highestSineElevation = previousSineElevation;

    const float initialRowFloat = convertElevationRadiansToHorizonPanoramaRowFloat(
        initialElevationRadians, minimumElevationRadians, maximumElevationRadians, inverseElevationSpan, heightTexels);
    int cursorRow = clamp(int(floor(initialRowFloat)), -1, int(heightTexels) - 1);
    const int firstClearRow = max(cursorRow + 1, 0);
    for (int clearRow = firstClearRow; clearRow < int(heightTexels); ++clearRow) {
        panoramaRadialDistanceOutput.Store(uint2(columnIndex, uint(clearRow)), 0.0);
    }

    const float geometricStepRatio = pow(outerEndMeters / innerStartMeters, 1.0 / float(horizonPanoramaMarchStepCount));
    float horizontalDistanceMeters = innerStartMeters;
    uint activeHitRowCount = 0u;

    for (uint stepIndex = 1u; stepIndex <= horizonPanoramaMarchStepCount; ++stepIndex) {
        horizontalDistanceMeters = (stepIndex == horizonPanoramaMarchStepCount)
                                       ? outerEndMeters
                                       : (horizontalDistanceMeters * geometricStepRatio);
        const float2 currentChartMeters = observerChartMeters + chartStepPerMeter * horizontalDistanceMeters;
        const float currentSurfaceHeightMeters = sampleHorizonClipmapSweepElevationMeters(
            sweepClipmapContext, columnContextClipmap, currentChartMeters);
        const float2 scaledChart = currentChartMeters * inversePlanetRadius;
        const float squaredOffset = dot(scaledChart, scaledChart);
        const float lengthFactor = sqrt(1.0 + squaredOffset);
        const float inverseLengthFactor = 1.0 / lengthFactor;
        const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
        const float3 currentAnchorMeters = float3(
            (currentChartMeters.x + scaledChart.x * currentSurfaceHeightMeters) * inverseLengthFactor,
            currentSurfaceHeightMeters - (planetRadiusMeters + currentSurfaceHeightMeters) * radialDropFactor,
            (currentChartMeters.y + scaledChart.y * currentSurfaceHeightMeters) * inverseLengthFactor);
        const float3 currentEyeToPointMeters = currentAnchorMeters - eyeProjectedMeters;
        const float currentInverseRadialDistance =
            rsqrt(max(dot(currentEyeToPointMeters, currentEyeToPointMeters), 1.0));
        const float currentSineElevation =
            clamp(dot(currentEyeToPointMeters, basisUpUnit) * currentInverseRadialDistance, -1.0, 1.0);

        if (currentSineElevation > highestSineElevation && cursorRow >= 0) {
            const float previousElevationRadians = asin(previousSineElevation);
            const float currentElevationRadians = asin(currentSineElevation);
            const float currentRowFloat = convertElevationRadiansToHorizonPanoramaRowFloat(
                currentElevationRadians, minimumElevationRadians, maximumElevationRadians, inverseElevationSpan,
                heightTexels);
            const int targetTopRow = max(0, int(ceil(currentRowFloat)));
            const float elevationStepDelta = max(currentElevationRadians - previousElevationRadians, 1.0e-6);

            for (int fillRow = cursorRow; fillRow >= targetTopRow; --fillRow) {
                const float rowElevationRadians = evaluateHorizonPanoramaRowCenterElevationRadians(
                    uint(fillRow), heightTexels, minimumElevationRadians, maximumElevationRadians);
                const float segmentFraction =
                    saturate((rowElevationRadians - previousElevationRadians) / elevationStepDelta);
                const float2 hitChartMeters = lerp(previousChartMeters, currentChartMeters, segmentFraction);
                const float hitSurfaceHeightMeters =
                    lerp(previousElevationHeightMeters, currentSurfaceHeightMeters, segmentFraction);
                float3 hitOutwardUnit;
                const float3 hitAnchorMeters = projectPlanetChartPointToAnchorMeters(
                    planetRadiusMeters, hitChartMeters, hitSurfaceHeightMeters, hitOutwardUnit);
                const float hitRadialDistanceMeters = max(length(hitAnchorMeters - eyeProjectedMeters), 1.0);
                const float farHorizonDissolve =
                    1.0 - smoothstep(outerFadeStartMeters, outerEndMeters, hitRadialDistanceMeters);
                const bool visibleRow = farHorizonDissolve > 1.0e-4;
                panoramaRadialDistanceOutput.Store(uint2(columnIndex, uint(fillRow)),
                                                   visibleRow ? hitRadialDistanceMeters : 0.0);
                if (visibleRow) {
                    ++activeHitRowCount;
                }
            }

            cursorRow = min(cursorRow, targetTopRow - 1);
            highestSineElevation = currentSineElevation;
        }

        previousChartMeters = currentChartMeters;
        previousElevationHeightMeters = currentSurfaceHeightMeters;
        previousSineElevation = currentSineElevation;
    }

    for (int skyRow = cursorRow; skyRow >= 0; --skyRow) {
        panoramaRadialDistanceOutput.Store(uint2(columnIndex, uint(skyRow)), 0.0);
    }
    columnActivePixelCounts[columnIndex] = activeHitRowCount;
}
