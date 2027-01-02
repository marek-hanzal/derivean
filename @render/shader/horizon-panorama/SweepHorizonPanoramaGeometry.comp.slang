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
    uint unusedRingIndex = 7u;
    float2 previousChartMeters = observerChartMeters + chartStepPerMeter * innerStartMeters;
    float previousElevationHeightMeters = sampleHorizonClipmapSurfaceElevationMeters(
        gridUniforms, columnContextClipmap, previousChartMeters, unusedRingIndex);
    float3 previousOutwardUnit;
    const float3 previousAnchorMeters = projectPlanetChartPointToAnchorMeters(
        planetRadiusMeters, previousChartMeters, previousElevationHeightMeters, previousOutwardUnit);
    const float3 previousEyeToPointMeters = previousAnchorMeters - eyeProjectedMeters;
    const float previousRadialDistanceMeters = max(length(previousEyeToPointMeters), 1.0);
    float previousSineElevation = clamp(dot(previousEyeToPointMeters, basisUpUnit) / previousRadialDistanceMeters, -1.0, 1.0);
    const float initialElevationRadians = asin(previousSineElevation);
    float highestSineElevation = previousSineElevation;

    const float initialRowFloat = convertElevationRadiansToHorizonPanoramaRowFloat(
        initialElevationRadians, minimumElevationRadians, maximumElevationRadians, inverseElevationSpan, heightTexels);
    int cursorRow = clamp(int(floor(initialRowFloat)), -1, int(heightTexels) - 1);
    for (int clearRow = cursorRow + 1; clearRow < int(heightTexels); ++clearRow) {
        if (clearRow >= 0) {
            panoramaRadialDistanceOutput.Store(uint2(columnIndex, uint(clearRow)), 0.0);
        }
    }

    const float geometricStepRatio = pow(outerEndMeters / innerStartMeters, 1.0 / float(horizonPanoramaMarchStepCount));
    float horizontalDistanceMeters = innerStartMeters;
    uint activeHitRowCount = 0u;

    for (uint stepIndex = 1u; stepIndex <= horizonPanoramaMarchStepCount; ++stepIndex) {
        horizontalDistanceMeters = (stepIndex == horizonPanoramaMarchStepCount)
                                       ? outerEndMeters
                                       : (horizontalDistanceMeters * geometricStepRatio);
        const float2 currentChartMeters = observerChartMeters + chartStepPerMeter * horizontalDistanceMeters;
        const float currentSurfaceHeightMeters = sampleHorizonClipmapSurfaceElevationMeters(
            gridUniforms, columnContextClipmap, currentChartMeters, unusedRingIndex);
        float3 currentOutwardUnit;
        const float3 currentAnchorMeters = projectPlanetChartPointToAnchorMeters(
            planetRadiusMeters, currentChartMeters, currentSurfaceHeightMeters, currentOutwardUnit);
        const float3 currentEyeToPointMeters = currentAnchorMeters - eyeProjectedMeters;
        const float currentRadialDistanceMeters = max(length(currentEyeToPointMeters), 1.0);
        const float currentSineElevation =
            clamp(dot(currentEyeToPointMeters, basisUpUnit) / currentRadialDistanceMeters, -1.0, 1.0);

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
