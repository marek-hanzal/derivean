#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"

static const float surfaceClipmapPi = 3.14159265359;

// Branchless bounds test avoiding nested scalar branches in compiled Metal and DXIL shaders.
bool chartPointInsideBounds(float2 chartMeters, float4 boundsMeters) {
    const float2 clearanceLow = chartMeters - boundsMeters.xy;
    const float2 clearanceHigh = boundsMeters.zw - chartMeters;
    const float2 clearance = min(clearanceLow, clearanceHigh);
    return min(clearance.x, clearance.y) >= 0.0;
}

int resolveBaseClipmapRing(SurfaceClipmapUniforms clipmap, float2 chartMeters) {
    if (clipmap.ringMetrics[0].w > 0.5 && chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[0])) {
        return 0;
    }
    if (clipmap.ringMetrics[1].w > 0.5 && chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[1])) {
        return 1;
    }
    if (clipmap.ringMetrics[2].w > 0.5 && chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[2])) {
        return 2;
    }
    if (clipmap.ringMetrics[3].w > 0.5 && chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[3])) {
        return 3;
    }
    return 4;
}

// Selects the finest active clipmap ring covering chartMeters at or above minimumRingIndex without dynamic indexing.
bool selectSurfaceClipmapRing(SurfaceClipmapUniforms clipmap, float2 chartMeters, int minimumRingIndex,
                              out float selectedLayerOut, out float4 selectedMetricsOut) {
    if (minimumRingIndex <= 0 && clipmap.ringMetrics[0].w > 0.5 &&
        chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[0])) {
        selectedLayerOut = 0.0;
        selectedMetricsOut = clipmap.ringMetrics[0];
        return true;
    }
    if (minimumRingIndex <= 1 && clipmap.ringMetrics[1].w > 0.5 &&
        chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[1])) {
        selectedLayerOut = 1.0;
        selectedMetricsOut = clipmap.ringMetrics[1];
        return true;
    }
    if (minimumRingIndex <= 2 && clipmap.ringMetrics[2].w > 0.5 &&
        chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[2])) {
        selectedLayerOut = 2.0;
        selectedMetricsOut = clipmap.ringMetrics[2];
        return true;
    }
    if (clipmap.ringMetrics[3].w > 0.5 && chartPointInsideBounds(chartMeters, clipmap.ringValidBoundsMeters[3])) {
        selectedLayerOut = 3.0;
        selectedMetricsOut = clipmap.ringMetrics[3];
        return true;
    }
    selectedLayerOut = -1.0;
    selectedMetricsOut = float4(0.0);
    return false;
}

float4 sampleHeightAndEmissionClipmap(Sampler2DArray heightEmissionClipmap, SurfaceClipmapUniforms clipmap,
                                      float2 chartMeters, int minimumRingIndex, out bool validOut,
                                      out float spacingMetersOut) {
    float selectedLayer = -1.0;
    float4 selectedMetrics = float4(0.0);
    if (!selectSurfaceClipmapRing(clipmap, chartMeters, minimumRingIndex, selectedLayer, selectedMetrics)) {
        validOut = false;
        spacingMetersOut = 0.0;
        return float4(0.0);
    }
    const float2 textureCoordinates = chartMeters * selectedMetrics.x;
    const float4 texel = heightEmissionClipmap.SampleLevel(float3(textureCoordinates, selectedLayer), 0.0);
    validOut = true;
    spacingMetersOut = selectedMetrics.y;
    return float4(texel.r + selectedMetrics.z, max(texel.gba, float3(0.0)));
}

// Smoothly fades clipmap lighting over the outer 12 percent of ring 3 so orbital altitudes show zero square seam.
float computeClipmapOuterFadeWeight(SurfaceClipmapUniforms clipmap, float2 chartMeters) {
    if (clipmap.ringMetrics[3].w < 0.5) {
        return 0.0;
    }
    const float4 outerBounds = clipmap.ringValidBoundsMeters[3];
    const float2 clearance = min(chartMeters - outerBounds.xy, outerBounds.zw - chartMeters);
    const float edgeClearance = min(clearance.x, clearance.y);
    const float fadeMarginMeters = max(0.12 * (outerBounds.z - outerBounds.x), 1.0);
    return smoothstep(0.0, fadeMarginMeters, edgeClearance);
}

// Computes a smooth C2 quintic 0..1 circular cross-fade weight across the outer 28 percent of the ring span
// (radialDistance in [0.44, 1.0]) so adjacent clipmap rings transition seamlessly with radial contours and reach
// 1.0 strictly before every square edge and corner. Ring 3 fades via computeClipmapOuterFadeWeight instead.
float computeClipmapRingCrossFadeWeight(SurfaceClipmapUniforms clipmap, float2 chartMeters, int ringIndex) {
    if (ringIndex < 0 || ringIndex >= 3) {
        return 0.0;
    }
    const float4 ringBounds =
        ringIndex == 0 ? clipmap.ringValidBoundsMeters[0]
                       : (ringIndex == 1 ? clipmap.ringValidBoundsMeters[1] : clipmap.ringValidBoundsMeters[2]);
    const float2 ringCenterMeters = 0.5 * (ringBounds.xy + ringBounds.zw);
    const float2 ringHalfExtentMeters = max(0.5 * (ringBounds.zw - ringBounds.xy), float2(1.0, 1.0));
    const float2 normalizedOffset = (chartMeters - ringCenterMeters) / ringHalfExtentMeters;
    const float radialDistance = length(normalizedOffset);
    const float fadeStartFraction = 1.0 - 2.0 * 0.28;
    const float linearFade =
        saturate((radialDistance - fadeStartFraction) / max(1.0 - fadeStartFraction, 1.0e-4));
    return linearFade * linearFade * linearFade * (linearFade * (6.0 * linearFade - 15.0) + 10.0);
}

// Samples terrain elevation from the finest active clipmap ring at or above minimumRingIndex with C2 radial
// cross-fade across rings 0..2 into the next coarser ring so square clipmap borders never appear on oceans.
float sampleRadiallyBlendedClipmapElevation(Sampler2DArray heightEmissionClipmap, SurfaceClipmapUniforms clipmap,
                                            float2 chartMeters, int minimumRingIndex, out bool validOut) {
    int ringIndex = max(minimumRingIndex, resolveBaseClipmapRing(clipmap, chartMeters));
    if (ringIndex >= 4) {
        validOut = false;
        return 0.0;
    }
    float ringCrossFadeWeight = computeClipmapRingCrossFadeWeight(clipmap, chartMeters, ringIndex);
    if (ringIndex < 3 && ringCrossFadeWeight >= 0.999) {
        ringIndex += 1;
        ringCrossFadeWeight = computeClipmapRingCrossFadeWeight(clipmap, chartMeters, ringIndex);
    }
    float unusedSpacingMeters = 0.0;
    const float4 primarySample = sampleHeightAndEmissionClipmap(
        heightEmissionClipmap, clipmap, chartMeters, ringIndex, validOut, unusedSpacingMeters);
    if (!validOut) {
        return 0.0;
    }
    if (ringIndex < 3 && ringCrossFadeWeight > 1.0e-4) {
        bool coarseValid = false;
        const float4 coarseSample = sampleHeightAndEmissionClipmap(
            heightEmissionClipmap, clipmap, chartMeters, ringIndex + 1, coarseValid, unusedSpacingMeters);
        if (coarseValid) {
            return lerp(primarySample.r, coarseSample.r, ringCrossFadeWeight);
        }
    }
    return primarySample.r;
}
