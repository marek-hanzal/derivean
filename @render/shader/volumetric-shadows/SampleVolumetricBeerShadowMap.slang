// Portable single-binding sampler for the 2-cascade 256x256x2 2-channel Exponential / Beer Volumetric Shadow Map.
// Performs 4-tap bilinear half2 filtering in light space, supports height-resolved receiver depth attenuation
// (so mountain summits above clouds stay sunlit while valleys, oceans, plumes, god rays, and lower clouds receive
// accurate translucent Beer shadows), and gracefully cross-fades to analytic CloudShadows beyond +/-48 km.
// References: Lokovic & Veach (SIGGRAPH 2000); Hillaire (2020) (docs/credits.md).
#pragma once

#include "volumetric-shadows/VolumetricShadowMapShared.slang"

struct VolumetricBeerShadowEvaluation {
    float transmittance;
    float opticalDepth;
    float eddingtonDiffuseTransmission;
    float mapCoverageWeight;
};

float2 sampleVolumetricBeerShadowCascadeBilinear(
    VolumetricBeerShadowReadBuffer shadowBuffer, uint cascadeIndex, float2 normalizedCoordinate
) {
    const float2 texelSpace = saturate(normalizedCoordinate) * float(volumetricBeerShadowResolutionTexels) - float2(0.5, 0.5);
    const int2 baseTexel = int2(floor(texelSpace));
    const float2 fraction = saturate(texelSpace - float2(baseTexel));
    const int maximumIndex = int(volumetricBeerShadowResolutionTexels) - 1;
    const uint lowTexelX = uint(clamp(baseTexel.x, 0, maximumIndex));
    const uint highTexelX = uint(clamp(baseTexel.x + 1, 0, maximumIndex));
    const uint lowTexelY = uint(clamp(baseTexel.y, 0, maximumIndex));
    const uint highTexelY = uint(clamp(baseTexel.y + 1, 0, maximumIndex));
    const uint cascadeBaseWord =
        volumetricBeerShadowHeaderWordCount + cascadeIndex * volumetricBeerShadowTexelsPerCascade;

    const float2 sample00 = unpackVolumetricBeerShadowTexel(
        loadVolumetricBeerShadowWord(shadowBuffer, cascadeBaseWord + lowTexelY * volumetricBeerShadowResolutionTexels + lowTexelX));
    const float2 sample10 = unpackVolumetricBeerShadowTexel(
        loadVolumetricBeerShadowWord(shadowBuffer, cascadeBaseWord + lowTexelY * volumetricBeerShadowResolutionTexels + highTexelX));
    const float2 sample01 = unpackVolumetricBeerShadowTexel(
        loadVolumetricBeerShadowWord(shadowBuffer, cascadeBaseWord + highTexelY * volumetricBeerShadowResolutionTexels + lowTexelX));
    const float2 sample11 = unpackVolumetricBeerShadowTexel(
        loadVolumetricBeerShadowWord(shadowBuffer, cascadeBaseWord + highTexelY * volumetricBeerShadowResolutionTexels + highTexelX));

    // Bilinear optical depth is unconditionally exact; weight front depth strictly by occluding texels so clear-sky
    // sentinel texels (-30000) never corrupt penumbra front-surface depth!
    const float bilinearWeight00 = (1.0 - fraction.x) * (1.0 - fraction.y);
    const float bilinearWeight10 = fraction.x * (1.0 - fraction.y);
    const float bilinearWeight01 = (1.0 - fraction.x) * fraction.y;
    const float bilinearWeight11 = fraction.x * fraction.y;
    const float interpolatedOpticalDepth =
        sample00.y * bilinearWeight00 + sample10.y * bilinearWeight10 +
        sample01.y * bilinearWeight01 + sample11.y * bilinearWeight11;

    const float occluderWeight00 = sample00.y > 1.0e-3 ? bilinearWeight00 : 0.0;
    const float occluderWeight10 = sample10.y > 1.0e-3 ? bilinearWeight10 : 0.0;
    const float occluderWeight01 = sample01.y > 1.0e-3 ? bilinearWeight01 : 0.0;
    const float occluderWeight11 = sample11.y > 1.0e-3 ? bilinearWeight11 : 0.0;
    const float occluderWeightSum = occluderWeight00 + occluderWeight10 + occluderWeight01 + occluderWeight11;
    const float interpolatedFrontDepthQuarterMeters =
        occluderWeightSum > 1.0e-5
            ? ((sample00.x * occluderWeight00 + sample10.x * occluderWeight10 +
                sample01.x * occluderWeight01 + sample11.x * occluderWeight11) / occluderWeightSum)
            : volumetricBeerShadowNoOccluderQuarterMeters;
    return float2(interpolatedFrontDepthQuarterMeters, interpolatedOpticalDepth);
}

// Evaluates 2-cascade Beer Shadow Map transmittance at an arbitrary planetary world-space position.
VolumetricBeerShadowEvaluation evaluateVolumetricBeerShadowAtWorldPosition(
    VolumetricBeerShadowReadBuffer shadowBuffer, float3 receiverWorldPositionMeters,
    float minimumDepthBehindFrontMeters = 0.0
) {
    VolumetricBeerShadowEvaluation result;
    result.transmittance = 1.0;
    result.opticalDepth = 0.0;
    result.eddingtonDiffuseTransmission = 1.0;
    result.mapCoverageWeight = 0.0;

    const float4 lightDirectionAndActive = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 2u);
    if (lightDirectionAndActive.w <= 0.5) {
        return result;
    }

    const float4 lightRightAndHalf0 = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 0u);
    const float4 lightUpAndHalf1 = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 1u);
    const float4 cascadeZeroOriginAndSpan = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 3u);
    const float4 cascadeOneOriginAndOvercast = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 4u);
    const float4 observerWorldAndCoverage = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 8u);

    result.eddingtonDiffuseTransmission = saturate(cascadeOneOriginAndOvercast.w);

    const float3 lightRightUnit = lightRightAndHalf0.xyz;
    const float3 lightUpUnit = lightUpAndHalf1.xyz;
    const float3 lightDirectionUnit = lightDirectionAndActive.xyz;

    const float2 receiverLightXY = float2(
        dot(receiverWorldPositionMeters, lightRightUnit),
        dot(receiverWorldPositionMeters, lightUpUnit)
    );
    const float receiverRelativeLightDepthMeters =
        dot(receiverWorldPositionMeters - observerWorldAndCoverage.xyz, lightDirectionUnit);

    const float inverseExtent0 = 0.5 / max(lightRightAndHalf0.w, 1.0);
    const float inverseExtent1 = 0.5 / max(lightUpAndHalf1.w, 1.0);
    const float2 coordinate0 = (receiverLightXY - cascadeZeroOriginAndSpan.xy) * inverseExtent0;
    const float2 coordinate1 = (receiverLightXY - cascadeOneOriginAndOvercast.xy) * inverseExtent1;

    const float edgeDistance0 = min(min(coordinate0.x, 1.0 - coordinate0.x), min(coordinate0.y, 1.0 - coordinate0.y));
    const float edgeDistance1 = min(min(coordinate1.x, 1.0 - coordinate1.x), min(coordinate1.y, 1.0 - coordinate1.y));
    if (edgeDistance1 <= 0.0) {
        return result;
    }

    float2 beerSample = float2(volumetricBeerShadowNoOccluderQuarterMeters, 0.0);
    if (edgeDistance0 >= 0.08) {
        beerSample = sampleVolumetricBeerShadowCascadeBilinear(shadowBuffer, 0u, coordinate0);
    } else if (edgeDistance0 > 0.0) {
        const float2 sample0 = sampleVolumetricBeerShadowCascadeBilinear(shadowBuffer, 0u, coordinate0);
        const float2 sample1 = sampleVolumetricBeerShadowCascadeBilinear(shadowBuffer, 1u, coordinate1);
        const float blendToZero = smoothstep(0.0, 0.08, edgeDistance0);
        const float opticalDepth = lerp(sample1.y, sample0.y, blendToZero);
        const float frontDepth = (sample0.y > 1.0e-3 && sample1.y > 1.0e-3)
            ? lerp(sample1.x, sample0.x, blendToZero)
            : ((sample0.y > sample1.y) ? sample0.x : sample1.x);
        beerSample = float2(frontDepth, opticalDepth);
    } else {
        beerSample = sampleVolumetricBeerShadowCascadeBilinear(shadowBuffer, 1u, coordinate1);
    }

    result.mapCoverageWeight = smoothstep(0.0, 0.08, edgeDistance1);
    if (beerSample.y <= 1.0e-4) {
        return result;
    }

    const float frontSurfaceDepthMeters = beerSample.x * volumetricBeerShadowDepthMetersFromQuarter;
    const float depthBehindFrontMeters =
        max(frontSurfaceDepthMeters - receiverRelativeLightDepthMeters, minimumDepthBehindFrontMeters);
    if (depthBehindFrontMeters <= 0.0) {
        return result;
    }
    const float cloudShadowSpanMeters = max(cascadeZeroOriginAndSpan.w, 80.0);
    // Use plume-scale ramp thickness (~180 m) whenever the front occluder lies below the cloud deck base (e.g. a
    // ground-level ash/smoke VolumetricPlume standing in a sunlit break between clouds), transitioning smoothly to the
    // full cloud-deck span once occluders reach cloud-base altitude.
    const float planetRadiusMeters = max(loadVolumetricBeerShadowHeaderVector(shadowBuffer, 5u).w, 1.0);
    const float cloudBaseAltitudeMeters = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 6u).w;
    const float3 frontOccluderWorldMeters = receiverWorldPositionMeters + lightDirectionUnit * depthBehindFrontMeters;
    const float frontOccluderAltitudeMeters = length(frontOccluderWorldMeters) - planetRadiusMeters;
    const float cloudAltitudeSpanWeight =
        smoothstep(cloudBaseAltitudeMeters - 160.0, cloudBaseAltitudeMeters + 40.0, frontOccluderAltitudeMeters);
    const float effectiveSpanMeters = lerp(min(cloudShadowSpanMeters, 180.0), cloudShadowSpanMeters, cloudAltitudeSpanWeight);
    const float shadowRampFraction = saturate(depthBehindFrontMeters / max(effectiveSpanMeters, 80.0));
    const float effectiveOpticalDepth = beerSample.y * shadowRampFraction * result.mapCoverageWeight;
    result.opticalDepth = effectiveOpticalDepth;
    result.transmittance = exp(-effectiveOpticalDepth);
    return result;
}

// Convenience wrapper converting a chart-space eye-relative offset (surfaceOffsetFromEyeMeters) into planetary world
// space using the self-describing Beer Shadow Map header (zero extra uniform plumbing needed by surface callers!).
VolumetricBeerShadowEvaluation evaluateVolumetricBeerShadowAtChartOffset(
    VolumetricBeerShadowReadBuffer shadowBuffer, float3 surfaceOffsetFromEyeMeters
) {
    const float4 lightDirectionAndActive = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 2u);
    if (lightDirectionAndActive.w <= 0.5) {
        VolumetricBeerShadowEvaluation clearResult;
        clearResult.transmittance = 1.0;
        clearResult.opticalDepth = 0.0;
        clearResult.eddingtonDiffuseTransmission = 1.0;
        clearResult.mapCoverageWeight = 0.0;
        return clearResult;
    }
    const float4 chartEastAndRadius = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 5u);
    const float4 chartUpAndCloudBase = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 6u);
    const float4 chartSouthAndCloudTop = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 7u);
    const float4 observerWorldAndCoverage = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 8u);
    const float3 worldOffsetMeters =
        chartEastAndRadius.xyz * surfaceOffsetFromEyeMeters.x +
        chartUpAndCloudBase.xyz * surfaceOffsetFromEyeMeters.y +
        chartSouthAndCloudTop.xyz * surfaceOffsetFromEyeMeters.z;
    return evaluateVolumetricBeerShadowAtWorldPosition(
        shadowBuffer, observerWorldAndCoverage.xyz + worldOffsetMeters, 0.0
    );
}

// Reads observer-zone mean terrain bounce radiance packed in header vector 10 for valley-fog bounce coupling.
float3 loadVolumetricBeerShadowTerrainBounceRadiance(VolumetricBeerShadowReadBuffer shadowBuffer) {
    const float4 lightDirectionAndActive = loadVolumetricBeerShadowHeaderVector(shadowBuffer, 2u);
    if (lightDirectionAndActive.w <= 0.5) {
        return float3(0.0, 0.0, 0.0);
    }
    return max(loadVolumetricBeerShadowHeaderVector(shadowBuffer, 10u).xyz, float3(0.0, 0.0, 0.0));
}
