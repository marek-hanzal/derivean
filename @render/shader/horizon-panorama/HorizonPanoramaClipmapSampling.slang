// Authoritative far-field ColumnContextClipmap elevation/material sampling and 6-step spherical planetary horizon
// self-shadowing (Max 1988) for the 50-250 km Horizon Panoramic Cache (zero abbreviations; <= 250 lines).
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"

struct HorizonPanoramaMaterialSample {
    float surfaceElevationMeters;
    float skinTemperatureKelvin;
    float3 matteAlbedoRgb;
    float surfaceRoughness;
    float openLiquidWeight;
    float3 fluidOpticalAbsorptionRgb;
    uint ringIndex;
};

// Lightweight field-only load of clipmapSurfaceElevationMeters (4 bytes at offset 168) for the 96-step height sweep.
float loadHorizonClipmapSurfaceElevationMeters(ColumnContextClipmapBuffer columnContextClipmap, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return asfloat(columnContextClipmap.Load(cellIndex * sparseSdfColumnContextCellByteStride + 168u));
#else
    return columnContextClipmap[cellIndex].clipmapSurfaceElevationMeters;
#endif
}

float blendHorizonClipmapElevationCorners(ColumnContextClipmapBuffer columnContextClipmap,
                                          SparseSdfToroidalCornerQuery corners) {
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    return loadHorizonClipmapSurfaceElevationMeters(columnContextClipmap, corners.index00) * weight00 +
           loadHorizonClipmapSurfaceElevationMeters(columnContextClipmap, corners.index10) * weight10 +
           loadHorizonClipmapSurfaceElevationMeters(columnContextClipmap, corners.index01) * weight01 +
           loadHorizonClipmapSurfaceElevationMeters(columnContextClipmap, corners.index11) * weight11;
}

float sampleHorizonClipmapSurfaceElevationMeters(SparseSdfGridUniforms gridUniforms,
                                                 ColumnContextClipmapBuffer columnContextClipmap,
                                                 float2 chartPositionMeters, out uint ringIndexOut) {
    const SparseSdfToroidalCornerQuery fineCorners =
        resolveToroidalClipmapCornersAtMinimumRing(gridUniforms, chartPositionMeters, 7u);
    ringIndexOut = fineCorners.ringIndex;
    float elevationMeters = blendHorizonClipmapElevationCorners(columnContextClipmap, fineCorners);
    if (fineCorners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, fineCorners.ringIndex + 1u);
        const float coarseElevationMeters = blendHorizonClipmapElevationCorners(columnContextClipmap, coarseCorners);
        elevationMeters = lerp(elevationMeters, coarseElevationMeters, fineCorners.coarseRingBlendWeight);
    }
    return elevationMeters;
}

HorizonPanoramaMaterialSample loadHorizonCellMaterialSample(ColumnContextClipmapBuffer columnContextClipmap,
                                                            uint cellIndex) {
    HorizonPanoramaMaterialSample sample;
#ifdef DERIVEAN_DXIL
    const uint baseOffset = cellIndex * sparseSdfColumnContextCellByteStride;
    const float4 fallbackOptics = asfloat(columnContextClipmap.Load4(baseOffset + 96u));
    const float4 fluidOpticsAndVelocity = asfloat(columnContextClipmap.Load4(baseOffset + 112u));
    const float waterDepthMeters = asfloat(columnContextClipmap.Load(baseOffset + 148u));
    const uint packedFluidChannels = columnContextClipmap.Load(baseOffset + 160u);
    const uint packedMetadata = columnContextClipmap.Load(baseOffset + 164u);
    const float2 elevationAndTemperature = asfloat(columnContextClipmap.Load2(baseOffset + 168u));
    sample.surfaceElevationMeters = elevationAndTemperature.x;
    sample.skinTemperatureKelvin = elevationAndTemperature.y;
#else
    const float4 fallbackOptics = columnContextClipmap[cellIndex].fallbackOptics;
    const float4 fluidOpticsAndVelocity = columnContextClipmap[cellIndex].fluidOpticsAndVelocity;
    const float waterDepthMeters = columnContextClipmap[cellIndex].waterDepthMeters;
    const uint packedFluidChannels = columnContextClipmap[cellIndex].packedFluidChannels;
    const uint packedMetadata = columnContextClipmap[cellIndex].packedMetadata;
    sample.surfaceElevationMeters = columnContextClipmap[cellIndex].clipmapSurfaceElevationMeters;
    sample.skinTemperatureKelvin = columnContextClipmap[cellIndex].clipmapSkinTemperatureKelvin;
#endif
    sample.matteAlbedoRgb = saturate(fallbackOptics.rgb);
    sample.surfaceRoughness = clamp(fallbackOptics.w, 0.10, 0.98);
    sample.fluidOpticalAbsorptionRgb = max(fluidOpticsAndVelocity.xyz, float3(0.0, 0.0, 0.0));
    const float4 fluidChannels = unpackFluidChannelsUnorm8x4(packedFluidChannels);
    const uint columnFlags = (packedMetadata >> 24u) & 0x7Fu;
    const bool hasActiveFluid = (columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u;
    const bool isOpaqueFluid = (columnFlags & sparseSdfColumnFlagIsOpaqueFluid) != 0u;
    const float depthGate = smoothstep(0.05, 0.45, max(waterDepthMeters, 0.0));
    const float liquidClearFraction = saturate(1.0 - fluidChannels.y) * saturate(1.0 - fluidChannels.x);
    sample.openLiquidWeight = (hasActiveFluid && !isOpaqueFluid) ? (fluidChannels.w * depthGate * liquidClearFraction) : 0.0;
    sample.ringIndex = 7u;
    return sample;
}

HorizonPanoramaMaterialSample blendHorizonMaterialCorners(ColumnContextClipmapBuffer columnContextClipmap,
                                                          SparseSdfToroidalCornerQuery corners) {
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    const HorizonPanoramaMaterialSample sample00 = loadHorizonCellMaterialSample(columnContextClipmap, corners.index00);
    const HorizonPanoramaMaterialSample sample10 = loadHorizonCellMaterialSample(columnContextClipmap, corners.index10);
    const HorizonPanoramaMaterialSample sample01 = loadHorizonCellMaterialSample(columnContextClipmap, corners.index01);
    const HorizonPanoramaMaterialSample sample11 = loadHorizonCellMaterialSample(columnContextClipmap, corners.index11);
    HorizonPanoramaMaterialSample blended;
    blended.surfaceElevationMeters = sample00.surfaceElevationMeters * weight00 +
                                     sample10.surfaceElevationMeters * weight10 +
                                     sample01.surfaceElevationMeters * weight01 +
                                     sample11.surfaceElevationMeters * weight11;
    blended.skinTemperatureKelvin = sample00.skinTemperatureKelvin * weight00 +
                                    sample10.skinTemperatureKelvin * weight10 +
                                    sample01.skinTemperatureKelvin * weight01 +
                                    sample11.skinTemperatureKelvin * weight11;
    blended.matteAlbedoRgb = sample00.matteAlbedoRgb * weight00 + sample10.matteAlbedoRgb * weight10 +
                             sample01.matteAlbedoRgb * weight01 + sample11.matteAlbedoRgb * weight11;
    blended.surfaceRoughness = sample00.surfaceRoughness * weight00 + sample10.surfaceRoughness * weight10 +
                               sample01.surfaceRoughness * weight01 + sample11.surfaceRoughness * weight11;
    blended.openLiquidWeight = sample00.openLiquidWeight * weight00 + sample10.openLiquidWeight * weight10 +
                               sample01.openLiquidWeight * weight01 + sample11.openLiquidWeight * weight11;
    blended.fluidOpticalAbsorptionRgb = sample00.fluidOpticalAbsorptionRgb * weight00 +
                                        sample10.fluidOpticalAbsorptionRgb * weight10 +
                                        sample01.fluidOpticalAbsorptionRgb * weight01 +
                                        sample11.fluidOpticalAbsorptionRgb * weight11;
    blended.ringIndex = corners.ringIndex;
    return blended;
}

HorizonPanoramaMaterialSample sampleHorizonMaterialAtChartPosition(SparseSdfGridUniforms gridUniforms,
                                                                   ColumnContextClipmapBuffer columnContextClipmap,
                                                                   float2 chartPositionMeters) {
    const SparseSdfToroidalCornerQuery fineCorners =
        resolveToroidalClipmapCornersAtMinimumRing(gridUniforms, chartPositionMeters, 7u);
    HorizonPanoramaMaterialSample sample = blendHorizonMaterialCorners(columnContextClipmap, fineCorners);
    if (fineCorners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, fineCorners.ringIndex + 1u);
        const HorizonPanoramaMaterialSample coarseSample =
            blendHorizonMaterialCorners(columnContextClipmap, coarseCorners);
        const float weight = saturate(fineCorners.coarseRingBlendWeight);
        sample.surfaceElevationMeters = lerp(sample.surfaceElevationMeters, coarseSample.surfaceElevationMeters, weight);
        sample.skinTemperatureKelvin = lerp(sample.skinTemperatureKelvin, coarseSample.skinTemperatureKelvin, weight);
        sample.matteAlbedoRgb = lerp(sample.matteAlbedoRgb, coarseSample.matteAlbedoRgb, weight);
        sample.surfaceRoughness = lerp(sample.surfaceRoughness, coarseSample.surfaceRoughness, weight);
        sample.openLiquidWeight = lerp(sample.openLiquidWeight, coarseSample.openLiquidWeight, weight);
        sample.fluidOpticalAbsorptionRgb =
            lerp(sample.fluidOpticalAbsorptionRgb, coarseSample.fluidOpticalAbsorptionRgb, weight);
    }
    return sample;
}

// Fast single-ring bilinear elevation query for soft-penumbra self-shadowing (skips secondary cross-ring blend).
float sampleHorizonClipmapElevationSingleRing(SparseSdfGridUniforms gridUniforms,
                                              ColumnContextClipmapBuffer columnContextClipmap,
                                              float2 chartPositionMeters) {
    const SparseSdfToroidalCornerQuery corners =
        resolveToroidalClipmapCornersAtMinimumRing(gridUniforms, chartPositionMeters, 7u);
    return blendHorizonClipmapElevationCorners(columnContextClipmap, corners);
}

// 4-step planetary horizon self-shadow march (Max 1988) with spherical planet drop -d^2 / (2 R).
float evaluateHorizonPanoramaSelfShadow(SparseSdfGridUniforms gridUniforms,
                                        ColumnContextClipmapBuffer columnContextClipmap, float2 chartPositionMeters,
                                        float surfaceElevationMeters, float3 radialUpUnit, float3 sunDirectionUnit,
                                        float planetRadiusMeters, float solarAngularRadiusRadians) {
    const float sunSineElevation = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    if (sunSineElevation >= 0.72) {
        return 1.0;
    }
    const float3 tangentRaw = sunDirectionUnit - radialUpUnit * sunSineElevation;
    const float tangentLengthSquared = dot(tangentRaw, tangentRaw);
    if (tangentLengthSquared < 1.0e-10) {
        return 1.0;
    }
    const float inverseTangentLength = rsqrt(tangentLengthSquared);
    const float sunCosineElevation = tangentLengthSquared * inverseTangentLength;
    const float3 sunAzimuthTangent = tangentRaw * inverseTangentLength;
    const float inversePlanetRadius = 1.0 / max(planetRadiusMeters, 1.0);
    const float safeRadialUpY = max(radialUpUnit.y, 0.05);
    const float2 sunChartStepPerMeter =
        (sunAzimuthTangent.xz - (chartPositionMeters * inversePlanetRadius) * sunAzimuthTangent.y) / safeRadialUpY;

    const float angularRadius =
        clamp(solarAngularRadiusRadians > 1.0e-4 ? solarAngularRadiusRadians : 0.00465, 1.0e-4, 0.25);
    const float lowerLimbTangent = (sunSineElevation - sunCosineElevation * angularRadius) /
                                   max(sunCosineElevation + sunSineElevation * angularRadius, 1.0e-4);
    const float upperLimbTangent = (sunSineElevation + sunCosineElevation * angularRadius) /
                                   max(sunCosineElevation - sunSineElevation * angularRadius, 0.02);

    static const float shadowDistancesMeters[4] = { 6000.0, 22000.0, 65000.0, 180000.0 };
    float maximumBlockingTangent = -1.0e5;
    [unroll]
    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        const float distanceMeters = shadowDistancesMeters[stepIndex];
        const float sphericalDropMeters = 0.5 * distanceMeters * distanceMeters * inversePlanetRadius;
        const float sampleHeightMeters = sampleHorizonClipmapElevationSingleRing(
            gridUniforms, columnContextClipmap, chartPositionMeters + sunChartStepPerMeter * distanceMeters);
        const float selfBiasMeters = 6.0 + 0.0025 * distanceMeters;
        const float blockingTangent =
            (sampleHeightMeters - surfaceElevationMeters - sphericalDropMeters - selfBiasMeters) / distanceMeters;
        maximumBlockingTangent = max(maximumBlockingTangent, blockingTangent);
        if (maximumBlockingTangent >= upperLimbTangent) {
            return 0.0;
        }
    }
    return maximumBlockingTangent <= lowerLimbTangent
               ? 1.0
               : (1.0 - smoothstep(lowerLimbTangent, max(upperLimbTangent, lowerLimbTangent + 1.0e-4),
                                   maximumBlockingTangent));
}
