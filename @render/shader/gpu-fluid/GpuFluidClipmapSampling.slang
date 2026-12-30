// Compact field-only ColumnContextClipmap fluid sampler and upwind topographic wave-sheltering raymarcher
// shared by BuildGpuFluidMeshlets.comp.slang.
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"

// Compact field-only fluid clipmap sample (reads ONLY fluid/elevation fields instead of copying full 176B cell).
struct FluidClipmapCellSample {
    float solidBedElevationMeters;
    float fluidSurfaceElevationMeters;
    float waterDepthMeters;
    float fluidTemperatureKelvin;
    float4 fluidChannels;
    float4 fluidOpticsAndVelocity;
    float4 fluidWaveAndFlow;
    uint columnFlags;
};

FluidClipmapCellSample loadFluidClipmapFields(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
    FluidClipmapCellSample sample;
#ifdef DERIVEAN_DXIL
    const uint baseByteOffset = cellIndex * sparseSdfColumnContextCellByteStride;
    const float4 elevationAndWater = clipmapBuffer.Load<float4>(baseByteOffset);
    sample.solidBedElevationMeters = elevationAndWater.x;
    sample.fluidSurfaceElevationMeters = elevationAndWater.z;
    sample.fluidOpticsAndVelocity = clipmapBuffer.Load<float4>(baseByteOffset + 112u);
    sample.fluidWaveAndFlow = clipmapBuffer.Load<float4>(baseByteOffset + 128u);
    sample.waterDepthMeters = asfloat(clipmapBuffer.Load(baseByteOffset + 148u));
    sample.fluidTemperatureKelvin = asfloat(clipmapBuffer.Load(baseByteOffset + 156u));
    sample.fluidChannels = unpackFluidChannelsUnorm8x4(clipmapBuffer.Load(baseByteOffset + 160u));
    sample.columnFlags = (clipmapBuffer.Load(baseByteOffset + 164u) >> 24u) & 0xFFu;
#else
    const float4 elevationAndWater = clipmapBuffer[cellIndex].elevationAndWater;
    sample.solidBedElevationMeters = elevationAndWater.x;
    sample.fluidSurfaceElevationMeters = elevationAndWater.z;
    sample.fluidOpticsAndVelocity = clipmapBuffer[cellIndex].fluidOpticsAndVelocity;
    sample.fluidWaveAndFlow = clipmapBuffer[cellIndex].fluidWaveAndFlow;
    sample.waterDepthMeters = clipmapBuffer[cellIndex].waterDepthMeters;
    sample.fluidTemperatureKelvin = clipmapBuffer[cellIndex].fluidTemperatureKelvin;
    sample.fluidChannels = unpackFluidChannelsUnorm8x4(clipmapBuffer[cellIndex].packedFluidChannels);
    sample.columnFlags = (clipmapBuffer[cellIndex].packedMetadata >> 24u) & 0xFFu;
#endif
    return sample;
}

float loadFluidClipmapSurfaceElevationOnly(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return asfloat(clipmapBuffer.Load(cellIndex * sparseSdfColumnContextCellByteStride + 168u));
#else
    return clipmapBuffer[cellIndex].clipmapSurfaceElevationMeters;
#endif
}

float sampleClipmapSurfaceElevationOnly(SparseSdfGridUniforms gridUniforms, ColumnContextClipmapBuffer clipmapBuffer,
                                        float2 chartPositionMeters) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(gridUniforms, chartPositionMeters);
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    float fineElevation = loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, corners.index00) * weight00 +
                          loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, corners.index10) * weight10 +
                          loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, corners.index01) * weight01 +
                          loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, corners.index11) * weight11;
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, corners.ringIndex + 1u);
        const float coarseWeight00 =
            (1.0 - coarseCorners.bilinearFraction.x) * (1.0 - coarseCorners.bilinearFraction.y);
        const float coarseWeight10 = coarseCorners.bilinearFraction.x * (1.0 - coarseCorners.bilinearFraction.y);
        const float coarseWeight01 = (1.0 - coarseCorners.bilinearFraction.x) * coarseCorners.bilinearFraction.y;
        const float coarseWeight11 = coarseCorners.bilinearFraction.x * coarseCorners.bilinearFraction.y;
        const float coarseElevation =
            loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, coarseCorners.index00) * coarseWeight00 +
            loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, coarseCorners.index10) * coarseWeight10 +
            loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, coarseCorners.index01) * coarseWeight01 +
            loadFluidClipmapSurfaceElevationOnly(clipmapBuffer, coarseCorners.index11) * coarseWeight11;
        fineElevation = lerp(fineElevation, coarseElevation, corners.coarseRingBlendWeight);
    }
    return fineElevation;
}

FluidClipmapCellSample blendFluidClipmapFields(ColumnContextClipmapBuffer clipmapBuffer,
                                               SparseSdfToroidalCornerQuery corners) {
    const FluidClipmapCellSample cell00 = loadFluidClipmapFields(clipmapBuffer, corners.index00);
    const FluidClipmapCellSample cell10 = loadFluidClipmapFields(clipmapBuffer, corners.index10);
    const FluidClipmapCellSample cell01 = loadFluidClipmapFields(clipmapBuffer, corners.index01);
    const FluidClipmapCellSample cell11 = loadFluidClipmapFields(clipmapBuffer, corners.index11);
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    FluidClipmapCellSample result;
    result.solidBedElevationMeters = cell00.solidBedElevationMeters * weight00 +
                                     cell10.solidBedElevationMeters * weight10 +
                                     cell01.solidBedElevationMeters * weight01 +
                                     cell11.solidBedElevationMeters * weight11;
    result.fluidSurfaceElevationMeters =
        cell00.fluidSurfaceElevationMeters * weight00 + cell10.fluidSurfaceElevationMeters * weight10 +
        cell01.fluidSurfaceElevationMeters * weight01 + cell11.fluidSurfaceElevationMeters * weight11;
    result.waterDepthMeters = cell00.waterDepthMeters * weight00 + cell10.waterDepthMeters * weight10 +
                              cell01.waterDepthMeters * weight01 + cell11.waterDepthMeters * weight11;
    result.fluidTemperatureKelvin =
        cell00.fluidTemperatureKelvin * weight00 + cell10.fluidTemperatureKelvin * weight10 +
        cell01.fluidTemperatureKelvin * weight01 + cell11.fluidTemperatureKelvin * weight11;
    result.fluidChannels = cell00.fluidChannels * weight00 + cell10.fluidChannels * weight10 +
                           cell01.fluidChannels * weight01 + cell11.fluidChannels * weight11;
    result.fluidOpticsAndVelocity =
        cell00.fluidOpticsAndVelocity * weight00 + cell10.fluidOpticsAndVelocity * weight10 +
        cell01.fluidOpticsAndVelocity * weight01 + cell11.fluidOpticsAndVelocity * weight11;
    result.fluidWaveAndFlow = cell00.fluidWaveAndFlow * weight00 + cell10.fluidWaveAndFlow * weight10 +
                              cell01.fluidWaveAndFlow * weight01 + cell11.fluidWaveAndFlow * weight11;
    const bool eastHalf = corners.bilinearFraction.x >= 0.5;
    const bool southHalf = corners.bilinearFraction.y >= 0.5;
    result.columnFlags = southHalf ? (eastHalf ? cell11.columnFlags : cell01.columnFlags)
                                   : (eastHalf ? cell10.columnFlags : cell00.columnFlags);
    return result;
}

FluidClipmapCellSample sampleFluidClipmapCell(SparseSdfGridUniforms gridUniforms,
                                              ColumnContextClipmapBuffer clipmapBuffer, float2 chartPositionMeters) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(gridUniforms, chartPositionMeters);
    FluidClipmapCellSample fineCell = blendFluidClipmapFields(clipmapBuffer, corners);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, corners.ringIndex + 1u);
        const FluidClipmapCellSample coarseCell = blendFluidClipmapFields(clipmapBuffer, coarseCorners);
        const float weight = saturate(corners.coarseRingBlendWeight);
        fineCell.solidBedElevationMeters =
            lerp(fineCell.solidBedElevationMeters, coarseCell.solidBedElevationMeters, weight);
        fineCell.fluidSurfaceElevationMeters =
            lerp(fineCell.fluidSurfaceElevationMeters, coarseCell.fluidSurfaceElevationMeters, weight);
        fineCell.waterDepthMeters = lerp(fineCell.waterDepthMeters, coarseCell.waterDepthMeters, weight);
        fineCell.fluidTemperatureKelvin =
            lerp(fineCell.fluidTemperatureKelvin, coarseCell.fluidTemperatureKelvin, weight);
        fineCell.fluidChannels = lerp(fineCell.fluidChannels, coarseCell.fluidChannels, weight);
        fineCell.fluidOpticsAndVelocity =
            lerp(fineCell.fluidOpticsAndVelocity, coarseCell.fluidOpticsAndVelocity, weight);
        fineCell.fluidWaveAndFlow = lerp(fineCell.fluidWaveAndFlow, coarseCell.fluidWaveAndFlow, weight);
        fineCell.columnFlags = weight < 0.5 ? fineCell.columnFlags : coarseCell.columnFlags;
    }
    return fineCell;
}

float evaluateSingleClipmapWaveShelterRayFromColumnContext(SparseSdfGridUniforms gridUniforms,
                                                           ColumnContextClipmapBuffer clipmapBuffer,
                                                           float2 chartPositionMeters,
                                                           float obstacleThresholdElevationMeters,
                                                           float2 rayDirectionUnit) {
    static const float stepDistancesMeters[6] = { 12.0, 32.0, 72.0, 144.0, 280.0, 480.0 };
    float rayExposure = 1.0;
    [unroll]
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        const float2 sampleChart = chartPositionMeters + rayDirectionUnit * stepDistancesMeters[stepIndex];
        const float obstacleHeightMeters =
            sampleClipmapSurfaceElevationOnly(gridUniforms, clipmapBuffer, sampleChart) -
            obstacleThresholdElevationMeters;
        if (obstacleHeightMeters > 0.0) {
            rayExposure = min(rayExposure, 1.0 - smoothstep(0.0, 0.65, obstacleHeightMeters));
            if (rayExposure <= 1.0e-3) {
                return 0.0;
            }
        }
    }
    return rayExposure;
}

float evaluateClipmapWaveShelterFromColumnContext(SparseSdfGridUniforms gridUniforms,
                                                  ColumnContextClipmapBuffer clipmapBuffer, float2 chartPositionMeters,
                                                  float fluidElevationMeters, float significantWaveHeightMeters,
                                                  float2 dominantWaveDirectionChart) {
    const float directionLength = length(dominantWaveDirectionChart);
    if (significantWaveHeightMeters <= 1.0e-4 || directionLength <= 1.0e-4) {
        return 1.0;
    }
    const float2 upwindCenter = -dominantWaveDirectionChart / directionLength;
    const float2 upwindLeft = float2(0.92718385 * upwindCenter.x - 0.37460659 * upwindCenter.y,
                                     0.37460659 * upwindCenter.x + 0.92718385 * upwindCenter.y);
    const float2 upwindRight = float2(0.92718385 * upwindCenter.x + 0.37460659 * upwindCenter.y,
                                      -0.37460659 * upwindCenter.x + 0.92718385 * upwindCenter.y);
    const float obstacleThresholdElevationMeters =
        fluidElevationMeters + max(0.35, 0.75 * max(significantWaveHeightMeters, 0.0));
    const float centerExposure = evaluateSingleClipmapWaveShelterRayFromColumnContext(
        gridUniforms, clipmapBuffer, chartPositionMeters, obstacleThresholdElevationMeters, upwindCenter);
    const float leftExposure = evaluateSingleClipmapWaveShelterRayFromColumnContext(
        gridUniforms, clipmapBuffer, chartPositionMeters, obstacleThresholdElevationMeters, upwindLeft);
    const float rightExposure = evaluateSingleClipmapWaveShelterRayFromColumnContext(
        gridUniforms, clipmapBuffer, chartPositionMeters, obstacleThresholdElevationMeters, upwindRight);
    return 0.50 * centerExposure + 0.25 * leftExposure + 0.25 * rightExposure;
}

bool trySampleActiveFluidNeighborElevation(SparseSdfGridUniforms gridUniforms,
                                           ColumnContextClipmapBuffer clipmapBuffer, float2 chartPositionMeters,
                                           out float fluidElevationMetersOut, out uint columnFlagsOut) {
    const FluidClipmapCellSample cell = sampleFluidClipmapCell(gridUniforms, clipmapBuffer, chartPositionMeters);
    const bool hasFluid =
        cell.fluidChannels.w > 0.015 || ((cell.columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u);
    fluidElevationMetersOut = cell.fluidSurfaceElevationMeters;
    columnFlagsOut = cell.columnFlags;
    return hasFluid;
}
