// Bilinear and cross-ring C^1 interpolation helpers for GpuColumnContextCell and packed fluid channels.
#pragma once

float4 unpackFluidChannelsUnorm8x4(uint packedWord) {
    return float4(float(packedWord & 0xFFu), float((packedWord >> 8u) & 0xFFu),
                  float((packedWord >> 16u) & 0xFFu), float((packedWord >> 24u) & 0xFFu)) *
           (1.0 / 255.0);
}

uint packFluidChannelsUnorm8x4(float4 channels) {
    const uint4 quantized = uint4(round(saturate(channels) * 255.0));
    return (quantized.x & 0xFFu) | ((quantized.y & 0xFFu) << 8u) |
           ((quantized.z & 0xFFu) << 16u) | ((quantized.w & 0xFFu) << 24u);
}

GpuColumnContextCell blendColumnContextCells(GpuColumnContextCell cell00, GpuColumnContextCell cell10,
                                             GpuColumnContextCell cell01, GpuColumnContextCell cell11,
                                             float2 fraction) {
    const float weight00 = (1.0 - fraction.x) * (1.0 - fraction.y);
    const float weight10 = fraction.x * (1.0 - fraction.y);
    const float weight01 = (1.0 - fraction.x) * fraction.y;
    const float weight11 = fraction.x * fraction.y;
    GpuColumnContextCell result;
    result.elevationAndWater =
        cell00.elevationAndWater * weight00 + cell10.elevationAndWater * weight10 +
        cell01.elevationAndWater * weight01 + cell11.elevationAndWater * weight11;
    result.axesChartVectors =
        cell00.axesChartVectors * weight00 + cell10.axesChartVectors * weight10 +
        cell01.axesChartVectors * weight01 + cell11.axesChartVectors * weight11;
    result.tectonicAndClimate =
        cell00.tectonicAndClimate * weight00 + cell10.tectonicAndClimate * weight10 +
        cell01.tectonicAndClimate * weight01 + cell11.tectonicAndClimate * weight11;
    result.surficialThicknesses =
        cell00.surficialThicknesses * weight00 + cell10.surficialThicknesses * weight10 +
        cell01.surficialThicknesses * weight01 + cell11.surficialThicknesses * weight11;
    result.macroCoupling =
        cell00.macroCoupling * weight00 + cell10.macroCoupling * weight10 +
        cell01.macroCoupling * weight01 + cell11.macroCoupling * weight11;
    result.gatesAndExposure =
        cell00.gatesAndExposure * weight00 + cell10.gatesAndExposure * weight10 +
        cell01.gatesAndExposure * weight01 + cell11.gatesAndExposure * weight11;
    result.fallbackOptics =
        cell00.fallbackOptics * weight00 + cell10.fallbackOptics * weight10 +
        cell01.fallbackOptics * weight01 + cell11.fallbackOptics * weight11;
    result.fluidOpticsAndVelocity =
        cell00.fluidOpticsAndVelocity * weight00 + cell10.fluidOpticsAndVelocity * weight10 +
        cell01.fluidOpticsAndVelocity * weight01 + cell11.fluidOpticsAndVelocity * weight11;
    result.fluidWaveAndFlow =
        cell00.fluidWaveAndFlow * weight00 + cell10.fluidWaveAndFlow * weight10 +
        cell01.fluidWaveAndFlow * weight01 + cell11.fluidWaveAndFlow * weight11;
    result.fluidWetness = cell00.fluidWetness * weight00 + cell10.fluidWetness * weight10 +
                          cell01.fluidWetness * weight01 + cell11.fluidWetness * weight11;
    result.waterDepthMeters = cell00.waterDepthMeters * weight00 + cell10.waterDepthMeters * weight10 +
                              cell01.waterDepthMeters * weight01 + cell11.waterDepthMeters * weight11;
    result.strataPhasePrimary = cell00.strataPhasePrimary * weight00 + cell10.strataPhasePrimary * weight10 +
                                cell01.strataPhasePrimary * weight01 + cell11.strataPhasePrimary * weight11;
    result.fluidTemperatureKelvin =
        cell00.fluidTemperatureKelvin * weight00 + cell10.fluidTemperatureKelvin * weight10 +
        cell01.fluidTemperatureKelvin * weight01 + cell11.fluidTemperatureKelvin * weight11;
    const float4 blendedFluidChannels =
        unpackFluidChannelsUnorm8x4(cell00.packedFluidChannels) * weight00 +
        unpackFluidChannelsUnorm8x4(cell10.packedFluidChannels) * weight10 +
        unpackFluidChannelsUnorm8x4(cell01.packedFluidChannels) * weight01 +
        unpackFluidChannelsUnorm8x4(cell11.packedFluidChannels) * weight11;
    result.packedFluidChannels = packFluidChannelsUnorm8x4(blendedFluidChannels);
    const bool eastHalf = fraction.x >= 0.5;
    const bool southHalf = fraction.y >= 0.5;
    result.packedMetadata =
        southHalf ? (eastHalf ? cell11.packedMetadata : cell01.packedMetadata)
                  : (eastHalf ? cell10.packedMetadata : cell00.packedMetadata);
    result.clipmapSurfaceElevationMeters =
        cell00.clipmapSurfaceElevationMeters * weight00 + cell10.clipmapSurfaceElevationMeters * weight10 +
        cell01.clipmapSurfaceElevationMeters * weight01 + cell11.clipmapSurfaceElevationMeters * weight11;
    result.clipmapSkinTemperatureKelvin =
        cell00.clipmapSkinTemperatureKelvin * weight00 + cell10.clipmapSkinTemperatureKelvin * weight10 +
        cell01.clipmapSkinTemperatureKelvin * weight01 + cell11.clipmapSkinTemperatureKelvin * weight11;
    result.mesoElevationAndSlopeDelta =
        cell00.mesoElevationAndSlopeDelta * weight00 + cell10.mesoElevationAndSlopeDelta * weight10 +
        cell01.mesoElevationAndSlopeDelta * weight01 + cell11.mesoElevationAndSlopeDelta * weight11;
    result.packedSubcellResidualsEastSouth = 0u;
    result.packedSubcellResidualCenterAndReserved = 0u;
    return result;
}

GpuColumnContextCell lerpColumnContextCells(GpuColumnContextCell fineCell, GpuColumnContextCell coarseCell,
                                            float coarseWeight) {
    const float clampedWeight = saturate(coarseWeight);
    if (clampedWeight <= 1.0e-4) {
        return fineCell;
    }
    GpuColumnContextCell result;
    result.elevationAndWater = lerp(fineCell.elevationAndWater, coarseCell.elevationAndWater, clampedWeight);
    result.axesChartVectors = lerp(fineCell.axesChartVectors, coarseCell.axesChartVectors, clampedWeight);
    result.tectonicAndClimate = lerp(fineCell.tectonicAndClimate, coarseCell.tectonicAndClimate, clampedWeight);
    result.surficialThicknesses = lerp(fineCell.surficialThicknesses, coarseCell.surficialThicknesses, clampedWeight);
    result.macroCoupling = lerp(fineCell.macroCoupling, coarseCell.macroCoupling, clampedWeight);
    result.gatesAndExposure = lerp(fineCell.gatesAndExposure, coarseCell.gatesAndExposure, clampedWeight);
    result.fallbackOptics = lerp(fineCell.fallbackOptics, coarseCell.fallbackOptics, clampedWeight);
    result.fluidOpticsAndVelocity =
        lerp(fineCell.fluidOpticsAndVelocity, coarseCell.fluidOpticsAndVelocity, clampedWeight);
    result.fluidWaveAndFlow = lerp(fineCell.fluidWaveAndFlow, coarseCell.fluidWaveAndFlow, clampedWeight);
    result.fluidWetness = lerp(fineCell.fluidWetness, coarseCell.fluidWetness, clampedWeight);
    result.waterDepthMeters = lerp(fineCell.waterDepthMeters, coarseCell.waterDepthMeters, clampedWeight);
    result.strataPhasePrimary = lerp(fineCell.strataPhasePrimary, coarseCell.strataPhasePrimary, clampedWeight);
    result.fluidTemperatureKelvin =
        lerp(fineCell.fluidTemperatureKelvin, coarseCell.fluidTemperatureKelvin, clampedWeight);
    const float4 blendedFluidChannels = lerp(unpackFluidChannelsUnorm8x4(fineCell.packedFluidChannels),
                                             unpackFluidChannelsUnorm8x4(coarseCell.packedFluidChannels),
                                             clampedWeight);
    result.packedFluidChannels = packFluidChannelsUnorm8x4(blendedFluidChannels);
    result.packedMetadata = clampedWeight < 0.5 ? fineCell.packedMetadata : coarseCell.packedMetadata;
    result.clipmapSurfaceElevationMeters =
        lerp(fineCell.clipmapSurfaceElevationMeters, coarseCell.clipmapSurfaceElevationMeters, clampedWeight);
    result.clipmapSkinTemperatureKelvin =
        lerp(fineCell.clipmapSkinTemperatureKelvin, coarseCell.clipmapSkinTemperatureKelvin, clampedWeight);
    result.mesoElevationAndSlopeDelta =
        lerp(fineCell.mesoElevationAndSlopeDelta, coarseCell.mesoElevationAndSlopeDelta, clampedWeight);
    result.packedSubcellResidualsEastSouth = 0u;
    result.packedSubcellResidualCenterAndReserved = 0u;
    return result;
}
