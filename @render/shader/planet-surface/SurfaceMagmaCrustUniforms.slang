// Binary-compatible Slang layout matching MagmaCrustShaderUniforms.hpp (fragment uniform slot 2, 752 bytes).
#pragma once

struct MagmaCrustScaleOriginUniforms {
    int4 baseCellAndReserved;
    float4 baseFractionAndCellSizeMeters;
    int4 coarseNoiseCellAndReserved;
    float4 coarseNoiseFractionAndInversePeriod;
    int4 fineNoiseCellAndReserved;
    float4 fineNoiseFractionAndInversePeriod;
    int4 microNoiseCellAndReserved;
    float4 microNoiseFractionAndInversePeriod;
    // x: baseRiftHalfWidthMeters, y: cyclePeriodSeconds, z: reliefAmplitudeMeters, w: minimumVisibleFilterMeters.
    float4 scaleDescriptorParameters;
    // x: riftCombineWeight, y: founderingAndAgeWeight, z: reliefCombineWeight, w: reserved.
    float4 combineWeightsAndReserved;
    // x: low 32 bits of (baseSeed ^ seedSalt), y: high 32 bits, zw: reserved.
    uint4 scaleSeedLowHighAndReserved;
};

struct MagmaCrustShaderUniforms {
    // x: active (> 0.5), y: elapsedSeconds, z: solidusTemperatureKelvin, w: liquidusTemperatureKelvin.
    float4 stateParameters;
    // xyz: double-precision projectSurfaceChart(anchorChart, radius), w: resolved planetRadiusMeters.
    float4 anchorSurfaceChartAndRadius;
    // x: superheatedMeltoutStartKelvin, y: superheatedMeltoutCompleteKelvin, zw: reserved.
    float4 meltoutBoundsKelvinAndReserved;
    MagmaCrustScaleOriginUniforms scales[4];
};
