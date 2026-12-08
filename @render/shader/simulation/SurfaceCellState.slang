#pragma once

// Matches the four float4 blocks and trailing float2 in GpuSurfaceCellState.hpp.
struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
    float2 cumulativeGeothermalDepthEnthalpy; // Signed accepted heat into the column (high, low), in K m.
};
