#pragma once

namespace derivean::engine::gpu {

// 48-byte (3 x float4) authoritative per-column surface continuum state for all 4 two-way coupled
// 512 x 512 GPU compute domains (1,048,576 live cells from 0.125 m voxels to 32.8 km horizon).
struct GpuSurfaceCellState {
    float fluidDepthMeters = 4.0f;
    float momentumEastMetersSquaredPerSecond = 0.0f;
    float momentumNorthMetersSquaredPerSecond = 0.0f;
    float temperatureKelvin = 2250.0f;

    float depthTemperatureProduct = 9000.0f;
    float depthRateMetersPerSecond = 0.0f;
    float temperatureRateKelvinPerSecond = 0.0f;
    float solidFraction = 0.0f;

    float bedrockElevationMeters = 0.0f;
    float gpuMaterialIndex = 83.0f; // Dense [0..127] index into GPU MaterialParameters table
    float poreMoistureFraction = 0.0f;
    float cumulativeRadiatedDepthTemperature = 0.0f;
};
static_assert(sizeof(GpuSurfaceCellState) == 48U, "GpuSurfaceCellState must be 3 x float4 (48 bytes)");

} // namespace derivean::engine::gpu
