#pragma once

namespace derivean::engine::gpu {

// 32-byte (2 x float4) authoritative per-column surface state for all 4 two-way coupled
// 512 x 512 GPU compute domains (1,048,576 live simulated cells from 0.125 m voxels to 32.8 km horizon).
struct GpuSurfaceCellState {
    float fluidDepthMeters = 2.0f;
    float momentumEastMetersSquaredPerSecond = 0.0f;
    float momentumNorthMetersSquaredPerSecond = 0.0f;
    float temperatureKelvin = 2250.0f;

    float depthTemperatureProduct = 4500.0f;
    float depthRateMetersPerSecond = 0.0f;
    float temperatureRateKelvinPerSecond = 0.0f;
    float materialPhaseFraction = 1.0f; // 1.0 = molten magma, reserved for solid crust / ocean / granular phases
};

} // namespace derivean::engine::gpu
