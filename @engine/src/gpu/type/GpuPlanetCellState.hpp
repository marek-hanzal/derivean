#pragma once

namespace derivean::engine::gpu {

// 32-byte (2 x float4) authoritative per-cell SCVT planet state living directly in GPU VRAM.
struct GpuPlanetCellState {
    float magmaDepthMeters = 2000.0f;
    float momentumComponentX = 0.0f;
    float momentumComponentY = 0.0f;
    float momentumComponentZ = 0.0f;

    float depthTemperatureProduct = 4500000.0f;
    float temperatureKelvin = 2250.0f;
    float depthRateMetersPerSecond = 0.0f;
    float temperatureRateKelvinPerSecond = 0.0f;
};

} // namespace derivean::engine::gpu
