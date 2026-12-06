#pragma once

namespace derivean::engine::gpu {

// 64-byte (4 x float4) authoritative per-cell SCVT planetary continuum state living in GPU VRAM.
struct GpuPlanetCellState {
    float fluidDepthMeters = 2000.0f;
    float momentumComponentX = 0.0f;
    float momentumComponentY = 0.0f;
    float momentumComponentZ = 0.0f;

    float depthTemperatureProduct = 4500000.0f;
    float temperatureKelvin = 2250.0f;
    float depthRateMetersPerSecond = 0.0f;
    float temperatureRateKelvinPerSecond = 0.0f;

    float bedrockElevationMeters = 0.0f;
    float solidFraction = 0.0f;
    float gpuMaterialIndex = 83.0f; // Default: molten Peridotite (19 + 64)
    float poreMoistureFraction = 0.0f;

    float cumulativeRadiatedDepthTemperature = 0.0f;
    float outgoingLongwaveFluxWattsPerSquareMeter = 0.0f;
    float incomingShortwaveFluxWattsPerSquareMeter = 0.0f;
    float radiativeResidualDepthTemperature = 0.0f;
};
static_assert(sizeof(GpuPlanetCellState) == 64U, "GpuPlanetCellState must be 4 x float4 (64 bytes)");

} // namespace derivean::engine::gpu
