#pragma once

namespace derivean::engine::gpu {

// 80-byte (5 x float4) authoritative per-cell SCVT planetary continuum state living in GPU VRAM.
// Double-single low parts (enthalpyLow, radiatedLow) preserve 48-bit precision across 60 Hz steps and +10y jumps (#76).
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
    float cumulativeAbsorbedSolarDepthTemperature = 0.0f;

    float depthTemperatureProductLow = 0.0f;
    float cumulativeRadiatedDepthTemperatureLow = 0.0f;
    float cumulativeAbsorbedSolarDepthTemperatureLow = 0.0f;
    float thermodynamicMaterialIndex = -1.0f; // Retained thermodynamic parent slot (<0 = infer from gpuMaterialIndex, #89)
};
static_assert(sizeof(GpuPlanetCellState) == 80U, "GpuPlanetCellState must be 5 x float4 (80 bytes)");

} // namespace derivean::engine::gpu
