#pragma once

namespace derivean::engine::gpu {

// 112-byte (7 x float4) authoritative per-cell SCVT planetary continuum & deep interior state living in GPU VRAM.
// Double-single low parts preserve 48-bit precision across 60 Hz steps and multi-year jumps (#76, #93).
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

    // Slice 4.1: Deep interior mantle reservoir (zero-origin delta T for cancellation-free 48-bit conservation)
    // and conductive/convective lithosphere thickness + geothermal heat flux.
    float mantleTemperatureDeltaHigh = 0.0f;
    float mantleTemperatureDeltaLow = 0.0f;
    float crustThicknessMeters = 0.0f;
    float basalGeothermalFluxWattsPerSquareMeter = 0.0f;

    float cumulativeRadiogenicMantleDeltaHigh = 0.0f;
    float cumulativeRadiogenicMantleDeltaLow = 0.0f;
    float cumulativeGeothermalDepthTemperatureHigh = 0.0f;
    float cumulativeGeothermalDepthTemperatureLow = 0.0f;
};
static_assert(sizeof(GpuPlanetCellState) == 112U, "GpuPlanetCellState must be 7 x float4 (112 bytes)");

} // namespace derivean::engine::gpu
