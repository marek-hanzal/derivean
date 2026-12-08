#pragma once

namespace derivean::engine::gpu {

// Authoritative per-column surface continuum state for all 4 two-way
// coupled 512 x 512 GPU compute domains (1,048,576 live cells from 0.125 m voxels to 32.8 km horizon).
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
    float gpuMaterialIndex = 83.0f; // Dense [0..127] visible/rheological slot into GPU MaterialParameters table
    float poreMoistureFraction = 0.0f;
    float cumulativeRadiatedDepthTemperature = 0.0f;

    // Double-single low parts (#86), retained thermodynamic parent material (#89), and physical thermal column depth (#85).
    float depthTemperatureProductLow = 0.0f;
    float cumulativeRadiatedDepthTemperatureLow = 0.0f;
    float thermodynamicMaterialIndex = -1.0f; // <0 = infer from gpuMaterialIndex
    float thermalColumnDepthMeters = -1.0f;   // Negative = unknown. Zero is a dry planetary column.
    // Signed geothermal heat accepted by this column, in depth-weighted equivalent kelvin.
    float cumulativeGeothermalDepthEnthalpyHigh = 0.0f;
    float cumulativeGeothermalDepthEnthalpyLow = 0.0f;
};
static_assert(sizeof(GpuSurfaceCellState) == 72U, "GpuSurfaceCellState must match the GPU structured buffer stride");

} // namespace derivean::engine::gpu
