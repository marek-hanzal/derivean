#pragma once

#include <cstdint>

namespace derivean::terrain::sparseSdf {

// Pre-localFlow baseline fluid and thermal state cached for Rings 0..2 so SWE wave ticks and localFlow attach/detach
// transitions patch fluid fields in-place with zero Delaunay walks, archetype evaluations, or recipe hashing.
struct BaselineColumnFluidState {
    float solidBedElevationMeters = 0.0f;
    float baseMacroElevationMeters = 0.0f;
    float fluidSurfaceElevationMeters = 0.0f;
    float waterDepthMeters = 0.0f;
    float surfaceTemperatureKelvin = 288.15f;
    float fluidTemperatureKelvin = 288.15f;
    float oceanSignificantWaveHeightMeters = 0.0f;
    float oceanPeakWavePeriodSeconds = 0.0f;
    float fluidDirectionEast = 1.0f;
    float fluidDirectionSouth = 0.0f;
    float fluidFlowVelocityMetersPerSecond = 0.0f;
    float surfaceIceFraction = 0.0f;
    float seaIceFreeboardDeltaMeters = 0.0f;
    float surfaceLiquidFraction = 0.0f;
    float crustalTotalThicknessMeters = 0.0f;
    float liveWaveExposureFraction = 1.0f;
    float liveBreakingFoamFraction = 0.0f;
    float fluidWetness = 0.0f;
    std::uint32_t packedFluidChannels = 0U;
    std::uint32_t baseColumnFlags = 0U;
    float clipmapSurfaceElevationMeters = 0.0f;
    float clipmapSkinTemperatureKelvin = 288.15f;
    bool hasWater = false;
    bool hasNearbyWaterSurface = false;
    bool isMolten = false;
    bool valid = false;
};

} // namespace derivean::terrain::sparseSdf
