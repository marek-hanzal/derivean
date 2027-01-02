// Lightweight Day-Time seasonal & diurnal temperature helpers for translucent surface fluid and prismatic cooling
// columns (depends strictly on PlanetSurfaceUniforms.slang).
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"

float evaluateThermalCycleNonMoltenGate(uint columnFlags, uint moltenPlateFlagBit, float baseTemperatureKelvin) {
    if ((columnFlags & moltenPlateFlagBit) != 0u) {
        return 0.0;
    }
    return 1.0 - smoothstep(420.0, 620.0, baseTemperatureKelvin);
}

// Evaluates live Day-Time instantaneous temperature for procedural prismatic cooling columns.
float resolveDayTimeColumnInstantaneousTemperatureKelvin(float baseLocalTemperatureKelvin, uint columnFlags,
                                                         uint moltenPlateFlagBit,
                                                         PlanetSurfaceUniforms surfaceUniforms) {
    if (surfaceUniforms.surfaceThermalCycleCryosphere.w <= 0.5) {
        return baseLocalTemperatureKelvin;
    }
    const float nonMoltenGate =
        evaluateThermalCycleNonMoltenGate(columnFlags, moltenPlateFlagBit, baseLocalTemperatureKelvin);
    const float totalOffsetKelvin =
        (surfaceUniforms.surfaceThermalCycleOffsetsKelvin.x + surfaceUniforms.surfaceThermalCycleOffsetsKelvin.y) *
        nonMoltenGate;
    return max(baseLocalTemperatureKelvin + totalOffsetKelvin, 2.725);
}

// Modulates surface-fluid ice cover continuously across winter freezing and spring/summer thaw based on CPU seasonal
// offsets, fluid depth thermal buffering, salinity proxy (terrestrialFluidFraction), and flow current speed.
float resolveDayTimeSeasonalFluidIceCoverFraction(float baseIceCoverFraction, float baseFluidTemperatureKelvin,
                                                  float fluidDepthMeters, float terrestrialFluidFraction,
                                                  float flowSpeedMetersPerSecond,
                                                  PlanetSurfaceUniforms surfaceUniforms) {
    if (surfaceUniforms.surfaceThermalCycleCryosphere.w <= 0.5 || baseFluidTemperatureKelvin <= 1.0 ||
        baseFluidTemperatureKelvin >= 450.0) {
        return baseIceCoverFraction;
    }
    const float depthBuffering =
        smoothstep(0.5, 45.0, max(fluidDepthMeters, 0.0)) * (1.0 - 0.55 * saturate(terrestrialFluidFraction));
    const float seasonalFluidOffsetKelvin = lerp(
        surfaceUniforms.surfaceThermalCycleOffsetsKelvin.x * 0.72, surfaceUniforms.surfaceThermalCycleOffsetsKelvin.z,
        depthBuffering);
    const float seasonalFluidTemperatureKelvin = max(baseFluidTemperatureKelvin + seasonalFluidOffsetKelvin, 2.725);
    const float freezingTemperatureKelvin = lerp(271.35, 273.15, saturate(terrestrialFluidFraction));
    const float currentFreezeSuppression = 1.0 - 0.55 * smoothstep(0.6, 2.5, max(flowSpeedMetersPerSecond, 0.0));
    const float seasonalFreezeCover =
        (1.0 - smoothstep(freezingTemperatureKelvin - 3.0, freezingTemperatureKelvin + 0.5,
                          seasonalFluidTemperatureKelvin)) *
        currentFreezeSuppression;
    if (seasonalFluidOffsetKelvin < -0.5) {
        return max(baseIceCoverFraction, seasonalFreezeCover);
    }
    if (seasonalFluidOffsetKelvin > 0.5 && baseIceCoverFraction < 0.99) {
        return min(baseIceCoverFraction, seasonalFreezeCover);
    }
    return baseIceCoverFraction;
}
