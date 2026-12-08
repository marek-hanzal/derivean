#pragma once

#include "simulation/DoubleSingleCommon.slang"

// Keep the seven 16-byte rows in sync with @engine/src/gpu/type/GpuPlanetAtmosphereTracerCellState.hpp.
struct PlanetAtmosphereTracerCellState {
    // xy = lowerSuspendedMassHigh/Low [kg/m^2], zw = lowerSuspendedEnthalpyHigh/Low [J/m^2]
    float4 lowerSuspendedMassAndEnthalpyDoubleSingle;
    // xy = upperSuspendedMassHigh/Low [kg/m^2], zw = upperSuspendedEnthalpyHigh/Low [J/m^2]
    float4 upperSuspendedMassAndEnthalpyDoubleSingle;
    // xy = lowerDepositedMassHigh/Low [kg/m^2], zw = lowerDepositedEnthalpyHigh/Low [J/m^2]
    float4 lowerDepositedMassAndEnthalpyDoubleSingle;
    // xy = upperRemovedMassHigh/Low [kg/m^2], zw = upperRemovedEnthalpyHigh/Low [J/m^2]
    float4 upperRemovedMassAndEnthalpyDoubleSingle;
    // x = pendingLowerMass [kg/m^2], y = pendingLowerEnthalpy [J/m^2],
    // z = pendingUpperMass [kg/m^2], w = pendingUpperEnthalpy [J/m^2]
    float4 pendingLayerTracerSources;
    // xy = cumulativeLowerSourceMassHigh/Low [kg/m^2], zw = cumulativeUpperSourceMassHigh/Low [kg/m^2]
    float4 cumulativeSourceMassDoubleSingle;
    // xy = cumulativeLowerSourceEnthalpyHigh/Low [J/m^2], zw = cumulativeUpperSourceEnthalpyHigh/Low [J/m^2]
    float4 cumulativeSourceEnthalpyDoubleSingle;
};

float4 canonicalizeSignedZeroFloat4Gpu(float4 value) {
    return float4(
        (value.x == 0.0) ? 0.0 : value.x,
        (value.y == 0.0) ? 0.0 : value.y,
        (value.z == 0.0) ? 0.0 : value.z,
        (value.w == 0.0) ? 0.0 : value.w
    );
}

float4 canonicalizeDoubleSinglePairRowGpu(float4 pairRow) {
    return float4(
        canonicalizeDoubleSingleForDoubleRoundTripGpu(pairRow.xy),
        canonicalizeDoubleSingleForDoubleRoundTripGpu(pairRow.zw)
    );
}

// Rounds all stored 48-bit tracer pairs onto the exact IEEE-754 binary64 grid and strips -0.0
// so GPU -> CPU double -> GPU snapshot round-trips match bit-for-bit across backends (#385).
void canonicalizePlanetAtmosphereTracerCellStateGpu(inout PlanetAtmosphereTracerCellState tracerState) {
    tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle =
        canonicalizeDoubleSinglePairRowGpu(tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle);
    tracerState.upperSuspendedMassAndEnthalpyDoubleSingle =
        canonicalizeDoubleSinglePairRowGpu(tracerState.upperSuspendedMassAndEnthalpyDoubleSingle);
    tracerState.lowerDepositedMassAndEnthalpyDoubleSingle =
        canonicalizeDoubleSinglePairRowGpu(tracerState.lowerDepositedMassAndEnthalpyDoubleSingle);
    tracerState.upperRemovedMassAndEnthalpyDoubleSingle =
        canonicalizeDoubleSinglePairRowGpu(tracerState.upperRemovedMassAndEnthalpyDoubleSingle);
    tracerState.pendingLayerTracerSources =
        canonicalizeSignedZeroFloat4Gpu(tracerState.pendingLayerTracerSources);
    tracerState.cumulativeSourceMassDoubleSingle =
        canonicalizeDoubleSinglePairRowGpu(tracerState.cumulativeSourceMassDoubleSingle);
    tracerState.cumulativeSourceEnthalpyDoubleSingle =
        canonicalizeDoubleSinglePairRowGpu(tracerState.cumulativeSourceEnthalpyDoubleSingle);
}
