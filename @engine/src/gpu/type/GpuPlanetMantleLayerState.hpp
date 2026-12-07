#pragma once

namespace derivean::engine::gpu {

// 16-byte (1 x float4) per-cell GPU storage for Slice 4.2b 2-layer Rayleigh-Benard mantle convection:
// carries 48-bit double-single deep lower-mantle delta T_l and 48-bit double-single Stokes
// lateral-inhibition field delta T_broad (preventing FP32 60 Hz underflow, #106 review P2)
// alongside the 112-byte GpuPlanetCellState.
struct GpuPlanetMantleLayerState {
    float lowerMantleDeltaHigh = 0.0f;
    float lowerMantleDeltaLow = 0.0f;
    float broadUpperMantleDeltaHigh = 0.0f;
    float broadUpperMantleDeltaLow = 0.0f;
};

static_assert(sizeof(GpuPlanetMantleLayerState) == 16U, "GpuPlanetMantleLayerState must stay 16-byte aligned");

} // namespace derivean::engine::gpu
