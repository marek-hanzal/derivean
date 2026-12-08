#pragma once

#include <cstddef>
#include <type_traits>

namespace derivean::engine::gpu {

// 112-byte (7 x float4), 16-byte-aligned authoritative per-cell GPU storage for the 2-layer conservative
// SCVT atmospheric tracer carrier (Epic #380 / #385; ~13.13 MiB across 3 triple-buffered slots at 40,962 cells).
// Rows 0..3 match docs/world-authority.md (volcanic carrier 64 B prefix) byte-for-byte:
//   - Row 0: lower-layer suspended tracer mass & enthalpy (fast-settling tropospheric tephra)
//   - Row 1: upper-layer suspended tracer mass & enthalpy (slow stratospheric aerosol)
//   - Row 2: lower-layer gravitationally deposited surface tracer mass & enthalpy
//   - Row 3: upper-layer optically inactive removed tracer mass & enthalpy
// Rows 4..6 carry the #362 per-layer pending injection channels and 48-bit cumulative source ledgers so
// initial + source == suspended_lower + suspended_upper + deposited_lower + removed_upper closes to 48-bit precision.
struct alignas(16) GpuPlanetAtmosphereTracerCellState {
    // float4 #0 (offset 0): Lower-layer suspended tracer mass [kg/m^2] and areal enthalpy [J/m^2] (48-bit).
    float lowerLayerSuspendedTracerMassKilogramsPerSquareMeterHigh = 0.0f;
    float lowerLayerSuspendedTracerMassKilogramsPerSquareMeterLow = 0.0f;
    float lowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float lowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeterLow = 0.0f;

    // float4 #1 (offset 16): Upper-layer suspended tracer mass [kg/m^2] and areal enthalpy [J/m^2] (48-bit).
    float upperLayerSuspendedTracerMassKilogramsPerSquareMeterHigh = 0.0f;
    float upperLayerSuspendedTracerMassKilogramsPerSquareMeterLow = 0.0f;
    float upperLayerSuspendedTracerEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float upperLayerSuspendedTracerEnthalpyJoulesPerSquareMeterLow = 0.0f;

    // float4 #2 (offset 32): Lower-layer deposited tracer mass [kg/m^2] and areal enthalpy [J/m^2] (48-bit).
    float lowerLayerDepositedTracerMassKilogramsPerSquareMeterHigh = 0.0f;
    float lowerLayerDepositedTracerMassKilogramsPerSquareMeterLow = 0.0f;
    float lowerLayerDepositedTracerEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float lowerLayerDepositedTracerEnthalpyJoulesPerSquareMeterLow = 0.0f;

    // float4 #3 (offset 48): Upper-layer optically inactive removed tracer mass [kg/m^2] and enthalpy [J/m^2] (48-bit).
    float upperLayerRemovedTracerMassKilogramsPerSquareMeterHigh = 0.0f;
    float upperLayerRemovedTracerMassKilogramsPerSquareMeterLow = 0.0f;
    float upperLayerRemovedTracerEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float upperLayerRemovedTracerEnthalpyJoulesPerSquareMeterLow = 0.0f;

    // float4 #4 (offset 64): Pending per-layer tracer injection source channels (#362 / #364),
    // consumed conservatively on cells with positive layer air mass and cleared on the same step.
    float pendingLowerLayerTracerSourceMassKilogramsPerSquareMeter = 0.0f;
    float pendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter = 0.0f;
    float pendingUpperLayerTracerSourceMassKilogramsPerSquareMeter = 0.0f;
    float pendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter = 0.0f;

    // float4 #5 (offset 80): Cumulative 48-bit accepted tracer source mass ledgers [kg/m^2].
    float cumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeterHigh = 0.0f;
    float cumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeterLow = 0.0f;
    float cumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeterHigh = 0.0f;
    float cumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeterLow = 0.0f;

    // float4 #6 (offset 96): Cumulative 48-bit accepted tracer source enthalpy ledgers [J/m^2].
    float cumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float cumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeterLow = 0.0f;
    float cumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float cumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeterLow = 0.0f;
};

static_assert(
    sizeof(GpuPlanetAtmosphereTracerCellState) == 112U,
    "GpuPlanetAtmosphereTracerCellState must be 7 x float4 (112 bytes)"
);
static_assert(
    alignof(GpuPlanetAtmosphereTracerCellState) == 16U,
    "GpuPlanetAtmosphereTracerCellState must be 16-byte aligned"
);
static_assert(
    std::is_trivially_copyable_v<GpuPlanetAtmosphereTracerCellState>,
    "GpuPlanetAtmosphereTracerCellState must be trivially copyable for GPU buffer transfer"
);
static_assert(
    offsetof(GpuPlanetAtmosphereTracerCellState, lowerLayerSuspendedTracerMassKilogramsPerSquareMeterHigh) == 0U
);
static_assert(
    offsetof(GpuPlanetAtmosphereTracerCellState, upperLayerSuspendedTracerMassKilogramsPerSquareMeterHigh) == 16U
);
static_assert(
    offsetof(GpuPlanetAtmosphereTracerCellState, lowerLayerDepositedTracerMassKilogramsPerSquareMeterHigh) == 32U
);
static_assert(
    offsetof(GpuPlanetAtmosphereTracerCellState, upperLayerRemovedTracerMassKilogramsPerSquareMeterHigh) == 48U
);
static_assert(
    offsetof(GpuPlanetAtmosphereTracerCellState, pendingLowerLayerTracerSourceMassKilogramsPerSquareMeter) == 64U
);
static_assert(
    offsetof(GpuPlanetAtmosphereTracerCellState, cumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeterHigh) == 80U
);
static_assert(
    offsetof(GpuPlanetAtmosphereTracerCellState, cumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeterHigh) == 96U
);

} // namespace derivean::engine::gpu
