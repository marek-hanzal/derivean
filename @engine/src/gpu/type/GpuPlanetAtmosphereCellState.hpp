#pragma once

#include <cstddef>
#include <type_traits>

namespace derivean::engine::gpu {

// 128-byte (8 x float4), 16-byte-aligned authoritative per-cell GPU storage for the 2-layer dry
// planetary atmosphere on SCVT (Epic #380 / #383 / #384; ~15.00 MiB across 3 triple-buffered slots at 40,962 cells).
// Mirrors the separate-buffer pattern of GpuPlanetMantleLayerState without expanding GpuPlanetCellState.
// Double-single pairs preserve 48-bit mass, enthalpy, top-of-atmosphere radiative, outgassing, and
// hydrostatic surface geopotential energy closure across 60 Hz steps and multi-kiloyear geological jumps.
struct alignas(16) GpuPlanetAtmosphereCellState {
    // float4 #0 (offset 0): Conserved 48-bit column mass per layer [kg/m^2].
    float lowerLayerMassKilogramsPerSquareMeterHigh = 0.0f;
    float lowerLayerMassKilogramsPerSquareMeterLow = 0.0f;
    float upperLayerMassKilogramsPerSquareMeterHigh = 0.0f;
    float upperLayerMassKilogramsPerSquareMeterLow = 0.0f;

    // float4 #1 (offset 16): Lower layer 3D tangential momentum [kg/(m*s)] and derived temperature [K].
    float lowerLayerMomentumComponentX = 0.0f;
    float lowerLayerMomentumComponentY = 0.0f;
    float lowerLayerMomentumComponentZ = 0.0f;
    float lowerLayerTemperatureKelvin = 0.0f;

    // float4 #2 (offset 32): Upper layer 3D tangential momentum [kg/(m*s)] and derived temperature [K].
    float upperLayerMomentumComponentX = 0.0f;
    float upperLayerMomentumComponentY = 0.0f;
    float upperLayerMomentumComponentZ = 0.0f;
    float upperLayerTemperatureKelvin = 0.0f;

    // float4 #3 (offset 48): Conserved 48-bit areal enthalpy per layer [J/m^2] (E_k = m_k * c_p * T_k).
    float lowerLayerEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float lowerLayerEnthalpyJoulesPerSquareMeterLow = 0.0f;
    float upperLayerEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float upperLayerEnthalpyJoulesPerSquareMeterLow = 0.0f;

    // float4 #4 (offset 64): Cumulative 48-bit top-of-atmosphere radiative and solar energy ledgers [J/m^2]
    // booked when the atmosphere is active (zero in vacuum so GpuPlanetCellState remains untouched).
    float cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterHigh = 0.0f;
    float cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterLow = 0.0f;
    float cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterHigh = 0.0f;
    float cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterLow = 0.0f;

    // float4 #5 (offset 80): Conservative outgassing source channel (#102 / #18) consumed into the lower layer
    // and cleared on the next step, plus instantaneous diagnostic fluxes [W/m^2].
    float pendingOutgassingMassKilogramsPerSquareMeter = 0.0f;
    float pendingOutgassingEnthalpyJoulesPerSquareMeter = 0.0f;
    float topOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter = 0.0f;
    float surfaceSensibleHeatFluxWattsPerSquareMeter = 0.0f;

    // float4 #6 (offset 96): Cumulative 48-bit outgassed mass [kg/m^2] and enthalpy [J/m^2] ledgers.
    float cumulativeOutgassedMassKilogramsPerSquareMeterHigh = 0.0f;
    float cumulativeOutgassedMassKilogramsPerSquareMeterLow = 0.0f;
    float cumulativeOutgassedEnthalpyJoulesPerSquareMeterHigh = 0.0f;
    float cumulativeOutgassedEnthalpyJoulesPerSquareMeterLow = 0.0f;

    // float4 #7 (offset 112): Cumulative 48-bit moving-surface boundary geopotential work [J/m^2]
    // (identically zero on fixed orography) and outgassed surface geopotential energy [J/m^2].
    float cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeterHigh = 0.0f;
    float cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeterLow = 0.0f;
    float cumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeterHigh = 0.0f;
    float cumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeterLow = 0.0f;
};

static_assert(
    sizeof(GpuPlanetAtmosphereCellState) == 128U,
    "GpuPlanetAtmosphereCellState must be 8 x float4 (128 bytes)"
);
static_assert(
    alignof(GpuPlanetAtmosphereCellState) == 16U,
    "GpuPlanetAtmosphereCellState must be 16-byte aligned"
);
static_assert(
    std::is_trivially_copyable_v<GpuPlanetAtmosphereCellState>,
    "GpuPlanetAtmosphereCellState must be trivially copyable for GPU buffer transfer"
);
static_assert(offsetof(GpuPlanetAtmosphereCellState, lowerLayerMassKilogramsPerSquareMeterHigh) == 0U);
static_assert(offsetof(GpuPlanetAtmosphereCellState, lowerLayerMomentumComponentX) == 16U);
static_assert(offsetof(GpuPlanetAtmosphereCellState, upperLayerMomentumComponentX) == 32U);
static_assert(offsetof(GpuPlanetAtmosphereCellState, lowerLayerEnthalpyJoulesPerSquareMeterHigh) == 48U);
static_assert(offsetof(GpuPlanetAtmosphereCellState, cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterHigh) == 64U);
static_assert(offsetof(GpuPlanetAtmosphereCellState, pendingOutgassingMassKilogramsPerSquareMeter) == 80U);
static_assert(offsetof(GpuPlanetAtmosphereCellState, cumulativeOutgassedMassKilogramsPerSquareMeterHigh) == 96U);
static_assert(offsetof(GpuPlanetAtmosphereCellState, cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeterHigh) == 112U);

} // namespace derivean::engine::gpu
