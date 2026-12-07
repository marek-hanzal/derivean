#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::gpu {

// 96-byte (6 x float4) per-cell GPU storage for Slice 4.2b 2-layer Rayleigh-Benard mantle convection
// and Slice 4.3 3-layer Crust / Lithosphere / Asthenosphere separation, conserved-mass differentiation,
// persistent two-pool upper-mantle melt depletion & fertile replenishment, and isostasy (#95, #106).
struct GpuPlanetMantleLayerState {
    // float4 #0: 48-bit double-single deep lower-mantle delta T_l and Stokes lateral-inhibition field delta T_broad.
    float lowerMantleDeltaHigh = 0.0f;
    float lowerMantleDeltaLow = 0.0f;
    float broadUpperMantleDeltaHigh = 0.0f;
    float broadUpperMantleDeltaLow = 0.0f;

    // float4 #1: Slice 4.3 chemical crust thickness [m], felsicFraction [0..1], upper crust-age word, mechanical lithosphere [m].
    float chemicalCrustThicknessMeters = 0.0f;
    float crustFelsicFraction = 0.0f;
    std::uint32_t crustAgeWholeSecondsHigh = 0U;
    float lithosphereThicknessMeters = 0.0f;

    // float4 #2: Slice 4.3 derived bulk density [kg/m^3], asthenosphere log10(viscosity [Pa*s]), dynamic & isostatic relief [m].
    float crustBulkDensityKilogramsPerCubicMeter = 3300.0f;
    float asthenosphereLog10ViscosityPascalSeconds = 22.29f;
    float dynamicTopographyMeters = 0.0f;
    float isostaticBedrockOffsetMeters = 0.0f;

    // float4 #3: Slice 4.3 conserved silicate & felsic mass reservoirs [kg/m^2]:
    // M_crust + M_mantle_source == const and f_crust * M_crust + M_felsic_mantle == const (#95).
    float chemicalCrustMassKilogramsPerSquareMeter = 0.0f;
    float mantleSourceMassDeltaKilogramsPerSquareMeter = 0.0f;
    float cumulativeDelaminatedRestiteMassKilogramsPerSquareMeter = 0.0f;
    float mantleFelsicMassDeltaKilogramsPerSquareMeter = 0.0f;

    // float4 #4: Slice 4.3 48-bit double-single upper-mantle resident melt depletion [kg/m^2] and
    // retained Rayleigh-Benard replenished lower-mantle rock fraction [0..1] (#95).
    float upperMantleDepletedMeltMassHigh = 0.0f;
    float upperMantleDepletedMeltMassLow = 0.0f;
    float upperMantleReplenishedFertileFractionHigh = 0.0f;
    float upperMantleReplenishedFertileFractionLow = 0.0f;

    // float4 #5: Slice 4.3 48-bit double-single cumulative melt depletion of the Rayleigh-Benard
    // replenished lower-mantle component [kg/m^2] (#95) and the remaining Q64.32 crust-age words (#167).
    float upperMantleReplenishedDepletedMeltMassHigh = 0.0f;
    float upperMantleReplenishedDepletedMeltMassLow = 0.0f;
    std::uint32_t crustAgeWholeSecondsLow = 0U;
    std::uint32_t crustAgeFractionalSeconds = 0U;
};

static_assert(sizeof(GpuPlanetMantleLayerState) == 96U, "GpuPlanetMantleLayerState must be 6 x float4 (96 bytes)");

static_assert(offsetof(GpuPlanetMantleLayerState, crustAgeWholeSecondsHigh) == 24U);
static_assert(offsetof(GpuPlanetMantleLayerState, crustAgeWholeSecondsLow) == 88U);
static_assert(offsetof(GpuPlanetMantleLayerState, crustAgeFractionalSeconds) == 92U);

} // namespace derivean::engine::gpu
