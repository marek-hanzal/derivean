#pragma once

namespace derivean::engine::gpu {

// 80-byte (5 x float4) per-cell GPU storage for Slice 4.2b 2-layer Rayleigh-Benard mantle convection
// and Slice 4.3 3-layer Crust / Lithosphere / Asthenosphere separation, conserved-mass differentiation,
// persistent upper-mantle melt depletion & fertile replenishment, and isostasy (#95, #106).
struct GpuPlanetMantleLayerState {
    // float4 #0: 48-bit double-single deep lower-mantle delta T_l and Stokes lateral-inhibition field delta T_broad.
    float lowerMantleDeltaHigh = 0.0f;
    float lowerMantleDeltaLow = 0.0f;
    float broadUpperMantleDeltaHigh = 0.0f;
    float broadUpperMantleDeltaLow = 0.0f;

    // float4 #1: Slice 4.3 chemical crust thickness [m], felsicFraction [0..1], crustAge [s], mechanical lithosphere [m].
    float chemicalCrustThicknessMeters = 0.0f;
    float crustFelsicFraction = 0.0f;
    float crustAgeSeconds = 0.0f;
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
    // unextracted Rayleigh-Benard replenished fertile lower-mantle fraction [0..1] (#95).
    float upperMantleDepletedMeltMassHigh = 0.0f;
    float upperMantleDepletedMeltMassLow = 0.0f;
    float upperMantleReplenishedFertileFractionHigh = 0.0f;
    float upperMantleReplenishedFertileFractionLow = 0.0f;
};

static_assert(sizeof(GpuPlanetMantleLayerState) == 80U, "GpuPlanetMantleLayerState must be 5 x float4 (80 bytes)");

} // namespace derivean::engine::gpu
