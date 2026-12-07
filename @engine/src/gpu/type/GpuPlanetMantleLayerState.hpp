#pragma once

namespace derivean::engine::gpu {

// 64-byte (4 x float4) per-cell GPU storage for Slice 4.2b 2-layer Rayleigh-Benard mantle convection
// and Slice 4.3 3-layer Crust / Lithosphere / Asthenosphere separation, conserved-mass differentiation, and isostasy (#95, #106).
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
};

static_assert(sizeof(GpuPlanetMantleLayerState) == 64U, "GpuPlanetMantleLayerState must be 4 x float4 (64 bytes)");

} // namespace derivean::engine::gpu
