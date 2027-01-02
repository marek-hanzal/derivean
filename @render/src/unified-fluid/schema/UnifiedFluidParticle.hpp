#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::unifiedFluid {

// Matches Slang GpuFluidParticle (64 bytes = 4 x float4, std140).
// Every 3D fluid particle carries full conserved physical & optical state so one uniform PBF/MLS-MPM solver handles
// clear water cascades, aerated spray, Bingham mud/debris slurries, and cooling viscous silicate flows identically.
struct alignas(16) GpuFluidParticle {
    // xyz: chart-local 3D position [m] (east, elevation, south),
    // w: particle mass [kg] (<= 0.0 marks inactive slot).
    glm::vec4 positionChartAndMassKilograms{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: chart-local 3D velocity [m/s] (east, up, south),
    // w: particle visual/interaction radius [m].
    glm::vec4 velocityChartAndRadiusMeters{0.0f, 0.0f, 0.0f, 0.28f};
    // x: temperatureKelvin [K], y: dynamicViscosityPascalSeconds [Pa*s],
    // z: yieldStrengthPascals [Pa], w: densityKilogramsPerCubicMeter [kg/m^3].
    glm::vec4 thermalAndRheologyState{288.15f, 1.0e-3f, 0.0f, 1000.0f};
    // x: local vorticity/aeration intensity [0..1+], y: suspended sediment turbidity [0..1],
    // z: particle age [s], w: continuous opacity fraction [0..1].
    glm::vec4 dynamicsTurbidityAgeAndOpacity{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuFluidParticle) == 64U && alignof(GpuFluidParticle) == 16U);

} // namespace derivean::render::unifiedFluid
