#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::engine::fluidContinuum {

// Explicit data-driven physical fluid source or impulse injection (64 bytes = 4 x float4, std140 GPU-identical).
// Used uniformly for waterfall brink discharges, crater/explosion splashes, slurry releases, or thermal vents
// without any hardcoded material-specific code path.
struct alignas(16) FluidParticleImpulseInjection {
    // xyz: chart-local 3D source center [m] (east, elevation, south), w: emission radius [m] (<= 0 disables slot).
    glm::vec4 centerChartAndRadiusMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: initial 3D velocity [m/s] (east, up, south), w: volumetric emission rate [m^3/s] or particle count hint.
    glm::vec4 velocityAndVolumeRate{0.0f, 0.0f, 0.0f, 0.0f};
    // x: temperatureKelvin [K], y: dynamicViscosityPascalSeconds [Pa*s],
    // z: yieldStrengthPascals [Pa], w: densityKilogramsPerCubicMeter [kg/m^3].
    glm::vec4 thermalAndRheologyParameters{288.0f, 1.0e-3f, 0.0f, 1000.0f};
    // x: surfaceTensionNewtonsPerMeter [N/m], y: turbidityFraction [0..1],
    // z: opacityFraction [0..1], w: targetParticleCountPerStep.
    glm::vec4 opticalAndEmissionBudget{0.0728f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(FluidParticleImpulseInjection) == 64U && alignof(FluidParticleImpulseInjection) == 16U);

} // namespace derivean::engine::fluidContinuum
