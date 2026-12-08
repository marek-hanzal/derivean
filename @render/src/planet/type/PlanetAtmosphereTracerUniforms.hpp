#pragma once

#include <cstddef>
#include <glm/vec4.hpp>
#include <type_traits>

namespace derivean::render::simulation {

// 32-byte (2 x float4), 16-byte-aligned uniform buffer shared across PlanetContinuumCellUpdate,
// PlanetRadiativeJump, and the 3 SCVT atmospheric tracer compute passes (#385).
// Matches @render/shader/simulation/atmosphere/PlanetAtmosphereTracerUniforms.slang (b2, space2).
struct alignas(16) PlanetAtmosphereTracerUniforms {
    // x = tracerTransportEnabledFlag, y = lowerSedimentationTimescaleSeconds [s],
    // z = upperRemovalTimescaleSeconds [s], w = verticalTracerExchangeEnabledFlag
    glm::vec4 tracerFlagsAndTimescales{0.0f, 0.0f, 0.0f, 0.0f};
    // x = lowerShortwaveExtinctionCrossSection [m^2/kg], y = upperShortwaveExtinctionCrossSection [m^2/kg],
    // z = minimumTracerMassRegularization [kg/m^2], w = maximumTracerOpticalDepth
    glm::vec4 tracerOpticsAndBounds{0.0f, 0.0f, 1.0e-12f, 50.0f};
};

static_assert(
    sizeof(PlanetAtmosphereTracerUniforms) == 32U,
    "PlanetAtmosphereTracerUniforms must match 2 x float4 (32 bytes)"
);
static_assert(
    alignof(PlanetAtmosphereTracerUniforms) == 16U,
    "PlanetAtmosphereTracerUniforms must be 16-byte aligned"
);
static_assert(
    std::is_trivially_copyable_v<PlanetAtmosphereTracerUniforms>,
    "PlanetAtmosphereTracerUniforms must be trivially copyable for SDL_PushGPUComputeUniformData"
);

} // namespace derivean::render::simulation
