#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/type/PlanetAtmosphereUniforms.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Dispatches deterministic CFL-safe 2-layer SCVT atmosphere dynamics substeps (EdgeFlux -> CellUpdate)
// ping-ponging across writable atmosphere buffer slots while preserving the protected rollback slot (#384, #299).
bool dispatchPlanetAtmosphereDynamicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    double stepDeltaSeconds,
    double signedCoriolisAngularVelocityRadiansPerSecond
) noexcept;

} // namespace derivean::render::simulation
