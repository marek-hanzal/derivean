#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "planet/type/PlanetAtmosphereDynamicsUniforms.hpp"
#include "planet/type/PlanetAtmosphereTracerUniforms.hpp"
#include "planet/type/PlanetAtmosphereUniforms.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Dispatches one SSP-RK2 stage of 2-layer SCVT Zalesak (1979) FCT atmospheric tracer advection
// (TracerEdgeFlux -> TracerLimiter -> TracerCellUpdate) sharing the exact air mass fluxes
// computed by PlanetAtmosphereEdgeFlux on the same stage (#385).
bool dispatchPlanetAtmosphereTracerAdvectionSubstep(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    SDL_GPUBuffer* stageInputAtmosphereBuffer,
    SDL_GPUBuffer* baseAtmosphereBuffer,
    SDL_GPUBuffer* stageInputTracerBuffer,
    SDL_GPUBuffer* baseTracerReadOnlyBuffer,
    SDL_GPUBuffer* stageOutputTracerBuffer,
    const PlanetAtmosphereDynamicsUniforms& dynamicsUniforms,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    const PlanetAtmosphereTracerUniforms& tracerUniforms
) noexcept;

// Dispatches a single column-only tracer cell update (source consumption + sedimentation/removal,
// zero edge advection) when enableAtmosphericTracerTransport is enabled without wind dynamics (#385).
bool dispatchPlanetAtmosphereTracerColumnStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    const PlanetAtmosphereTracerUniforms& tracerUniforms,
    double stepDeltaSeconds
) noexcept;

} // namespace derivean::render::simulation
