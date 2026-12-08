#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/atmosphere/type/AtmosphereDynamicsSubstepSchedule.hpp"
#include "planet/type/PlanetAtmosphereTracerUniforms.hpp"
#include "planet/type/PlanetAtmosphereUniforms.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Plans one CFL-safe dynamics dispatch chunk (never stretching substepDeltaSeconds above
// maximumSafeSubstepSeconds) from cached state, Riemann bounds, and GPU peak wave-speed telemetry (#384).
derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule planPlanetAtmosphereDynamicsChunkSchedule(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double remainingStepDeltaSeconds
) noexcept;

// Dispatches deterministic CFL-safe 2-layer SCVT atmosphere dynamics substeps
// (EdgeFlux -> [TracerEdgeFlux -> TracerLimiter -> TracerCellUpdate] -> CellUpdate)
// ping-ponging across writable buffer slots while preserving protected rollback slots (#384, #385, #299).
bool dispatchPlanetAtmosphereDynamicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    const PlanetAtmosphereTracerUniforms& tracerUniforms,
    bool enableHorizontalTracerAdvection,
    const derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule& schedule,
    double signedCoriolisAngularVelocityRadiansPerSecond,
    bool resetPeakWaveSpeedTelemetry
) noexcept;

} // namespace derivean::render::simulation
