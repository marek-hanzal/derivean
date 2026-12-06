#pragma once

#include "gpu/type/GpuPlanetCellState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <span>

namespace derivean::render::simulation {

// Executes one explicit global SCVT planet GPU step: Pass A (edge fluxes) -> Pass B (cell update + cooling).
void dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) noexcept;

// Executes an instant closed-form Stefan-Boltzmann radiative cooling jump across all global SCVT cells.
void dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) noexcept;

// Projects a downloaded GPU planet cell snapshot onto CPU worldState with the exact captured time and step.
void applyPlanetSnapshotToWorldState(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    double capturedElapsedTimeSeconds,
    std::uint64_t capturedStepCount
);

// Blocking GPU -> CPU download of the active global SCVT planet buffer into worldState.
bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState
);

} // namespace derivean::render::simulation
