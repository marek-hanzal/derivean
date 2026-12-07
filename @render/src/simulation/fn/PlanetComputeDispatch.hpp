#pragma once

#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"
#include "time/type/SimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <span>

namespace derivean::render::simulation {

bool hasSurfaceThermalForcing(const derivean::simulation::planet::PlanetConfiguration& configuration) noexcept;

// Builds unified continuous phase-aware solar-insolation + radiative jump uniforms for planet and surface passes,
// deriving process activation flags strictly from the validated compiled execution plan when provided.
RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState = nullptr
) noexcept;

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState = nullptr
) noexcept;

// Executes one explicit global SCVT planet GPU step: Pass A (edge fluxes) -> Pass B (cell update + solar/cooling + Coriolis).
void dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept;

void dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept;

// Executes an instant closed-form Stefan-Boltzmann + solar radiative jump across all global SCVT cells.
void dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds
) noexcept;

void dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept;

// Publishes a complete planet and mantle snapshot with its captured metadata, or leaves worldState untouched (#142).
bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    const PlanetReadbackMetadata& metadata
);

// Polls or waits for an in-flight asynchronous planet+mantle readback and publishes cells, mantle
// layers, epoch, diagnostics, and generation atomically only when both download buffers map and copy
// cleanly. Retires the completed fence cleanly on failure without mutating published state (#142).
bool harvestCompletedPlanetReadback(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion
);

// Snapshots pre-record GPU planet epoch before recording planet writes onto a new unsubmitted command buffer (#87).
void beginPlanetWriteOnCommandBuffer(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer
) noexcept;

// Tests the host snapshot against the same submitted GPU state that blocking readback would copy.
bool hasCurrentPlanetSnapshot(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
) noexcept;

// Blocking GPU -> CPU download of the submitted global SCVT planet state into worldState.
// While `unsubmittedCommandBuffer` holds planet writes, use the protected pre-record slot and epoch (#87).
bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
);

} // namespace derivean::render::simulation
