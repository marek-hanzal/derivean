#pragma once

#include "gpu/type/SurfaceCrustReliefParams.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Executes race-free V-cycle two-way AMR coupling with conservative exterior-ring reflux (Berger & Colella 1989).
void dispatchTwoWaySurfaceCoupling(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources
) noexcept;

// Executes substepped 4-domain surface shallow-continuum finite-volume steps + f-plane Coriolis followed by V-cycle coupling.
void dispatchSurfacePhysicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept;

// Executes coordinate-preserving non-wrapping shift across all 4 domains + boundary ledger accounting.
void dispatchSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double fallbackSpecificEnthalpyEquivalentKelvin,
    double fallbackThermalColumnDepthMeters = 0.0,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch = nullptr,
    const engine::gpu::GpuCrustReliefParams* crustReliefParams = nullptr
) noexcept;

// Executes closed-form Stefan-Boltzmann + solar + deep-interior geothermal exchange across all 1,048,576 surface columns
// and advances the 1-cell hosting interior column mirror in lockstep (#87, #93).
void dispatchSurfaceRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept;

// Executes the GPU crosshair raymarch (with exact D1..D3 smooth bilinear & D3 live Delaunay morph)
// plus 32x32 fine (+/-2 m) and exact D0-complete 32x32 coarse (+/-16 m) solid-height collision patches (#108, #110).
void dispatchSurfaceRaymarchProbe(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit
) noexcept;

} // namespace derivean::render::simulation
