#pragma once

#include "gpu/type/SurfaceCrustReliefParams.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Initializes all 4 nested 512 x 512 GPU surface domains (1,048,576 cells) strictly on GPU via
// SurfaceInitializeDomains.comp using the exact shared PhaseEquilibriumCommon & SurfaceDelaunayPatchCommon
// rules (zero CPU per-cell surface physics or 64 MB staging uploads, #112, #111).
bool dispatchSurfaceInitializeDomains(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    double anchorThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch
) noexcept;

// Atomically resets the boundary ledger + anchor interior column and initializes all 4 surface domains on GPU.
// Returns false on any staging/command-buffer/submit failure so callers never commit a broken transition (#111, #112).
bool initializeSurfaceDomainsAndResetLedgerOnGpu(
    const GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    double anchorThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    const SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    bool waitForCompletion = false
) noexcept;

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

// Executes coordinate-preserving non-wrapping shift across all 4 domains, boundary ledger accounting,
// and optional target anchor interior column upload as one atomic GPU sequence.
// Preflight-validates every required pipeline, storage buffer, and staging buffer and stages all upload
// payloads before encoding any GPU pass, recording the interior column copy only after shift and ledger
// passes succeed. Returns false without writing the interior column or mutating activeSurfaceBufferIndex /
// domainShiftRemainder* on any validation, staging, or pass failure (#111).
bool dispatchSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double fallbackSpecificEnthalpyEquivalentKelvin,
    double fallbackThermalColumnDepthMeters = 0.0,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch = nullptr,
    const engine::gpu::GpuCrustReliefParams* crustReliefParams = nullptr,
    const SurfaceAnchorInteriorColumn* targetAnchorInteriorColumn = nullptr
) noexcept;

// Dispatches the authoritative GPU SurfaceProbe.comp shader at the player/origin footprint,
// reads back the exact GPU foot elevation and 32x32 fine/coarse collision patches (without publishing
// the vertical nadir ray as a crosshair hit), and publishes them together with grounded camera elevation (#112).
bool publishAuthoritativeGpuOriginFootProbe(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool resetCameraHorizontalAndPitch
) noexcept;

// Executes closed-form Stefan-Boltzmann + solar + deep-interior geothermal exchange across all 1,048,576 surface columns
// followed by the 1-thread GPU anchor interior column update (`SurfaceAnchorInteriorStep.comp`) (#87, #93, #112).
void dispatchSurfaceRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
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
