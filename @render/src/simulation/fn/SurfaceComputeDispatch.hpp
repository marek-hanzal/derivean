#pragma once

#include "gpu/type/SurfaceCrustReliefParams.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/PreparedSurfaceShiftTransaction.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "time/type/SimulationClock.hpp"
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
// When `uploadSpatialPatchToGpu` is false, the caller has already staged and uploaded
// `surfacePlanetPatchBuffer` onto `commandBuffer` inside a unified reset copy pass (#134).
bool dispatchSurfaceInitializeDomains(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    double anchorThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    std::uint32_t targetSurfaceBufferIndex,
    bool uploadSpatialPatchToGpu = true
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

// Executes substepped 4-domain surface shallow-continuum finite-volume steps + f-plane Coriolis followed by V-cycle coupling,
// validated directly against the compiled SurfaceStep Pass DAG.
void dispatchSurfacePhysicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept;

// Executes one complete production SurfaceStep directly from the validated compiled SurfaceStep Pass DAG:
// continuum substeps + equilibration + rheology -> two-way coupling + reflux + equilibrations ->
// synchronous radiative/solar/geothermal + anchor interior + equilibrations (#136).
void dispatchSurfaceStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept;

// Phase 1 of an atomic GPU surface shift: preflight-validates every required pipeline, storage buffer,
// and staging buffer, stages upload payloads, copies the live boundary ledger into
// domainBoundaryLedgerScratchBuffer, runs the coordinate-preserving shift into the inactive ping-pong
// surface buffer, and accumulates all 4 domain ledgers strictly into domainBoundaryLedgerScratchBuffer.
// Never mutates active surface cells, domainBoundaryLedgerBuffers, surfaceAnchorInteriorBuffers, or host
// activeSurfaceBufferIndex / domainShiftRemainder* (#111, #134).
bool prepareSurfaceShiftOnScratchBuffers(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double fallbackSpecificEnthalpyEquivalentKelvin,
    double fallbackThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    const engine::gpu::GpuCrustReliefParams* crustReliefParams,
    const SurfaceAnchorInteriorColumn* targetAnchorInteriorColumn,
    PreparedSurfaceShiftTransaction& outputPreparedTransaction,
    double fallbackFloorTemperatureKelvin = -1.0
) noexcept;

// Phase 2 of an atomic GPU surface shift: commits domainBoundaryLedgerScratchBuffer -> inactive
// domainBoundaryLedgerBuffers slot and (when present) surfaceAnchorInteriorUploadBuffer -> inactive
// surfaceAnchorInteriorBuffers slot inside ONE SINGLE final SDL_BeginGPUCopyPass (with cycle = false),
// then flips active indices and domainShiftRemainder* (#111, #134).
// If opening that single final copy pass fails, zero live GPU buffers or host indices are mutated (#111).
bool commitPreparedSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const PreparedSurfaceShiftTransaction& preparedTransaction
) noexcept;

// Executes coordinate-preserving non-wrapping shift across all 4 domains, boundary ledger accounting,
// and optional target anchor interior column upload as one atomic GPU sequence.
// Runs all shift and ledger compute work against inactive/scratch buffers and commits both the live
// boundary ledger and target anchor interior column inside one single final copy pass so any validation,
// staging, compute-pass, or late copy-pass failure leaves active surface cells, live boundary ledger,
// anchor interior column, activeSurfaceBufferIndex, and domainShiftRemainder* untouched (#111).
bool dispatchSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double fallbackSpecificEnthalpyEquivalentKelvin,
    double fallbackThermalColumnDepthMeters = -1.0,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch = nullptr,
    const engine::gpu::GpuCrustReliefParams* crustReliefParams = nullptr,
    const SurfaceAnchorInteriorColumn* targetAnchorInteriorColumn = nullptr,
    double fallbackFloorTemperatureKelvin = -1.0
) noexcept;

// Dispatches the authoritative GPU SurfaceProbe.comp shader at the player/origin footprint,
// reads back the exact GPU foot elevation and 32x32 fine/coarse collision patches (without publishing
// the vertical nadir ray as a crosshair hit), and publishes them together with grounded camera elevation (#112).
bool publishAuthoritativeGpuOriginFootProbe(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool resetCameraHorizontalAndPitch
) noexcept;

void resolveProbeHorizonSeamSubmission(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer,
    bool submitted
) noexcept;

// Executes the GPU crosshair raymarch (with exact D1..D3 smooth bilinear & D3 live Delaunay morph)
// plus 32x32 fine (+/-2 m) and exact D0-complete 32x32 coarse (+/-16 m) solid-height collision patches (#108, #110).
bool dispatchSurfaceRaymarchProbe(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit
) noexcept;

} // namespace derivean::render::simulation
