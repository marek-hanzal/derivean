#pragma once

#include "gpu/type/SurfaceCrustReliefParams.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/PreparedSurfaceShiftTransaction.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include <SDL3/SDL_gpu.h>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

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

} // namespace derivean::render::simulation
