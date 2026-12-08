#pragma once

#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include <SDL3/SDL_gpu.h>
#include <cstdint>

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

} // namespace derivean::render::simulation
