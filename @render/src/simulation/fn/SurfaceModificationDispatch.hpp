#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/PersistentModifiedSurfaceSite.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::simulation {

// Encodes SurfaceApplyModification.comp + 4-domain boundary ledger update onto commandBuffer (#113).
bool dispatchApplySurfaceLocalModification(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    const engine::voxel::SurfaceLocalModification& modification
) noexcept;

// Uploads only the 16 MiB domain slices selected by domainMask into the inactive ping-pong VRAM buffer
// and encodes SurfaceCompositePersistentSite.comp + boundary ledger update onto commandBuffer (#113).
bool dispatchCompositeSinglePersistentSite(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const PersistentModifiedSurfaceSite& site,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    double compositeRadiusMeters,
    std::uint32_t domainMask
) noexcept;

} // namespace derivean::render::simulation
