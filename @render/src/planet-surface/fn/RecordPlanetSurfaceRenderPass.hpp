#pragma once

#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <span>

namespace derivean::render::world {

// Uploads dirty static/dynamic surface geometry, 3D rock formations, surface clutter, dynamic voxels, and plumes.
[[nodiscard]] bool uploadPlanetSurfaceFrameResources(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, bool staticUploadRequired, bool dynamicUploadRequired,
    SurfaceGeometryGpuBuffer& staticGeometryBuffer, SurfaceGeometryGpuBuffer& dynamicGeometryBuffer,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedStaticEntries,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries,
    RockFormationRenderer& rockFormationRenderer, SurfaceClutterRenderer& surfaceClutterRenderer,
    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer, VolumetricPlumeRenderer& volumetricPlumeRenderer,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    double radiusMeters, float aspectRatio, const engine::surfaceExplorer::SurfaceRelief* relief,
    core::WorkQueue* workQueue, const PlanetSurfaceDrawOptions& options, std::size_t& uploadedGeometryBytesOut);

// Records the opaque surface + dynamic voxel + sky render pass, volumetric plume pass, and HDR bloom resolve.
[[nodiscard]] bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept;

} // namespace derivean::render::world
