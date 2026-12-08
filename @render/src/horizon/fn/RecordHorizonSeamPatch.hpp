#pragma once

#include "horizon/type/HorizonSeamPatchCache.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <optional>

namespace derivean::render::horizon {

// A supplied copy pass belongs to the caller. With no pass, the probe owns a dedicated cycled upload.
std::optional<std::uint32_t> recordHorizonSeamPatch(
    HorizonSeamPatchCache& cache,
    SDL_GPUDevice* gpuDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUCopyPass* copyPass,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* transferBuffer,
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept;

void resolveHorizonSeamPatchSubmission(
    HorizonSeamPatchCache& cache,
    SDL_GPUCommandBuffer* commandBuffer,
    bool submitted
) noexcept;

} // namespace derivean::render::horizon
