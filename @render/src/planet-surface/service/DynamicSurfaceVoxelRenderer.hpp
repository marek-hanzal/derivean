#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <span>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// Instanced 3D dynamic voxel pass drawing incoming 3D bolide voxel clusters and ballistic ejecta voxels
// directly into the planetary surface reversed-Z depth buffer and HDR radiance target (strictly matte + Planck).
class DynamicSurfaceVoxelRenderer {
  public:
    DynamicSurfaceVoxelRenderer() = default;
    ~DynamicSurfaceVoxelRenderer();
    DynamicSurfaceVoxelRenderer(const DynamicSurfaceVoxelRenderer&) = delete;
    DynamicSurfaceVoxelRenderer& operator=(const DynamicSurfaceVoxelRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool uploadInstances(SDL_GPUCommandBuffer* commands,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                       const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
                                       std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> instances);

    void draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands, const PlanetSurfaceUniforms& uniforms,
              bool useLinearHdrPipeline) const noexcept;

    [[nodiscard]] std::uint32_t uploadedInstanceCount() const noexcept {
        return uploadedInstanceCount_;
    }

  private:
    [[nodiscard]] bool ensureBufferCapacity(std::uint32_t requiredBytes);

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrPipeline_ = nullptr;
    SDL_GPUBuffer* storageBuffer_ = nullptr;
    SDL_GPUTransferBuffer* transferBuffer_ = nullptr;
    std::uint32_t capacityBytes_ = 0U;
    std::uint32_t uploadedInstanceCount_ = 0U;
};

} // namespace world
} // namespace derivean::render
