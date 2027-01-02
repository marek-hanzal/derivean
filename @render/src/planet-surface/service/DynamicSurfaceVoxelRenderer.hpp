#pragma once

#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/DynamicBoulderArchetypeRange.hpp"
#include "planet-surface/schema/DynamicBoulderInstanceBucket.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityDrawRecord.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// Instanced 3D dual-contoured faceted rock boulder renderer drawing incoming bolide clusters and ballistic ejecta
// into directional shadow cascades and the Unified Visibility Buffer (channel 5).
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

    void drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                       const PlanetSurfaceUniforms& uniforms, SurfaceDepthPassMode depthPassMode) const noexcept;

    [[nodiscard]] std::uint32_t collectVisibilityDraws(
        std::vector<visibilityBuffer::VisibilityDrawRecord>& drawRecordsInOut,
        visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut) const;

    void drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                        const PlanetSurfaceUniforms& uniforms, SDL_GPUGraphicsPipeline* visibilityPipeline,
                        std::uint32_t firstDrawIdentifier) const noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::uint32_t uploadedInstanceCount() const noexcept {
        return uploadedInstanceCount_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return (storageBuffer_ != nullptr ? static_cast<std::size_t>(capacityBytes_) : 0U) +
               (transferBuffer_ != nullptr ? static_cast<std::size_t>(capacityBytes_) : 0U) + boulderAtlasGpuBytes_;
    }

  private:
    [[nodiscard]] bool ensureBufferCapacity(std::uint32_t requiredBytes);
    [[nodiscard]] bool ensureBoulderAtlasUploaded(SDL_GPUCopyPass* copyPass);
    void drawArchetypeBatches(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                              const PlanetSurfaceUniforms& uniforms) const noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* shadowDepthPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prepassDepthPipeline_ = nullptr;
    SDL_GPUBuffer* storageBuffer_ = nullptr;
    SDL_GPUTransferBuffer* transferBuffer_ = nullptr;
    SDL_GPUBuffer* boulderVertexBuffer_ = nullptr;
    SDL_GPUBuffer* boulderIndexBuffer_ = nullptr;
    std::array<DynamicBoulderArchetypeRange, dynamicBoulderArchetypeCount> archetypeRanges_{};
    std::array<DynamicBoulderInstanceBucket, dynamicBoulderArchetypeCount> archetypeBuckets_{};
    std::uint32_t capacityBytes_ = 0U;
    std::uint32_t uploadedInstanceCount_ = 0U;
    std::size_t boulderAtlasGpuBytes_ = 0U;
    bool hasPendingBoulderAtlasUpload_ = false;
};

} // namespace world
} // namespace derivean::render
