#pragma once

#include "planet-surface/schema/DynamicBoulderArchetypeRange.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace unifiedMemory {
class UnifiedMemoryUploadBatch;
class UnifiedMemoryUploadRing;
} // namespace unifiedMemory

namespace world {

// Single-indirect-draw instanced 3D faceted rock boulder renderer drawing incoming bolide clusters and ballistic ejecta
// into the Unified Visibility Buffer (channel 5) with zero per-archetype CPU draw loops.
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

    void attachVisibilityChannelBindings(
        visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut) const noexcept;

    void drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                        const PlanetSurfaceUniforms& uniforms,
                        SDL_GPUGraphicsPipeline* visibilityPipeline) const noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::uint32_t uploadedInstanceCount() const noexcept {
        return uploadedInstanceCount_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return (storageBuffer_ != nullptr ? static_cast<std::size_t>(capacityBytes_) : 0U) +
               (indirectCommandBuffer_ != nullptr ? sizeof(SDL_GPUIndirectDrawCommand) : 0U) + boulderAtlasGpuBytes_;
    }

  private:
    [[nodiscard]] bool ensureBufferCapacity(std::uint32_t requiredBytes);
    [[nodiscard]] bool ensureBoulderAtlasStaged(unifiedMemory::UnifiedMemoryUploadBatch& uploadBatch);

    SDL_GPUDevice* device_ = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing_ = nullptr;
    SDL_GPUBuffer* storageBuffer_ = nullptr;
    SDL_GPUBuffer* indirectCommandBuffer_ = nullptr;
    SDL_GPUBuffer* boulderVertexBuffer_ = nullptr;
    SDL_GPUBuffer* boulderIndexBuffer_ = nullptr;
    std::array<DynamicBoulderArchetypeRange, dynamicBoulderArchetypeCount> archetypeRanges_{};
    std::uint32_t maximumArchetypeIndexCount_ = 0U;
    std::uint32_t capacityBytes_ = 0U;
    std::uint32_t uploadedInstanceCount_ = 0U;
    std::size_t boulderAtlasGpuBytes_ = 0U;
    bool hasPendingBoulderAtlasUpload_ = false;
};

} // namespace world
} // namespace derivean::render
