#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "prismatic-meshlets/fn/AcquirePrismaticColumnMeshletPipelines.hpp"
#include "prismatic-meshlets/fn/PrismaticColumnMeshletBufferResources.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace prismaticMeshlets {

// RAII owner for production Band A procedural 5-7-sided prismatic cooling column meshlets (Unified Visibility Buffer
// Channel 2). Lazily allocates GPU vertex/instance pools ONLY when columnar cooling outcrops are active in the clipmap
// (0 bytes and 0 dispatches on non-columnar worlds).
class PrismaticColumnMeshletRenderer final {
  public:
    PrismaticColumnMeshletRenderer() = default;
    ~PrismaticColumnMeshletRenderer();
    PrismaticColumnMeshletRenderer(const PrismaticColumnMeshletRenderer&) = delete;
    PrismaticColumnMeshletRenderer& operator=(const PrismaticColumnMeshletRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool prepareAndBuildFrame(SDL_GPUCommandBuffer* commandBuffer,
                                            const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                            const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
                                            SDL_GPUBuffer* columnContextClipmapBuffer,
                                            SDL_GPUBuffer* stackRecipesBuffer,
                                            const world::PlanetSurfaceUniforms& surfaceUniforms,
                                            bool bandAActive) noexcept;

    void attachVisibilityChannelBindings(visibilityBuffer::VisibilityChannelBindings& bindingsInOut,
                                         SDL_GPUBuffer* columnContextClipmapBuffer,
                                         const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept;

    void drawVisibility(SDL_GPURenderPass* visibilityRenderPass, SDL_GPUCommandBuffer* commandBuffer,
                        const world::PlanetSurfaceUniforms& surfaceUniforms) const noexcept;

    void drawShadowCascade(SDL_GPURenderPass* shadowRenderPass, SDL_GPUCommandBuffer* commandBuffer,
                           const world::PlanetSurfaceUniforms& passUniforms, std::uint32_t cascadeIndex) const noexcept;

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return activeForCurrentFrame_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return bufferResources_.allocatedGpuBytes;
    }

    [[nodiscard]] double lastBuildEncodeMilliseconds() const noexcept {
        return lastBuildEncodeMilliseconds_;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    PrismaticColumnMeshletPipelineSet pipelines_{};
    terrain::prismaticMeshlets::PrismaticColumnMeshletBufferResources bufferResources_{};
    bool staticIndexBufferUploaded_ = false;
    bool pendingStaticIndexUpload_ = false;
    bool activeForCurrentFrame_ = false;
    double lastBuildEncodeMilliseconds_ = 0.0;
};

} // namespace prismaticMeshlets
} // namespace derivean::render
