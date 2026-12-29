#pragma once

#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/DynamicBoulderArchetypeRange.hpp"
#include "planet-surface/schema/DynamicBoulderInstanceBucket.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class AtmosphereLookupTextures;
class CascadeShadowRenderer;
class ScreenSpaceAmbientOcclusion;
class VolumetricCloudNoiseTextures;

// Instanced 3D dual-contoured faceted rock boulder pass drawing incoming bolide clusters and ballistic ejecta
// directly into the planetary surface reversed-Z depth buffer and HDR radiance target.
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
    void draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands, const PlanetSurfaceUniforms& uniforms,
              const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
              const CascadeShadowShaderUniforms& cascadeShadowUniforms,
              const CascadeShadowRenderer* cascadeShadowRenderer,
              const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
              const VolumetricCloudNoiseTextures* volumetricCloudNoise,
              const AtmosphereLookupTextures* atmosphereLookupTextures, bool useLinearHdrPipeline,
              bool reusePrepassDepth) const noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] std::uint32_t uploadedInstanceCount() const noexcept {
        return uploadedInstanceCount_;
    }

  private:
    [[nodiscard]] bool ensureBufferCapacity(std::uint32_t requiredBytes);
    [[nodiscard]] bool ensureBoulderAtlasUploaded(SDL_GPUCopyPass* copyPass);
    void drawArchetypeBatches(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                              const PlanetSurfaceUniforms& uniforms) const noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrDepthEqualPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrDepthEqualPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrDepthWritePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrDepthWritePipeline_ = nullptr;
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
    bool hasPendingBoulderAtlasUpload_ = false;
};

} // namespace world
} // namespace derivean::render
