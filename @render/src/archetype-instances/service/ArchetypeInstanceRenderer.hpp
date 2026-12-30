#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/schema/ArchetypeInstanceDrawBucket.hpp"
#include "archetype-instances/schema/ArchetypeInstanceMeshRange.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <span>
#include <utility>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace world {
class AtmosphereLookupTextures;
class CascadeShadowRenderer;
class ScreenSpaceAmbientOcclusion;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
} // namespace world

namespace archetypeInstances {

// Optional 1x1 fallback samplers/textures used only when an individual atmospheric/shadow service is absent.
struct ArchetypeInstanceFragmentFallbacks {
    SDL_GPUSampler* linearClampSampler = nullptr;
    SDL_GPUSampler* nearestClampSampler = nullptr;
    SDL_GPUTexture* fallbackTexture2d = nullptr;
    SDL_GPUTexture* fallbackTexture2dArray = nullptr;
    SDL_GPUTexture* fallbackTexture3d = nullptr;
};

// Hardware-instanced GPU renderer for Layer 4 procedural untextured 3D micro-clutter (categories 1U..6U).
// Owns the shared static base mesh vertex/index buffers, grow-only per-frame instance storage buffer, and depth/opaque
// pipelines, issuing at most 1 hardware instanced draw call per category across all active near-field tiles.
class ArchetypeInstanceRenderer final {
  public:
    ArchetypeInstanceRenderer() = default;
    ~ArchetypeInstanceRenderer();
    ArchetypeInstanceRenderer(const ArchetypeInstanceRenderer&) = delete;
    ArchetypeInstanceRenderer& operator=(const ArchetypeInstanceRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool uploadFrameTileInstances(
        SDL_GPUCommandBuffer* commandBuffer, std::span<const CompiledTileArchetypeInstances* const> cameraVisibleTiles,
        std::span<const CompiledTileArchetypeInstances* const> shadowOnlyTiles, glm::vec2 observerChartMeters,
        float observerAltitudeMeters);

    [[nodiscard]] bool uploadCompiledTileInstances(SDL_GPUCommandBuffer* commandBuffer,
                                                   const CompiledTileArchetypeInstances& compiledInstances,
                                                   glm::vec2 observerChartMeters, float observerAltitudeMeters);

    void drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const world::PlanetSurfaceUniforms& passUniforms,
                       world::SurfaceDepthPassMode depthPassMode) const noexcept;

    void drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                    const world::PlanetSurfaceUniforms& surfaceUniforms,
                    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                    const world::SurfaceLightingClipmap* surfaceClipmap,
                    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
                    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
                    const world::CascadeShadowRenderer* cascadeShadowRenderer,
                    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
                    const ArchetypeInstanceFragmentFallbacks& fallbacks, bool useLinearHdrPipeline,
                    bool reusePrepassDepth) const noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool hasCameraSolidInstances() const noexcept {
        return cameraSolidInstanceCount_ > 0U && instanceStorageBuffer_ != nullptr &&
               meshVertexStorageBuffer_ != nullptr && meshIndexBuffer_ != nullptr;
    }

    [[nodiscard]] bool hasShadowCastingInstances() const noexcept {
        return shadowCastingInstanceCount_ > 0U && instanceStorageBuffer_ != nullptr &&
               meshVertexStorageBuffer_ != nullptr && meshIndexBuffer_ != nullptr;
    }

    [[nodiscard]] bool hasCameraAnyInstances() const noexcept {
        return cameraTotalInstanceCount_ > 0U && instanceStorageBuffer_ != nullptr &&
               meshVertexStorageBuffer_ != nullptr && meshIndexBuffer_ != nullptr;
    }

    [[nodiscard]] std::size_t uploadedInstanceCount() const noexcept {
        return uploadedInstanceCount_;
    }

    [[nodiscard]] std::size_t cameraVisibleInstanceCount() const noexcept {
        return cameraTotalInstanceCount_;
    }

    [[nodiscard]] std::size_t shadowCastingInstanceCount() const noexcept {
        return shadowCastingInstanceCount_;
    }

    [[nodiscard]] std::size_t activeDrawCallCount() const noexcept {
        return activeDrawCallCount_;
    }

    [[nodiscard]] std::size_t activeTriangleCount() const noexcept {
        return activeTriangleCount_;
    }

    [[nodiscard]] std::size_t categoryCameraInstanceCount(std::uint16_t categoryCode) const noexcept {
        const std::uint32_t categoryIndex = resolveArchetypeInstanceCategoryIndex(categoryCode);
        return categoryIndex < archetypeInstanceCategoryCount ? buckets_[categoryIndex].cameraInstanceCount : 0U;
    }

    [[nodiscard]] std::size_t lastUploadedBytes() const noexcept {
        return lastUploadedBytes_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return static_cast<std::size_t>(instanceCapacityCount_) * sizeof(ArchetypeInstanceGpuRecord) +
               staticMeshGpuBytes_;
    }

    [[nodiscard]] double lastUploadMilliseconds() const noexcept {
        return lastUploadMilliseconds_;
    }

    [[nodiscard]] double lastDrawEncodeMilliseconds() const noexcept {
        return lastDrawEncodeMilliseconds_;
    }

  private:
    void resetFrameDrawState() noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* solidHdrDepthEqualPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* solidSdrDepthEqualPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* solidHdrDepthWritePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* solidSdrDepthWritePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* doubleSidedHdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* doubleSidedSdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* shadowDepthPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prepassDepthPipeline_ = nullptr;

    SDL_GPUBuffer* meshVertexStorageBuffer_ = nullptr;
    SDL_GPUBuffer* meshIndexBuffer_ = nullptr;
    std::array<ArchetypeInstanceMeshRange, archetypeInstanceCategoryCount> meshCategoryRanges_{};
    std::size_t staticMeshGpuBytes_ = 0U;
    bool hasPendingStaticMeshUpload_ = false;

    SDL_GPUBuffer* instanceStorageBuffer_ = nullptr;
    SDL_GPUTransferBuffer* instanceTransferBuffer_ = nullptr;
    std::uint32_t instanceCapacityCount_ = 0U;

    std::vector<std::pair<const CompiledTileArchetypeInstances*, std::uint64_t>> uploadedCameraTileSignatures_;
    std::vector<std::pair<const CompiledTileArchetypeInstances*, std::uint64_t>> uploadedShadowTileSignatures_;
    bool hasValidGpuInstanceBuffer_ = false;
    bool hasPendingInstanceUpload_ = false;

    std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount> buckets_{};
    glm::vec2 observerChartMeters_{0.0f, 0.0f};
    float observerAltitudeMeters_ = 0.0f;
    std::size_t uploadedInstanceCount_ = 0U;
    std::size_t cameraTotalInstanceCount_ = 0U;
    std::size_t cameraSolidInstanceCount_ = 0U;
    std::size_t shadowCastingInstanceCount_ = 0U;
    std::size_t activeDrawCallCount_ = 0U;
    std::size_t activeTriangleCount_ = 0U;
    std::size_t lastUploadedBytes_ = 0U;
    double lastUploadMilliseconds_ = 0.0;
    mutable double lastDrawEncodeMilliseconds_ = 0.0;
};

} // namespace archetypeInstances
} // namespace derivean::render
