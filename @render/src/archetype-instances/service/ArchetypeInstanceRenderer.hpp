#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/schema/ArchetypeInstanceDrawBucket.hpp"
#include "archetype-instances/schema/ArchetypeInstanceGpuRecord.hpp"
#include "archetype-instances/schema/ArchetypeInstanceMeshRange.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityDrawRecord.hpp"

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

namespace archetypeInstances {

// Hardware-instanced GPU renderer for procedural untextured 3D micro-clutter (categories 1U..6U).
// Owns shared static base mesh vertex/index buffers, grow-only per-frame instance storage buffer, shadow depth
// pipeline, and Visibility Buffer Pass A draw submission (at most 1 instanced draw call per active category).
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

    [[nodiscard]] std::uint32_t collectVisibilityDraws(
        std::vector<visibilityBuffer::VisibilityDrawRecord>& drawRecordsInOut,
        visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut) const;

    void drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                        const world::PlanetSurfaceUniforms& surfaceUniforms,
                        SDL_GPUGraphicsPipeline* solidVisibilityPipeline,
                        SDL_GPUGraphicsPipeline* doubleSidedVisibilityPipeline,
                        std::uint32_t firstDrawIdentifier) const noexcept;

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
