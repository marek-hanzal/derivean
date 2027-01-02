#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainHiZCullingInputs.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainPipelineSet.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainResources.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::adaptiveTerrain {

// Unified single-tree GPU adaptive quadtree terrain renderer (0.5 m .. 524 km, zero rings, zero Band A/B/C cutouts).
class AdaptiveTerrainRenderer {
  public:
    AdaptiveTerrainRenderer() = default;
    ~AdaptiveTerrainRenderer();

    AdaptiveTerrainRenderer(const AdaptiveTerrainRenderer&) = delete;
    AdaptiveTerrainRenderer& operator=(const AdaptiveTerrainRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool prepareAndBuildFrame(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
        const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings,
        const AdaptiveTerrainHiZCullingInputs& hiZCullingInputs, double planetRadiusMeters,
        float verticalFieldOfViewRadians, std::uint32_t viewportHeightPixels, float observerAltitudeMeters) noexcept;

    [[nodiscard]] bool classifyVisibilityRasterQueues(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, bool enableSoftwareRasterizer,
        float maximumTriangleSpanPixelsOverride = 0.0f, float maximumMeshletExtentPixelsOverride = 0.0f) noexcept;

    [[nodiscard]] bool recordSoftwareRasterizeVisibility(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        SDL_GPUBuffer* softwareVisibilityBuffer) noexcept;

    [[nodiscard]] bool classifyAndSoftwareRasterizeVisibility(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        SDL_GPUBuffer* softwareVisibilityBuffer, bool enableSoftwareRasterizer,
        float maximumTriangleSpanPixelsOverride = 0.0f, float maximumMeshletExtentPixelsOverride = 0.0f) noexcept;

    void drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                        const world::PlanetSurfaceUniforms& surfaceUniforms) const noexcept;

    void attachVisibilityChannelBindings(visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
                                         SDL_GPUBuffer* columnContextClipmapBuffer, SDL_GPUBuffer* stackRecipesBuffer,
                                         SDL_GPUBuffer* stratigraphyRecordsBuffer,
                                         const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept;

    [[nodiscard]] bool isReadyForCurrentFrame() const noexcept {
        return readyForCurrentFrame_;
    }

    [[nodiscard]] bool softwareRasterPreparedThisFrame() const noexcept {
        return softwareRasterPreparedThisFrame_;
    }

    [[nodiscard]] SDL_GPUBuffer* activeRasterQueueIndirectCommandsBuffer() const noexcept {
        return readyForCurrentFrame_ ? resources_.frameSlots[activeFrameSlotIndex_].rasterQueueIndirectCommandsBuffer
                                     : nullptr;
    }

    [[nodiscard]] SDL_GPUBuffer* staticPatchIndexBuffer() const noexcept {
        return resources_.staticPatchIndexBuffer;
    }

    [[nodiscard]] SDL_GPUBuffer* activePatchVerticesBuffer() const noexcept {
        return readyForCurrentFrame_ ? resources_.frameSlots[activeFrameSlotIndex_].patchVerticesBuffer : nullptr;
    }

    [[nodiscard]] SDL_GPUBuffer* activePatchQuantizationBoundsBuffer() const noexcept {
        return readyForCurrentFrame_ ? resources_.frameSlots[activeFrameSlotIndex_].patchQuantizationBoundsBuffer
                                     : nullptr;
    }

    [[nodiscard]] SDL_GPUBuffer* activeQuadtreeCountersBuffer() const noexcept {
        return readyForCurrentFrame_ ? resources_.frameSlots[activeFrameSlotIndex_].quadtreeCountersBuffer : nullptr;
    }

    [[nodiscard]] SDL_GPUBuffer* activeLeafPatchNodesBuffer() const noexcept {
        return readyForCurrentFrame_ ? resources_.frameSlots[activeFrameSlotIndex_].leafPatchNodesBuffer : nullptr;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes;
    }

    [[nodiscard]] double lastBuildEncodeMilliseconds() const noexcept {
        return lastBuildEncodeMilliseconds_;
    }

    [[nodiscard]] bool usedPreviousFrameHiZThisFrame() const noexcept {
        return usedPreviousFrameHiZThisFrame_;
    }

  private:
    [[nodiscard]] bool ensureResourcesUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept;
    void releaseBufferResources() noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    AdaptiveTerrainResources resources_{};
    AdaptiveTerrainPipelineSet pipelines_{};
    std::uint32_t activeFrameSlotIndex_ = 0U;
    bool staticResourcesUploaded_ = false;
    bool pendingStaticUpload_ = false;
    bool readyForCurrentFrame_ = false;
    bool usedPreviousFrameHiZThisFrame_ = false;
    bool softwareRasterPreparedThisFrame_ = false;
    double lastBuildEncodeMilliseconds_ = 0.0;
};

} // namespace derivean::render::adaptiveTerrain
