#pragma once

#include "cascade-shadows/schema/CascadeShadowFramePlan.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/PlanGpuTerrainMeshletRings.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletSchemas.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace gpuMeshlets {

// RAII owner for GPU-Driven Band B/C Terrain Meshlets (5,760 meshlets spanning 16 m .. 786 km, ~21 MiB VRAM):
// synthesizes curved vertices, 2:1 outer edge stitching, skirts, bounding spheres, and backface cones strictly on GPU
// from the shared ColumnContextClipmap, performs 2-pass Reversed-Z Hi-Z + Frustum + Backface Cone + Band A Cutout
// compute culling, and emits EXACTLY ONE SDL_DrawGPUIndexedPrimitivesIndirect(..., draw_count=1, first_instance=0)
// per pass into the Unified Visibility Buffer and 4-cascade CascadeShadowRenderer.
class GpuTerrainMeshletRenderer final {
  public:
    GpuTerrainMeshletRenderer() = default;
    ~GpuTerrainMeshletRenderer();
    GpuTerrainMeshletRenderer(const GpuTerrainMeshletRenderer&) = delete;
    GpuTerrainMeshletRenderer& operator=(const GpuTerrainMeshletRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool synthesizeDirtyRings(SDL_GPUCommandBuffer* commandBuffer, glm::dvec2 observerChartMeters,
                                            double planetRadiusMeters,
                                            const sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                            SDL_GPUBuffer* columnContextClipmapBuffer,
                                            const world::SurfaceFrameIdentity& frameIdentity,
                                            std::uint32_t dirtyClipmapRingMask) noexcept;

    [[nodiscard]] bool cullCameraPassOneAndShadows(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const world::CascadeShadowFramePlan& shadowPlan, const glm::vec3& observerChartMeters,
        float bandACutoutRadiusMeters, float nearPlaneMeters, float farPlaneMeters, bool usePreviousFrameHiZ,
        SDL_GPUTexture* hiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
        std::uint32_t hiZMipCount, const glm::mat4& previousHiZViewProjection,
        const glm::vec3& previousHiZEyeProjectedMeters, const std::optional<SDL_Rect>& viewport) noexcept;

    [[nodiscard]] bool cullCameraPassTwoDisoccluded(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
        const glm::vec3& observerChartMeters, float bandACutoutRadiusMeters, float nearPlaneMeters,
        float farPlaneMeters, SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels,
        std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept;

    void drawVisibilityPassOne(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                               const world::PlanetSurfaceUniforms& surfaceUniforms,
                               const glm::vec3& observerChartMeters, float bandACutoutRadiusMeters) const noexcept;

    void drawVisibilityPassTwo(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                               const world::PlanetSurfaceUniforms& surfaceUniforms,
                               const glm::vec3& observerChartMeters, float bandACutoutRadiusMeters) const noexcept;

    void drawShadowCascade(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                           const world::PlanetSurfaceUniforms& cascadeUniforms,
                           std::uint32_t cascadeIndex) const noexcept;

    void attachVisibilityChannelBindings(visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
                                         SDL_GPUBuffer* columnContextClipmapBuffer, SDL_GPUBuffer* stackRecipesBuffer,
                                         SDL_GPUBuffer* stratigraphyRecordsBuffer,
                                         const sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept;

    [[nodiscard]] bool isReadyForCurrentFrame() const noexcept {
        return readyForCurrentFrame_ && meshletVerticesBuffer_ != nullptr && staticIndexBuffer_ != nullptr;
    }

    [[nodiscard]] bool usedTwoPassHiZThisFrame() const noexcept {
        return usedTwoPassHiZThisFrame_;
    }

    [[nodiscard]] SDL_GPUBuffer* staticMeshletIndexBuffer() const noexcept {
        return staticIndexBuffer_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return allocatedGpuBytes_;
    }

    [[nodiscard]] std::uint32_t totalMeshletCount() const noexcept {
        return readyForCurrentFrame_ ? gpuTerrainMeshletTotalCount : 0U;
    }

    [[nodiscard]] std::size_t maximumActiveTriangleCount() const noexcept {
        return readyForCurrentFrame_
                   ? static_cast<std::size_t>(gpuTerrainMeshletTotalCount) * gpuTerrainMeshletSurfaceTriangleCount
                   : 0U;
    }

    [[nodiscard]] std::size_t activeDrawCallCount() const noexcept {
        return readyForCurrentFrame_ ? (usedTwoPassHiZThisFrame_ ? 2U : 1U) : 0U;
    }

    [[nodiscard]] double lastSynthesisEncodeMilliseconds() const noexcept {
        return lastSynthesisEncodeMilliseconds_;
    }

    [[nodiscard]] double lastCullEncodeMilliseconds() const noexcept {
        return lastCullEncodeMilliseconds_;
    }

    [[nodiscard]] double lastDrawEncodeMilliseconds() const noexcept {
        return lastDrawEncodeMilliseconds_;
    }

  private:
    void recordIndexedIndirectDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                   SDL_GPUGraphicsPipeline* pipeline, const world::PlanetSurfaceUniforms& uniforms,
                                   std::uint32_t indirectCommandSlot, const glm::vec3& observerChartMeters,
                                   float bandACutoutRadiusMeters) const noexcept;
    [[nodiscard]] bool ensureStaticResourcesUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUTexture* fallbackHiZTexture_ = nullptr;

    SDL_GPUBuffer* staticIndexBuffer_ = nullptr;
    SDL_GPUBuffer* meshletVerticesBuffer_ = nullptr;
    SDL_GPUBuffer* meshletDescriptorsBuffer_ = nullptr;
    SDL_GPUBuffer* visibleMeshletIndicesBuffer_ = nullptr;
    SDL_GPUBuffer* occludedCandidateBuffer_ = nullptr;
    SDL_GPUBuffer* passTwoDummySinkBuffer_ = nullptr;
    SDL_GPUBuffer* indirectCommandsBuffer_ = nullptr;
    SDL_GPUBuffer* cullCountersBuffer_ = nullptr;
    SDL_GPUTransferBuffer* staticIndexTransferBuffer_ = nullptr;

    SDL_GPUComputePipeline* buildMeshletsPipeline_ = nullptr;
    SDL_GPUComputePipeline* resetIndirectPipeline_ = nullptr;
    SDL_GPUComputePipeline* cullMeshletsPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* visibilityPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* shadowDepthPipeline_ = nullptr;

    std::array<CachedMeshletRingPlacement, gpuTerrainMeshletRingCount> cachedRingPlacements_{};
    world::SurfaceFrameIdentity activeFrameIdentity_{};
    bool staticResourcesInitialized_ = false;
    bool pendingStaticResourcesInit_ = false;
    bool readyForCurrentFrame_ = false;
    bool usedTwoPassHiZThisFrame_ = false;

    std::size_t allocatedGpuBytes_ = 0U;
    double lastSynthesisEncodeMilliseconds_ = 0.0;
    double lastCullEncodeMilliseconds_ = 0.0;
    mutable double lastDrawEncodeMilliseconds_ = 0.0;
};

} // namespace gpuMeshlets
} // namespace derivean::render
