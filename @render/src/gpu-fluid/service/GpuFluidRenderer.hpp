#pragma once

#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/fn/AcquireGpuFluidPipelines.hpp"
#include "gpu-fluid/fn/GpuFluidBufferResources.hpp"
#include "gpu-fluid/fn/RecordGpuFluidTranslucentPass.hpp"
#include "gpu-meshlets/schema/CachedMeshletRingPlacement.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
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

namespace gpuFluid {

// RAII owner for 100% GPU-Driven Fluid Meshlets (2,944 meshlets spanning 0.5 m .. 524 km in ~25.5 MiB VRAM):
// synthesizes opaque (molten crust / consolidated sea ice) and translucent (ocean / lakes / rivers / cascade pools)
// fluid geometry directly from ColumnContextClipmap on GPU, culls against frustum and Reversed-Z Hi-Z, and issues
// EXACTLY ONE SDL_DrawGPUIndexedPrimitivesIndirect(..., draw_count=1, first_instance=0) per active fluid pass.
class GpuFluidRenderer final {
  public:
    GpuFluidRenderer() = default;
    ~GpuFluidRenderer();
    GpuFluidRenderer(const GpuFluidRenderer&) = delete;
    GpuFluidRenderer& operator=(const GpuFluidRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool synthesizeDirtyRings(SDL_GPUCommandBuffer* commandBuffer, glm::dvec2 observerChartMeters,
                                            double planetRadiusMeters,
                                            const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                            SDL_GPUBuffer* columnContextClipmapBuffer,
                                            const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
                                            const world::SurfaceFrameIdentity& frameIdentity,
                                            std::uint32_t dirtyClipmapRingMask) noexcept;

    [[nodiscard]] bool cullOpaqueFluid(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
        float farPlaneMeters, bool enablePreviousHiZ = false, SDL_GPUTexture* previousHiZPyramidTexture = nullptr,
        std::uint32_t hiZWidthPixels = 0U, std::uint32_t hiZHeightPixels = 0U, std::uint32_t hiZMipCount = 0U,
        const glm::mat4& previousHiZViewProjection = glm::mat4{1.0f},
        const glm::vec3& previousHiZEyeProjectedMeters = glm::vec3{0.0f}, float guardBandPixels = 6.0f,
        const std::optional<SDL_Rect>& previousViewport = std::nullopt) noexcept;

    [[nodiscard]] bool cullTranslucentFluidAgainstHiZ(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
        float farPlaneMeters, SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels,
        std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept;

    [[nodiscard]] std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> cullStorageBufferWriteBindings() const noexcept {
        return {{
            {.buffer = resources_.visibleFluidIndicesBuffer, .cycle = false},
            {.buffer = resources_.indirectCommandsBuffer, .cycle = false},
            {.buffer = resources_.cullCountersBuffer, .cycle = false},
        }};
    }

    void dispatchCullTranslucentFluidIntoComputePass(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass,
        const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters, float farPlaneMeters,
        SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
        std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept;

    void drawOpaqueVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                              const world::PlanetSurfaceUniforms& surfaceUniforms,
                              SDL_GPUBuffer* staticMeshletIndexBuffer) const noexcept;

    void attachOpaqueVisibilityChannelBindings(visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
                                               SDL_GPUBuffer* staticMeshletIndexBuffer) const noexcept;

    [[nodiscard]] bool drawTranslucentFluidPass(const GpuFluidTranslucentPassInputs& passInputs) noexcept;

    [[nodiscard]] bool hasDrawableOpaqueFluid() const noexcept {
        return readyForCurrentFrame_ && hasOpaqueFluid_;
    }

    [[nodiscard]] bool hasDrawableTranslucentFluid() const noexcept {
        return readyForCurrentFrame_ && hasTranslucentFluid_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedBaseGpuBytes + opaqueSceneCopyState_.allocatedGpuBytes();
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

    [[nodiscard]] SDL_GPUBuffer* cullCountersBuffer() const noexcept {
        return readyForCurrentFrame_ ? resources_.cullCountersBuffer : nullptr;
    }

    [[nodiscard]] SDL_GPUBuffer* indirectCommandsBuffer() const noexcept {
        return readyForCurrentFrame_ ? resources_.indirectCommandsBuffer : nullptr;
    }

    [[nodiscard]] bool usedPreviousFrameHiZForOpaqueThisFrame() const noexcept {
        return usedPreviousFrameHiZForOpaqueThisFrame_;
    }

    [[nodiscard]] bool usedCurrentFrameHiZForTranslucentThisFrame() const noexcept {
        return usedCurrentFrameHiZForTranslucentThisFrame_;
    }

  private:
    [[nodiscard]] bool ensureResourcesAllocated() noexcept;
    [[nodiscard]] bool ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept;
    [[nodiscard]] bool ensureIndirectCommandsReset(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUTextureFormat cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;

    GpuFluidBufferResources resources_{};
    GpuFluidPipelineSet pipelines_{};
    GpuFluidOpaqueSceneCopyState opaqueSceneCopyState_{};
    std::array<gpuMeshlets::CachedMeshletRingPlacement, gpuFluidMeshletRingCount> cachedRingPlacements_{};
    world::SurfaceFrameIdentity activeFrameIdentity_{};

    bool resourcesAllocated_ = false;
    bool fallbacksInitialized_ = false;
    bool pendingFallbacksInitialization_ = false;
    bool readyForCurrentFrame_ = false;
    bool indirectCommandsResetThisFrame_ = false;
    bool opaqueCulledThisFrame_ = false;
    bool translucentCulledThisFrame_ = false;
    bool hasOpaqueFluid_ = false;
    bool hasTranslucentFluid_ = false;
    bool usedPreviousFrameHiZForOpaqueThisFrame_ = false;
    bool usedCurrentFrameHiZForTranslucentThisFrame_ = false;

    double lastSynthesisEncodeMilliseconds_ = 0.0;
    double lastCullEncodeMilliseconds_ = 0.0;
    mutable double lastDrawEncodeMilliseconds_ = 0.0;
};

} // namespace gpuFluid
} // namespace derivean::render
