#pragma once

#include "cascade-shadows/schema/CascadeShadowFramePlan.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/fn/AcquireGpuFluidPipelines.hpp"
#include "gpu-fluid/fn/RecordGpuFluidTranslucentPass.hpp"
#include "gpu-fluid/schema/GpuFluidSchemas.hpp"
#include "gpu-meshlets/fn/PlanGpuTerrainMeshletRings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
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
                                            const sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                            SDL_GPUBuffer* columnContextClipmapBuffer,
                                            const sparseSdf::ColumnContextClipmapState& clipmapState,
                                            const world::SurfaceFrameIdentity& frameIdentity,
                                            std::uint32_t dirtyClipmapRingMask) noexcept;

    [[nodiscard]] bool cullOpaqueAndShadowFluid(SDL_GPUCommandBuffer* commandBuffer,
                                                const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                const world::CascadeShadowFramePlan& shadowPlan, float nearPlaneMeters,
                                                float farPlaneMeters) noexcept;

    [[nodiscard]] bool cullTranslucentFluidAgainstHiZ(
        SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
        float farPlaneMeters, SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels,
        std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept;

    void drawOpaqueVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                              const world::PlanetSurfaceUniforms& surfaceUniforms,
                              SDL_GPUBuffer* staticMeshletIndexBuffer) const noexcept;

    void drawOpaqueShadowCascade(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                 const world::PlanetSurfaceUniforms& cascadeUniforms,
                                 SDL_GPUBuffer* staticMeshletIndexBuffer, std::uint32_t cascadeIndex) const noexcept;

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
        return allocatedBaseGpuBytes_ + opaqueSceneCopyState_.allocatedGpuBytes();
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
    [[nodiscard]] bool ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;

    SDL_GPUBuffer* fluidMeshletVerticesBuffer_ = nullptr;
    SDL_GPUBuffer* fluidMeshletDescriptorsBuffer_ = nullptr;
    SDL_GPUBuffer* visibleFluidIndicesBuffer_ = nullptr;
    SDL_GPUBuffer* indirectCommandsBuffer_ = nullptr;
    SDL_GPUBuffer* cullCountersBuffer_ = nullptr;

    SDL_GPUTexture* fallbackColorTexture2d_ = nullptr;
    SDL_GPUTexture* fallbackDepthTexture2d_ = nullptr;
    SDL_GPUTexture* fallbackHiZTexture_ = nullptr;

    GpuFluidPipelineSet pipelines_{};
    GpuFluidOpaqueSceneCopyState opaqueSceneCopyState_{};
    std::array<gpuMeshlets::CachedMeshletRingPlacement, gpuFluidMeshletRingCount> cachedRingPlacements_{};
    world::SurfaceFrameIdentity activeFrameIdentity_{};

    bool fallbacksInitialized_ = false;
    bool pendingFallbacksInit_ = false;
    bool readyForCurrentFrame_ = false;
    bool hasOpaqueFluid_ = false;
    bool hasTranslucentFluid_ = false;

    std::size_t allocatedBaseGpuBytes_ = 0U;
    double lastSynthesisEncodeMilliseconds_ = 0.0;
    double lastCullEncodeMilliseconds_ = 0.0;
    mutable double lastDrawEncodeMilliseconds_ = 0.0;
};

} // namespace gpuFluid
} // namespace derivean::render
