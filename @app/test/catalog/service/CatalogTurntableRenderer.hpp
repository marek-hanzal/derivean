#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "schema/CatalogShaderCompileOutcome.hpp"
#include "schema/CatalogSpecimenGeologicalUniforms.hpp"
#include "schema/CatalogTurntableFrameUniforms.hpp"
#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::application::catalog {

// RAII 4-stage Band-A-style SDL_GPU turntable renderer:
// 1. One-time 192^3 R16_FLOAT SDF brick bake per specimen switch / hot-reload + #632 ProceduralPbrTextureCache,
// 2. Fast Raymarch + Soft Shadow + 5-tap AO compute (primitives direct OR hardware-trilinear 192^3 Sampler3D),
// 3. Dedicated zero-spill columnar OR general landform hit-pixel analytical resolve (skipped on primitives/sky/plinth),
// 4. Deferred production #632 PBR Cache triplanar shading + DielectricSolidSurfaceRadiance + AgX fragment pass.
class CatalogTurntableRenderer {
  public:
    CatalogTurntableRenderer() = default;
    ~CatalogTurntableRenderer();

    CatalogTurntableRenderer(const CatalogTurntableRenderer&) = delete;
    CatalogTurntableRenderer& operator=(const CatalogTurntableRenderer&) = delete;

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice, std::string& errorMessageOut);
    void shutdown() noexcept;

    [[nodiscard]] bool applyHotReload(const CatalogShaderCompileOutcome& compileOutcome, std::string& errorMessageOut);

    [[nodiscard]] bool recordFrame(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture,
                                   const CatalogTurntableFrameUniforms& frameUniforms,
                                   const CatalogSpecimenGeologicalUniforms& geologicalUniforms,
                                   const render::sparseSdf::GpuColumnStratigraphyRecord& stratigraphyRecord,
                                   SDL_Rect turntableViewportRectangle);

    void finishFrameSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool lastFrameBakedSpecimenVolume() const noexcept {
        return lastFrameBakedSpecimenVolume_;
    }

    [[nodiscard]] bool proceduralPbrCacheReady() const noexcept {
        return proceduralPbrTextureCache_.isInitialized() &&
               proceduralPbrTextureCache_.cacheUniforms().cacheStatusAndCounts.x != 0U;
    }

  private:
    [[nodiscard]] bool ensureVolumeBakeAndResolvePipelines(std::uint32_t volumeMode, std::string& errorMessageOut);
    [[nodiscard]] bool ensureGeometrySampleBufferCapacity(std::uint32_t viewportWidthPixels,
                                                          std::uint32_t viewportHeightPixels);
    [[nodiscard]] bool uploadStratigraphyIfNeeded(SDL_GPUCommandBuffer* commandBuffer,
                                                  const render::sparseSdf::GpuColumnStratigraphyRecord& stratigraphy);
    [[nodiscard]] bool bakeSpecimenVolumeIfNeeded(SDL_GPUCommandBuffer* commandBuffer,
                                                  const CatalogTurntableFrameUniforms& frameUniforms,
                                                  const CatalogSpecimenGeologicalUniforms& geologicalUniforms);

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUTextureFormat colorTargetFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;

    SDL_GPUComputePipeline* bakeVolumePipeline_ = nullptr;
    SDL_GPUComputePipeline* raymarchPipeline_ = nullptr;
    SDL_GPUComputePipeline* resolveLandformPipeline_ = nullptr;
    SDL_GPUComputePipeline* resolveColumnsPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* shadePipeline_ = nullptr;

    SDL_GPUTexture* specimenVolumeTexture_ = nullptr;
    SDL_GPUBuffer* stratigraphyBuffer_ = nullptr;
    SDL_GPUTransferBuffer* stratigraphyTransferBuffer_ = nullptr;
    SDL_GPUBuffer* geometrySampleBuffer_ = nullptr;
    std::uint32_t geometrySampleCapacityPixels_ = 0U;

    render::proceduralPbrCache::ProceduralPbrTextureCache proceduralPbrTextureCache_{};

    std::vector<std::uint8_t> activeVertexBytecode_{};
    std::vector<std::uint8_t> activeBakeVolumeBytecode_{};
    std::vector<std::uint8_t> activeRaymarchBytecode_{};
    std::vector<std::uint8_t> activeResolveLandformBytecode_{};
    std::vector<std::uint8_t> activeResolveColumnsBytecode_{};
    std::vector<std::uint8_t> activeShadeBytecode_{};

    render::sparseSdf::GpuColumnStratigraphyRecord uploadedStratigraphy_{};
    bool stratigraphyUploaded_ = false;
    std::uint32_t bakedSpecimenKind_ = 0xFFFFFFFFU;
    std::uint32_t bakedMaterialOverride_ = 0xFFFFFFFFU;
    bool bakedVolumeValid_ = false;
    bool lastFrameBakedSpecimenVolume_ = false;
};

} // namespace derivean::application::catalog
