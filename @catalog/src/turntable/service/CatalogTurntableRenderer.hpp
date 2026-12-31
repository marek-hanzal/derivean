#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "prismatic-meshlets/fn/PrismaticColumnMeshletBufferResources.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "shader-reload/schema/CatalogShaderCompileOutcome.hpp"
#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"
#include "specimen/schema/CatalogSpecimenGeologicalUniforms.hpp"
#include "turntable/fn/CatalogPrismaticColumnPasses.hpp"
#include "turntable/schema/CatalogTurntableFrameUniforms.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::catalog {

// RAII hybrid Band-A-style SDL_GPU turntable renderer:
// 1. One-time 192^3 R16_FLOAT SDF brick bake + ProceduralPbrTextureCache (+ GPU prismatic column meshlet build),
// 2. Fast Raymarch + Soft Shadow + 5-tap AO compute on hardware-trilinear 192^3 Sampler3D (+ hit-pixel primitive snap),
// 3. Hybrid Reverse-Z D32_FLOAT + R32G32_UINT sharp prismatic column meshlet raster + 2048^2 PCF shadow + merge
// resolve,
//    OR general landform analytical resolve (skipped on primitives/sky/plinth),
// 4. ONE unified Deferred production PBR Cache triplanar shading + Clay Mode + AgX fragment pass.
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
    [[nodiscard]] bool ensurePrismaticMeshletResources(SDL_GPUCommandBuffer* commandBuffer, std::uint32_t viewportWidth,
                                                       std::uint32_t viewportHeight);
    [[nodiscard]] bool uploadStratigraphyIfNeeded(SDL_GPUCommandBuffer* commandBuffer,
                                                  const render::sparseSdf::GpuColumnStratigraphyRecord& stratigraphy);
    [[nodiscard]] bool bakeSpecimenVolumeIfNeeded(SDL_GPUCommandBuffer* commandBuffer,
                                                  const CatalogTurntableFrameUniforms& frameUniforms,
                                                  const CatalogSpecimenGeologicalUniforms& geologicalUniforms);

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUTextureFormat colorTargetFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;

    SDL_GPUComputePipeline* bakeVolumePipeline_ = nullptr;
    SDL_GPUComputePipeline* raymarchPipeline_ = nullptr;
    SDL_GPUComputePipeline* resolveLandformPipeline_ = nullptr;
    SDL_GPUComputePipeline* resolveColumnsPipeline_ = nullptr;
    SDL_GPUComputePipeline* buildPrismaticColumnsPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prismaticVisibilityPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prismaticShadowPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* shadePipeline_ = nullptr;

    SDL_GPUTexture* specimenVolumeTexture_ = nullptr;
    SDL_GPUBuffer* stratigraphyBuffer_ = nullptr;
    SDL_GPUTransferBuffer* stratigraphyTransferBuffer_ = nullptr;
    SDL_GPUBuffer* geometrySampleBuffer_ = nullptr;
    std::uint32_t geometrySampleCapacityPixels_ = 0U;

    render::prismaticMeshlets::PrismaticColumnMeshletBufferResources prismaticBuffers_{};
    CatalogPrismaticColumnTargets prismaticTargets_{};
    bool prismaticStaticIndexUploaded_ = false;
    bool pendingPrismaticStaticIndexUpload_ = false;
    bool prismaticColumnsBuilt_ = false;
    std::uint32_t builtPrismaticMaterialKey_ = 0xFFFFFFFFU;

    render::proceduralPbrCache::ProceduralPbrTextureCache proceduralPbrTextureCache_{};

    std::vector<std::uint8_t> activeVertexBytecode_{};
    std::vector<std::uint8_t> activeBakeVolumeBytecode_{};
    std::vector<std::uint8_t> activeRaymarchBytecode_{};
    std::vector<std::uint8_t> activeResolveLandformBytecode_{};
    std::vector<std::uint8_t> activeResolveColumnsBytecode_{};
    std::vector<std::uint8_t> activeShadeBytecode_{};
    std::vector<std::uint8_t> activeBuildPrismaticColumnsBytecode_{};
    std::vector<std::uint8_t> activePrismaticVisibilityVertexBytecode_{};
    std::vector<std::uint8_t> activePrismaticVisibilityFragmentBytecode_{};
    std::vector<std::uint8_t> activePrismaticShadowVertexBytecode_{};
    std::vector<std::uint8_t> activePrismaticDepthOnlyFragmentBytecode_{};

    render::sparseSdf::GpuColumnStratigraphyRecord uploadedStratigraphy_{};
    bool stratigraphyUploaded_ = false;
    std::uint32_t bakedSpecimenKind_ = 0xFFFFFFFFU;
    std::uint32_t bakedMaterialOverride_ = 0xFFFFFFFFU;
    bool bakedVolumeValid_ = false;
    bool lastFrameBakedSpecimenVolume_ = false;
};

} // namespace derivean::catalog
