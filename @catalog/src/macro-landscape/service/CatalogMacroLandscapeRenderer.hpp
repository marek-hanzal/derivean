#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "macro-landscape/schema/CatalogMacroLandscapeUniforms.hpp"
#include "macro-landscape/schema/CatalogMacroQuadtreeSignature.hpp"
#include "meso-evolution/service/MesoSurfaceEvolutionPipeline.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <string>

namespace derivean::catalog {

// RAII GPU-driven adaptive quadtree macro landscape renderer for the 10x10 km lookdev showcase:
// 1. One-time 2048x2048 MesoSurfaceEvolutionPipeline bake (shared @render layered physical operators + optional
//    analytical seed for Regimes 0..3) and RGBA16F FP32-normal/horizon-occlusion bake,
// 2. 10-pass zero-hole guaranteed GPU adaptive quadtree subdivision & frustum culling -> 1 indirect indexed draw,
// 3. Reverse-Z D32_FLOAT studio sky backdrop + pure-geometry adaptive terrain & standing-water rasterization.
class CatalogMacroLandscapeRenderer {
  public:
    CatalogMacroLandscapeRenderer() = default;
    ~CatalogMacroLandscapeRenderer();

    CatalogMacroLandscapeRenderer(const CatalogMacroLandscapeRenderer&) = delete;
    CatalogMacroLandscapeRenderer& operator=(const CatalogMacroLandscapeRenderer&) = delete;

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice, std::string& errorMessageOut);
    void shutdown() noexcept;

    [[nodiscard]] bool recordFrame(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture,
                                   std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                   const CatalogMacroLandscapeUniforms& macroUniforms, SDL_Rect viewportRectangle);

    void finishFrameSubmission(bool wasSubmitted) noexcept;
    void invalidateQuadtreeCache() noexcept;

    [[nodiscard]] bool lastFrameBakedMacroCache() const noexcept {
        return lastFrameBakedMacroCache_;
    }

    [[nodiscard]] bool lastFrameUpdatedQuadtree() const noexcept {
        return lastFrameUpdatedQuadtree_;
    }

  private:
    [[nodiscard]] bool ensureDepthTargetCapacity(std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels);
    [[nodiscard]] bool uploadStaticIndexBufferIfNeeded(SDL_GPUCommandBuffer* commandBuffer);
    [[nodiscard]] bool bakeMacroCachesIfNeeded(SDL_GPUCommandBuffer* commandBuffer,
                                               const CatalogMacroLandscapeUniforms& macroUniforms);
    [[nodiscard]] bool recordAdaptiveQuadtreePasses(SDL_GPUCommandBuffer* commandBuffer,
                                                    const CatalogMacroLandscapeUniforms& macroUniforms);

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUTextureFormat colorTargetFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;

    terrain::meso_evolution::MesoSurfaceEvolutionPipeline evolutionPipeline_;

    SDL_GPUComputePipeline* bakeHeightfieldPipeline_ = nullptr;
    SDL_GPUComputePipeline* bakeOcclusionPipeline_ = nullptr;
    SDL_GPUComputePipeline* subdivideQuadtreePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* skyBackdropPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* landscapePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* waterSurfacePipeline_ = nullptr;

    SDL_GPUTexture* seedElevationTexture_ = nullptr;
    SDL_GPUTexture* seedMasksTexture_ = nullptr;
    SDL_GPUTexture* normalOcclusionTexture_ = nullptr;
    SDL_GPUTexture* depthTargetTexture_ = nullptr;
    std::uint32_t depthTargetWidthPixels_ = 0U;
    std::uint32_t depthTargetHeightPixels_ = 0U;

    SDL_GPUBuffer* patchIndexBuffer_ = nullptr;
    SDL_GPUTransferBuffer* patchIndexTransferBuffer_ = nullptr;
    SDL_GPUBuffer* quadtreeQueueBufferA_ = nullptr;
    SDL_GPUBuffer* quadtreeQueueBufferB_ = nullptr;
    SDL_GPUBuffer* leafPatchBuffer_ = nullptr;
    SDL_GPUBuffer* quadtreeCountersBuffer_ = nullptr;

    bool patchIndexBufferUploaded_ = false;
    bool macroCachesBaked_ = false;
    bool lastFrameBakedMacroCache_ = false;
    bool lastFrameUpdatedQuadtree_ = false;
    bool quadtreeCacheValid_ = false;
    bool pendingPatchIndexUploadCommit_ = false;
    bool pendingMacroCacheBakeCommit_ = false;
    bool pendingQuadtreeCacheCommit_ = false;
    bool bakedMacroHasWaterSurface_ = false;
    bool pendingBakedMacroHasWaterSurface_ = false;
    float bakedMacroWaterCeilingMeters_ = 0.0f;
    float pendingBakedMacroWaterCeilingMeters_ = 0.0f;
    std::uint32_t bakedMacroReliefRegimeIndex_ = 0xFFFFFFFFU;
    std::uint32_t pendingBakedMacroReliefRegimeIndex_ = 0xFFFFFFFFU;
    std::uint64_t elevationCacheRevision_ = 0U;
    CatalogMacroQuadtreeSignature cachedQuadtreeSignature_{};
    CatalogMacroQuadtreeSignature pendingQuadtreeSignature_{};
};

} // namespace derivean::catalog
