#pragma once

#include "archetype-fluid/schema/ArchetypeFluidPassUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>

namespace derivean::render::archetypeFluid {

[[nodiscard]] SDL_GPUSampler* createNearestClampFluidSampler(SDL_GPUDevice* device) noexcept;

[[nodiscard]] SDL_GPUTexture* createFluidTexture2d(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                   std::uint32_t heightPixels, SDL_GPUTextureFormat format,
                                                   SDL_GPUTextureUsageFlags usageFlags) noexcept;

[[nodiscard]] SDL_GPUTexture* createFallbackFluidTexture2dArray(SDL_GPUDevice* device,
                                                                SDL_GPUTextureFormat format) noexcept;

[[nodiscard]] SDL_GPUTexture* createFallbackFluidTexture3d(SDL_GPUDevice* device, SDL_GPUTextureFormat format) noexcept;

void releaseFluidTextureIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept;

[[nodiscard]] bool clearSinglePixelFluidFallbackTexture(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* texture,
                                                        float clearValue = 0.0f) noexcept;

[[nodiscard]] bool downsampleOpaqueSceneForTranslucentFluid(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUGraphicsPipeline* downsamplePipeline, SDL_GPUTexture* colorSource,
    SDL_GPUTexture* colorDestination, SDL_GPUTexture* depthSource, SDL_GPUTexture* depthDestination,
    SDL_GPUSampler* linearClampSampler, SDL_GPUSampler* nearestClampSampler) noexcept;

[[nodiscard]] ArchetypeTranslucentFluidPassUniforms buildTranslucentFluidPassUniforms(
    std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, bool hasOpaqueSceneCopies, const SDL_Rect* viewport) noexcept;

void applyFluidPassViewport(SDL_GPURenderPass* renderPass, const SDL_Rect* viewport) noexcept;

} // namespace derivean::render::archetypeFluid
