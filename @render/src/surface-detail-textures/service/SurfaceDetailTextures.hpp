#pragma once

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Owns the deterministic 7-layer 512x512 mipmapped geological micro-detail GPU Texture2DArray pair
// (normalHeightCavity + materialDetail with Toksvig variance) and anisotropic trilinear repeat sampler.
class SurfaceDetailTextures {
  public:
    SurfaceDetailTextures() = default;
    ~SurfaceDetailTextures();
    SurfaceDetailTextures(const SurfaceDetailTextures&) = delete;
    SurfaceDetailTextures& operator=(const SurfaceDetailTextures&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice, core::WorkQueue* workQueue = nullptr);
    void bind(SDL_GPURenderPass* renderPass,
              std::uint32_t firstSlot = surfaceDetailDefaultFirstFragmentSlot) const noexcept;
    void release() noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return detailSampler_ != nullptr;
    }

  private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTexture* normalHeightCavityTexture_ = nullptr;
    SDL_GPUTexture* materialDetailTexture_ = nullptr;
    SDL_GPUSampler* detailSampler_ = nullptr;
};

} // namespace derivean::render::world
