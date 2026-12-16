#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::world {

class SpaceSkyTextures {
  public:
    SpaceSkyTextures() = default;
    ~SpaceSkyTextures();
    SpaceSkyTextures(const SpaceSkyTextures&) = delete;
    SpaceSkyTextures& operator=(const SpaceSkyTextures&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void bind(SDL_GPURenderPass* renderPass) const noexcept;

  private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTexture* computedMilkyWay_ = nullptr;
    SDL_GPUTexture* moon_ = nullptr;
    SDL_GPUTexture* corona_ = nullptr;
    SDL_GPUSampler* sampler_ = nullptr;
    SDL_GPUSampler* coronaSampler_ = nullptr;
};

} // namespace derivean::render::world
