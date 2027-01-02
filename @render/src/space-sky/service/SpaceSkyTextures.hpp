#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>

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

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return allocatedGpuBytes_;
    }

  private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTexture* computedMilkyWay_ = nullptr;
    SDL_GPUTexture* moon_ = nullptr;
    SDL_GPUSampler* sampler_ = nullptr;
    std::size_t allocatedGpuBytes_ = 0U;
};

} // namespace derivean::render::world
