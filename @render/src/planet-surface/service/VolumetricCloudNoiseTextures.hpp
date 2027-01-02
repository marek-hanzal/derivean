#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Owns the tileable mipmapped 3D Perlin-Worley shape (64^3, 7 mips) and detail (64^3, 7 mips) GPU volume textures
// and linear repeat sampler bound to the 3D surface sky volumetric cloud raymarch pass.
class VolumetricCloudNoiseTextures {
  public:
    VolumetricCloudNoiseTextures() = default;
    ~VolumetricCloudNoiseTextures();
    VolumetricCloudNoiseTextures(const VolumetricCloudNoiseTextures&) = delete;
    VolumetricCloudNoiseTextures& operator=(const VolumetricCloudNoiseTextures&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice, core::WorkQueue* workQueue = nullptr);
    void release() noexcept;
    void bind(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot = 3U) const noexcept;
    void bindCompute(SDL_GPUComputePass* computePass, std::uint32_t firstSlot = 0U) const noexcept;
    void bindComputeShapeOnly(SDL_GPUComputePass* computePass, std::uint32_t slot = 0U) const noexcept;

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return allocatedGpuBytes_;
    }

    [[nodiscard]] SDL_GPUTexture* shapeVolumeTexture() const noexcept {
        return shapeVolume_;
    }

    [[nodiscard]] SDL_GPUTexture* detailVolumeTexture() const noexcept {
        return detailVolume_;
    }

    [[nodiscard]] SDL_GPUSampler* volumeSampler() const noexcept {
        return volumeSampler_;
    }

  private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTexture* shapeVolume_ = nullptr;
    SDL_GPUTexture* detailVolume_ = nullptr;
    SDL_GPUSampler* volumeSampler_ = nullptr;
    std::size_t allocatedGpuBytes_ = 0U;
};

} // namespace derivean::render::world
