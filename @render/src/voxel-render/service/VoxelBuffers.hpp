#pragma once
#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render {
struct VoxelTerrain;

// Own the native face and material resources together for one immutable geometry.
class VoxelBuffers {
  public:
    VoxelBuffers() = default;
    ~VoxelBuffers();

    VoxelBuffers(const VoxelBuffers&) = delete;
    VoxelBuffers& operator=(const VoxelBuffers&) = delete;

    [[nodiscard]] bool update(SDL_GPUDevice* device, const std::shared_ptr<const VoxelTerrain>& terrain,
                              SDL_GPUCopyPass* copies = nullptr);

    [[nodiscard]] bool retains(SDL_GPUDevice* device,
                               const std::shared_ptr<const VoxelTerrain>& terrain) const noexcept {
        return device == owner && terrain && cached.lock() == terrain;
    }

    void clear() noexcept;

    [[nodiscard]] SDL_GPUBuffer* faces() const noexcept {
        return faceBuffer;
    }

    [[nodiscard]] SDL_GPUTextureSamplerBinding materials() const noexcept {
        return {materialTexture, nearestSampler};
    }

  private:
    SDL_GPUDevice* owner = nullptr;
    SDL_GPUBuffer* faceBuffer = nullptr;
    SDL_GPUTexture* materialTexture = nullptr;
    SDL_GPUSampler* nearestSampler = nullptr;
    std::weak_ptr<const VoxelTerrain> cached;
};
} // namespace derivean::render
