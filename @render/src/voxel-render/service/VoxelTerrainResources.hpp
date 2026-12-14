#pragma once
#include "voxel-render/service/FlightResources.hpp"
#include <memory>

namespace derivean::render {
struct VoxelTerrain;

// Device-owned cache of the last native geometry. The device clears it before destruction.
class VoxelTerrainResources {
  public:
    VoxelTerrainResources() = default;
    ~VoxelTerrainResources();

    VoxelTerrainResources(const VoxelTerrainResources&) = delete;
    VoxelTerrainResources& operator=(const VoxelTerrainResources&) = delete;

    [[nodiscard]] bool update(SDL_GPUDevice* device, const std::shared_ptr<const VoxelTerrain>& terrain);
    void clear() noexcept;

    [[nodiscard]] FlightResources& flight() noexcept {
        return flightResources;
    }

    [[nodiscard]] bool updateNative(SDL_GPUDevice* device, const std::shared_ptr<const VoxelTerrain>& terrain);

    [[nodiscard]] SDL_GPUBuffer* faces() const noexcept {
        return faceBuffer;
    }

    [[nodiscard]] SDL_GPUTextureSamplerBinding materials() const noexcept {
        return {materialTexture, nearestSampler};
    }

  private:
    void clearNative() noexcept;
    FlightResources flightResources;
    SDL_GPUDevice* owner = nullptr;
    SDL_GPUBuffer* faceBuffer = nullptr;
    SDL_GPUTexture* materialTexture = nullptr;
    SDL_GPUSampler* nearestSampler = nullptr;
    std::weak_ptr<const VoxelTerrain> cached;
};
} // namespace derivean::render
