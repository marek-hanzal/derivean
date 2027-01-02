#pragma once

#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace unifiedMemory {
class UnifiedMemoryUploadRing;
}

namespace world {

// Owns the persistent two-scale 64x64 RGBA16F ocean wave field textures (swell and short chop), reusable staging
// transfer buffer, and linear repeat sampler bound to PlanetSurface fragment slots 5 and 6.
class OceanWaveFieldTextures {
  public:
    OceanWaveFieldTextures() = default;
    ~OceanWaveFieldTextures();
    OceanWaveFieldTextures(const OceanWaveFieldTextures&) = delete;
    OceanWaveFieldTextures& operator=(const OceanWaveFieldTextures&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice);
    void release() noexcept;
    [[nodiscard]] bool update(SDL_GPUCommandBuffer* commandBuffer,
                              const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) noexcept;
    [[nodiscard]] bool matchesUploadedSnapshot(
        const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) const noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void bind(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot = 5U) const noexcept;
    void bindVertex(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot = 0U) const noexcept;

    [[nodiscard]] std::uint64_t uploadCount() const noexcept {
        return uploadCount_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        constexpr std::size_t waveTileBytes =
            static_cast<std::size_t>(simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot::gridResolution) *
            static_cast<std::size_t>(simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot::gridResolution) * 8ULL;
        return (swellFieldTexture_ != nullptr ? waveTileBytes : 0U) +
               (chopFieldTexture_ != nullptr ? waveTileBytes : 0U);
    }

  private:
    struct UploadedWaveFieldKey {
        bool active = false;
        std::uint64_t planetSeed = 0U;
        std::uint8_t dominantFaceIndex = 0U;
        std::int64_t quantizedElapsedTime = 0;
        std::int32_t quantizedWaveHeight = 0;
        std::uint64_t quantizedWindHash = 0U;

        [[nodiscard]] bool operator==(const UploadedWaveFieldKey&) const noexcept = default;
    };

    [[nodiscard]] static UploadedWaveFieldKey buildUploadKey(
        const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) noexcept;

    SDL_GPUDevice* gpuDevice_ = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing_ = nullptr;
    SDL_GPUTexture* swellFieldTexture_ = nullptr;
    SDL_GPUTexture* chopFieldTexture_ = nullptr;
    SDL_GPUSampler* waveFieldSampler_ = nullptr;
    UploadedWaveFieldKey uploadedKey_{};
    bool hasUploadedState_ = false;
    bool hasPendingUpload_ = false;
    std::uint64_t uploadCount_ = 0U;
};

} // namespace world
} // namespace derivean::render
