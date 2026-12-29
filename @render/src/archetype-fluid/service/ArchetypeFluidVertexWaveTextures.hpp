#pragma once

#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::archetypeFluid {

// Lightweight RAII owner of the two-scale 64x64 RGBA16F JONSWAP ocean wave field textures (swell and short chop)
// bound to vertex sampler slots 0 and 1 for 3D vertex wave displacement in ArchetypeTranslucentFluid.vert.slang.
class ArchetypeFluidVertexWaveTextures final {
  public:
    ArchetypeFluidVertexWaveTextures() = default;
    ~ArchetypeFluidVertexWaveTextures();
    ArchetypeFluidVertexWaveTextures(const ArchetypeFluidVertexWaveTextures&) = delete;
    ArchetypeFluidVertexWaveTextures& operator=(const ArchetypeFluidVertexWaveTextures&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice) noexcept;
    void release() noexcept;
    [[nodiscard]] bool ensureInitializedAndUpdated(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void bindVertexSamplers(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot = 0U) const noexcept;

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
    SDL_GPUTexture* swellFieldTexture_ = nullptr;
    SDL_GPUTexture* chopFieldTexture_ = nullptr;
    SDL_GPUTransferBuffer* stagingTransferBuffer_ = nullptr;
    SDL_GPUSampler* waveFieldSampler_ = nullptr;
    UploadedWaveFieldKey uploadedKey_{};
    bool hasUploadedState_ = false;
    bool hasPendingUpload_ = false;
};

} // namespace derivean::render::archetypeFluid
