#pragma once

#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::archetypeFluid {

// Zero-cost source-compatibility stub: translucent fluid vertex wave displacement binds the shared
// PlanetSurfaceRenderer::oceanWaveFieldTextures_ directly via OceanWaveFieldTextures::bindVertex(),
// eliminating the duplicate 64x64 RGBA16F GPU textures, staging transfer buffer, memcpy, and CopyPass.
class ArchetypeFluidVertexWaveTextures final {
  public:
    ArchetypeFluidVertexWaveTextures() = default;
    ~ArchetypeFluidVertexWaveTextures() = default;
    ArchetypeFluidVertexWaveTextures(const ArchetypeFluidVertexWaveTextures&) = delete;
    ArchetypeFluidVertexWaveTextures& operator=(const ArchetypeFluidVertexWaveTextures&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice) noexcept {
        return gpuDevice != nullptr;
    }

    void release() noexcept {
    }

    [[nodiscard]] bool ensureInitializedAndUpdated(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot& snapshot) noexcept {
        static_cast<void>(snapshot);
        return commandBuffer != nullptr;
    }

    void finishSubmission(bool wasSubmitted) noexcept {
        static_cast<void>(wasSubmitted);
    }

    void bindVertexSamplers(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot = 0U) const noexcept {
        static_cast<void>(renderPass);
        static_cast<void>(firstSlot);
    }
};

} // namespace derivean::render::archetypeFluid
