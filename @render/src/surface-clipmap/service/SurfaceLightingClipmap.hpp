#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"
#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Owns the four-layer GPU clipmap texture arrays, two-pass compute global-illumination baker, and sampler
// used for long-range horizon shadows, world-space ambient occlusion, and unified 1-bounce diffuse GI.
class SurfaceLightingClipmap {
  public:
    SurfaceLightingClipmap() = default;
    ~SurfaceLightingClipmap();
    SurfaceLightingClipmap(const SurfaceLightingClipmap&) = delete;
    SurfaceLightingClipmap& operator=(const SurfaceLightingClipmap&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool update(SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer,
                              double radiusMeters, const engine::surfaceExplorer::SurfaceRelief* relief,
                              const glm::vec4& localSunDirectionAndIrradiance,
                              const glm::vec4& localMoonDirectionAndIrradiance, core::WorkQueue* workQueue,
                              const glm::vec4& atmosphericShellParameters = {0.0f, 8400.0f, 0.00465f, 0.0f},
                              const AtmosphericOpticalUniforms& atmosphericOptics = {},
                              bool allowStaggeredReanchorReset = false);
    void finishSubmission(bool wasSubmitted) noexcept;

    void bind(SDL_GPURenderPass* renderPass) const noexcept;

    [[nodiscard]] const SurfaceClipmapUniforms& uniforms() const noexcept {
        return uniforms_;
    }

    [[nodiscard]] const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings() const noexcept {
        return rings_;
    }

    [[nodiscard]] double lastUpdateMilliseconds() const noexcept {
        return lastUpdateMilliseconds_;
    }

    [[nodiscard]] std::size_t lastUpdatedTexelCount() const noexcept {
        return lastUpdatedTexelCount_;
    }

    [[nodiscard]] bool hasPendingStaggeredReset() const noexcept {
        return tracking_.staggeredRingResetActive;
    }

  private:
    [[nodiscard]] bool ensureTransferBufferCapacity(std::uint32_t requiredBytes);

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* outgoingRadiancePipeline_ = nullptr;
    SDL_GPUComputePipeline* indirectLightingPipeline_ = nullptr;
    SDL_GPUTexture* heightEmissionTexture_ = nullptr;
    SDL_GPUTexture* albedoTexture_ = nullptr;
    SDL_GPUTexture* heightRadianceTexture_ = nullptr;
    SDL_GPUTexture* indirectIrradianceTexture_ = nullptr;
    SDL_GPUTexture* lightingDirectionTexture_ = nullptr;
    SDL_GPUSampler* sampler_ = nullptr;
    SDL_GPUTransferBuffer* transferBuffer_ = nullptr;
    std::uint32_t transferBufferCapacityBytes_ = 0U;
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> rings_{};
    SurfaceClipmapTrackingState tracking_{};
    SurfaceClipmapUniforms uniforms_{};
    glm::vec4 lastBakedSunDirectionAndIrradiance_{0.0f, 0.0f, 0.0f, -1.0f};
    glm::vec4 lastBakedMoonDirectionAndIrradiance_{0.0f, 0.0f, 0.0f, -1.0f};
    glm::vec4 lastBakedAtmosphericShellParameters_{0.0f, 8400.0f, 0.00465f, 0.0f};
    AtmosphericOpticalUniforms lastBakedAtmosphericOptics_{};
    bool hasBakedLighting_ = false;
    bool hasPendingGpuUpdate_ = false;
    double lastUpdateMilliseconds_ = 0.0;
    std::size_t lastUpdatedTexelCount_ = 0U;
};

} // namespace derivean::render::world
