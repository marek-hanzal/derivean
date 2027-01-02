#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"
#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Owns the four-layer GPU clipmap texture arrays, GPU terrain baker (sampling ColumnContextClipmap directly),
// two-pass compute global-illumination baker, and sampler for horizon shadows, world-space AO, and 1-bounce GI.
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
                              const glm::vec4& localMoonDirectionAndIrradiance,
                              SDL_GPUBuffer* columnContextClipmapBuffer,
                              const terrain::sparseSdf::SparseSdfGridUniforms* gridUniforms,
                              std::uint32_t dirtyColumnContextRingMask = 0U, bool hasAnyHighEmissionCells = false,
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

    [[nodiscard]] bool hasBakedLighting() const noexcept {
        return hasBakedLighting_;
    }

    [[nodiscard]] bool hasPendingGpuUpdate() const noexcept {
        return hasPendingGpuUpdate_;
    }

    [[nodiscard]] SDL_GPUTexture* heightEmissionTexture() const noexcept {
        return heightEmissionTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* albedoTexture() const noexcept {
        return albedoTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* heightRadianceTexture() const noexcept {
        return heightRadianceTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* indirectIrradianceTexture() const noexcept {
        return indirectIrradianceTexture_;
    }

    [[nodiscard]] SDL_GPUSampler* sampler() const noexcept {
        return sampler_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const std::size_t arrayTexelCount = static_cast<std::size_t>(surfaceClipmapResolution) *
                                            static_cast<std::size_t>(surfaceClipmapResolution) *
                                            static_cast<std::size_t>(surfaceClipmapRingCount);
        std::size_t totalBytes = 0U;
        if (heightEmissionTexture_ != nullptr) {
            totalBytes += arrayTexelCount * 8ULL;
        }
        if (albedoTexture_ != nullptr) {
            totalBytes += arrayTexelCount * 4ULL;
        }
        if (heightRadianceTexture_ != nullptr) {
            totalBytes += arrayTexelCount * 8ULL;
        }
        if (indirectIrradianceTexture_ != nullptr) {
            totalBytes += arrayTexelCount * 8ULL;
        }
        if (lightingDirectionTexture_ != nullptr) {
            totalBytes += arrayTexelCount * 8ULL;
        }
        return totalBytes;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* terrainBakePipeline_ = nullptr;
    SDL_GPUComputePipeline* outgoingRadiancePipeline_ = nullptr;
    SDL_GPUComputePipeline* indirectLightingPipeline_ = nullptr;
    SDL_GPUTexture* heightEmissionTexture_ = nullptr;
    SDL_GPUTexture* albedoTexture_ = nullptr;
    SDL_GPUTexture* heightRadianceTexture_ = nullptr;
    SDL_GPUTexture* indirectIrradianceTexture_ = nullptr;
    SDL_GPUTexture* lightingDirectionTexture_ = nullptr;
    SDL_GPUSampler* sampler_ = nullptr;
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
