#pragma once

#include "volumetric-fog/constant/VolumetricFogConstants.hpp"
#include "volumetric-fog/schema/VolumetricFogLocalLight.hpp"
#include "volumetric-fog/schema/VolumetricFogPassInputs.hpp"
#include "volumetric-fog/schema/VolumetricFogTelemetry.hpp"
#include "volumetric-fog/schema/VolumetricFogUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace volumetricFog {

// RAII owner for the Frostbite / Wronski exponential-depth frustum-aligned 3D Froxel Volumetric Fog & God Rays
// pipeline (160x90x64 RGBA16F, 2 ping-pong volumes = 14.06 MiB, 64^3 R8_UNORM STBN = 256 KiB, up to 32 local dynamic
// lights = 2.5 KiB). Lazily allocates all working volumes strictly on atmospheric frames (0 B working VRAM and 0.00 ms
// on airless/vacuum worlds) and supports split AsyncCompute scheduling (Pass 1 Inject -> Wave 6, Pass 2 Integrate ->
// Wave 7, Pass 3 Apply -> Graphics after TranslucentFluidDraw).
class VolumetricFogRenderer final {
  public:
    VolumetricFogRenderer() = default;
    ~VolumetricFogRenderer();
    VolumetricFogRenderer(const VolumetricFogRenderer&) = delete;
    VolumetricFogRenderer& operator=(const VolumetricFogRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void invalidateHistory() noexcept;
    void resetFrameInactive() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool prepareAndRecordInjectPass(const VolumetricFogPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordIntegratePass(SDL_GPUCommandBuffer* commandBuffer) noexcept;
    [[nodiscard]] bool recordApplyPass(const VolumetricFogPassInputs& inputs) noexcept;

    [[nodiscard]] SDL_GPUTexture* integratedVolumeTextureOrFallback() const noexcept {
        if (activeThisFrame_ && volumeTextures_[stagedIntegratedIndex_] != nullptr) {
            return volumeTextures_[stagedIntegratedIndex_];
        }
        return fallbackIdentity3dTexture_;
    }

    [[nodiscard]] const VolumetricFogApplyUniforms& currentApplyUniforms() const noexcept {
        return currentApplyUniforms_;
    }

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return activeThisFrame_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept;
    [[nodiscard]] VolumetricFogTelemetry telemetry() const noexcept;

  private:
    [[nodiscard]] bool ensureBaseFallbackUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept;
    [[nodiscard]] bool ensureActiveResourcesAllocated(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUSampler* nearestRepeatSampler_ = nullptr;

    SDL_GPUComputePipeline* injectPipeline_ = nullptr;
    SDL_GPUComputePipeline* integratePipeline_ = nullptr;

    SDL_GPUTexture* fallbackIdentity3dTexture_ = nullptr;
    SDL_GPUTexture* fallbackZero2dTexture_ = nullptr;
    SDL_GPUTexture* fallbackZero2dArrayTexture_ = nullptr;
    SDL_GPUTexture* fallbackZeroUint3dTexture_ = nullptr;
    SDL_GPUBuffer* fallbackZeroStorageBuffer_ = nullptr;

    std::array<SDL_GPUTexture*, volumetricFogPingPongVolumeCount> volumeTextures_{nullptr, nullptr};
    SDL_GPUTexture* spatiotemporalBlueNoiseTexture_ = nullptr;
    SDL_GPUBuffer* localLightsBuffer_ = nullptr;

    bool baseFallbackUploaded_ = false;
    bool pendingBaseFallbackUpload_ = false;
    bool activeFallbacksUploaded_ = false;
    bool pendingActiveFallbacksUpload_ = false;
    bool activeThisFrame_ = false;
    bool integrateRecordedThisFrame_ = false;
    bool pendingCommitHistory_ = false;
    bool pendingInvalidateHistory_ = false;
    bool lastFrameTemporalReprojected_ = false;

    std::uint32_t committedHistoryIndex_ = 0U;
    std::uint32_t stagedWriteHistoryIndex_ = 1U;
    std::uint32_t stagedIntegratedIndex_ = 0U;
    std::uint32_t rollingFrameIndex_ = 0U;
    std::uint32_t volumeAllocationCount_ = 0U;
    std::uint32_t activeLocalLightCount_ = 0U;

    VolumetricFogTemporalHistoryState committedHistory_{};
    VolumetricFogTemporalHistoryState stagedHistory_{};
    VolumetricFogIntegrateUniforms currentIntegrateUniforms_{};
    VolumetricFogApplyUniforms currentApplyUniforms_{};
    visibilityBuffer::VisibilityCameraFrameUniforms currentCameraFrameUniforms_{};
    double lastEncodeMilliseconds_ = 0.0;
};

} // namespace volumetricFog
} // namespace derivean::render
