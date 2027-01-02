#pragma once

#include "temporal-super-resolution/fn/AcquireTemporalSuperResolutionPipelines.hpp"
#include "temporal-super-resolution/fn/TemporalSuperResolutionGovernor.hpp"
#include "temporal-super-resolution/schema/CommittedTemporalHistoryState.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionFramePlan.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionFrameRequest.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace temporalSuperResolution {

// RAII owner for Temporal Super-Resolution (TSR), Dynamic Resolution Scaling (60-100% with zero per-scale
// texture reallocations), native-resolution RGBA16F ping-pong history, HDR-safe FidelityFX RCAS sharpening,
// and the 10-frame sliding-window 60/120 FPS frame-time governor.
class TemporalSuperResolutionPass final {
  public:
    TemporalSuperResolutionPass() = default;
    ~TemporalSuperResolutionPass();
    TemporalSuperResolutionPass(const TemporalSuperResolutionPass&) = delete;
    TemporalSuperResolutionPass& operator=(const TemporalSuperResolutionPass&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void resetHistory() noexcept;
    void recordObservedGpuFrameMilliseconds(double gpuFrameMilliseconds) noexcept;

    [[nodiscard]] bool prepareFrame(const TemporalSuperResolutionFrameRequest& request,
                                    TemporalSuperResolutionFramePlan& framePlanOut) noexcept;

    [[nodiscard]] bool recordTemporalResolveAndSharpen(SDL_GPUCommandBuffer* commandBuffer,
                                                       const TemporalSuperResolutionFramePlan& framePlan,
                                                       SDL_GPUTexture* currentHardwareDepthTexture,
                                                       SDL_GPUTexture* destinationHdrSceneTexture,
                                                       SDL_GPUTextureFormat destinationHdrSceneFormat) noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return graphicsDevice_ != nullptr && device_ != nullptr && pipelines_.isComplete();
    }

    [[nodiscard]] SDL_GPUTexture* activeNativeHistoryTexture() const noexcept {
        return historyColorTextures_[readBufferIndex_];
    }

    [[nodiscard]] SDL_GPUTexture* internalSceneColorTexture() const noexcept {
        return internalSceneColorTexture_;
    }

    [[nodiscard]] std::uint32_t backingWidthPixels() const noexcept {
        return backingWidthPixels_;
    }

    [[nodiscard]] std::uint32_t backingHeightPixels() const noexcept {
        return backingHeightPixels_;
    }

    [[nodiscard]] std::uint32_t textureAllocationCount() const noexcept {
        return textureAllocationCount_;
    }

    [[nodiscard]] TemporalSuperResolutionTelemetry telemetry() const noexcept;
    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept;

  private:
    void releaseRenderTargets() noexcept;
    [[nodiscard]] bool ensureBackingTextures(std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels,
                                             SDL_GPUTextureFormat internalSceneColorFormat) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    TemporalSuperResolutionPipelineSet pipelines_{};

    SDL_GPUTexture* internalSceneColorTexture_ = nullptr;
    std::array<SDL_GPUTexture*, 2U> motionAndDepthTextures_{nullptr, nullptr};
    std::array<SDL_GPUTexture*, 2U> historyColorTextures_{nullptr, nullptr};
    SDL_GPUTextureFormat internalSceneColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::uint32_t backingWidthPixels_ = 0U;
    std::uint32_t backingHeightPixels_ = 0U;
    std::uint32_t textureAllocationCount_ = 0U;
    std::uint32_t readBufferIndex_ = 0U;
    std::uint32_t jitterFrameCounter_ = 0U;
    std::uint32_t accumulatedFrameCount_ = 0U;

    TemporalSuperResolutionGovernorState governorState_{};
    CommittedTemporalHistoryState committedHistory_{};
    CommittedTemporalHistoryState pendingHistory_{};
    TemporalSuperResolutionTelemetry latestTelemetry_{};
    bool hasPendingCommit_ = false;
    bool historyResetQueued_ = false;
};

} // namespace temporalSuperResolution
} // namespace derivean::render
