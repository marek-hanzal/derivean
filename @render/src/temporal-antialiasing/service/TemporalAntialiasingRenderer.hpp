#pragma once

#include "temporal-antialiasing/constant/TemporalAntialiasingSettings.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingCameraHistory.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingPreparedFrame.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace temporalAntialiasing {

// RAII GPU service owning the portable Temporal Antialiasing compute pipelines, ping-pong linear HDR history textures,
// reusable half-resolution RG16_FLOAT motion vectors & R8_UNORM disocclusion confidence (shared with #621 SDF GI),
// Halton(2, 3) sub-pixel jitter sequence, and double-precision chart re-anchor camera history.
class TemporalAntialiasingRenderer final {
  public:
    TemporalAntialiasingRenderer() = default;
    ~TemporalAntialiasingRenderer();

    TemporalAntialiasingRenderer(const TemporalAntialiasingRenderer&) = delete;
    TemporalAntialiasingRenderer& operator=(const TemporalAntialiasingRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void invalidateHistory() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] TemporalAntialiasingPreparedFrame prepareFrame(
        const TemporalAntialiasingCameraSnapshot& currentCameraSnapshot, bool enabled) noexcept;

    [[nodiscard]] bool recordOpaqueMotionVectorsPass(
        SDL_GPUCommandBuffer* commandBuffer, const TemporalAntialiasingPreparedFrame& preparedFrame,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        SDL_GPUBuffer* visibilityDepthBuffer, bool hasVisibilityDepth) noexcept;

    [[nodiscard]] bool recordPasses(SDL_GPUCommandBuffer* commandBuffer,
                                    const TemporalAntialiasingPreparedFrame& preparedFrame,
                                    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                    SDL_GPUTexture* currentSceneColorTexture, SDL_GPUBuffer* visibilityDepthBuffer,
                                    bool hasVisibilityDepth, SDL_GPUTexture* postOpaqueDepthTexture = nullptr) noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && generateMotionVectorsPipeline_ != nullptr &&
               resolveTemporalAntialiasingPipeline_ != nullptr && linearClampSampler_ != nullptr &&
               nearestClampSampler_ != nullptr && fallbackVisibilityDepthBuffer_ != nullptr &&
               fallbackPostOpaqueDepthTexture_ != nullptr;
    }

    [[nodiscard]] SDL_GPUTexture* currentResolvedColorTexture() const noexcept {
        return activeResolvedColorTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* motionVectorTexture() const noexcept {
        return resources_.motionVectorTexture;
    }

    [[nodiscard]] SDL_GPUTexture* disocclusionConfidenceTexture() const noexcept {
        return resources_.disocclusionConfidenceTexture;
    }

    [[nodiscard]] SDL_GPUTexture* currentHalfResolutionLinearDepthTexture() const noexcept {
        return activeHalfResolutionLinearDepthTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* previousHalfResolutionLinearDepthTexture() const noexcept {
        return activePreviousHalfResolutionLinearDepthTexture_;
    }

    [[nodiscard]] bool hasPreparedOpaqueMotionVectors() const noexcept {
        return hasPreparedOpaqueMotionVectors_;
    }

    [[nodiscard]] float activeContrastAdaptiveSharpeningStrength() const noexcept {
        return activeContrastAdaptiveSharpeningStrength_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes();
    }

    [[nodiscard]] std::uint32_t committedAccumulatedHistoryFrameCount() const noexcept {
        return committedAccumulatedFrameCount_;
    }

    [[nodiscard]] bool lastPreparedFrameResetHistory() const noexcept {
        return lastPreparedFrameResetHistory_;
    }

    [[nodiscard]] double lastMotionVectorEncodeMilliseconds() const noexcept {
        return lastMotionVectorEncodeMilliseconds_;
    }

    [[nodiscard]] double lastResolveEncodeMilliseconds() const noexcept {
        return lastResolveEncodeMilliseconds_;
    }

    [[nodiscard]] double lastTotalEncodeMilliseconds() const noexcept {
        return lastMotionVectorEncodeMilliseconds_ + lastResolveEncodeMilliseconds_;
    }

    [[nodiscard]] const TemporalAntialiasingResources& resources() const noexcept {
        return resources_;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUComputePipeline* generateMotionVectorsPipeline_ = nullptr;
    SDL_GPUComputePipeline* resolveTemporalAntialiasingPipeline_ = nullptr;
    SDL_GPUBuffer* fallbackVisibilityDepthBuffer_ = nullptr;
    SDL_GPUTexture* fallbackPostOpaqueDepthTexture_ = nullptr;
    bool fallbackPostOpaqueDepthCleared_ = false;
    bool pendingFallbackPostOpaqueDepthCleared_ = false;
    TemporalAntialiasingResources resources_{};

    TemporalAntialiasingCameraSnapshot committedCameraSnapshot_{};
    std::uint32_t committedWriteSlotIndex_ = 0U;
    std::uint32_t committedHaltonPhaseIndex_ = 0U;
    std::uint32_t committedAccumulatedFrameCount_ = 0U;
    std::uint32_t committedFrameSequenceIndex_ = 0U;

    bool hasPendingCommit_ = false;
    TemporalAntialiasingCameraSnapshot pendingCameraSnapshot_{};
    std::uint32_t pendingWriteSlotIndex_ = 0U;
    std::uint32_t pendingHaltonPhaseIndex_ = 0U;
    std::uint32_t pendingAccumulatedFrameCount_ = 0U;
    std::uint32_t pendingFrameSequenceIndex_ = 0U;

    SDL_GPUTexture* activeResolvedColorTexture_ = nullptr;
    SDL_GPUTexture* activeHalfResolutionLinearDepthTexture_ = nullptr;
    SDL_GPUTexture* activePreviousHalfResolutionLinearDepthTexture_ = nullptr;
    bool hasPreparedOpaqueMotionVectors_ = false;
    std::uint32_t preparedOpaqueWriteSlotIndex_ = 0U;
    float activeContrastAdaptiveSharpeningStrength_ = 0.0f;
    bool lastPreparedFrameResetHistory_ = true;
    double lastMotionVectorEncodeMilliseconds_ = 0.0;
    double lastResolveEncodeMilliseconds_ = 0.0;
};

} // namespace temporalAntialiasing
} // namespace derivean::render
