#pragma once

#include "visibility-bitmask-occlusion/constant/VisibilityBitmaskOcclusionConstants.hpp"
#include "visibility-bitmask-occlusion/schema/VisibilityBitmaskOcclusionPassInputs.hpp"
#include "visibility-bitmask-occlusion/schema/VisibilityBitmaskOcclusionTelemetry.hpp"
#include "visibility-bitmask-occlusion/schema/VisibilityBitmaskOcclusionUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace visibilityBitmaskOcclusion {

// RAII owner for EGSR 2023 Visibility Bitmask AO + 1-Bounce Screen-Space Micro-Bounce and its 3x3 bilateral denoise.
// Allocates native-size RGBA16F backing textures once (zero DRS reallocations) and dispatches strictly over the active
// internal viewport stored in VisibilityCameraFrameUniforms::viewportExtentAndReserved.
class VisibilityBitmaskOcclusionRenderer final {
  public:
    VisibilityBitmaskOcclusionRenderer() = default;
    ~VisibilityBitmaskOcclusionRenderer();

    VisibilityBitmaskOcclusionRenderer(const VisibilityBitmaskOcclusionRenderer&) = delete;
    VisibilityBitmaskOcclusionRenderer& operator=(const VisibilityBitmaskOcclusionRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void invalidateHistory() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool ensureResources(std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels,
                                       SDL_GPUTexture* externalRawTexture = nullptr,
                                       SDL_GPUTexture* externalFilteredTexture = nullptr) noexcept;

    [[nodiscard]] bool recordPass(const VisibilityBitmaskOcclusionPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordRawPass(const VisibilityBitmaskOcclusionPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordFilterPass(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept;
    void dispatchFilterIntoComputePass(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass, SDL_GPUBuffer* visibilityDepthBuffer,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept;

    [[nodiscard]] bool recordPassWithUniforms(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer, SDL_GPUBuffer* resolvedSurfaceBuffer,
        SDL_GPUTexture* hierarchicalDepthPyramidTexture, SDL_GPUTexture* previousSceneColorTexture,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const VisibilityBitmaskOcclusionUniforms& occlusionUniforms,
        const VisibilityBitmaskFilterUniforms& filterUniforms) noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && linearClampSampler_ != nullptr && nearestClampSampler_ != nullptr &&
               computeOcclusionPipeline_ != nullptr && filterOcclusionPipeline_ != nullptr &&
               fallbackHierarchicalDepthTexture_ != nullptr && fallbackPreviousSceneColorTexture_ != nullptr;
    }

    [[nodiscard]] SDL_GPUTexture* rawOutputTexture() const noexcept {
        return rawOcclusionAndBounceTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* outputTexture() const noexcept {
        return filteredOcclusionAndBounceTexture_;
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

    [[nodiscard]] VisibilityBitmaskOcclusionTelemetry telemetry() const noexcept {
        return latestTelemetry_;
    }

    void resetFrameInactive() noexcept {
        latestTelemetry_.visibilityBitmaskOcclusionPassMilliseconds = 0.0;
        latestTelemetry_.visibilityBitmaskOcclusionEnabled = false;
        latestTelemetry_.previousSceneColorReprojected = false;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (!ownsBackingTextures_ || rawOcclusionAndBounceTexture_ == nullptr ||
            filteredOcclusionAndBounceTexture_ == nullptr) {
            return 0U;
        }
        const std::size_t halfWidthPixels = (static_cast<std::size_t>(backingWidthPixels_) + 1U) / 2U;
        const std::size_t halfHeightPixels = (static_cast<std::size_t>(backingHeightPixels_) + 1U) / 2U;
        const std::size_t rawBytes = halfWidthPixels * halfHeightPixels * visibilityBitmaskTextureBytesPerTexel;
        const std::size_t fullBytes = static_cast<std::size_t>(backingWidthPixels_) *
                                      static_cast<std::size_t>(backingHeightPixels_) *
                                      visibilityBitmaskTextureBytesPerTexel;
        return rawBytes + fullBytes;
    }

  private:
    void releaseBackingTextures() noexcept;
    [[nodiscard]] bool ensureFallbackTexturesInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUComputePipeline* computeOcclusionPipeline_ = nullptr;
    SDL_GPUComputePipeline* filterOcclusionPipeline_ = nullptr;
    SDL_GPUTexture* rawOcclusionAndBounceTexture_ = nullptr;
    SDL_GPUTexture* filteredOcclusionAndBounceTexture_ = nullptr;
    bool ownsBackingTextures_ = false;
    SDL_GPUTexture* fallbackHierarchicalDepthTexture_ = nullptr;
    SDL_GPUTexture* fallbackPreviousSceneColorTexture_ = nullptr;
    std::uint32_t backingWidthPixels_ = 0U;
    std::uint32_t backingHeightPixels_ = 0U;
    std::uint32_t textureAllocationCount_ = 0U;
    std::uint32_t temporalFrameIndex_ = 0U;
    bool fallbackTexturesInitialized_ = false;
    bool fallbackTexturesPendingInitialization_ = false;
    bool hasPendingHistoryCommit_ = false;
    VisibilityBitmaskPreviousFrameHistory committedHistory_{};
    VisibilityBitmaskPreviousFrameHistory pendingHistory_{};
    VisibilityBitmaskOcclusionTelemetry latestTelemetry_{};
    double stagedRawPassEncodeMilliseconds_ = 0.0;
    bool stagedRawPassReadyForFilter_ = false;
};

} // namespace visibilityBitmaskOcclusion
} // namespace derivean::render
