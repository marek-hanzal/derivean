#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "filmic-post-process/fn/RecordFilmicPostProcessPasses.hpp"
#include "filmic-post-process/schema/FilmicPostProcessParameters.hpp"
#include "filmic-post-process/schema/FilmicPostProcessUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace filmicPostProcess {

// RAII owner for the canonical linear RGBA16F offscreen HDR scene target, 256-bin GPU luminance histogram +
// asymmetric temporal eye adaptation, 6-mip energy-conserving Dual-Kawase bloom + wide-angle physical veiling glare,
// and pre-baked 32x32x32 log-inset AgX display lookup transform.
class FilmicPostProcess final {
  public:
    FilmicPostProcess() = default;
    ~FilmicPostProcess();

    FilmicPostProcess(const FilmicPostProcess&) = delete;
    FilmicPostProcess& operator=(const FilmicPostProcess&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] SDL_GPUTexture* prepareSceneTarget(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                     SDL_GPUTexture* externalBloomMipZeroTexture = nullptr,
                                                     bool deferOwnedBloomMipZeroAllocation = false);
    [[nodiscard]] bool bindExternalBloomMipZeroTexture(SDL_GPUTexture* externalBloomMipZeroTexture) noexcept;
    void detachExternalBloomMipZeroTexture() noexcept;

    [[nodiscard]] bool applyAndResolve(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* destinationTarget,
                                       SDL_GPUTextureFormat destinationFormat,
                                       const std::optional<SDL_Rect>& viewport = std::nullopt,
                                       const FilmicPostProcessParameters& parameters = {});

    void resetEyeAdaptation() noexcept {
        forceSnapNextFrame_ = true;
    }

    void finishSubmission(bool wasSubmitted) noexcept;

    // Synchronous readback helper reserved for GPU contract verification and diagnostics (never called per-frame).
    [[nodiscard]] bool downloadEyeAdaptationState(EyeAdaptationStateRecord& stateOut) const noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return graphicsDevice_ != nullptr && device_ != nullptr && linearClampSampler_ != nullptr &&
               nearestClampSampler_ != nullptr && histogramBuildPipeline_ != nullptr &&
               eyeAdaptationResolvePipeline_ != nullptr && bakeAgxLookupPipeline_ != nullptr &&
               downsamplePipeline_ != nullptr && upsamplePipeline_ != nullptr && agxDisplayLookupTexture_ != nullptr &&
               blueNoiseDitherTexture_ != nullptr && luminanceHistogramBuffer_ != nullptr &&
               eyeAdaptationStateBuffer_ != nullptr;
    }

    [[nodiscard]] SDL_GPUTexture* hdrSceneTexture() const noexcept {
        return hdrSceneTexture_;
    }

    [[nodiscard]] bool hdrSceneSupportsComputeStorageWrite() const noexcept {
        return hdrSceneSupportsComputeStorageWrite_;
    }

    [[nodiscard]] std::uint32_t hdrSceneWidthPixels() const noexcept {
        return sceneWidthPixels_;
    }

    [[nodiscard]] std::uint32_t hdrSceneHeightPixels() const noexcept {
        return sceneHeightPixels_;
    }

    [[nodiscard]] SDL_GPUTextureFormat hdrSceneFormat() const noexcept {
        return hdrSceneTextureFormat;
    }

    [[nodiscard]] SDL_GPUTexture* bloomMipTexture(std::size_t mipIndex) const noexcept {
        return mipIndex < bloomMips_.size() ? bloomMips_[mipIndex].texture : nullptr;
    }

    [[nodiscard]] std::uint32_t bloomMipWidthPixels(std::size_t mipIndex) const noexcept {
        return mipIndex < bloomMips_.size() ? bloomMips_[mipIndex].widthPixels : 0U;
    }

    [[nodiscard]] std::uint32_t bloomMipHeightPixels(std::size_t mipIndex) const noexcept {
        return mipIndex < bloomMips_.size() ? bloomMips_[mipIndex].heightPixels : 0U;
    }

    [[nodiscard]] SDL_GPUTextureFormat bloomMipFormat() const noexcept {
        return hdrSceneTextureFormat;
    }

    [[nodiscard]] SDL_GPUTexture* agxDisplayLookupTexture() const noexcept {
        return agxDisplayLookupTexture_;
    }

    [[nodiscard]] SDL_GPUBuffer* eyeAdaptationStateBuffer() const noexcept {
        return eyeAdaptationStateBuffer_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        std::size_t totalBytes = 0U;
        if (hdrSceneTexture_ != nullptr) {
            totalBytes += static_cast<std::size_t>(sceneWidthPixels_) * static_cast<std::size_t>(sceneHeightPixels_) *
                          hdrSceneTextureBytesPerTexel;
        }
        for (std::size_t mipIndex = 0U; mipIndex < bloomMips_.size(); ++mipIndex) {
            const detail::BloomMipTarget& mipTarget = bloomMips_[mipIndex];
            if (mipTarget.texture != nullptr && (mipIndex > 0U || ownsBloomMipZeroTexture_)) {
                totalBytes += static_cast<std::size_t>(mipTarget.widthPixels) *
                              static_cast<std::size_t>(mipTarget.heightPixels) * hdrSceneTextureBytesPerTexel;
            }
        }
        if (agxDisplayLookupTexture_ != nullptr) {
            totalBytes += static_cast<std::size_t>(agxDisplayLookupDimension) *
                          static_cast<std::size_t>(agxDisplayLookupDimension) *
                          static_cast<std::size_t>(agxDisplayLookupDimension) * hdrSceneTextureBytesPerTexel;
        }
        if (blueNoiseDitherTexture_ != nullptr) {
            totalBytes += static_cast<std::size_t>(blueNoiseDitherDimension) *
                          static_cast<std::size_t>(blueNoiseDitherDimension) * blueNoiseDitherTextureBytesPerTexel;
        }
        if (luminanceHistogramBuffer_ != nullptr) {
            totalBytes += static_cast<std::size_t>(luminanceHistogramBinCount) * sizeof(std::uint32_t);
        }
        if (eyeAdaptationStateBuffer_ != nullptr) {
            totalBytes += sizeof(EyeAdaptationStateRecord);
        }
        return totalBytes;
    }

  private:
    void releaseRenderTargets() noexcept;
    [[nodiscard]] bool ensurePersistentBuffersInitialized(SDL_GPUCommandBuffer* commands) noexcept;
    [[nodiscard]] bool ensureAgxDisplayLookupBaked(SDL_GPUCommandBuffer* commands, AgxLookPreset lookPreset) noexcept;
    [[nodiscard]] SDL_GPUGraphicsPipeline* acquireCompositePipeline(SDL_GPUTextureFormat destinationFormat);

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUComputePipeline* histogramBuildPipeline_ = nullptr;
    SDL_GPUComputePipeline* eyeAdaptationResolvePipeline_ = nullptr;
    SDL_GPUComputePipeline* bakeAgxLookupPipeline_ = nullptr;
    SDL_GPUComputePipeline* downsamplePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* upsamplePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* cachedCompositePipeline_ = nullptr;
    SDL_GPUTextureFormat cachedCompositeFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTexture* hdrSceneTexture_ = nullptr;
    SDL_GPUTexture* agxDisplayLookupTexture_ = nullptr;
    SDL_GPUTexture* blueNoiseDitherTexture_ = nullptr;
    SDL_GPUBuffer* luminanceHistogramBuffer_ = nullptr;
    SDL_GPUBuffer* eyeAdaptationStateBuffer_ = nullptr;
    SDL_GPUTransferBuffer* initializationTransferBuffer_ = nullptr;
    std::uint32_t sceneWidthPixels_ = 0U;
    std::uint32_t sceneHeightPixels_ = 0U;
    std::uint32_t blueNoiseDitherFrameIndex_ = 0U;
    std::array<detail::BloomMipTarget, dualKawaseBloomMipCount> bloomMips_{};
    bool hdrSceneSupportsComputeStorageWrite_ = false;
    bool ownsBloomMipZeroTexture_ = false;
    bool persistentBuffersInitialized_ = false;
    bool initializedPersistentBuffersThisSubmission_ = false;
    bool forceSnapNextFrame_ = true;
    bool clearedForceSnapThisSubmission_ = false;
    bool bakedAgxLookupThisSubmission_ = false;
    bool appliedCompositeThisSubmission_ = false;
    std::optional<AgxLookPreset> bakedAgxLookPreset_{};
    std::optional<AgxLookPreset> previousBakedAgxLookPreset_{};
};

} // namespace filmicPostProcess
} // namespace derivean::render
