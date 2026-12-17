#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <chrono>
#include <cstdint>

namespace derivean::application::test {

// Shared RAII offscreen color (+ optional depth) render target and download transfer buffer for GPU contract tests.
class OffscreenGpuReadbackTarget {
  public:
    OffscreenGpuReadbackTarget() = default;
    OffscreenGpuReadbackTarget(const OffscreenGpuReadbackTarget&) = delete;
    OffscreenGpuReadbackTarget& operator=(const OffscreenGpuReadbackTarget&) = delete;

    ~OffscreenGpuReadbackTarget() {
        release();
    }

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice, std::uint32_t widthPixels,
                                  std::uint32_t heightPixels, bool createDepthTexture = false) noexcept {
        release();
        device_ = graphicsDevice.deviceHandle();
        if (device_ == nullptr || widthPixels == 0U || heightPixels == 0U) {
            return false;
        }
        widthPixels_ = widthPixels;
        heightPixels_ = heightPixels;
        const auto colorFormat = graphicsDevice.swapchainFormat();
        blueFirst_ = colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
                     colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB;

        const SDL_GPUTextureCreateInfo colorInformation{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = colorFormat,
            .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
            .width = widthPixels_,
            .height = heightPixels_,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
        };
        const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                                                  widthPixels_ * heightPixels_ * 4U, 0U};
        colorTexture_ = SDL_CreateGPUTexture(device_, &colorInformation);
        downloadBuffer_ = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
        if (createDepthTexture) {
            auto depthInformation = colorInformation;
            depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
            depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
            depthTexture_ = SDL_CreateGPUTexture(device_, &depthInformation);
        }
        if (colorTexture_ == nullptr || downloadBuffer_ == nullptr ||
            (createDepthTexture && depthTexture_ == nullptr)) {
            release();
            return false;
        }
        return true;
    }

    void release() noexcept {
        if (device_ != nullptr) {
            if (colorTexture_ != nullptr) {
                SDL_ReleaseGPUTexture(device_, colorTexture_);
            }
            if (depthTexture_ != nullptr) {
                SDL_ReleaseGPUTexture(device_, depthTexture_);
            }
            if (downloadBuffer_ != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer_);
            }
        }
        device_ = nullptr;
        colorTexture_ = nullptr;
        depthTexture_ = nullptr;
        downloadBuffer_ = nullptr;
        widthPixels_ = 0U;
        heightPixels_ = 0U;
    }

    [[nodiscard]] bool recordDownload(SDL_GPUCommandBuffer* commandBuffer) const noexcept {
        auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (copyPass == nullptr) {
            return false;
        }
        const SDL_GPUTextureRegion source{.texture = colorTexture_, .w = widthPixels_, .h = heightPixels_, .d = 1U};
        const SDL_GPUTextureTransferInfo destination{
            .transfer_buffer = downloadBuffer_,
            .pixels_per_row = widthPixels_,
            .rows_per_layer = heightPixels_,
        };
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        SDL_EndGPUCopyPass(copyPass);
        return true;
    }

    [[nodiscard]] bool submitAndWait(SDL_GPUCommandBuffer* commandBuffer, double* elapsedMillisecondsOut = nullptr,
                                     bool* submittedOut = nullptr) const noexcept {
        const auto started = std::chrono::steady_clock::now();
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        const bool submitted = fence != nullptr;
        if (submittedOut != nullptr) {
            *submittedOut = submitted;
        }
        if (!submitted) {
            return false;
        }
        const bool completed = SDL_WaitForGPUFences(device_, true, &fence, 1U);
        if (elapsedMillisecondsOut != nullptr) {
            *elapsedMillisecondsOut =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        }
        SDL_ReleaseGPUFence(device_, fence);
        return completed;
    }

    [[nodiscard]] const std::uint8_t* downloadAndMapPixels() const noexcept {
        auto* copyCommands = SDL_AcquireGPUCommandBuffer(device_);
        if (copyCommands == nullptr) {
            return nullptr;
        }
        if (!recordDownload(copyCommands)) {
            SDL_CancelGPUCommandBuffer(copyCommands);
            return nullptr;
        }
        if (!submitAndWait(copyCommands)) {
            return nullptr;
        }
        return mapPixels();
    }

    [[nodiscard]] const std::uint8_t* mapPixels() const noexcept {
        return static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device_, downloadBuffer_, false));
    }

    void unmapPixels() const noexcept {
        SDL_UnmapGPUTransferBuffer(device_, downloadBuffer_);
    }

    [[nodiscard]] std::array<int, 3> readRgb(const std::uint8_t* pixels, std::uint32_t column,
                                             std::uint32_t row) const noexcept {
        const auto* pixel = pixels + (row * widthPixels_ + column) * 4U;
        return {pixel[blueFirst_ ? 2 : 0], pixel[1], pixel[blueFirst_ ? 0 : 2]};
    }

    [[nodiscard]] std::array<std::uint8_t, 4> readRgba(const std::uint8_t* pixels, std::uint32_t column,
                                                       std::uint32_t row) const noexcept {
        const auto* pixel = pixels + (row * widthPixels_ + column) * 4U;
        return {pixel[blueFirst_ ? 2 : 0], pixel[1], pixel[blueFirst_ ? 0 : 2], pixel[3]};
    }

    [[nodiscard]] SDL_GPUTexture* colorTexture() const noexcept {
        return colorTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* depthTexture() const noexcept {
        return depthTexture_;
    }

    [[nodiscard]] bool isBlueFirst() const noexcept {
        return blueFirst_;
    }

    [[nodiscard]] std::uint32_t widthPixels() const noexcept {
        return widthPixels_;
    }

    [[nodiscard]] std::uint32_t heightPixels() const noexcept {
        return heightPixels_;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTexture* colorTexture_ = nullptr;
    SDL_GPUTexture* depthTexture_ = nullptr;
    SDL_GPUTransferBuffer* downloadBuffer_ = nullptr;
    std::uint32_t widthPixels_ = 0U;
    std::uint32_t heightPixels_ = 0U;
    bool blueFirst_ = false;
};

} // namespace derivean::application::test
