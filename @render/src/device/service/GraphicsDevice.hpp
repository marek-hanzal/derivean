#pragma once

#include "device/schema/ShaderLoadSpecification.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifierHash.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mutex>
#include <unordered_map>

namespace derivean::render::device {

// RAII owner for the native SDL_GPUDevice, window claim, depth render target, samplers,
// and device-lifetime graphics pipeline cache.
class GraphicsDevice {
  public:
    GraphicsDevice() = default;
    ~GraphicsDevice();

    GraphicsDevice(const GraphicsDevice&) = delete;
    GraphicsDevice& operator=(const GraphicsDevice&) = delete;

    bool initialize(SDL_Window* window, bool enableGpuValidation = false);
    void shutdown() noexcept;
    void releaseMismatchedDepth(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;
    [[nodiscard]] SDL_GPUTexture* prepareDepthTarget(
        std::uint32_t widthPixels, std::uint32_t heightPixels,
        decltype(&SDL_CreateGPUTexture) createTexture = SDL_CreateGPUTexture);

    SDL_GPUShader* createEmbeddedShader(const ShaderLoadSpecification& specification) const;
    SDL_GPUComputePipeline* createEmbeddedComputePipeline(
        const terrain::EmbeddedComputePipelineSpecification& specification) const;
    SDL_GPUComputePipeline* acquireCachedComputePipeline(
        const terrain::EmbeddedComputePipelineSpecification& specification) const;
    SDL_GPUComputePipeline* acquireCachedTerrainComputePipeline(
        const terrain::EmbeddedComputePipelineSpecification& specification) const;

    SDL_GPUGraphicsPipeline* acquireCachedGraphicsPipeline(
        engine::stringIdentifier::StringIdentifier cacheIdentifier, SDL_GPUTextureFormat colorFormat,
        const std::function<SDL_GPUGraphicsPipeline*(SDL_GPUDevice*)>& pipelineBuilder) const;

    SDL_GPUGraphicsPipeline* acquireCachedGraphicsPipeline(
        engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier, SDL_GPUTextureFormat colorFormat,
        const std::function<SDL_GPUGraphicsPipeline*(SDL_GPUDevice*)>& pipelineBuilder) const;

    SDL_GPUTexture* createTextureRgba8(const std::uint8_t* pixelData, std::uint32_t widthPixels,
                                       std::uint32_t heightPixels) const;

    SDL_GPUDevice* deviceHandle() const noexcept {
        return gpuDevice_;
    }

    SDL_Window* windowHandle() const noexcept {
        return window_;
    }

    SDL_GPUTextureFormat swapchainFormat() const noexcept {
        return swapchainFormat_;
    }

    SDL_GPUTexture* depthTexture() const noexcept {
        return depthTexture_;
    }

    SDL_GPUSampler* linearClampSampler() const noexcept {
        return linearClampSampler_;
    }

    SDL_GPUSampler* nearestClampSampler() const noexcept {
        return nearestClampSampler_;
    }

    std::uint32_t depthWidthPixels() const noexcept {
        return depthWidthPixels_;
    }

    std::uint32_t depthHeightPixels() const noexcept {
        return depthHeightPixels_;
    }

    [[nodiscard]] bool gpuValidationEnabled() const noexcept {
        return gpuValidationEnabled_;
    }

    [[nodiscard]] std::size_t depthTargetAllocatedGpuBytes() const noexcept {
        return depthTexture_ != nullptr
                   ? static_cast<std::size_t>(depthWidthPixels_) * static_cast<std::size_t>(depthHeightPixels_) * 4ULL
                   : 0U;
    }

  private:
    SDL_Window* window_ = nullptr;
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    SDL_GPUTexture* depthTexture_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    std::uint32_t depthWidthPixels_ = 0;
    std::uint32_t depthHeightPixels_ = 0;
    bool gpuValidationEnabled_ = false;

    mutable std::mutex pipelineCacheMutex_;
    mutable std::unordered_map<engine::stringIdentifier::StringIdentifier, SDL_GPUGraphicsPipeline*,
                               engine::stringIdentifier::StringIdentifierHash>
        graphicsPipelineCache_;
    mutable std::unordered_map<engine::stringIdentifier::StringIdentifier, SDL_GPUComputePipeline*,
                               engine::stringIdentifier::StringIdentifierHash>
        computePipelineCache_;
};

} // namespace derivean::render::device
