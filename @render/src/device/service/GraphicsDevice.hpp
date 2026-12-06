#pragma once

#include "device/type/ComputePipelineSpecification.hpp"
#include "device/type/ShaderLoadSpecification.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::device {

// RAII owner for the native SDL_GPUDevice, window claim, depth render target, and samplers.
class GraphicsDevice {
public:
    GraphicsDevice() = default;
    ~GraphicsDevice();

    GraphicsDevice(const GraphicsDevice&) = delete;
    GraphicsDevice& operator=(const GraphicsDevice&) = delete;

    bool initialize(SDL_Window* window);
    void shutdown() noexcept;
    void ensureDepthTargetSize(std::uint32_t widthPixels, std::uint32_t heightPixels);

    SDL_GPUShader* createEmbeddedShader(const ShaderLoadSpecification& specification) const;
    SDL_GPUComputePipeline* createEmbeddedComputePipeline(const ComputePipelineSpecification& specification) const;
    SDL_GPUBuffer* createInitializedStorageBuffer(
        SDL_GPUBufferUsageFlags usageFlags,
        const void* initialDataPointer,
        std::uint32_t byteCount
    ) const;
    SDL_GPUTexture* createTextureRgba8(const std::uint8_t* pixelData, std::uint32_t widthPixels, std::uint32_t heightPixels) const;

    SDL_GPUDevice* deviceHandle() const noexcept { return gpuDevice_; }
    SDL_Window* windowHandle() const noexcept { return window_; }
    SDL_GPUTextureFormat swapchainFormat() const noexcept { return swapchainFormat_; }
    SDL_GPUTexture* depthTexture() const noexcept { return depthTexture_; }
    SDL_GPUSampler* linearClampSampler() const noexcept { return linearClampSampler_; }
    std::uint32_t depthWidthPixels() const noexcept { return depthWidthPixels_; }
    std::uint32_t depthHeightPixels() const noexcept { return depthHeightPixels_; }

private:
    SDL_Window* window_ = nullptr;
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    SDL_GPUTexture* depthTexture_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    std::uint32_t depthWidthPixels_ = 0;
    std::uint32_t depthHeightPixels_ = 0;
};

} // namespace derivean::render::device
