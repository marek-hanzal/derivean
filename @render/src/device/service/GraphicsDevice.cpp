// Cohesive RAII owner for SDL_GPUDevice, swapchain/depth targets, embedded shader/buffer creation, and device-lifetime pipeline caches (397 lines).
#include "device/service/GraphicsDevice.hpp"

#include "resource/fn/EmbeddedResources.hpp"

#include <cstdio>
#include <cstring>
#include <string>

namespace derivean::render::device {

namespace {

#if defined(__APPLE__)
constexpr SDL_GPUShaderFormat embeddedShaderFormat = SDL_GPU_SHADERFORMAT_METALLIB;
#else
constexpr SDL_GPUShaderFormat embeddedShaderFormat = SDL_GPU_SHADERFORMAT_DXIL;
#endif

} // namespace

GraphicsDevice::~GraphicsDevice() {
    shutdown();
}

bool GraphicsDevice::initialize(SDL_Window* window) {
    window_ = window;
    gpuDevice_ = SDL_CreateGPUDevice(embeddedShaderFormat, false, nullptr);
    if (gpuDevice_ == nullptr) {
        std::fprintf(stderr, "[render] SDL_CreateGPUDevice failed: %s\n", SDL_GetError());
        return false;
    }

    if (window_ != nullptr) {
        if (!SDL_ClaimWindowForGPUDevice(gpuDevice_, window_)) {
            std::fprintf(stderr, "[render] SDL_ClaimWindowForGPUDevice failed: %s\n", SDL_GetError());
            shutdown();
            return false;
        }
        SDL_SetGPUSwapchainParameters(
            gpuDevice_,
            window_,
            SDL_GPU_SWAPCHAINCOMPOSITION_SDR,
            SDL_GPU_PRESENTMODE_VSYNC
        );
        swapchainFormat_ = SDL_GetGPUSwapchainTextureFormat(gpuDevice_, window_);
    }

    SDL_GPUSamplerCreateInfo samplerInfo{};
    samplerInfo.min_filter = SDL_GPU_FILTER_LINEAR;
    samplerInfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    samplerInfo.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInfo.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    linearClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInfo);
    if (linearClampSampler_ == nullptr) {
        shutdown();
        return false;
    }

    int pixelWidth = 1280;
    int pixelHeight = 720;
    if (window_ != nullptr) {
        SDL_GetWindowSizeInPixels(window_, &pixelWidth, &pixelHeight);
    }
    if (prepareDepthTarget(
            static_cast<std::uint32_t>(pixelWidth > 0 ? pixelWidth : 1280),
            static_cast<std::uint32_t>(pixelHeight > 0 ? pixelHeight : 720)
        ) == nullptr) {
        shutdown();
        return false;
    }
    return true;
}

void GraphicsDevice::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    {
        std::scoped_lock lock(pipelineCacheMutex_);
        for (const auto& [cacheKey, computePipeline] : computePipelineCache_) {
            if (computePipeline != nullptr) {
                SDL_ReleaseGPUComputePipeline(gpuDevice_, computePipeline);
            }
        }
        computePipelineCache_.clear();
        for (const auto& [cacheKey, graphicsPipeline] : graphicsPipelineCache_) {
            if (graphicsPipeline != nullptr) {
                SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, graphicsPipeline);
            }
        }
        graphicsPipelineCache_.clear();
    }
    if (depthTexture_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, depthTexture_);
        depthTexture_ = nullptr;
    }
    if (linearClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, linearClampSampler_);
        linearClampSampler_ = nullptr;
    }
    if (window_ != nullptr) {
        SDL_ReleaseWindowFromGPUDevice(gpuDevice_, window_);
        window_ = nullptr;
    }
    SDL_DestroyGPUDevice(gpuDevice_);
    gpuDevice_ = nullptr;
    depthWidthPixels_ = 0;
    depthHeightPixels_ = 0;
}

SDL_GPUTexture* GraphicsDevice::prepareDepthTarget(
    std::uint32_t widthPixels,
    std::uint32_t heightPixels,
    decltype(&SDL_CreateGPUTexture) createTexture
) {
    if (gpuDevice_ == nullptr || widthPixels == 0 || heightPixels == 0) {
        return nullptr;
    }
    if (depthTexture_ != nullptr && depthWidthPixels_ == widthPixels && depthHeightPixels_ == heightPixels) {
        return depthTexture_;
    }
    // Drop the mismatched attachment before allocating so a resize can recover under memory pressure.
    SDL_ReleaseGPUTexture(gpuDevice_, depthTexture_);
    depthTexture_ = nullptr;
    depthWidthPixels_ = 0;
    depthHeightPixels_ = 0;

    SDL_GPUTextureCreateInfo textureInfo{};
    textureInfo.type = SDL_GPU_TEXTURETYPE_2D;
    textureInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    textureInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInfo.width = widthPixels;
    textureInfo.height = heightPixels;
    textureInfo.layer_count_or_depth = 1;
    textureInfo.num_levels = 1;
    textureInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    depthTexture_ = createTexture(gpuDevice_, &textureInfo);
    if (depthTexture_ != nullptr) {
        depthWidthPixels_ = widthPixels;
        depthHeightPixels_ = heightPixels;
    }
    return depthTexture_;
}

SDL_GPUShader* GraphicsDevice::createEmbeddedShader(const ShaderLoadSpecification& specification) const {
    const EmbeddedResourceView resourceView = findEmbeddedRenderResource(specification.resourcePath);
    if (resourceView.isEmpty()) {
        std::fprintf(stderr, "[render] Missing embedded shader: %.*s\n",
                     static_cast<int>(specification.resourcePath.size()),
                     specification.resourcePath.data());
        return nullptr;
    }

    SDL_GPUShaderCreateInfo shaderInfo{};
    shaderInfo.code = resourceView.dataPointer;
    shaderInfo.code_size = resourceView.byteCount;
    shaderInfo.stage = specification.shaderStage;
    shaderInfo.num_samplers = specification.samplerCount;
    shaderInfo.num_storage_buffers = specification.storageBufferCount;
    shaderInfo.num_uniform_buffers = specification.uniformBufferCount;
    shaderInfo.entrypoint = (specification.shaderStage == SDL_GPU_SHADERSTAGE_VERTEX) ? "vsMain" : "fsMain";
    shaderInfo.format = embeddedShaderFormat;

    SDL_GPUShader* shaderHandle = SDL_CreateGPUShader(gpuDevice_, &shaderInfo);
    if (shaderHandle == nullptr) {
        std::fprintf(stderr, "[render] SDL_CreateGPUShader failed (%.*s): %s\n",
                     static_cast<int>(specification.resourcePath.size()),
                     specification.resourcePath.data(),
                     SDL_GetError());
    }
    return shaderHandle;
}

SDL_GPUComputePipeline* GraphicsDevice::createEmbeddedComputePipeline(
    const ComputePipelineSpecification& specification
) const {
    const EmbeddedResourceView resourceView = findEmbeddedRenderResource(specification.resourcePath);
    if (resourceView.isEmpty()) {
        std::fprintf(stderr, "[render] Missing embedded compute shader: %.*s\n",
                     static_cast<int>(specification.resourcePath.size()),
                     specification.resourcePath.data());
        return nullptr;
    }

    SDL_GPUComputePipelineCreateInfo pipelineInfo{};
    pipelineInfo.code = resourceView.dataPointer;
    pipelineInfo.code_size = resourceView.byteCount;
    pipelineInfo.entrypoint = "csMain";
    pipelineInfo.format = embeddedShaderFormat;
    pipelineInfo.num_readonly_storage_buffers = specification.readOnlyStorageBufferCount;
    pipelineInfo.num_readwrite_storage_buffers = specification.readWriteStorageBufferCount;
    pipelineInfo.num_uniform_buffers = specification.uniformBufferCount;
    pipelineInfo.num_samplers = specification.samplerCount;
    pipelineInfo.threadcount_x = specification.threadCountX;
    pipelineInfo.threadcount_y = specification.threadCountY;
    pipelineInfo.threadcount_z = specification.threadCountZ;

    SDL_GPUComputePipeline* pipelineHandle = SDL_CreateGPUComputePipeline(gpuDevice_, &pipelineInfo);
    if (pipelineHandle == nullptr) {
        std::fprintf(stderr, "[render] SDL_CreateGPUComputePipeline failed (%.*s): %s\n",
                     static_cast<int>(specification.resourcePath.size()),
                     specification.resourcePath.data(),
                     SDL_GetError());
    }
    return pipelineHandle;
}

SDL_GPUComputePipeline* GraphicsDevice::acquireCachedComputePipeline(
    const ComputePipelineSpecification& specification
) const {
    if (gpuDevice_ == nullptr) {
        return nullptr;
    }
    std::string cacheKey;
    cacheKey.reserve(specification.resourcePath.size() + 48U);
    cacheKey.append(specification.resourcePath);
    cacheKey.push_back('|');
    cacheKey.append(std::to_string(specification.readOnlyStorageBufferCount));
    cacheKey.push_back(',');
    cacheKey.append(std::to_string(specification.readWriteStorageBufferCount));
    cacheKey.push_back(',');
    cacheKey.append(std::to_string(specification.uniformBufferCount));
    cacheKey.push_back(',');
    cacheKey.append(std::to_string(specification.samplerCount));
    cacheKey.push_back('|');
    cacheKey.append(std::to_string(specification.threadCountX));
    cacheKey.push_back('x');
    cacheKey.append(std::to_string(specification.threadCountY));
    cacheKey.push_back('x');
    cacheKey.append(std::to_string(specification.threadCountZ));

    {
        std::scoped_lock lock(pipelineCacheMutex_);
        const auto existing = computePipelineCache_.find(cacheKey);
        if (existing != computePipelineCache_.end()) {
            return existing->second;
        }
    }

    SDL_GPUComputePipeline* compiledPipeline = createEmbeddedComputePipeline(specification);
    if (compiledPipeline == nullptr) {
        return nullptr;
    }
    std::scoped_lock lock(pipelineCacheMutex_);
    const auto [iterator, inserted] = computePipelineCache_.emplace(std::move(cacheKey), compiledPipeline);
    if (!inserted) {
        SDL_ReleaseGPUComputePipeline(gpuDevice_, compiledPipeline);
        return iterator->second;
    }
    return compiledPipeline;
}

SDL_GPUGraphicsPipeline* GraphicsDevice::acquireCachedGraphicsPipeline(
    std::string_view cacheName,
    SDL_GPUTextureFormat colorFormat,
    const std::function<SDL_GPUGraphicsPipeline*(SDL_GPUDevice*)>& pipelineBuilder
) const {
    if (gpuDevice_ == nullptr) {
        return nullptr;
    }
    std::string cacheKey;
    cacheKey.reserve(cacheName.size() + 16U);
    cacheKey.append(cacheName);
    cacheKey.push_back('|');
    cacheKey.append(std::to_string(static_cast<int>(colorFormat)));

    {
        std::scoped_lock lock(pipelineCacheMutex_);
        const auto existing = graphicsPipelineCache_.find(cacheKey);
        if (existing != graphicsPipelineCache_.end()) {
            return existing->second;
        }
    }

    SDL_GPUGraphicsPipeline* compiledPipeline = pipelineBuilder(gpuDevice_);
    if (compiledPipeline == nullptr) {
        return nullptr;
    }
    std::scoped_lock lock(pipelineCacheMutex_);
    const auto [iterator, inserted] = graphicsPipelineCache_.emplace(std::move(cacheKey), compiledPipeline);
    if (!inserted) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, compiledPipeline);
        return iterator->second;
    }
    return compiledPipeline;
}

SDL_GPUBuffer* GraphicsDevice::createInitializedStorageBuffer(
    SDL_GPUBufferUsageFlags usageFlags,
    const void* initialDataPointer,
    std::uint32_t byteCount
) const {
    if (gpuDevice_ == nullptr || byteCount == 0U) {
        return nullptr;
    }
    SDL_GPUBufferCreateInfo bufferInfo{usageFlags, byteCount, 0U};
    SDL_GPUBuffer* gpuBuffer = SDL_CreateGPUBuffer(gpuDevice_, &bufferInfo);
    if (gpuBuffer == nullptr) {
        return nullptr;
    }
    if (initialDataPointer == nullptr) {
        return gpuBuffer;
    }

    SDL_GPUTransferBufferCreateInfo transferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice_, &transferInfo);
    if (stagingBuffer == nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, gpuBuffer);
        return nullptr;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, stagingBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingBuffer);
        SDL_ReleaseGPUBuffer(gpuDevice_, gpuBuffer);
        return nullptr;
    }
    std::memcpy(mappedPointer, initialDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUTransferBufferLocation source{stagingBuffer, 0U};
    SDL_GPUBufferRegion destination{gpuBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingBuffer);
    return gpuBuffer;
}

SDL_GPUTexture* GraphicsDevice::createTextureRgba8(
    const std::uint8_t* pixelData,
    std::uint32_t widthPixels,
    std::uint32_t heightPixels
) const {
    if (gpuDevice_ == nullptr || pixelData == nullptr || widthPixels == 0 || heightPixels == 0) {
        return nullptr;
    }

    SDL_GPUTextureCreateInfo textureInfo{};
    textureInfo.type = SDL_GPU_TEXTURETYPE_2D;
    textureInfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    textureInfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInfo.width = widthPixels;
    textureInfo.height = heightPixels;
    textureInfo.layer_count_or_depth = 1;
    textureInfo.num_levels = 1;
    textureInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* textureHandle = SDL_CreateGPUTexture(gpuDevice_, &textureInfo);
    if (textureHandle == nullptr) {
        return nullptr;
    }

    const std::uint32_t byteCount = widthPixels * heightPixels * 4U;
    SDL_GPUTransferBufferCreateInfo transferInfo{};
    transferInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    transferInfo.size = byteCount;
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice_, &transferInfo);
    if (stagingBuffer == nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, textureHandle);
        return nullptr;
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, stagingBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingBuffer);
        SDL_ReleaseGPUTexture(gpuDevice_, textureHandle);
        return nullptr;
    }
    std::memcpy(mappedPointer, pixelData, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    SDL_GPUCopyPass* copyPass = commandBuffer == nullptr ? nullptr : SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingBuffer);
        SDL_ReleaseGPUTexture(gpuDevice_, textureHandle);
        return nullptr;
    }
    SDL_GPUTextureTransferInfo transferSource{};
    transferSource.transfer_buffer = stagingBuffer;
    transferSource.pixels_per_row = widthPixels;
    transferSource.rows_per_layer = heightPixels;
    SDL_GPUTextureRegion textureRegion{};
    textureRegion.texture = textureHandle;
    textureRegion.w = widthPixels;
    textureRegion.h = heightPixels;
    textureRegion.d = 1;
    SDL_UploadToGPUTexture(copyPass, &transferSource, &textureRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingBuffer);
    if (!submitted) {
        SDL_ReleaseGPUTexture(gpuDevice_, textureHandle);
        return nullptr;
    }
    return textureHandle;
}

} // namespace derivean::render::device
