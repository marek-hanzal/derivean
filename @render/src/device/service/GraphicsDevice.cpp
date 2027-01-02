#include "device/service/GraphicsDevice.hpp"

#include "device/fn/CreateEmbeddedShaders.hpp"
#include "device/fn/UploadDeviceResources.hpp"
#include "resource/fn/TerrainComputePipelineLoading.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <cstdio>

namespace derivean::render::device {

namespace {

inline constexpr engine::stringIdentifier::StringIdentifier terrainComputePipelineNamespaceIdentifier =
    engine::stringIdentifier::makeCompileTimeStringIdentifier("terrain:");

template <typename PipelineType, typename BuilderCallback, typename ReleaserCallback>
[[nodiscard]] PipelineType* acquireCachedDevicePipeline(
    std::mutex& cacheMutex,
    std::unordered_map<engine::stringIdentifier::StringIdentifier, PipelineType*,
                       engine::stringIdentifier::StringIdentifierHash>& cache,
    engine::stringIdentifier::StringIdentifier cacheKey, BuilderCallback&& buildPipeline,
    ReleaserCallback&& releasePipeline) {
    {
        std::scoped_lock lock(cacheMutex);
        const auto existing = cache.find(cacheKey);
        if (existing != cache.end()) {
            return existing->second;
        }
    }

    PipelineType* compiledPipeline = buildPipeline();
    if (compiledPipeline == nullptr) {
        return nullptr;
    }

    std::scoped_lock lock(cacheMutex);
    const auto [iterator, inserted] = cache.emplace(cacheKey, compiledPipeline);
    if (!inserted) {
        releasePipeline(compiledPipeline);
        return iterator->second;
    }
    return compiledPipeline;
}

} // namespace

GraphicsDevice::~GraphicsDevice() {
    shutdown();
}

bool GraphicsDevice::initialize(SDL_Window* window, bool enableGpuValidation) {
    window_ = window;
    gpuValidationEnabled_ = false;
    gpuDevice_ = SDL_CreateGPUDevice(embeddedGpuShaderFormat, enableGpuValidation, nullptr);
    if (gpuDevice_ == nullptr) {
        std::fprintf(stderr, "[render] SDL_CreateGPUDevice failed: %s\n", SDL_GetError());
        return false;
    }
    gpuValidationEnabled_ = enableGpuValidation;

    if (window_ != nullptr) {
        if (!SDL_ClaimWindowForGPUDevice(gpuDevice_, window_)) {
            std::fprintf(stderr, "[render] SDL_ClaimWindowForGPUDevice failed: %s\n", SDL_GetError());
            shutdown();
            return false;
        }
        SDL_SetGPUSwapchainParameters(gpuDevice_, window_, SDL_GPU_SWAPCHAINCOMPOSITION_SDR, SDL_GPU_PRESENTMODE_VSYNC);
        swapchainFormat_ = SDL_GetGPUSwapchainTextureFormat(gpuDevice_, window_);
    }

    SDL_GPUSamplerCreateInfo samplerInformation{};
    samplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.min_lod = 0.0f;
    samplerInformation.max_lod = 16.0f;
    linearClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInformation);
    samplerInformation.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerInformation.mag_filter = SDL_GPU_FILTER_NEAREST;
    nearestClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInformation);
    if (linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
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
        for (const auto& [cacheKey, graphicsPipeline] : graphicsPipelineCache_) {
            if (graphicsPipeline != nullptr) {
                SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, graphicsPipeline);
            }
        }
        graphicsPipelineCache_.clear();
        for (const auto& [cacheKey, computePipeline] : computePipelineCache_) {
            if (computePipeline != nullptr) {
                SDL_ReleaseGPUComputePipeline(gpuDevice_, computePipeline);
            }
        }
        computePipelineCache_.clear();
    }
    if (depthTexture_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, depthTexture_);
        depthTexture_ = nullptr;
    }
    if (linearClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, linearClampSampler_);
        linearClampSampler_ = nullptr;
    }
    if (nearestClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, nearestClampSampler_);
        nearestClampSampler_ = nullptr;
    }
    if (window_ != nullptr) {
        SDL_ReleaseWindowFromGPUDevice(gpuDevice_, window_);
        window_ = nullptr;
    }
    SDL_DestroyGPUDevice(gpuDevice_);
    gpuDevice_ = nullptr;
    depthWidthPixels_ = 0U;
    depthHeightPixels_ = 0U;
    gpuValidationEnabled_ = false;
}

void GraphicsDevice::releaseMismatchedDepth(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept {
    if (depthTexture_ && (widthPixels != depthWidthPixels_ || heightPixels != depthHeightPixels_)) {
        SDL_ReleaseGPUTexture(gpuDevice_, depthTexture_);
        depthTexture_ = nullptr;
        depthWidthPixels_ = 0;
        depthHeightPixels_ = 0;
    }
}

SDL_GPUTexture* GraphicsDevice::prepareDepthTarget(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                   decltype(&SDL_CreateGPUTexture) createTexture) {
    if (gpuDevice_ == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return nullptr;
    }
    if (depthTexture_ != nullptr && depthWidthPixels_ == widthPixels && depthHeightPixels_ == heightPixels) {
        return depthTexture_;
    }
    releaseMismatchedDepth(widthPixels, heightPixels);
    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D;
    textureInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    textureInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInformation.width = widthPixels;
    textureInformation.height = heightPixels;
    textureInformation.layer_count_or_depth = 1U;
    textureInformation.num_levels = 1U;
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;

    depthTexture_ = createTexture(gpuDevice_, &textureInformation);
    if (depthTexture_ != nullptr) {
        depthWidthPixels_ = widthPixels;
        depthHeightPixels_ = heightPixels;
    }
    return depthTexture_;
}

SDL_GPUShader* GraphicsDevice::createEmbeddedShader(const ShaderLoadSpecification& specification) const {
    return createEmbeddedGraphicsShader(gpuDevice_, specification);
}

SDL_GPUComputePipeline* GraphicsDevice::createEmbeddedComputePipeline(
    const terrain::EmbeddedComputePipelineSpecification& specification) const {
    return createEmbeddedGpuComputePipeline(gpuDevice_, specification);
}

SDL_GPUComputePipeline* GraphicsDevice::acquireCachedComputePipeline(
    const terrain::EmbeddedComputePipelineSpecification& specification) const {
    const engine::stringIdentifier::StringIdentifier cacheKey =
        engine::stringIdentifier::registerDebugStringIdentifier(specification.resourcePath);
    return acquireCachedDevicePipeline<SDL_GPUComputePipeline>(
        pipelineCacheMutex_, computePipelineCache_, cacheKey,
        [&] {
            return createEmbeddedGpuComputePipeline(gpuDevice_, specification);
        },
        [&](SDL_GPUComputePipeline* pipeline) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, pipeline);
        });
}

SDL_GPUComputePipeline* GraphicsDevice::acquireCachedTerrainComputePipeline(
    const terrain::EmbeddedComputePipelineSpecification& specification) const {
    const engine::stringIdentifier::StringIdentifier resourceIdentifier =
        engine::stringIdentifier::registerDebugStringIdentifier(specification.resourcePath);
    const engine::stringIdentifier::StringIdentifier cacheKey = engine::stringIdentifier::combineStringIdentifiers(
        terrainComputePipelineNamespaceIdentifier, resourceIdentifier);
    return acquireCachedDevicePipeline<SDL_GPUComputePipeline>(
        pipelineCacheMutex_, computePipelineCache_, cacheKey,
        [&] {
            return terrain::createEmbeddedTerrainComputePipeline(gpuDevice_, specification);
        },
        [&](SDL_GPUComputePipeline* pipeline) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, pipeline);
        });
}

SDL_GPUGraphicsPipeline* GraphicsDevice::acquireCachedGraphicsPipeline(
    engine::stringIdentifier::StringIdentifier cacheIdentifier, SDL_GPUTextureFormat colorFormat,
    const std::function<SDL_GPUGraphicsPipeline*(SDL_GPUDevice*)>& pipelineBuilder) const {
    if (gpuDevice_ == nullptr) {
        return nullptr;
    }
    const engine::stringIdentifier::StringIdentifier cacheKey =
        engine::stringIdentifier::combineStringIdentifierWithInteger(cacheIdentifier,
                                                                     static_cast<std::uint64_t>(colorFormat));
    return acquireCachedDevicePipeline(
        pipelineCacheMutex_, graphicsPipelineCache_, cacheKey,
        [&] {
            return pipelineBuilder(gpuDevice_);
        },
        [&](SDL_GPUGraphicsPipeline* pipeline) {
            SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, pipeline);
        });
}

SDL_GPUGraphicsPipeline* GraphicsDevice::acquireCachedGraphicsPipeline(
    engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier, SDL_GPUTextureFormat colorFormat,
    const std::function<SDL_GPUGraphicsPipeline*(SDL_GPUDevice*)>& pipelineBuilder) const {
    return acquireCachedGraphicsPipeline(engine::stringIdentifier::registerDebugStringIdentifier(cacheIdentifier),
                                         colorFormat, pipelineBuilder);
}

SDL_GPUTexture* GraphicsDevice::createTextureRgba8(const std::uint8_t* pixelData, std::uint32_t widthPixels,
                                                   std::uint32_t heightPixels) const {
    return uploadTextureRgba8(gpuDevice_, pixelData, widthPixels, heightPixels);
}

} // namespace derivean::render::device
