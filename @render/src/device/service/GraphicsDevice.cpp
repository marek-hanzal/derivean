// Cohesive RAII lifecycle, swapchain pacing & HDR color-space negotiation, unified-memory upload ring ownership, and
// thread-safe single-flight pipeline registry for SDL_GPUDevice (509 lines).
#include "device/service/GraphicsDevice.hpp"

#include "device/fn/ApplySwapchainParameterFallback.hpp"
#include "device/fn/CreateEmbeddedShaders.hpp"
#include "device/fn/SwapchainColorSpaceNegotiation.hpp"
#include "device/fn/SwapchainPresentModeNegotiation.hpp"
#include "device/fn/UploadDeviceResources.hpp"
#include "pipeline-cache/fn/PipelineCacheHashing.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "resource/fn/EmbeddedTerrainResources.hpp"
#include "resource/fn/TerrainComputePipelineLoading.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <cstdio>
#include <utility>

namespace derivean::render::device {
namespace {

inline constexpr engine::stringIdentifier::StringIdentifier terrainComputePipelineNamespaceIdentifier =
    engine::stringIdentifier::makeCompileTimeStringIdentifier("terrain:");
inline constexpr engine::stringIdentifier::StringIdentifier renderShaderDigestNamespaceIdentifier =
    engine::stringIdentifier::makeCompileTimeStringIdentifier("render-digest:");
inline constexpr engine::stringIdentifier::StringIdentifier terrainShaderDigestNamespaceIdentifier =
    engine::stringIdentifier::makeCompileTimeStringIdentifier("terrain-digest:");

} // namespace

GraphicsDevice::~GraphicsDevice() {
    shutdown();
}

bool GraphicsDevice::initialize(SDL_Window* window, bool enableGpuValidation,
                                const pipelineCache::BinaryPipelineCacheConfiguration& cacheConfiguration) {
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
        swapchainPresentCapabilities_ = querySwapchainPresentCapabilities(gpuDevice_, window_);
        swapchainColorSpaceCapabilities_ = querySwapchainColorSpaceCapabilities(gpuDevice_, window_);
        displayRefreshMetrics_ = queryWindowDisplayRefreshMetrics(window_);
        displayHdrProperties_ = queryWindowDisplayHdrProperties(window_);
        highDynamicRangePreference_ = HighDynamicRangePreference::Automatic;
        allowHiddenWindowHighDynamicRange_ = false;
        swapchainParametersApplied_ = false;
        const SwapchainPacingConfiguration initialPacing = selectSwapchainPacingConfiguration(
            FramePacingPolicy::AdaptiveDisplayRefresh, swapchainPresentCapabilities_);
        const SwapchainColorSpaceConfiguration initialColorSpace =
            selectSwapchainColorSpaceConfiguration(highDynamicRangePreference_, swapchainColorSpaceCapabilities_,
                                                   displayHdrProperties_, allowHiddenWindowHighDynamicRange_);
        if (!applySwapchainParameters(initialPacing, initialColorSpace)) {
            std::fprintf(stderr, "[render] Initial swapchain negotiation failed: %s\n", SDL_GetError());
            shutdown();
            return false;
        }
    } else {
        swapchainPresentCapabilities_ = querySwapchainPresentCapabilities(gpuDevice_, nullptr);
        swapchainColorSpaceCapabilities_ = querySwapchainColorSpaceCapabilities(gpuDevice_, nullptr);
        displayRefreshMetrics_ = {};
        displayHdrProperties_ = {};
        highDynamicRangePreference_ = HighDynamicRangePreference::Automatic;
        allowHiddenWindowHighDynamicRange_ = false;
        swapchainPacingConfiguration_ = selectSwapchainPacingConfiguration(FramePacingPolicy::AdaptiveDisplayRefresh,
                                                                           swapchainPresentCapabilities_);
        swapchainColorSpaceConfiguration_ = selectSwapchainColorSpaceConfiguration(
            highDynamicRangePreference_, swapchainColorSpaceCapabilities_, displayHdrProperties_, false);
        swapchainFormat_ = swapchainColorSpaceConfiguration_.swapchainTextureFormat;
        swapchainParametersApplied_ = false;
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

    binaryPipelineCache_.initialize(gpuDevice_, embeddedGpuShaderFormat, cacheConfiguration);
    static_cast<void>(unifiedMemoryUploadRing_.initialize(gpuDevice_, window_ != nullptr));
    return true;
}

bool GraphicsDevice::applySwapchainParameters(
    SwapchainPacingConfiguration targetPacingConfiguration,
    SwapchainColorSpaceConfiguration targetColorSpaceConfiguration,
    decltype(&SDL_SetGPUSwapchainParameters) setSwapchainParameters) noexcept {
    if (gpuDevice_ == nullptr) {
        return false;
    }
    if (window_ == nullptr) {
        swapchainPacingConfiguration_ = targetPacingConfiguration;
        swapchainColorSpaceConfiguration_ = targetColorSpaceConfiguration;
        swapchainFormat_ = targetColorSpaceConfiguration.swapchainTextureFormat;
        return true;
    }
    if (setSwapchainParameters == nullptr) {
        setSwapchainParameters = SDL_SetGPUSwapchainParameters;
    }

    const bool compositionOrPresentNeedsUpdate =
        !swapchainParametersApplied_ ||
        swapchainPacingConfiguration_.presentMode != targetPacingConfiguration.presentMode ||
        swapchainColorSpaceConfiguration_.swapchainComposition != targetColorSpaceConfiguration.swapchainComposition;
    if (compositionOrPresentNeedsUpdate) {
        const SwapchainParameterFallbackOutcome fallbackOutcome = applySwapchainParametersWithCapabilityFallback(
            targetColorSpaceConfiguration.swapchainComposition, targetPacingConfiguration.presentMode,
            swapchainColorSpaceCapabilities_, swapchainPresentCapabilities_,
            [this, setSwapchainParameters](SDL_GPUSwapchainComposition candidateComposition,
                                           SDL_GPUPresentMode candidatePresentMode) noexcept {
                return setSwapchainParameters(gpuDevice_, window_, candidateComposition, candidatePresentMode);
            });
        if (!fallbackOutcome.configured) {
            return false;
        }
        targetPacingConfiguration.presentMode = fallbackOutcome.appliedPresentMode;
        targetPacingConfiguration.tearFree = (fallbackOutcome.appliedPresentMode != SDL_GPU_PRESENTMODE_IMMEDIATE);
        targetColorSpaceConfiguration.swapchainComposition = fallbackOutcome.appliedComposition;
        swapchainFormat_ = SDL_GetGPUSwapchainTextureFormat(gpuDevice_, window_);
        displayHdrProperties_ = queryWindowDisplayHdrProperties(window_);
    }

    const bool framesInFlightNeedsUpdate =
        !swapchainParametersApplied_ ||
        swapchainPacingConfiguration_.allowedFramesInFlight != targetPacingConfiguration.allowedFramesInFlight;
    if (framesInFlightNeedsUpdate &&
        !SDL_SetGPUAllowedFramesInFlight(gpuDevice_, targetPacingConfiguration.allowedFramesInFlight)) {
        return false;
    }

    targetColorSpaceConfiguration.swapchainTextureFormat = swapchainFormat_;
    targetColorSpaceConfiguration.activeOutputMode =
        resolveActiveDisplayOutputMode(targetColorSpaceConfiguration.swapchainComposition, swapchainFormat_);
    targetColorSpaceConfiguration.displayHdrCapable = displayPropertiesIndicateHdrCapability(displayHdrProperties_);
    const bool hdrActive = (targetColorSpaceConfiguration.activeOutputMode != DisplayOutputMode::StandardDynamicRange);
    resolveDisplayLuminanceBounds(displayHdrProperties_, swapchainColorSpaceCapabilities_.isMetalBackend, hdrActive,
                                  targetColorSpaceConfiguration.sdrPaperWhiteNits,
                                  targetColorSpaceConfiguration.displayPeakLuminanceNits,
                                  targetColorSpaceConfiguration.displayHdrHeadroom);

    swapchainPacingConfiguration_ = targetPacingConfiguration;
    swapchainColorSpaceConfiguration_ = targetColorSpaceConfiguration;
    swapchainParametersApplied_ = true;
    return true;
}

bool GraphicsDevice::configureSwapchainPacing(
    FramePacingPolicy policy, decltype(&SDL_SetGPUSwapchainParameters) setSwapchainParameters) noexcept {
    if (gpuDevice_ == nullptr) {
        return false;
    }
    const SwapchainPacingConfiguration targetPacing =
        selectSwapchainPacingConfiguration(policy, swapchainPresentCapabilities_);
    if (window_ != nullptr && swapchainParametersApplied_ &&
        swapchainPacingConfiguration_.presentMode == targetPacing.presentMode &&
        swapchainPacingConfiguration_.allowedFramesInFlight == targetPacing.allowedFramesInFlight) {
        swapchainPacingConfiguration_.policy = policy;
        return true;
    }
    return applySwapchainParameters(targetPacing, swapchainColorSpaceConfiguration_, setSwapchainParameters);
}

bool GraphicsDevice::configureSwapchainColorSpace(
    HighDynamicRangePreference preference, bool allowHiddenWindowHighDynamicRange,
    decltype(&SDL_SetGPUSwapchainParameters) setSwapchainParameters) noexcept {
    if (gpuDevice_ == nullptr) {
        return false;
    }
    highDynamicRangePreference_ = preference;
    allowHiddenWindowHighDynamicRange_ = allowHiddenWindowHighDynamicRange;
    if (window_ != nullptr) {
        displayHdrProperties_ = queryWindowDisplayHdrProperties(window_);
    }
    const SwapchainColorSpaceConfiguration targetColorSpace =
        selectSwapchainColorSpaceConfiguration(highDynamicRangePreference_, swapchainColorSpaceCapabilities_,
                                               displayHdrProperties_, allowHiddenWindowHighDynamicRange_);
    return applySwapchainParameters(swapchainPacingConfiguration_, targetColorSpace, setSwapchainParameters);
}

DisplayRefreshMetrics GraphicsDevice::refreshDisplayMetrics() noexcept {
    if (gpuDevice_ != nullptr) {
        swapchainPresentCapabilities_ = querySwapchainPresentCapabilities(gpuDevice_, window_);
    }
    displayRefreshMetrics_ = queryWindowDisplayRefreshMetrics(window_);
    return displayRefreshMetrics_;
}

SwapchainColorSpaceConfiguration GraphicsDevice::refreshDisplayColorSpace() noexcept {
    if (gpuDevice_ == nullptr) {
        return swapchainColorSpaceConfiguration_;
    }
    swapchainPresentCapabilities_ = querySwapchainPresentCapabilities(gpuDevice_, window_);
    swapchainColorSpaceCapabilities_ = querySwapchainColorSpaceCapabilities(gpuDevice_, window_);
    displayHdrProperties_ = queryWindowDisplayHdrProperties(window_);
    static_cast<void>(configureSwapchainColorSpace(highDynamicRangePreference_, allowHiddenWindowHighDynamicRange_));
    return swapchainColorSpaceConfiguration_;
}

void GraphicsDevice::registerPreShutdownHook(void (*preShutdownCallback)(void*) noexcept,
                                             void* preShutdownContext) const noexcept {
    const std::scoped_lock lock(preShutdownHookMutex_);
    preShutdownCallback_ = preShutdownCallback;
    preShutdownContext_ = preShutdownContext;
}

void GraphicsDevice::clearPreShutdownHook() const noexcept {
    const std::scoped_lock lock(preShutdownHookMutex_);
    preShutdownCallback_ = nullptr;
    preShutdownContext_ = nullptr;
}

bool GraphicsDevice::flushBinaryPipelineCacheToDisk() const {
    return binaryPipelineCache_.flushToDisk();
}

void GraphicsDevice::recordFirstSurfaceFrameCompilation(std::uint64_t compiledPipelineCount,
                                                        double compileStutterMilliseconds) const noexcept {
    binaryPipelineCache_.recordFirstSurfaceFrameCompilation(compiledPipelineCount, compileStutterMilliseconds);
}

void GraphicsDevice::shutdown() noexcept {
    void (*shutdownCallback)(void*) noexcept = nullptr;
    void* shutdownContext = nullptr;
    {
        const std::scoped_lock lock(preShutdownHookMutex_);
        shutdownCallback = std::exchange(preShutdownCallback_, nullptr);
        shutdownContext = std::exchange(preShutdownContext_, nullptr);
    }
    if (shutdownCallback != nullptr) {
        shutdownCallback(shutdownContext);
    }

    if (gpuDevice_ == nullptr) {
        return;
    }
    binaryPipelineCache_.shutdownAndFlush();
    SDL_WaitForGPUIdle(gpuDevice_);
    unifiedMemoryUploadRing_.shutdown();
    {
        const std::scoped_lock lock(pipelineCacheMutex_);
        for (const auto [cacheKey, graphicsPipeline] : graphicsPipelineCache_) {
            static_cast<void>(cacheKey);
            if (graphicsPipeline != nullptr) {
                SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, graphicsPipeline);
            }
        }
        graphicsPipelineCache_.clear();
        inFlightGraphicsPipelineKeys_.clear();
        for (const auto [cacheKey, computePipeline] : computePipelineCache_) {
            static_cast<void>(cacheKey);
            if (computePipeline != nullptr) {
                SDL_ReleaseGPUComputePipeline(gpuDevice_, computePipeline);
            }
        }
        computePipelineCache_.clear();
        inFlightComputePipelineKeys_.clear();
    }
    {
        const std::scoped_lock lock(shaderDigestCacheMutex_);
        shaderDigestCache_.clear();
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
    displayRefreshMetrics_ = {};
    swapchainPresentCapabilities_ = {};
    swapchainPacingConfiguration_ = {};
    swapchainColorSpaceCapabilities_ = {};
    displayHdrProperties_ = {};
    swapchainColorSpaceConfiguration_ = {};
    highDynamicRangePreference_ = HighDynamicRangePreference::Automatic;
    allowHiddenWindowHighDynamicRange_ = false;
    swapchainParametersApplied_ = false;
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
    SDL_GPUShader* shaderHandle = createEmbeddedGraphicsShader(gpuDevice_, specification);
    if (shaderHandle != nullptr) {
        if (auto* const activeCapture = detail::currentThreadGraphicsHashCapture(); activeCapture != nullptr) {
            const engine::stringIdentifier::StringIdentifier digestKey =
                engine::stringIdentifier::combineStringIdentifiers(renderShaderDigestNamespaceIdentifier,
                                                                   specification.resourcePath.identifier);
            const detail::EmbeddedShaderDigestRecord digest = detail::resolveMemoizedEmbeddedShaderDigest(
                shaderDigestCacheMutex_, shaderDigestCache_, digestKey,
                findEmbeddedRenderResourceByIdentifier(specification.resourcePath.identifier));
            const std::uint64_t stageLayoutHash = pipelineCache::computeGraphicsShaderStageLayoutHash64(
                specification.resourcePath.identifier.value, specification.shaderStage, specification.samplerCount,
                specification.storageTextureCount, specification.storageBufferCount, specification.uniformBufferCount);
            if (specification.shaderStage == SDL_GPU_SHADERSTAGE_VERTEX) {
                activeCapture->vertexContentHash64 =
                    pipelineCache::combinePipelineCacheHashes(activeCapture->vertexContentHash64, digest.contentHash64);
                activeCapture->vertexLayoutHash64 =
                    pipelineCache::combinePipelineCacheHashes(activeCapture->vertexLayoutHash64, stageLayoutHash);
            } else {
                activeCapture->fragmentContentHash64 = pipelineCache::combinePipelineCacheHashes(
                    activeCapture->fragmentContentHash64, digest.contentHash64);
                activeCapture->fragmentLayoutHash64 =
                    pipelineCache::combinePipelineCacheHashes(activeCapture->fragmentLayoutHash64, stageLayoutHash);
            }
            activeCapture->totalShaderByteCount += digest.byteCount;
        }
    }
    return shaderHandle;
}

SDL_GPUComputePipeline* GraphicsDevice::createEmbeddedComputePipeline(
    const terrain::EmbeddedComputePipelineSpecification& specification) const {
    return createEmbeddedGpuComputePipeline(gpuDevice_, specification);
}

SDL_GPUComputePipeline* GraphicsDevice::acquireCachedComputePipelineInternal(
    const terrain::EmbeddedComputePipelineSpecification& specification, bool isTerrainBundle) const {
    if (gpuDevice_ == nullptr) {
        return nullptr;
    }
    const engine::stringIdentifier::StringIdentifier resourceIdentifier =
        engine::stringIdentifier::registerDebugStringIdentifier(specification.resourcePath);
    const engine::stringIdentifier::StringIdentifier cacheKey =
        isTerrainBundle ? engine::stringIdentifier::combineStringIdentifiers(terrainComputePipelineNamespaceIdentifier,
                                                                             resourceIdentifier)
                        : resourceIdentifier;
    return detail::acquireSingleFlightCachedPipeline<SDL_GPUComputePipeline>(
        pipelineCacheMutex_, pipelineCacheCondition_, computePipelineCache_, inFlightComputePipelineKeys_,
        binaryPipelineCache_, cacheKey,
        [&] {
            return isTerrainBundle ? terrain::createEmbeddedTerrainComputePipeline(gpuDevice_, specification)
                                   : createEmbeddedGpuComputePipeline(gpuDevice_, specification);
        },
        [&](const detail::CompiledPipelineTimingResult& timingResult) {
            const engine::stringIdentifier::StringIdentifier digestKey =
                engine::stringIdentifier::combineStringIdentifiers(
                    isTerrainBundle ? terrainShaderDigestNamespaceIdentifier : renderShaderDigestNamespaceIdentifier,
                    resourceIdentifier);
            const terrain::EmbeddedResourceView resourceView =
                isTerrainBundle ? terrain::findEmbeddedTerrainResourceByIdentifier(resourceIdentifier)
                                : findEmbeddedRenderResourceByIdentifier(resourceIdentifier);
            const detail::EmbeddedShaderDigestRecord digest = detail::resolveMemoizedEmbeddedShaderDigest(
                shaderDigestCacheMutex_, shaderDigestCache_, digestKey, resourceView);
            const std::uint64_t layoutHash64 =
                pipelineCache::computeComputePipelineLayoutHash64(specification, isTerrainBundle);
            const std::uint64_t cacheKey64 = pipelineCache::computeBinaryPipelineCacheKey64(
                binaryPipelineCache_.environmentFingerprint().fingerprintHash64, resourceIdentifier.value,
                digest.contentHash64, layoutHash64);
            const pipelineCache::BinaryPipelineCacheEntryRecord entryRecord{
                .cacheKey64 = cacheKey64,
                .pipelineIdentifierHash64 = resourceIdentifier.value,
                .shaderContentHash64 = digest.contentHash64,
                .pipelineLayoutHash64 = layoutHash64,
                .shaderBinaryByteCount = digest.byteCount,
                .compiledDurationMicroseconds = timingResult.compileMicroseconds,
                .pipelineKind =
                    static_cast<std::uint32_t>(isTerrainBundle ? pipelineCache::CachedPipelineKind::TerrainCompute
                                                               : pipelineCache::CachedPipelineKind::RenderCompute),
                .colorTargetFormat = 0U,
            };
            static_cast<void>(
                binaryPipelineCache_.recordCompiledPipeline(entryRecord, timingResult.compileNanoseconds));
        },
        [&](SDL_GPUComputePipeline* pipeline) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, pipeline);
        });
}

SDL_GPUComputePipeline* GraphicsDevice::acquireCachedComputePipeline(
    const terrain::EmbeddedComputePipelineSpecification& specification) const {
    return acquireCachedComputePipelineInternal(specification, false);
}

SDL_GPUComputePipeline* GraphicsDevice::acquireCachedTerrainComputePipeline(
    const terrain::EmbeddedComputePipelineSpecification& specification) const {
    return acquireCachedComputePipelineInternal(specification, true);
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
    detail::ActiveGraphicsPipelineHashCapture hashCapture{};
    return detail::acquireSingleFlightCachedPipeline<SDL_GPUGraphicsPipeline>(
        pipelineCacheMutex_, pipelineCacheCondition_, graphicsPipelineCache_, inFlightGraphicsPipelineKeys_,
        binaryPipelineCache_, cacheKey,
        [&] {
            const detail::ScopedGraphicsPipelineHashCapture captureGuard(hashCapture);
            return pipelineBuilder(gpuDevice_);
        },
        [&](const detail::CompiledPipelineTimingResult& timingResult) {
            const std::uint64_t shaderContentHash64 = pipelineCache::combinePipelineCacheHashes(
                hashCapture.vertexContentHash64, hashCapture.fragmentContentHash64);
            const std::uint64_t stageLayoutHash64 = pipelineCache::combinePipelineCacheHashes(
                hashCapture.vertexLayoutHash64, hashCapture.fragmentLayoutHash64);
            const std::uint64_t layoutHash64 =
                pipelineCache::combinePipelineCacheHashes(stageLayoutHash64, static_cast<std::uint64_t>(colorFormat));
            const std::uint64_t cacheKey64 = pipelineCache::computeBinaryPipelineCacheKey64(
                binaryPipelineCache_.environmentFingerprint().fingerprintHash64, cacheIdentifier.value,
                shaderContentHash64, layoutHash64);
            const pipelineCache::BinaryPipelineCacheEntryRecord entryRecord{
                .cacheKey64 = cacheKey64,
                .pipelineIdentifierHash64 = cacheIdentifier.value,
                .shaderContentHash64 = shaderContentHash64,
                .pipelineLayoutHash64 = layoutHash64,
                .shaderBinaryByteCount = hashCapture.totalShaderByteCount,
                .compiledDurationMicroseconds = timingResult.compileMicroseconds,
                .pipelineKind = static_cast<std::uint32_t>(pipelineCache::CachedPipelineKind::Graphics),
                .colorTargetFormat = static_cast<std::uint32_t>(colorFormat),
            };
            static_cast<void>(
                binaryPipelineCache_.recordCompiledPipeline(entryRecord, timingResult.compileNanoseconds));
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
