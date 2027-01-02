// Cohesion note (512 lines): owns FilmicPostProcess RAII lifecycle (pipelines, RGBA16F target, 32^3 AgX lookup,
// 64x64 blue-noise dither lookup, histogram/adaptation buffers, SDR/EDR/HDR10 composite resolve, and readback helper).
#include "filmic-post-process/service/FilmicPostProcess.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/ResolveBackdropClearColor.hpp"
#include "device/fn/SwapchainColorSpaceNegotiation.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/BlueNoiseDitherTable.hpp"
#include "filmic-post-process/fn/CreateFilmicPostProcessResources.hpp"
#include "filmic-post-process/fn/RecordFilmicPostProcessPasses.hpp"

#include <algorithm>
#include <array>
#include <cstring>

namespace derivean::render::filmicPostProcess {

FilmicPostProcess::~FilmicPostProcess() {
    release();
}

void FilmicPostProcess::releaseRenderTargets() noexcept {
    if (device_ != nullptr) {
        if (hdrSceneTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, hdrSceneTexture_);
        }
        for (std::size_t mipIndex = 0U; mipIndex < bloomMips_.size(); ++mipIndex) {
            if (bloomMips_[mipIndex].texture != nullptr && (mipIndex > 0U || ownsBloomMipZeroTexture_)) {
                SDL_ReleaseGPUTexture(device_, bloomMips_[mipIndex].texture);
            }
        }
    }
    hdrSceneTexture_ = nullptr;
    hdrSceneSupportsComputeStorageWrite_ = false;
    ownsBloomMipZeroTexture_ = false;
    sceneWidthPixels_ = 0U;
    sceneHeightPixels_ = 0U;
    bloomMips_ = {};
}

void FilmicPostProcess::release() noexcept {
    releaseRenderTargets();
    if (device_ != nullptr) {
        if (agxDisplayLookupTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, agxDisplayLookupTexture_);
        }
        if (blueNoiseDitherTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, blueNoiseDitherTexture_);
        }
        if (luminanceHistogramBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, luminanceHistogramBuffer_);
        }
        if (eyeAdaptationStateBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, eyeAdaptationStateBuffer_);
        }
        if (initializationTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, initializationTransferBuffer_);
        }
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    histogramBuildPipeline_ = nullptr;
    eyeAdaptationResolvePipeline_ = nullptr;
    bakeAgxLookupPipeline_ = nullptr;
    downsamplePipeline_ = nullptr;
    upsamplePipeline_ = nullptr;
    cachedCompositePipeline_ = nullptr;
    cachedCompositeFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    agxDisplayLookupTexture_ = nullptr;
    blueNoiseDitherTexture_ = nullptr;
    luminanceHistogramBuffer_ = nullptr;
    eyeAdaptationStateBuffer_ = nullptr;
    initializationTransferBuffer_ = nullptr;
    blueNoiseDitherFrameIndex_ = 0U;
    persistentBuffersInitialized_ = false;
    initializedPersistentBuffersThisSubmission_ = false;
    forceSnapNextFrame_ = true;
    clearedForceSnapThisSubmission_ = false;
    bakedAgxLookupThisSubmission_ = false;
    appliedCompositeThisSubmission_ = false;
    bakedAgxLookPreset_.reset();
    previousBakedAgxLookPreset_.reset();
}

void FilmicPostProcess::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        if (initializedPersistentBuffersThisSubmission_) {
            persistentBuffersInitialized_ = false;
        }
        if (bakedAgxLookupThisSubmission_) {
            bakedAgxLookPreset_ = previousBakedAgxLookPreset_;
        }
        if (clearedForceSnapThisSubmission_) {
            forceSnapNextFrame_ = true;
        }
    } else if (appliedCompositeThisSubmission_) {
        blueNoiseDitherFrameIndex_ = (blueNoiseDitherFrameIndex_ + 1U) & blueNoiseDitherFrameIndexMask;
    }
    initializedPersistentBuffersThisSubmission_ = false;
    bakedAgxLookupThisSubmission_ = false;
    clearedForceSnapThisSubmission_ = false;
    appliedCompositeThisSubmission_ = false;
    previousBakedAgxLookPreset_.reset();
}

bool FilmicPostProcess::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    histogramBuildPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/filmic-post-process/BuildLuminanceHistogram.comp",
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = luminanceHistogramThreadGroupSize,
        .threadCountY = luminanceHistogramThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    eyeAdaptationResolvePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/filmic-post-process/ResolveEyeAdaptation.comp",
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = luminanceHistogramBinCount,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    bakeAgxLookupPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/filmic-post-process/BakeAgxDisplayLookup.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = agxDisplayLookupThreadGroupSize,
        .threadCountY = agxDisplayLookupThreadGroupSize,
        .threadCountZ = agxDisplayLookupThreadGroupSize,
    });
    downsamplePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/filmic-post-process/DualKawaseDownsample.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = filmicComputeThreadGroupSize,
        .threadCountY = filmicComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    upsamplePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "filmic-post-process-dual-kawase-upsample", hdrSceneTextureFormat, [this](SDL_GPUDevice* gpuDevice) {
            return buildDualKawaseUpsamplePipeline(*graphicsDevice_, gpuDevice, hdrSceneTextureFormat);
        });

    agxDisplayLookupTexture_ = createAgxDisplayLookupTexture3d(device_);
    blueNoiseDitherTexture_ = graphicsDevice.createTextureRgba8(blueNoiseDitherRgba8Pixels.data(),
                                                                blueNoiseDitherDimension, blueNoiseDitherDimension);
    luminanceHistogramBuffer_ = createFilmicStorageBuffer(
        device_, static_cast<std::uint32_t>(luminanceHistogramBinCount * sizeof(std::uint32_t)),
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE);
    eyeAdaptationStateBuffer_ =
        createFilmicStorageBuffer(device_, static_cast<std::uint32_t>(sizeof(EyeAdaptationStateRecord)),
                                  SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                      SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ);
    initializationTransferBuffer_ = createFilmicInitializationTransferBuffer(device_);

    if (!isInitialized() || initializationTransferBuffer_ == nullptr) {
        release();
        return false;
    }
    return true;
}

SDL_GPUGraphicsPipeline* FilmicPostProcess::acquireCompositePipeline(SDL_GPUTextureFormat destinationFormat) {
    if (graphicsDevice_ == nullptr) {
        return nullptr;
    }
    if (cachedCompositePipeline_ != nullptr && cachedCompositeFormat_ == destinationFormat) {
        return cachedCompositePipeline_;
    }
    SDL_GPUGraphicsPipeline* pipeline = graphicsDevice_->acquireCachedGraphicsPipeline(
        "filmic-post-process-composite", destinationFormat, [this, destinationFormat](SDL_GPUDevice* gpuDevice) {
            return buildFilmicCompositePipeline(*graphicsDevice_, gpuDevice, destinationFormat);
        });
    if (pipeline != nullptr) {
        cachedCompositePipeline_ = pipeline;
        cachedCompositeFormat_ = destinationFormat;
    }
    return pipeline;
}

void FilmicPostProcess::detachExternalBloomMipZeroTexture() noexcept {
    if (!ownsBloomMipZeroTexture_) {
        bloomMips_[0U].texture = nullptr;
    }
}

bool FilmicPostProcess::bindExternalBloomMipZeroTexture(SDL_GPUTexture* externalBloomMipZeroTexture) noexcept {
    if (!isInitialized() || hdrSceneTexture_ == nullptr || sceneWidthPixels_ == 0U || sceneHeightPixels_ == 0U) {
        return false;
    }
    const std::uint32_t mipZeroWidth = std::max(1U, sceneWidthPixels_ / 2U);
    const std::uint32_t mipZeroHeight = std::max(1U, sceneHeightPixels_ / 2U);
    if (externalBloomMipZeroTexture != nullptr) {
        if (ownsBloomMipZeroTexture_ && bloomMips_[0U].texture != nullptr) {
            SDL_ReleaseGPUTexture(device_, bloomMips_[0U].texture);
        }
        bloomMips_[0U] = {externalBloomMipZeroTexture, mipZeroWidth, mipZeroHeight};
        ownsBloomMipZeroTexture_ = false;
        return true;
    }
    if (ownsBloomMipZeroTexture_ && bloomMips_[0U].texture != nullptr && bloomMips_[0U].widthPixels == mipZeroWidth &&
        bloomMips_[0U].heightPixels == mipZeroHeight) {
        return true;
    }
    SDL_GPUTexture* ownedMipZeroTexture = createDualKawaseBloomMipTexture(device_, mipZeroWidth, mipZeroHeight);
    if (ownedMipZeroTexture == nullptr) {
        return false;
    }
    bloomMips_[0U] = {ownedMipZeroTexture, mipZeroWidth, mipZeroHeight};
    ownsBloomMipZeroTexture_ = true;
    return true;
}

SDL_GPUTexture* FilmicPostProcess::prepareSceneTarget(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                      SDL_GPUTexture* externalBloomMipZeroTexture,
                                                      bool deferOwnedBloomMipZeroAllocation) {
    if (!isInitialized() || widthPixels == 0U || heightPixels == 0U) {
        return nullptr;
    }
    if (hdrSceneTexture_ != nullptr && sceneWidthPixels_ == widthPixels && sceneHeightPixels_ == heightPixels) {
        if ((externalBloomMipZeroTexture != nullptr || !deferOwnedBloomMipZeroAllocation) &&
            !bindExternalBloomMipZeroTexture(externalBloomMipZeroTexture)) {
            return nullptr;
        }
        return hdrSceneTexture_;
    }

    releaseRenderTargets();
    hdrSceneTexture_ =
        createFilmicSceneColorTexture(device_, widthPixels, heightPixels, &hdrSceneSupportsComputeStorageWrite_);
    if (hdrSceneTexture_ == nullptr) {
        return nullptr;
    }

    std::uint32_t mipWidth = widthPixels;
    std::uint32_t mipHeight = heightPixels;
    for (std::size_t mipIndex = 0U; mipIndex < dualKawaseBloomMipCount; ++mipIndex) {
        mipWidth = std::max(1U, mipWidth / 2U);
        mipHeight = std::max(1U, mipHeight / 2U);
        if (mipIndex == 0U && (externalBloomMipZeroTexture != nullptr || deferOwnedBloomMipZeroAllocation)) {
            bloomMips_[0U] = {externalBloomMipZeroTexture, mipWidth, mipHeight};
            ownsBloomMipZeroTexture_ = false;
            continue;
        }
        SDL_GPUTexture* mipTexture = createDualKawaseBloomMipTexture(device_, mipWidth, mipHeight);
        if (mipTexture == nullptr) {
            releaseRenderTargets();
            return nullptr;
        }
        bloomMips_[mipIndex] = {mipTexture, mipWidth, mipHeight};
        if (mipIndex == 0U) {
            ownsBloomMipZeroTexture_ = true;
        }
    }

    sceneWidthPixels_ = widthPixels;
    sceneHeightPixels_ = heightPixels;
    return hdrSceneTexture_;
}

bool FilmicPostProcess::ensurePersistentBuffersInitialized(SDL_GPUCommandBuffer* commands) noexcept {
    if (persistentBuffersInitialized_) {
        return true;
    }
    if (device_ == nullptr || commands == nullptr || initializationTransferBuffer_ == nullptr) {
        return false;
    }
    constexpr std::uint32_t histogramByteSize =
        static_cast<std::uint32_t>(luminanceHistogramBinCount * sizeof(std::uint32_t));
    constexpr std::uint32_t stateByteSize = static_cast<std::uint32_t>(sizeof(EyeAdaptationStateRecord));
    auto* mappedBytes =
        static_cast<std::uint8_t*>(SDL_MapGPUTransferBuffer(device_, initializationTransferBuffer_, true));
    if (mappedBytes == nullptr) {
        return false;
    }
    std::memset(mappedBytes, 0, histogramByteSize);
    const EyeAdaptationStateRecord initialState{};
    std::memcpy(mappedBytes + histogramByteSize, &initialState, stateByteSize);
    SDL_UnmapGPUTransferBuffer(device_, initializationTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation histogramSource{initializationTransferBuffer_, 0U};
    const SDL_GPUBufferRegion histogramDestination{luminanceHistogramBuffer_, 0U, histogramByteSize};
    SDL_UploadToGPUBuffer(copyPass, &histogramSource, &histogramDestination, false);

    const SDL_GPUTransferBufferLocation stateSource{initializationTransferBuffer_, histogramByteSize};
    const SDL_GPUBufferRegion stateDestination{eyeAdaptationStateBuffer_, 0U, stateByteSize};
    SDL_UploadToGPUBuffer(copyPass, &stateSource, &stateDestination, false);
    SDL_EndGPUCopyPass(copyPass);

    persistentBuffersInitialized_ = true;
    initializedPersistentBuffersThisSubmission_ = true;
    return true;
}

bool FilmicPostProcess::ensureAgxDisplayLookupBaked(SDL_GPUCommandBuffer* commands, AgxLookPreset lookPreset) noexcept {
    if (bakedAgxLookPreset_.has_value() && *bakedAgxLookPreset_ == lookPreset) {
        return true;
    }
    const SDL_GPUStorageTextureReadWriteBinding outputBinding{agxDisplayLookupTexture_, 0U, 0U, true, 0U, 0U, 0U};
    SDL_GPUComputePass* bakePass = SDL_BeginGPUComputePass(commands, &outputBinding, 1U, nullptr, 0U);
    if (bakePass == nullptr) {
        return false;
    }
    const FilmicDisplayLookupBakeUniforms bakeUniforms{
        .lookupParameters = {static_cast<std::uint32_t>(lookPreset), agxDisplayLookupDimension, 0U, 0U},
    };
    const std::uint32_t groupCount =
        computeFilmicDispatchGroupCount(agxDisplayLookupDimension, agxDisplayLookupThreadGroupSize);
    SDL_BindGPUComputePipeline(bakePass, bakeAgxLookupPipeline_);
    SDL_PushGPUComputeUniformData(commands, 0U, &bakeUniforms, sizeof(bakeUniforms));
    SDL_DispatchGPUCompute(bakePass, groupCount, groupCount, groupCount);
    SDL_EndGPUComputePass(bakePass);
    if (!bakedAgxLookupThisSubmission_) {
        previousBakedAgxLookPreset_ = bakedAgxLookPreset_;
        bakedAgxLookupThisSubmission_ = true;
    }
    bakedAgxLookPreset_ = lookPreset;
    return true;
}

bool FilmicPostProcess::applyAndResolve(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* destinationTarget,
                                        SDL_GPUTextureFormat destinationFormat, const std::optional<SDL_Rect>& viewport,
                                        const FilmicPostProcessParameters& parameters) {
    if (!isInitialized() || commands == nullptr || destinationTarget == nullptr || hdrSceneTexture_ == nullptr ||
        destinationFormat == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return false;
    }
    if (bloomMips_[0U].texture == nullptr && !bindExternalBloomMipZeroTexture(nullptr)) {
        return false;
    }
    SDL_GPUGraphicsPipeline* compositePipeline = acquireCompositePipeline(destinationFormat);
    if (compositePipeline == nullptr || !ensurePersistentBuffersInitialized(commands) ||
        !ensureAgxDisplayLookupBaked(commands, parameters.lookPreset)) {
        return false;
    }
    if (parameters.autoExposureEnabled) {
        if (!detail::recordLuminanceHistogramAndEyeAdaptation(
                commands, histogramBuildPipeline_, eyeAdaptationResolvePipeline_, hdrSceneTexture_, linearClampSampler_,
                luminanceHistogramBuffer_, eyeAdaptationStateBuffer_, sceneWidthPixels_, sceneHeightPixels_, viewport,
                parameters, forceSnapNextFrame_)) {
            return false;
        }
        if (forceSnapNextFrame_) {
            clearedForceSnapThisSubmission_ = true;
        }
        forceSnapNextFrame_ = false;
    }
    if (!detail::recordDualKawaseBloomPyramid(commands, downsamplePipeline_, upsamplePipeline_, hdrSceneTexture_,
                                              bloomMips_, linearClampSampler_, eyeAdaptationStateBuffer_,
                                              sceneWidthPixels_, sceneHeightPixels_, viewport, parameters)) {
        return false;
    }

    const bool partialViewport =
        viewport && viewport->w > 0 && viewport->h > 0 &&
        (viewport->x != 0 || viewport->y != 0 || static_cast<std::uint32_t>(viewport->w) != sceneWidthPixels_ ||
         static_cast<std::uint32_t>(viewport->h) != sceneHeightPixels_);
    device::SwapchainColorSpaceConfiguration activeDisplayOutput{};
    if (parameters.displayOutputOverride.has_value()) {
        activeDisplayOutput = *parameters.displayOutputOverride;
    } else if (graphicsDevice_ != nullptr && destinationFormat == graphicsDevice_->swapchainFormat() &&
               graphicsDevice_->activeHdrOutputMode() != device::DisplayOutputMode::StandardDynamicRange) {
        activeDisplayOutput = graphicsDevice_->swapchainColorSpaceConfiguration();
    }
    const float clampedPaperWhiteNits = std::clamp(activeDisplayOutput.sdrPaperWhiteNits,
                                                   device::minimumSdrPaperWhiteNits, device::maximumSdrPaperWhiteNits);
    const float clampedPeakNits =
        std::clamp(activeDisplayOutput.displayPeakLuminanceNits, device::minimumDisplayPeakLuminanceNits,
                   device::maximumDisplayPeakLuminanceNits);
    const float clampedHeadroom =
        std::clamp(activeDisplayOutput.displayHdrHeadroom, 1.0f, device::maximumSafeHdrHeadroomLinear);
    constexpr SDL_FColor filmicBackdropSrgbColor{0.010f, 0.012f, 0.018f, 1.0f};
    const SDL_GPUColorTargetInfo resolveTarget{
        .texture = destinationTarget,
        .clear_color = device::resolveBackdropClearColorForDisplayOutput(
            filmicBackdropSrgbColor, activeDisplayOutput.activeOutputMode, clampedPaperWhiteNits),
        .load_op = partialViewport ? SDL_GPU_LOADOP_CLEAR : SDL_GPU_LOADOP_DONT_CARE,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* resolvePass = SDL_BeginGPURenderPass(commands, &resolveTarget, 1U, nullptr);
    if (resolvePass == nullptr) {
        return false;
    }
    if (partialViewport) {
        SDL_SetGPUScissor(resolvePass, &*viewport);
    }
    const std::uint32_t effectiveBlueNoiseFrameIndex =
        parameters.blueNoiseDitherFrameIndexOverride.value_or(blueNoiseDitherFrameIndex_) &
        blueNoiseDitherFrameIndexMask;
    const float packedBlueNoiseDitherControl =
        parameters.blueNoiseDitherEnabled ? static_cast<float>(effectiveBlueNoiseFrameIndex) : -1.0f;
    const FilmicCompositeUniforms compositeUniforms{
        .bloomAndGlareParameters =
            {
                parameters.bloomIntensity,
                parameters.veilingGlareIntensity,
                parameters.manualExposureScale,
                defaultBloomPyramidNormalizationGain,
            },
        .thresholdAndKnee =
            {
                defaultDualKawaseBloomThresholdRadiance,
                defaultDualKawaseBloomThresholdRadiance - defaultDualKawaseBloomSoftKneeRadiance,
                2.0f * defaultDualKawaseBloomSoftKneeRadiance,
                0.25f / defaultDualKawaseBloomSoftKneeRadiance,
            },
        .normalizationAndFlags =
            {
                defaultVeilingGlareNormalizationGain,
                static_cast<float>(agxDisplayLookupDimension),
                parameters.autoExposureEnabled ? 1.0f : 0.0f,
                packedBlueNoiseDitherControl,
            },
        .activeViewportCoordinateBounds =
            computeFilmicActiveViewportCoordinateBounds(sceneWidthPixels_, sceneHeightPixels_, viewport),
        .displayLuminanceParameters = {clampedHeadroom, clampedPaperWhiteNits, clampedPeakNits, 0.0f},
        .displayOutputFlags = {static_cast<std::uint32_t>(activeDisplayOutput.activeOutputMode),
                               static_cast<std::uint32_t>(parameters.lookPreset), 0U, 0U},
    };
    const std::array<SDL_GPUTextureSamplerBinding, 5U> textureBindings{{
        {hdrSceneTexture_, linearClampSampler_},
        {bloomMips_[0U].texture, linearClampSampler_},
        {bloomMips_[defaultVeilingGlareMipIndex].texture, linearClampSampler_},
        {agxDisplayLookupTexture_, linearClampSampler_},
        {blueNoiseDitherTexture_, nearestClampSampler_},
    }};
    SDL_BindGPUGraphicsPipeline(resolvePass, compositePipeline);
    SDL_BindGPUFragmentSamplers(resolvePass, 0U, textureBindings.data(),
                                static_cast<std::uint32_t>(textureBindings.size()));
    SDL_BindGPUFragmentStorageBuffers(resolvePass, 0U, &eyeAdaptationStateBuffer_, 1U);
    SDL_PushGPUFragmentUniformData(commands, 0U, &compositeUniforms, sizeof(compositeUniforms));
    device::drawGpuPrimitives(resolvePass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(resolvePass);
    appliedCompositeThisSubmission_ = true;
    return true;
}

bool FilmicPostProcess::downloadEyeAdaptationState(EyeAdaptationStateRecord& stateOut) const noexcept {
    if (device_ == nullptr || eyeAdaptationStateBuffer_ == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = static_cast<std::uint32_t>(sizeof(EyeAdaptationStateRecord)),
        .props = 0U,
    };
    SDL_GPUTransferBuffer* downloadBuffer = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
    if (downloadBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device_);
    if (commandBuffer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer);
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer);
        return false;
    }
    const SDL_GPUBufferRegion sourceRegion{eyeAdaptationStateBuffer_, 0U,
                                           static_cast<std::uint32_t>(sizeof(EyeAdaptationStateRecord))};
    const SDL_GPUTransferBufferLocation destinationLocation{downloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer);
        return false;
    }
    const bool waited = SDL_WaitForGPUFences(device_, true, &fence, 1U);
    SDL_ReleaseGPUFence(device_, fence);
    if (!waited) {
        SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer);
        return false;
    }
    const void* mapped = SDL_MapGPUTransferBuffer(device_, downloadBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer);
        return false;
    }
    std::memcpy(&stateOut, mapped, sizeof(stateOut));
    SDL_UnmapGPUTransferBuffer(device_, downloadBuffer);
    SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer);
    return true;
}

} // namespace derivean::render::filmicPostProcess
