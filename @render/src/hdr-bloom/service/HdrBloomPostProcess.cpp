// Cohesion note (284 lines): owns the single HDR bloom post-process service lifecycle (HDR render target, R11G11B10
// mip chain, compute downsample, additive fragment upsample, and cached composite pipeline).
#include "hdr-bloom/service/HdrBloomPostProcess.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/fn/CreateHdrBloomResources.hpp"
#include "hdr-bloom/schema/HdrBloomUniforms.hpp"

#include <algorithm>

namespace derivean::render::world {

HdrBloomPostProcess::~HdrBloomPostProcess() {
    release();
}

void HdrBloomPostProcess::releaseRenderTargets() noexcept {
    if (device_ != nullptr) {
        if (hdrSceneTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, hdrSceneTexture_);
        }
        for (auto& mip : bloomMips_) {
            if (mip.texture != nullptr) {
                SDL_ReleaseGPUTexture(device_, mip.texture);
            }
        }
    }
    hdrSceneTexture_ = nullptr;
    sceneWidthPixels_ = 0U;
    sceneHeightPixels_ = 0U;
    bloomMips_ = {};
}

void HdrBloomPostProcess::release() noexcept {
    releaseRenderTargets();
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    downsamplePipeline_ = nullptr;
    upsamplePipeline_ = nullptr;
    bloomMipFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    cachedCompositePipeline_ = nullptr;
    cachedCompositeFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
}

bool HdrBloomPostProcess::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }

    bloomMipFormat_ = resolveHdrBloomMipFormat(device_);
    downsamplePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/hdr-bloom/HdrBloomDownsample.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = hdrBloomComputeThreadGroupSize,
        .threadCountY = hdrBloomComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    upsamplePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "hdr-bloom-upsample-additive", bloomMipFormat_, [this](SDL_GPUDevice* gpuDevice) {
            return buildHdrBloomUpsamplePipeline(*graphicsDevice_, gpuDevice, bloomMipFormat_);
        });
    if (downsamplePipeline_ == nullptr || upsamplePipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

SDL_GPUGraphicsPipeline* HdrBloomPostProcess::acquireCompositePipeline(SDL_GPUTextureFormat destinationFormat) {
    if (graphicsDevice_ == nullptr) {
        return nullptr;
    }
    if (cachedCompositePipeline_ != nullptr && cachedCompositeFormat_ == destinationFormat) {
        return cachedCompositePipeline_;
    }
    SDL_GPUGraphicsPipeline* pipeline = graphicsDevice_->acquireCachedGraphicsPipeline(
        "hdr-bloom-composite", destinationFormat, [this, destinationFormat](SDL_GPUDevice* gpuDevice) {
            return buildHdrBloomCompositePipeline(*graphicsDevice_, gpuDevice, destinationFormat);
        });
    if (pipeline != nullptr) {
        cachedCompositePipeline_ = pipeline;
        cachedCompositeFormat_ = destinationFormat;
    }
    return pipeline;
}

SDL_GPUTexture* HdrBloomPostProcess::prepareSceneTarget(std::uint32_t widthPixels, std::uint32_t heightPixels) {
    if (!isInitialized() || widthPixels == 0U || heightPixels == 0U) {
        return nullptr;
    }
    if (hdrSceneTexture_ != nullptr && sceneWidthPixels_ == widthPixels && sceneHeightPixels_ == heightPixels) {
        return hdrSceneTexture_;
    }

    releaseRenderTargets();
    hdrSceneTexture_ = createHdrSceneColorTexture(device_, widthPixels, heightPixels);
    if (hdrSceneTexture_ == nullptr) {
        return nullptr;
    }

    std::uint32_t mipWidth = widthPixels;
    std::uint32_t mipHeight = heightPixels;
    for (std::size_t mipIndex = 0U; mipIndex < hdrBloomMipCount; ++mipIndex) {
        mipWidth = std::max(1U, mipWidth / 2U);
        mipHeight = std::max(1U, mipHeight / 2U);
        SDL_GPUTexture* mipTexture = createHdrBloomMipTexture(device_, mipWidth, mipHeight, bloomMipFormat_);
        if (mipTexture == nullptr) {
            releaseRenderTargets();
            return nullptr;
        }
        bloomMips_[mipIndex] = {mipTexture, mipWidth, mipHeight};
    }

    sceneWidthPixels_ = widthPixels;
    sceneHeightPixels_ = heightPixels;
    return hdrSceneTexture_;
}

bool HdrBloomPostProcess::applyBloomAndResolve(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* destinationTarget,
                                               SDL_GPUTextureFormat destinationFormat,
                                               const std::optional<SDL_Rect>& viewport, float bloomIntensity,
                                               float exposureScale, SDL_GPUTexture* sceneSourceOverride,
                                               float contrastAdaptiveSharpeningStrength) {
    SDL_GPUTexture* const activeSceneTexture = sceneSourceOverride != nullptr ? sceneSourceOverride : hdrSceneTexture_;
    if (!isInitialized() || commands == nullptr || destinationTarget == nullptr || activeSceneTexture == nullptr) {
        return false;
    }
    SDL_GPUGraphicsPipeline* compositePipeline = acquireCompositePipeline(destinationFormat);
    if (compositePipeline == nullptr) {
        return false;
    }

    // 1. Progressive 6-mip 13-tap Jimenez (2014) compute downsample pyramid with gentle Karis firefly suppression.
    const bool clampToOriginViewport =
        viewport && viewport->x == 0 && viewport->y == 0 && viewport->w > 0 && viewport->h > 0;
    const std::uint32_t activeSceneWidthPixels =
        clampToOriginViewport ? std::min(sceneWidthPixels_, static_cast<std::uint32_t>(viewport->w))
                              : sceneWidthPixels_;
    const std::uint32_t activeSceneHeightPixels =
        clampToOriginViewport ? std::min(sceneHeightPixels_, static_cast<std::uint32_t>(viewport->h))
                              : sceneHeightPixels_;
    SDL_GPUTexture* sourceTexture = activeSceneTexture;
    for (std::size_t mipIndex = 0U; mipIndex < hdrBloomMipCount; ++mipIndex) {
        const BloomMipTarget& destinationMip = bloomMips_[mipIndex];
        const SDL_GPUStorageTextureReadWriteBinding outputBinding{destinationMip.texture, 0U, 0U, true, 0U, 0U, 0U};
        SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commands, &outputBinding, 1U, nullptr, 0U);
        if (computePass == nullptr) {
            return false;
        }
        const std::uint32_t dispatchWidthPixels =
            clampToOriginViewport
                ? std::min(destinationMip.widthPixels, std::max(1U, (activeSceneWidthPixels >> (mipIndex + 1U)) + 4U))
                : destinationMip.widthPixels;
        const std::uint32_t dispatchHeightPixels =
            clampToOriginViewport
                ? std::min(destinationMip.heightPixels, std::max(1U, (activeSceneHeightPixels >> (mipIndex + 1U)) + 4U))
                : destinationMip.heightPixels;
        const HdrBloomDownsampleUniforms downsampleUniforms{
            .inverseDestinationAndFlags =
                {
                    1.0f / static_cast<float>(destinationMip.widthPixels),
                    1.0f / static_cast<float>(destinationMip.heightPixels),
                    mipIndex == 0U ? 1.0f : 0.0f,
                    hdrSceneMaximumHalfFloatRadiance,
                },
            .thresholdAndKnee =
                {
                    hdrBloomThresholdRadiance,
                    hdrBloomThresholdRadiance - hdrBloomSoftKneeRadiance,
                    2.0f * hdrBloomSoftKneeRadiance,
                    0.25f / hdrBloomSoftKneeRadiance,
                },
            .destinationDimensions = {dispatchWidthPixels, dispatchHeightPixels, 0U, 0U},
        };
        const SDL_GPUTextureSamplerBinding sourceBinding{sourceTexture, linearClampSampler_};
        SDL_BindGPUComputePipeline(computePass, downsamplePipeline_);
        SDL_BindGPUComputeSamplers(computePass, 0U, &sourceBinding, 1U);
        SDL_PushGPUComputeUniformData(commands, 0U, &downsampleUniforms, sizeof(downsampleUniforms));
        SDL_DispatchGPUCompute(computePass, computeHdrBloomDispatchGroupCount(dispatchWidthPixels),
                               computeHdrBloomDispatchGroupCount(dispatchHeightPixels), 1U);
        SDL_EndGPUComputePass(computePass);

        sourceTexture = destinationMip.texture;
    }

    // 2. Progressive 9-tap tent hardware-additive upsample pyramid accumulating into each R11G11B10_UFLOAT finer mip.
    for (std::size_t mipIndex = hdrBloomMipCount - 1U; mipIndex > 0U; --mipIndex) {
        const BloomMipTarget& coarseMip = bloomMips_[mipIndex];
        const BloomMipTarget& fineMip = bloomMips_[mipIndex - 1U];
        const SDL_GPUColorTargetInfo upsampleTarget{
            .texture = fineMip.texture,
            .load_op = SDL_GPU_LOADOP_LOAD,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        SDL_GPURenderPass* upsamplePass = SDL_BeginGPURenderPass(commands, &upsampleTarget, 1U, nullptr);
        if (upsamplePass == nullptr) {
            return false;
        }
        const std::uint32_t dispatchWidthPixels =
            clampToOriginViewport
                ? std::min(fineMip.widthPixels, std::max(1U, (activeSceneWidthPixels >> mipIndex) + 4U))
                : fineMip.widthPixels;
        const std::uint32_t dispatchHeightPixels =
            clampToOriginViewport
                ? std::min(fineMip.heightPixels, std::max(1U, (activeSceneHeightPixels >> mipIndex) + 4U))
                : fineMip.heightPixels;
        if (clampToOriginViewport &&
            (dispatchWidthPixels < fineMip.widthPixels || dispatchHeightPixels < fineMip.heightPixels)) {
            const SDL_Rect scissorRectangle{0, 0, static_cast<int>(dispatchWidthPixels),
                                            static_cast<int>(dispatchHeightPixels)};
            SDL_SetGPUScissor(upsamplePass, &scissorRectangle);
        }
        const HdrBloomUpsampleUniforms upsampleUniforms{
            .inverseDestinationAndScatterWeight =
                {
                    1.0f / static_cast<float>(fineMip.widthPixels),
                    1.0f / static_cast<float>(fineMip.heightPixels),
                    hdrBloomUpsampleScatterWeight,
                    0.0f,
                },
            .destinationDimensions = {dispatchWidthPixels, dispatchHeightPixels, 0U, 0U},
        };
        const SDL_GPUTextureSamplerBinding coarseBinding{coarseMip.texture, linearClampSampler_};
        SDL_BindGPUGraphicsPipeline(upsamplePass, upsamplePipeline_);
        SDL_BindGPUFragmentSamplers(upsamplePass, 0U, &coarseBinding, 1U);
        SDL_PushGPUFragmentUniformData(commands, 0U, &upsampleUniforms, sizeof(upsampleUniforms));
        device::drawGpuPrimitives(upsamplePass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(upsamplePass);
    }

    // 3. Composite subtle linear-HDR optical bloom strictly before AgX tone mapping and dithered sRGB encode.
    const bool partialViewport =
        viewport && viewport->w > 0 && viewport->h > 0 &&
        (viewport->x != 0 || viewport->y != 0 || static_cast<std::uint32_t>(viewport->w) != sceneWidthPixels_ ||
         static_cast<std::uint32_t>(viewport->h) != sceneHeightPixels_);
    const SDL_GPUColorTargetInfo resolveTarget{
        .texture = destinationTarget,
        .clear_color = {0.010f, 0.012f, 0.018f, 1.0f},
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
    const HdrBloomCompositeUniforms compositeUniforms{
        .bloomParameters = {bloomIntensity, exposureScale, contrastAdaptiveSharpeningStrength, 0.0f},
        .inverseSceneDimensionsAndReserved =
            {
                sceneWidthPixels_ > 0U ? (1.0f / static_cast<float>(sceneWidthPixels_)) : 0.0f,
                sceneHeightPixels_ > 0U ? (1.0f / static_cast<float>(sceneHeightPixels_)) : 0.0f,
                0.0f,
                0.0f,
            },
        .activeViewportCoordinateBounds =
            computeHdrBloomActiveViewportCoordinateBounds(sceneWidthPixels_, sceneHeightPixels_, viewport),
    };
    const std::array<SDL_GPUTextureSamplerBinding, 2U> bindings{{
        {activeSceneTexture, linearClampSampler_},
        {bloomMips_[0U].texture, linearClampSampler_},
    }};
    SDL_BindGPUGraphicsPipeline(resolvePass, compositePipeline);
    SDL_BindGPUFragmentSamplers(resolvePass, 0U, bindings.data(), static_cast<std::uint32_t>(bindings.size()));
    SDL_PushGPUFragmentUniformData(commands, 0U, &compositeUniforms, sizeof(compositeUniforms));
    device::drawGpuPrimitives(resolvePass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(resolvePass);
    return true;
}

} // namespace derivean::render::world
