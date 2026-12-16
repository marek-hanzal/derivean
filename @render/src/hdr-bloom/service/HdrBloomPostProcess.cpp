#include "hdr-bloom/service/HdrBloomPostProcess.hpp"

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

    downsamplePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "hdr-bloom-downsample", hdrSceneTextureFormat, [&](SDL_GPUDevice* gpuDevice) {
            return buildHdrBloomFullscreenPipeline(graphicsDevice, gpuDevice,
                                                   "shader/hdr-bloom/HdrBloomDownsample.frag", 1U,
                                                   hdrSceneTextureFormat, false);
        });
    upsamplePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "hdr-bloom-upsample", hdrSceneTextureFormat, [&](SDL_GPUDevice* gpuDevice) {
            return buildHdrBloomFullscreenPipeline(graphicsDevice, gpuDevice, "shader/hdr-bloom/HdrBloomUpsample.frag",
                                                   1U, hdrSceneTextureFormat, true);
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
    return graphicsDevice_->acquireCachedGraphicsPipeline(
        "hdr-bloom-composite", destinationFormat, [this, destinationFormat](SDL_GPUDevice* gpuDevice) {
            return buildHdrBloomFullscreenPipeline(
                *graphicsDevice_, gpuDevice, "shader/hdr-bloom/HdrBloomComposite.frag", 2U, destinationFormat, false);
        });
}

SDL_GPUTexture* HdrBloomPostProcess::prepareSceneTarget(std::uint32_t widthPixels, std::uint32_t heightPixels) {
    if (!isInitialized() || widthPixels == 0U || heightPixels == 0U) {
        return nullptr;
    }
    if (hdrSceneTexture_ != nullptr && sceneWidthPixels_ == widthPixels && sceneHeightPixels_ == heightPixels) {
        return hdrSceneTexture_;
    }

    releaseRenderTargets();
    hdrSceneTexture_ = createHdrBloomColorTexture(device_, widthPixels, heightPixels);
    if (hdrSceneTexture_ == nullptr) {
        return nullptr;
    }

    std::uint32_t mipWidth = widthPixels;
    std::uint32_t mipHeight = heightPixels;
    for (std::size_t mipIndex = 0U; mipIndex < hdrBloomMipCount; ++mipIndex) {
        mipWidth = std::max(1U, mipWidth / 2U);
        mipHeight = std::max(1U, mipHeight / 2U);
        SDL_GPUTexture* mipTexture = createHdrBloomColorTexture(device_, mipWidth, mipHeight);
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
                                               float exposureScale) {
    if (!isInitialized() || commands == nullptr || destinationTarget == nullptr || hdrSceneTexture_ == nullptr) {
        return false;
    }
    SDL_GPUGraphicsPipeline* compositePipeline = acquireCompositePipeline(destinationFormat);
    if (compositePipeline == nullptr) {
        return false;
    }

    // 1. Progressive 5-mip 13-tap Jimenez (2014) downsample pyramid with Karis average on pass 0.
    SDL_GPUTexture* sourceTexture = hdrSceneTexture_;
    std::uint32_t sourceWidth = sceneWidthPixels_;
    std::uint32_t sourceHeight = sceneHeightPixels_;
    for (std::size_t mipIndex = 0U; mipIndex < hdrBloomMipCount; ++mipIndex) {
        const BloomMipTarget& destinationMip = bloomMips_[mipIndex];
        const SDL_GPUColorTargetInfo colorTarget{
            .texture = destinationMip.texture,
            .load_op = SDL_GPU_LOADOP_DONT_CARE,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(commands, &colorTarget, 1U, nullptr);
        if (pass == nullptr) {
            return false;
        }
        const HdrBloomDownsampleUniforms downsampleUniforms{
            .texelSizeAndFlags =
                {
                    1.0f / static_cast<float>(sourceWidth),
                    1.0f / static_cast<float>(sourceHeight),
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
        };
        const SDL_GPUTextureSamplerBinding sourceBinding{sourceTexture, linearClampSampler_};
        SDL_BindGPUGraphicsPipeline(pass, downsamplePipeline_);
        SDL_BindGPUFragmentSamplers(pass, 0U, &sourceBinding, 1U);
        SDL_PushGPUFragmentUniformData(commands, 0U, &downsampleUniforms, sizeof(downsampleUniforms));
        SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(pass);

        sourceTexture = destinationMip.texture;
        sourceWidth = destinationMip.widthPixels;
        sourceHeight = destinationMip.heightPixels;
    }

    // 2. Progressive 9-tap tent upsample pyramid with additive optical scatter accumulation.
    for (std::size_t mipIndex = hdrBloomMipCount - 1U; mipIndex > 0U; --mipIndex) {
        const BloomMipTarget& coarseMip = bloomMips_[mipIndex];
        const BloomMipTarget& fineMip = bloomMips_[mipIndex - 1U];
        const SDL_GPUColorTargetInfo colorTarget{
            .texture = fineMip.texture,
            .load_op = SDL_GPU_LOADOP_LOAD,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(commands, &colorTarget, 1U, nullptr);
        if (pass == nullptr) {
            return false;
        }
        const HdrBloomUpsampleUniforms upsampleUniforms{
            .texelSizeAndWeights =
                {
                    1.0f / static_cast<float>(coarseMip.widthPixels),
                    1.0f / static_cast<float>(coarseMip.heightPixels),
                    hdrBloomFilterRadiusTexels,
                    hdrBloomUpsampleScatterWeight,
                },
        };
        const SDL_GPUTextureSamplerBinding coarseBinding{coarseMip.texture, linearClampSampler_};
        SDL_BindGPUGraphicsPipeline(pass, upsamplePipeline_);
        SDL_BindGPUFragmentSamplers(pass, 0U, &coarseBinding, 1U);
        SDL_PushGPUFragmentUniformData(commands, 0U, &upsampleUniforms, sizeof(upsampleUniforms));
        SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(pass);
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
        .bloomParameters = {bloomIntensity, exposureScale, 0.0f, 0.0f},
    };
    const std::array<SDL_GPUTextureSamplerBinding, 2U> bindings{{
        {hdrSceneTexture_, linearClampSampler_},
        {bloomMips_[0U].texture, linearClampSampler_},
    }};
    SDL_BindGPUGraphicsPipeline(resolvePass, compositePipeline);
    SDL_BindGPUFragmentSamplers(resolvePass, 0U, bindings.data(), static_cast<std::uint32_t>(bindings.size()));
    SDL_PushGPUFragmentUniformData(commands, 0U, &compositeUniforms, sizeof(compositeUniforms));
    SDL_DrawGPUPrimitives(resolvePass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(resolvePass);
    return true;
}

} // namespace derivean::render::world
