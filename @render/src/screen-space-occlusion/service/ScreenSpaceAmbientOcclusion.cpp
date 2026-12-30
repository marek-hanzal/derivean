#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "screen-space-occlusion/constant/ScreenSpaceOcclusionSettings.hpp"
#include "screen-space-occlusion/fn/CreateScreenSpaceOcclusionResources.hpp"
#include "screen-space-occlusion/schema/ScreenSpaceOcclusionComputeUniforms.hpp"
#include "screen-space-occlusion/schema/ScreenSpaceOcclusionFilterUniforms.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean::render::world {

ScreenSpaceAmbientOcclusion::~ScreenSpaceAmbientOcclusion() {
    release();
}

void ScreenSpaceAmbientOcclusion::releaseHalfResolutionTextures() noexcept {
    if (device_ != nullptr) {
        if (rawOcclusionAndDepthTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, rawOcclusionAndDepthTexture_);
        }
        if (filteredOcclusionTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, filteredOcclusionTexture_);
        }
    }
    rawOcclusionAndDepthTexture_ = nullptr;
    filteredOcclusionTexture_ = nullptr;
    halfWidthPixels_ = 0U;
    halfHeightPixels_ = 0U;
    activeThisFrame_ = false;
}

void ScreenSpaceAmbientOcclusion::release() noexcept {
    releaseHalfResolutionTextures();
    if (device_ != nullptr && fallbackWhiteTexture_ != nullptr) {
        SDL_ReleaseGPUTexture(device_, fallbackWhiteTexture_);
    }
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    computeOcclusionPipeline_ = nullptr;
    computeVisibilityOcclusionPipeline_ = nullptr;
    filterOcclusionPipeline_ = nullptr;
    fallbackWhiteTexture_ = nullptr;
    filteredFormat_ = SDL_GPU_TEXTUREFORMAT_R8_UNORM;
    activeThisFrame_ = false;
    lastEncodeMilliseconds_ = 0.0;
}

bool ScreenSpaceAmbientOcclusion::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    fallbackWhiteTexture_ = createSinglePixelWhiteOcclusionFallback(graphicsDevice);
    filteredFormat_ = selectFilteredScreenOcclusionFormat(device_);
    computeOcclusionPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/screen-space-occlusion/ComputeScreenSpaceOcclusion.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = screenSpaceOcclusionComputeThreadGroupSize,
        .threadCountY = screenSpaceOcclusionComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    computeVisibilityOcclusionPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/screen-space-occlusion/ComputeScreenSpaceOcclusionVisibility.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = screenSpaceOcclusionComputeThreadGroupSize,
        .threadCountY = screenSpaceOcclusionComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    filterOcclusionPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/screen-space-occlusion/FilterScreenSpaceOcclusion.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = screenSpaceOcclusionComputeThreadGroupSize,
        .threadCountY = screenSpaceOcclusionComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    if (nearestClampSampler_ == nullptr || fallbackWhiteTexture_ == nullptr || computeOcclusionPipeline_ == nullptr ||
        computeVisibilityOcclusionPipeline_ == nullptr || filterOcclusionPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

bool ScreenSpaceAmbientOcclusion::ensureHalfResolutionTextures(std::uint32_t halfWidthPixels,
                                                               std::uint32_t halfHeightPixels) noexcept {
    if (device_ == nullptr || halfWidthPixels == 0U || halfHeightPixels == 0U) {
        return false;
    }
    if (rawOcclusionAndDepthTexture_ != nullptr && filteredOcclusionTexture_ != nullptr &&
        halfWidthPixels_ == halfWidthPixels && halfHeightPixels_ == halfHeightPixels) {
        return true;
    }
    releaseHalfResolutionTextures();
    constexpr SDL_GPUTextureUsageFlags rawOcclusionUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    const SDL_GPUTextureFormat rawOcclusionFormat =
        SDL_GPUTextureSupportsFormat(device_, SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT, SDL_GPU_TEXTURETYPE_2D,
                                     rawOcclusionUsage)
            ? SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT
            : SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT;
    rawOcclusionAndDepthTexture_ =
        createScreenSpaceOcclusionTexture2d(device_, halfWidthPixels, halfHeightPixels, rawOcclusionFormat);
    filteredOcclusionTexture_ =
        createScreenSpaceOcclusionTexture2d(device_, halfWidthPixels, halfHeightPixels, filteredFormat_);
    if (rawOcclusionAndDepthTexture_ == nullptr || filteredOcclusionTexture_ == nullptr) {
        releaseHalfResolutionTextures();
        return false;
    }
    halfWidthPixels_ = halfWidthPixels;
    halfHeightPixels_ = halfHeightPixels;
    return true;
}

bool ScreenSpaceAmbientOcclusion::computeOcclusionInternal(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* depthTarget, SDL_GPUBuffer* visibilityDepthBuffer,
    std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels, const std::optional<SDL_Rect>& viewport,
    float verticalFieldOfViewRadians, float aspectRatio, float nearPlaneMeters, float farPlaneMeters) noexcept {
    activeThisFrame_ = false;
    const bool useVisibilityBuffer = visibilityDepthBuffer != nullptr;
    if (device_ == nullptr || commandBuffer == nullptr || depthWidthPixels == 0U || depthHeightPixels == 0U ||
        filterOcclusionPipeline_ == nullptr ||
        (useVisibilityBuffer ? (computeVisibilityOcclusionPipeline_ == nullptr)
                             : (depthTarget == nullptr || computeOcclusionPipeline_ == nullptr))) {
        return false;
    }
    const auto started = std::chrono::steady_clock::now();
    const std::uint32_t halfWidthPixels = std::max(1U, (depthWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (depthHeightPixels + 1U) / 2U);
    if (!ensureHalfResolutionTextures(halfWidthPixels, halfHeightPixels)) {
        return false;
    }

    const bool clampToViewportBounds =
        viewport && viewport->x >= 0 && viewport->y >= 0 && viewport->w > 0 && viewport->h > 0;
    const std::uint32_t activeHalfWidthPixels =
        clampToViewportBounds
            ? std::min(halfWidthPixels, std::max(1U, (static_cast<std::uint32_t>(viewport->x + viewport->w) + 1U) / 2U))
            : halfWidthPixels;
    const std::uint32_t activeHalfHeightPixels =
        clampToViewportBounds
            ? std::min(halfHeightPixels,
                       std::max(1U, (static_cast<std::uint32_t>(viewport->y + viewport->h) + 1U) / 2U))
            : halfHeightPixels;
    const ScreenSpaceOcclusionComputeUniforms computeUniforms = buildScreenSpaceOcclusionComputeUniforms(
        depthWidthPixels, depthHeightPixels, activeHalfWidthPixels, activeHalfHeightPixels, viewport,
        verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters);
    const ScreenSpaceOcclusionFilterUniforms filterUniforms{
        .inverseHalfSizeAndFadeEnd =
            {
                1.0f / static_cast<float>(halfWidthPixels),
                1.0f / static_cast<float>(halfHeightPixels),
                screenSpaceOcclusionFadeEndMeters,
                0.0f,
            },
        .halfResolutionDimensions = {activeHalfWidthPixels, activeHalfHeightPixels, 0U, 0U},
    };
    const std::uint32_t groupCountX = computeScreenSpaceOcclusionGroupCount(activeHalfWidthPixels);
    const std::uint32_t groupCountY = computeScreenSpaceOcclusionGroupCount(activeHalfHeightPixels);

    const bool rawPassDispatched =
        useVisibilityBuffer
            ? dispatchVisibilityDepthOcclusionComputePass(
                  commandBuffer, computeVisibilityOcclusionPipeline_, visibilityDepthBuffer,
                  rawOcclusionAndDepthTexture_, &computeUniforms, sizeof(computeUniforms), groupCountX, groupCountY)
            : dispatchSingleSamplerOcclusionComputePass(
                  commandBuffer, computeOcclusionPipeline_, depthTarget, nearestClampSampler_,
                  rawOcclusionAndDepthTexture_, &computeUniforms, sizeof(computeUniforms), groupCountX, groupCountY);
    if (!rawPassDispatched ||
        !dispatchSingleSamplerOcclusionComputePass(
            commandBuffer, filterOcclusionPipeline_, rawOcclusionAndDepthTexture_, nearestClampSampler_,
            filteredOcclusionTexture_, &filterUniforms, sizeof(filterUniforms), groupCountX, groupCountY)) {
        return false;
    }

    activeThisFrame_ = true;
    lastEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool ScreenSpaceAmbientOcclusion::computeOcclusion(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* depthTarget,
                                                   std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels,
                                                   const std::optional<SDL_Rect>& viewport,
                                                   float verticalFieldOfViewRadians, float aspectRatio,
                                                   float nearPlaneMeters, float farPlaneMeters) noexcept {
    return computeOcclusionInternal(commandBuffer, depthTarget, nullptr, depthWidthPixels, depthHeightPixels, viewport,
                                    verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters);
}

bool ScreenSpaceAmbientOcclusion::computeOcclusionFromVisibilityDepth(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer, std::uint32_t depthWidthPixels,
    std::uint32_t depthHeightPixels, const std::optional<SDL_Rect>& viewport, float verticalFieldOfViewRadians,
    float aspectRatio, float nearPlaneMeters, float farPlaneMeters) noexcept {
    return computeOcclusionInternal(commandBuffer, nullptr, visibilityDepthBuffer, depthWidthPixels, depthHeightPixels,
                                    viewport, verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters);
}

void ScreenSpaceAmbientOcclusion::setInactive() noexcept {
    activeThisFrame_ = false;
    lastEncodeMilliseconds_ = 0.0;
}

void ScreenSpaceAmbientOcclusion::bind(SDL_GPURenderPass* renderPass, std::uint32_t slotIndex) const noexcept {
    if (renderPass == nullptr || linearClampSampler_ == nullptr) {
        return;
    }
    SDL_GPUTexture* boundTexture =
        (activeThisFrame_ && filteredOcclusionTexture_ != nullptr) ? filteredOcclusionTexture_ : fallbackWhiteTexture_;
    if (boundTexture == nullptr) {
        return;
    }
    const SDL_GPUTextureSamplerBinding occlusionBinding{boundTexture, linearClampSampler_};
    SDL_BindGPUFragmentSamplers(renderPass, slotIndex, &occlusionBinding, 1U);
}

glm::vec4 ScreenSpaceAmbientOcclusion::samplingCoordinateScaleAndActive() const noexcept {
    if (!activeThisFrame_ || filteredOcclusionTexture_ == nullptr || halfWidthPixels_ == 0U ||
        halfHeightPixels_ == 0U) {
        return {0.0f, 0.0f, 0.0f, 0.0f};
    }
    return {
        0.5f / static_cast<float>(halfWidthPixels_),
        0.5f / static_cast<float>(halfHeightPixels_),
        1.0f,
        0.0f,
    };
}

} // namespace derivean::render::world
