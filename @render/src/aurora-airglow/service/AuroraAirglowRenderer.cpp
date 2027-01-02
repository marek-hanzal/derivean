// Cohesive RAII Aurora Borealis & Night-Sky Airglow compute renderer (338 lines; single RAII service managing 3
// compute pipelines, ping-pong half-resolution sky layer, 128x128 octahedral water-reflection hemisphere map, 80-byte
// directional GI lobe buffer, lazy zero-daytime allocation, and submission-safe rollback).
#include "aurora-airglow/service/AuroraAirglowRenderer.hpp"

#include "aurora-airglow/constant/AuroraAirglowConstants.hpp"
#include "aurora-airglow/fn/AuroraAirglowGpuResourceHelpers.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/BlueNoiseDitherTable.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"

#include <array>
#include <chrono>

namespace derivean::render::auroraAirglow {

AuroraAirglowRenderer::~AuroraAirglowRenderer() {
    release();
}

bool AuroraAirglowRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }
    const SDL_GPUSamplerCreateInfo repeatSamplerDescription{
        .min_filter = SDL_GPU_FILTER_NEAREST,
        .mag_filter = SDL_GPU_FILTER_NEAREST,
        .mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST,
        .address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT,
        .address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT,
        .address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_REPEAT,
    };
    nearestRepeatSampler_ = SDL_CreateGPUSampler(device_, &repeatSamplerDescription);
    layerBakePipeline_ = graphicsDevice.acquireCachedComputePipeline(auroraLayerBakePipelineSpecification);
    hemisphereBakePipeline_ = graphicsDevice.acquireCachedComputePipeline(auroraHemisphereBakePipelineSpecification);
    irradianceReducePipeline_ =
        graphicsDevice.acquireCachedComputePipeline(auroraIrradianceReducePipelineSpecification);
    fallbackBlackTexture_ = device::createTexture2d(device_, 1U, 1U, auroraRadianceTextureFormat,
                                                    SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
    const SDL_GPUBufferCreateInfo fallbackBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = auroraIrradianceLobesBufferByteSize,
        .props = 0U,
    };
    fallbackZeroLobesBuffer_ = SDL_CreateGPUBuffer(device_, &fallbackBufferDescription);
    if (nearestRepeatSampler_ == nullptr || layerBakePipeline_ == nullptr || hemisphereBakePipeline_ == nullptr ||
        irradianceReducePipeline_ == nullptr || fallbackBlackTexture_ == nullptr ||
        fallbackZeroLobesBuffer_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void AuroraAirglowRenderer::releaseLayerTextures() noexcept {
    for (SDL_GPUTexture*& texture : layerTextures_) {
        device::releaseTextureIfValid(device_, texture);
    }
    layerWidthPixels_ = layerHeightPixels_ = 0U;
    committedHistory_.valid = stagedHistory_.valid = false;
}

void AuroraAirglowRenderer::release() noexcept {
    releaseLayerTextures();
    device::releaseTextureIfValid(device_, fallbackBlackTexture_);
    device::releaseTextureIfValid(device_, blueNoiseTexture_);
    device::releaseTextureIfValid(device_, hemisphereRadianceTexture_);
    if (device_ != nullptr) {
        if (fallbackZeroLobesBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, fallbackZeroLobesBuffer_);
        }
        if (irradianceLobesBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, irradianceLobesBuffer_);
        }
        if (nearestRepeatSampler_ != nullptr) {
            SDL_ReleaseGPUSampler(device_, nearestRepeatSampler_);
        }
    }
    fallbackZeroLobesBuffer_ = irradianceLobesBuffer_ = nullptr;
    nearestRepeatSampler_ = linearClampSampler_ = nullptr;
    layerBakePipeline_ = hemisphereBakePipeline_ = irradianceReducePipeline_ = nullptr;
    device_ = nullptr;
    currentWriteIndex_ = committedWriteIndex_ = 0U;
    fallbacksUploaded_ = pendingFallbacksUpload_ = blueNoiseUploaded_ = pendingBlueNoiseUpload_ = activeThisFrame_ =
        pendingCommitHistory_ = false;
    committedHistory_ = stagedHistory_ = {};
    lastEncodeMilliseconds_ = 0.0;
}

void AuroraAirglowRenderer::resetFrameInactive() noexcept {
    activeThisFrame_ = false;
    pendingCommitHistory_ = false;
    lastEncodeMilliseconds_ = 0.0;
}

void AuroraAirglowRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (pendingFallbacksUpload_) {
            fallbacksUploaded_ = true;
        }
        if (pendingBlueNoiseUpload_) {
            blueNoiseUploaded_ = true;
        }
        if (pendingCommitHistory_) {
            committedHistory_ = stagedHistory_;
            committedWriteIndex_ = currentWriteIndex_;
        }
    } else {
        if (pendingFallbacksUpload_) {
            fallbacksUploaded_ = false;
        }
        if (pendingBlueNoiseUpload_) {
            blueNoiseUploaded_ = false;
        }
        currentWriteIndex_ = committedWriteIndex_;
        activeThisFrame_ = false;
    }
    pendingFallbacksUpload_ = pendingBlueNoiseUpload_ = pendingCommitHistory_ = false;
}

bool AuroraAirglowRenderer::ensureFallbacksUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbacksUploaded_ || pendingFallbacksUpload_) {
        return true;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackBlackTexture_, 0.0f) ||
        !detail::uploadZeroedStorageBuffer(device_, commandBuffer, fallbackZeroLobesBuffer_,
                                           auroraIrradianceLobesBufferByteSize)) {
        return false;
    }
    pendingFallbacksUpload_ = true;
    return true;
}

bool AuroraAirglowRenderer::ensureActiveTargetsAllocated(SDL_GPUCommandBuffer* commandBuffer,
                                                         std::uint32_t layerWidthPixels,
                                                         std::uint32_t layerHeightPixels) noexcept {
    if (blueNoiseTexture_ == nullptr) {
        const SDL_GPUTextureCreateInfo blueNoiseDescription{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
            .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
            .width = filmicPostProcess::blueNoiseDitherDimension,
            .height = filmicPostProcess::blueNoiseDitherDimension,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        blueNoiseTexture_ = SDL_CreateGPUTexture(device_, &blueNoiseDescription);
        if (blueNoiseTexture_ == nullptr) {
            return false;
        }
    }
    if (!blueNoiseUploaded_ && !pendingBlueNoiseUpload_) {
        if (!detail::uploadBlueNoiseTexture(device_, commandBuffer, blueNoiseTexture_)) {
            return false;
        }
        pendingBlueNoiseUpload_ = true;
    }
    if (hemisphereRadianceTexture_ == nullptr) {
        hemisphereRadianceTexture_ = detail::createComputeSampledRadianceTexture(
            device_, auroraHemisphereMapDimensionPixels, auroraHemisphereMapDimensionPixels);
        if (hemisphereRadianceTexture_ == nullptr) {
            return false;
        }
    }
    if (irradianceLobesBuffer_ == nullptr) {
        const SDL_GPUBufferCreateInfo lobesDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            .size = auroraIrradianceLobesBufferByteSize,
            .props = 0U,
        };
        irradianceLobesBuffer_ = SDL_CreateGPUBuffer(device_, &lobesDescription);
        if (irradianceLobesBuffer_ == nullptr) {
            return false;
        }
    }
    if (layerTextures_[0U] == nullptr || layerTextures_[1U] == nullptr || layerWidthPixels_ != layerWidthPixels ||
        layerHeightPixels_ != layerHeightPixels) {
        releaseLayerTextures();
        layerTextures_[0U] = detail::createComputeSampledRadianceTexture(device_, layerWidthPixels, layerHeightPixels);
        layerTextures_[1U] = detail::createComputeSampledRadianceTexture(device_, layerWidthPixels, layerHeightPixels);
        if (layerTextures_[0U] == nullptr || layerTextures_[1U] == nullptr) {
            releaseLayerTextures();
            return false;
        }
        layerWidthPixels_ = layerWidthPixels;
        layerHeightPixels_ = layerHeightPixels;
    }
    return true;
}

bool AuroraAirglowRenderer::prepareAndRecordPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                   const world::PlanetSurfacePreparedFrame& preparedFrame,
                                                   const world::PlanetSurfaceSkyUniforms& skyUniforms,
                                                   std::uint32_t viewportWidthPixels,
                                                   std::uint32_t viewportHeightPixels) noexcept {
    activeThisFrame_ = false;
    pendingCommitHistory_ = false;
    lastEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    if (!ensureFallbacksUploaded(commandBuffer)) {
        return false;
    }
    if (!shouldDispatchAuroraAirglow(skyUniforms)) {
        stagedHistory_ = committedHistory_;
        stagedHistory_.valid = false;
        pendingCommitHistory_ = true;
        return true;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    const auto [layerWidthPixels, layerHeightPixels] =
        resolveAuroraLayerDimensions(viewportWidthPixels, viewportHeightPixels);
    if (!ensureActiveTargetsAllocated(commandBuffer, layerWidthPixels, layerHeightPixels)) {
        return false;
    }
    const bool historyValid = isAuroraTemporalHistoryCompatible(committedHistory_, preparedFrame, skyUniforms,
                                                                layerWidthPixels, layerHeightPixels);
    const std::uint32_t readHistoryIndex = committedWriteIndex_;
    const std::uint32_t writeTargetIndex = historyValid ? (1U - readHistoryIndex) : 0U;
    const AuroraAirglowPassUniforms passUniforms = buildAuroraAirglowPassUniforms(
        preparedFrame, skyUniforms, committedHistory_, layerWidthPixels, layerHeightPixels, historyValid);

    // 1. Half-resolution temporally reprojected sky aurora & airglow pass + 128x128 octahedral hemisphere pass.
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 1U> layerWriteBinding{
        {{.texture = layerTextures_[writeTargetIndex], .mip_level = 0U, .layer = 0U, .cycle = true}}};
    SDL_GPUComputePass* layerPass = SDL_BeginGPUComputePass(commandBuffer, layerWriteBinding.data(), 1U, nullptr, 0U);
    if (layerPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(layerPass, layerBakePipeline_);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> layerSamplers{{
        {historyValid ? layerTextures_[readHistoryIndex] : fallbackBlackTexture_, linearClampSampler_},
        {blueNoiseTexture_, nearestRepeatSampler_},
    }};
    SDL_BindGPUComputeSamplers(layerPass, 0U, layerSamplers.data(), static_cast<std::uint32_t>(layerSamplers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    SDL_DispatchGPUCompute(
        layerPass, (layerWidthPixels + auroraLayerComputeThreadGroupSize - 1U) / auroraLayerComputeThreadGroupSize,
        (layerHeightPixels + auroraLayerComputeThreadGroupSize - 1U) / auroraLayerComputeThreadGroupSize, 1U);
    SDL_EndGPUComputePass(layerPass);

    const std::array<SDL_GPUStorageTextureReadWriteBinding, 1U> hemisphereWriteBinding{
        {{.texture = hemisphereRadianceTexture_, .mip_level = 0U, .layer = 0U, .cycle = true}}};
    SDL_GPUComputePass* hemispherePass =
        SDL_BeginGPUComputePass(commandBuffer, hemisphereWriteBinding.data(), 1U, nullptr, 0U);
    if (hemispherePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(hemispherePass, hemisphereBakePipeline_);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    const std::uint32_t hemisphereGroups =
        (auroraHemisphereMapDimensionPixels + auroraHemisphereComputeThreadGroupSize - 1U) /
        auroraHemisphereComputeThreadGroupSize;
    SDL_DispatchGPUCompute(hemispherePass, hemisphereGroups, hemisphereGroups, 1U);
    SDL_EndGPUComputePass(hemispherePass);

    // 2. Single-workgroup solid-angle reduction from 128x128 hemisphere map into 5 directional GI lobes (80 bytes).
    const SDL_GPUStorageBufferReadWriteBinding lobesWriteBinding{irradianceLobesBuffer_, true, 0U, 0U, 0U};
    SDL_GPUComputePass* reducePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &lobesWriteBinding, 1U);
    if (reducePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(reducePass, irradianceReducePipeline_);
    const SDL_GPUTextureSamplerBinding hemisphereSampler{hemisphereRadianceTexture_, linearClampSampler_};
    SDL_BindGPUComputeSamplers(reducePass, 0U, &hemisphereSampler, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    SDL_DispatchGPUCompute(reducePass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(reducePass);

    currentWriteIndex_ = writeTargetIndex;
    stagedHistory_ = AuroraTemporalCameraState{
        .previousWorldLook = {skyUniforms.worldLookAndExposure.x, skyUniforms.worldLookAndExposure.y,
                              skyUniforms.worldLookAndExposure.z},
        .previousWorldRight = {skyUniforms.worldRight.x, skyUniforms.worldRight.y, skyUniforms.worldRight.z},
        .previousWorldUp = {skyUniforms.worldUp.x, skyUniforms.worldUp.y, skyUniforms.worldUp.z},
        .previousObserverPositionMeters = {skyUniforms.observerPositionMeters.x, skyUniforms.observerPositionMeters.y,
                                           skyUniforms.observerPositionMeters.z},
        .landingGeneration = preparedFrame.landingGeneration,
        .layerWidthPixels = layerWidthPixels,
        .layerHeightPixels = layerHeightPixels,
        .frameIndex = (committedHistory_.frameIndex + 1U) & 0x0FFFU,
        .valid = true,
    };
    activeThisFrame_ = true;
    pendingCommitHistory_ = true;
    lastEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    return true;
}

std::size_t AuroraAirglowRenderer::allocatedGpuBytes() const noexcept {
    std::size_t totalBytes = 0U;
    if (fallbackBlackTexture_ != nullptr) {
        totalBytes += auroraRadianceTextureBytesPerTexel;
    }
    if (fallbackZeroLobesBuffer_ != nullptr) {
        totalBytes += auroraIrradianceLobesBufferByteSize;
    }
    if (blueNoiseTexture_ != nullptr) {
        totalBytes += filmicPostProcess::blueNoiseDitherRgba8Pixels.size();
    }
    for (SDL_GPUTexture* texture : layerTextures_) {
        if (texture != nullptr) {
            totalBytes += static_cast<std::size_t>(layerWidthPixels_) * static_cast<std::size_t>(layerHeightPixels_) *
                          auroraRadianceTextureBytesPerTexel;
        }
    }
    if (hemisphereRadianceTexture_ != nullptr) {
        totalBytes += static_cast<std::size_t>(auroraHemisphereMapDimensionPixels) *
                      static_cast<std::size_t>(auroraHemisphereMapDimensionPixels) * auroraRadianceTextureBytesPerTexel;
    }
    if (irradianceLobesBuffer_ != nullptr) {
        totalBytes += auroraIrradianceLobesBufferByteSize;
    }
    return totalBytes;
}

AuroraAirglowTelemetry AuroraAirglowRenderer::telemetry() const noexcept {
    return AuroraAirglowTelemetry{
        .auroraAirglowEncodeMilliseconds = lastEncodeMilliseconds_,
        .layerWidthPixels = activeThisFrame_ ? layerWidthPixels_ : 0U,
        .layerHeightPixels = activeThisFrame_ ? layerHeightPixels_ : 0U,
        .allocatedGpuBytes = allocatedGpuBytes(),
        .auroraAirglowActive = activeThisFrame_,
    };
}

} // namespace derivean::render::auroraAirglow
