// Cohesive RAII Volumetric Froxel Fog renderer (494 lines; single RAII service managing 2 compute pipelines, fullscreen
// linear radiative-transfer apply pass, lazy 160x90x64 RGBA16F ping-pong volumes, 64^3 STBN volume, 32-light buffer,
// and submission-safe temporal rollback).
#include "volumetric-fog/service/VolumetricFogRenderer.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "volumetric-fog/fn/BuildSpatiotemporalBlueNoiseVolume.hpp"
#include "volumetric-fog/fn/BuildVolumetricFogLocalLights.hpp"
#include "volumetric-fog/fn/BuildVolumetricFogUniforms.hpp"
#include "volumetric-fog/fn/VolumetricFogResourceHelpers.hpp"

#include <array>
#include <chrono>
#include <cstring>
#include <span>

namespace derivean::render::volumetricFog {

VolumetricFogRenderer::~VolumetricFogRenderer() {
    release();
}

bool VolumetricFogRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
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
    const SDL_GPUSamplerCreateInfo repeatSamplerDescription{
        .min_filter = SDL_GPU_FILTER_NEAREST,
        .mag_filter = SDL_GPU_FILTER_NEAREST,
        .mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST,
        .address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT,
        .address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT,
        .address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_REPEAT,
    };
    nearestRepeatSampler_ = SDL_CreateGPUSampler(device_, &repeatSamplerDescription);
    injectPipeline_ = graphicsDevice.acquireCachedComputePipeline(volumetricFogInjectPipelineSpecification);
    integratePipeline_ = graphicsDevice.acquireCachedComputePipeline(volumetricFogIntegratePipelineSpecification);
    fallbackIdentity3dTexture_ = detail::createVolumetricFogTexture3d(device_, volumetricFogVolumeTextureFormat,
                                                                      SDL_GPU_TEXTUREUSAGE_SAMPLER, 1U, 1U, 1U);
    if (nearestRepeatSampler_ == nullptr || injectPipeline_ == nullptr || integratePipeline_ == nullptr ||
        fallbackIdentity3dTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void VolumetricFogRenderer::release() noexcept {
    for (SDL_GPUTexture*& volumeTexture : volumeTextures_) {
        device::releaseTextureIfValid(device_, volumeTexture);
    }
    device::releaseTextureIfValid(device_, spatiotemporalBlueNoiseTexture_);
    device::releaseTextureIfValid(device_, fallbackIdentity3dTexture_);
    device::releaseTextureIfValid(device_, fallbackZero2dTexture_);
    device::releaseTextureIfValid(device_, fallbackZero2dArrayTexture_);
    device::releaseTextureIfValid(device_, fallbackZeroUint3dTexture_);
    if (device_ != nullptr) {
        if (localLightsBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, localLightsBuffer_);
        }
        if (fallbackZeroStorageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, fallbackZeroStorageBuffer_);
        }
        if (nearestRepeatSampler_ != nullptr) {
            SDL_ReleaseGPUSampler(device_, nearestRepeatSampler_);
        }
    }
    localLightsBuffer_ = fallbackZeroStorageBuffer_ = nullptr;
    nearestRepeatSampler_ = linearClampSampler_ = nearestClampSampler_ = nullptr;
    injectPipeline_ = integratePipeline_ = nullptr;
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    baseFallbackUploaded_ = pendingBaseFallbackUpload_ = activeFallbacksUploaded_ = pendingActiveFallbacksUpload_ =
        activeThisFrame_ = integrateRecordedThisFrame_ = pendingCommitHistory_ = pendingInvalidateHistory_ =
            lastFrameTemporalReprojected_ = false;
    committedHistoryIndex_ = stagedIntegratedIndex_ = rollingFrameIndex_ = volumeAllocationCount_ =
        activeLocalLightCount_ = 0U;
    stagedWriteHistoryIndex_ = 1U;
    committedHistory_ = stagedHistory_ = {};
    currentApplyUniforms_ = {};
    lastEncodeMilliseconds_ = 0.0;
}

void VolumetricFogRenderer::invalidateHistory() noexcept {
    committedHistory_.valid = false;
    stagedHistory_.valid = false;
    lastFrameTemporalReprojected_ = false;
}

void VolumetricFogRenderer::resetFrameInactive() noexcept {
    activeThisFrame_ = false;
    integrateRecordedThisFrame_ = false;
    pendingCommitHistory_ = false;
    pendingInvalidateHistory_ = false;
    lastFrameTemporalReprojected_ = false;
    activeLocalLightCount_ = 0U;
    currentApplyUniforms_.exposureAndOutputFlags.z = 0.0f;
    lastEncodeMilliseconds_ = 0.0;
}

void VolumetricFogRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (pendingBaseFallbackUpload_) {
            baseFallbackUploaded_ = true;
        }
        if (pendingActiveFallbacksUpload_) {
            activeFallbacksUploaded_ = true;
        }
        if (pendingInvalidateHistory_) {
            committedHistory_.valid = false;
        } else if (pendingCommitHistory_) {
            committedHistory_ = stagedHistory_;
            committedHistoryIndex_ = stagedWriteHistoryIndex_;
            rollingFrameIndex_ = (rollingFrameIndex_ + 1U) & 0xFFFFU;
        }
    } else {
        if (pendingBaseFallbackUpload_) {
            baseFallbackUploaded_ = false;
        }
        if (pendingActiveFallbacksUpload_) {
            activeFallbacksUploaded_ = false;
        }
        activeThisFrame_ = false;
        integrateRecordedThisFrame_ = false;
    }
    pendingBaseFallbackUpload_ = pendingActiveFallbacksUpload_ = pendingCommitHistory_ = pendingInvalidateHistory_ =
        false;
}

bool VolumetricFogRenderer::ensureBaseFallbackUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (baseFallbackUploaded_ || pendingBaseFallbackUpload_) {
        return true;
    }
    unifiedMemory::UnifiedMemoryUploadBatch uploadBatch = graphicsDevice_->unifiedMemoryUploadRing().beginBatch();
    if (!detail::queueTexture3dUploadBytes(uploadBatch, fallbackIdentity3dTexture_, 1U, 1U, 1U,
                                           detail::identityFroxelHalf4Texel.data(),
                                           static_cast<std::uint32_t>(sizeof(detail::identityFroxelHalf4Texel))) ||
        !uploadBatch.flush(commandBuffer)) {
        return false;
    }
    pendingBaseFallbackUpload_ = true;
    return true;
}

bool VolumetricFogRenderer::ensureActiveResourcesAllocated(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (volumeTextures_[0U] == nullptr || volumeTextures_[1U] == nullptr) {
        for (SDL_GPUTexture*& volumeTexture : volumeTextures_) {
            if (volumeTexture == nullptr) {
                volumeTexture = detail::createVolumetricFogTexture3d(
                    device_, volumetricFogVolumeTextureFormat,
                    SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
                    volumetricFogGridWidthTexels, volumetricFogGridHeightTexels, volumetricFogGridDepthSlices);
                if (volumeTexture == nullptr) {
                    return false;
                }
            }
        }
        ++volumeAllocationCount_;
    }
    if (spatiotemporalBlueNoiseTexture_ == nullptr) {
        spatiotemporalBlueNoiseTexture_ = detail::createVolumetricFogTexture3d(
            device_, spatiotemporalBlueNoiseTextureFormat, SDL_GPU_TEXTUREUSAGE_SAMPLER,
            spatiotemporalBlueNoiseDimension, spatiotemporalBlueNoiseDimension, spatiotemporalBlueNoiseDimension);
        if (spatiotemporalBlueNoiseTexture_ == nullptr) {
            return false;
        }
    }
    if (localLightsBuffer_ == nullptr) {
        const SDL_GPUBufferCreateInfo lightsBufferDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = static_cast<std::uint32_t>(sizeof(VolumetricFogLocalLight) * volumetricFogMaximumLocalLights),
            .props = 0U,
        };
        localLightsBuffer_ = SDL_CreateGPUBuffer(device_, &lightsBufferDescription);
        if (localLightsBuffer_ == nullptr) {
            return false;
        }
    }
    if (fallbackZero2dTexture_ == nullptr) {
        fallbackZero2dTexture_ =
            device::createTexture2d(device_, 1U, 1U, volumetricFogVolumeTextureFormat, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    }
    if (fallbackZero2dArrayTexture_ == nullptr) {
        fallbackZero2dArrayTexture_ = device::createFallbackTexture2dArray(device_, volumetricFogVolumeTextureFormat);
    }
    if (fallbackZeroUint3dTexture_ == nullptr) {
        fallbackZeroUint3dTexture_ = detail::createVolumetricFogTexture3d(
            device_, SDL_GPU_TEXTUREFORMAT_R32_UINT, SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ, 1U, 1U, 1U);
    }
    if (fallbackZeroStorageBuffer_ == nullptr) {
        const SDL_GPUBufferCreateInfo zeroBufferDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = detail::fallbackZeroStorageBufferByteSize,
            .props = 0U,
        };
        fallbackZeroStorageBuffer_ = SDL_CreateGPUBuffer(device_, &zeroBufferDescription);
    }
    if (fallbackZero2dTexture_ == nullptr || fallbackZero2dArrayTexture_ == nullptr ||
        fallbackZeroUint3dTexture_ == nullptr || fallbackZeroStorageBuffer_ == nullptr) {
        return false;
    }
    if (!activeFallbacksUploaded_ && !pendingActiveFallbacksUpload_) {
        constexpr std::array<std::uint16_t, 4U> zeroHalf4{0U, 0U, 0U, 0U};
        constexpr std::uint32_t zeroUint = 0U;
        std::array<std::uint8_t, detail::fallbackZeroStorageBufferByteSize> zeroBytes{};
        unifiedMemory::UnifiedMemoryUploadBatch uploadBatch = graphicsDevice_->unifiedMemoryUploadRing().beginBatch();
        auto* const blueNoiseUploadDestination = static_cast<std::uint8_t*>(uploadBatch.reserveTextureUpload(
            spatiotemporalBlueNoiseTexture_, spatiotemporalBlueNoiseDimension, spatiotemporalBlueNoiseDimension,
            spatiotemporalBlueNoiseDimension, static_cast<std::uint32_t>(spatiotemporalBlueNoiseVolumeBytes), 0U, 0U,
            spatiotemporalBlueNoiseDimension, spatiotemporalBlueNoiseDimension, false));
        if (blueNoiseUploadDestination == nullptr) {
            return false;
        }
        fillSpatiotemporalBlueNoiseVolumeBytes(
            std::span<std::uint8_t>{blueNoiseUploadDestination, spatiotemporalBlueNoiseVolumeBytes});
        const bool queued =
            detail::queueTexture3dUploadBytes(uploadBatch, fallbackZero2dTexture_, 1U, 1U, 1U, zeroHalf4.data(),
                                              static_cast<std::uint32_t>(sizeof(zeroHalf4))) &&
            detail::queueTexture3dUploadBytes(uploadBatch, fallbackZero2dArrayTexture_, 1U, 1U, 1U, zeroHalf4.data(),
                                              static_cast<std::uint32_t>(sizeof(zeroHalf4))) &&
            detail::queueTexture3dUploadBytes(uploadBatch, fallbackZeroUint3dTexture_, 1U, 1U, 1U, &zeroUint,
                                              static_cast<std::uint32_t>(sizeof(zeroUint))) &&
            uploadBatch.queueBufferUploadCopy(fallbackZeroStorageBuffer_, 0U, zeroBytes.data(),
                                              detail::fallbackZeroStorageBufferByteSize, false);
        if (!queued || !uploadBatch.flush(commandBuffer)) {
            return false;
        }
        pendingActiveFallbacksUpload_ = true;
    }
    return true;
}

bool VolumetricFogRenderer::prepareAndRecordInjectPass(const VolumetricFogPassInputs& inputs) noexcept {
    resetFrameInactive();
    if (device_ == nullptr || graphicsDevice_ == nullptr || inputs.commandBuffer == nullptr) {
        return false;
    }
    if (!ensureBaseFallbackUploaded(inputs.commandBuffer)) {
        return false;
    }
    if (!isVolumetricFogPassActive(inputs)) {
        currentApplyUniforms_ = buildVolumetricFogApplyUniforms(inputs, false);
        pendingInvalidateHistory_ = true;
        return true;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    if (!ensureActiveResourcesAllocated(inputs.commandBuffer)) {
        return false;
    }
    std::array<VolumetricFogLocalLight, volumetricFogMaximumLocalLights> localLights{};
    activeLocalLightCount_ = buildVolumetricFogLocalLights(
        *inputs.unjitteredSurfaceUniforms, inputs.explorer, inputs.explorerView, inputs.planetRadiusMeters,
        inputs.dynamicVoxels, inputs.volumetricPlumes, inputs.explicitLocalLights, localLights);
    if (!graphicsDevice_->unifiedMemoryUploadRing().uploadBuffer(
            inputs.commandBuffer, localLightsBuffer_, 0U, localLights.data(),
            static_cast<std::uint32_t>(sizeof(localLights)), true)) {
        return false;
    }

    bool temporalHistoryValid = false;
    const VolumetricFogInjectUniforms injectUniforms = buildVolumetricFogInjectUniforms(
        inputs, committedHistory_, rollingFrameIndex_, activeLocalLightCount_, temporalHistoryValid, stagedHistory_);
    const std::uint32_t readHistoryIndex = committedHistoryIndex_;
    const std::uint32_t writeHistoryIndex = 1U - readHistoryIndex;

    const SDL_GPUStorageTextureReadWriteBinding injectWriteBinding{
        .texture = volumeTextures_[writeHistoryIndex],
        .mip_level = 0U,
        .layer = 0U,
        .cycle = true,
    };
    SDL_GPUComputePass* injectPass =
        SDL_BeginGPUComputePass(inputs.commandBuffer, &injectWriteBinding, 1U, nullptr, 0U);
    if (injectPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(injectPass, injectPipeline_);
    SDL_GPUSampler* cloudSampler =
        inputs.volumetricCloudNoiseSampler != nullptr ? inputs.volumetricCloudNoiseSampler : linearClampSampler_;
    SDL_GPUSampler* clipmapSampler =
        inputs.surfaceLightingClipmapSampler != nullptr ? inputs.surfaceLightingClipmapSampler : linearClampSampler_;
    const std::array<SDL_GPUTextureSamplerBinding, 11U> injectSamplers{{
        {temporalHistoryValid ? volumeTextures_[readHistoryIndex] : fallbackIdentity3dTexture_, linearClampSampler_},
        {spatiotemporalBlueNoiseTexture_, nearestRepeatSampler_},
        {inputs.volumetricCloudShapeTexture != nullptr ? inputs.volumetricCloudShapeTexture
                                                       : fallbackIdentity3dTexture_,
         cloudSampler},
        {inputs.volumetricCloudDetailTexture != nullptr ? inputs.volumetricCloudDetailTexture
                                                        : fallbackIdentity3dTexture_,
         cloudSampler},
        {inputs.sparseSignedDistanceBrickAtlasTexture != nullptr ? inputs.sparseSignedDistanceBrickAtlasTexture
                                                                 : fallbackIdentity3dTexture_,
         linearClampSampler_},
        {inputs.virtualShadowPhysicalAtlasTexture != nullptr ? inputs.virtualShadowPhysicalAtlasTexture
                                                             : fallbackZero2dTexture_,
         nearestClampSampler_},
        {inputs.surfaceLightingClipmapHeightTexture != nullptr ? inputs.surfaceLightingClipmapHeightTexture
                                                               : fallbackZero2dArrayTexture_,
         clipmapSampler},
        {inputs.surfaceLightingClipmapIndirectTexture != nullptr ? inputs.surfaceLightingClipmapIndirectTexture
                                                                 : fallbackZero2dArrayTexture_,
         clipmapSampler},
        {inputs.atmosphereDirectTransmittanceTexture != nullptr ? inputs.atmosphereDirectTransmittanceTexture
                                                                : fallbackZero2dTexture_,
         linearClampSampler_},
        {inputs.radianceCascadesIndirectTexture != nullptr ? inputs.radianceCascadesIndirectTexture
                                                           : fallbackZero2dTexture_,
         linearClampSampler_},
        {inputs.hierarchicalDepthPyramidTexture != nullptr ? inputs.hierarchicalDepthPyramidTexture
                                                           : fallbackZero2dTexture_,
         nearestClampSampler_},
    }};
    SDL_BindGPUComputeSamplers(injectPass, 0U, injectSamplers.data(),
                               static_cast<std::uint32_t>(injectSamplers.size()));
    SDL_GPUTexture* indirectionTexture = inputs.sparseSignedDistanceIndirectionTexture != nullptr
                                             ? inputs.sparseSignedDistanceIndirectionTexture
                                             : fallbackZeroUint3dTexture_;
    SDL_BindGPUComputeStorageTextures(injectPass, 0U, &indirectionTexture, 1U);
    const std::array<SDL_GPUBuffer*, 6U> injectStorageBuffers{
        inputs.columnContextClipmapBuffer != nullptr ? inputs.columnContextClipmapBuffer : fallbackZeroStorageBuffer_,
        inputs.sparseSignedDistanceGridStateBuffer != nullptr ? inputs.sparseSignedDistanceGridStateBuffer
                                                              : fallbackZeroStorageBuffer_,
        inputs.virtualShadowPageTableBuffer != nullptr ? inputs.virtualShadowPageTableBuffer
                                                       : fallbackZeroStorageBuffer_,
        inputs.auroraAmbientIrradianceBuffer != nullptr ? inputs.auroraAmbientIrradianceBuffer
                                                        : fallbackZeroStorageBuffer_,
        localLightsBuffer_,
        inputs.volumetricBeerShadowBuffer != nullptr ? inputs.volumetricBeerShadowBuffer : fallbackZeroStorageBuffer_,
    };
    SDL_BindGPUComputeStorageBuffers(injectPass, 0U, injectStorageBuffers.data(),
                                     static_cast<std::uint32_t>(injectStorageBuffers.size()));

    const virtualShadowMaps::VirtualShadowMapUniforms fallbackVirtualShadowUniforms{};
    const virtualShadowMaps::VirtualShadowMapUniforms& virtualShadowUniforms =
        inputs.virtualShadowMapUniforms != nullptr ? *inputs.virtualShadowMapUniforms : fallbackVirtualShadowUniforms;
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.cameraFrameUniforms,
                                  sizeof(visibilityBuffer::VisibilityCameraFrameUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, inputs.unjitteredSurfaceUniforms,
                                  sizeof(world::PlanetSurfaceUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 2U, &virtualShadowUniforms, sizeof(virtualShadowUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 3U, &injectUniforms, sizeof(injectUniforms));
    SDL_DispatchGPUCompute(injectPass, volumetricFogGridWidthTexels / volumetricFogInjectThreadGroupX,
                           volumetricFogGridHeightTexels / volumetricFogInjectThreadGroupY,
                           volumetricFogGridDepthSlices / volumetricFogInjectThreadGroupZ);
    SDL_EndGPUComputePass(injectPass);

    stagedWriteHistoryIndex_ = writeHistoryIndex;
    stagedIntegratedIndex_ = readHistoryIndex;
    currentCameraFrameUniforms_ = *inputs.cameraFrameUniforms;
    currentIntegrateUniforms_ = buildVolumetricFogIntegrateUniforms(true);
    currentApplyUniforms_ = buildVolumetricFogApplyUniforms(inputs, true);
    activeThisFrame_ = true;
    lastFrameTemporalReprojected_ = temporalHistoryValid;
    pendingCommitHistory_ = true;
    lastEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    return true;
}

bool VolumetricFogRenderer::recordIntegratePass(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (!activeThisFrame_ || integrateRecordedThisFrame_) {
        return true;
    }
    if (device_ == nullptr || commandBuffer == nullptr || volumeTextures_[stagedWriteHistoryIndex_] == nullptr ||
        volumeTextures_[stagedIntegratedIndex_] == nullptr) {
        return false;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    const SDL_GPUStorageTextureReadWriteBinding integrateWriteBinding{
        .texture = volumeTextures_[stagedIntegratedIndex_],
        .mip_level = 0U,
        .layer = 0U,
        .cycle = true,
    };
    SDL_GPUComputePass* integratePass = SDL_BeginGPUComputePass(commandBuffer, &integrateWriteBinding, 1U, nullptr, 0U);
    if (integratePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(integratePass, integratePipeline_);
    const SDL_GPUTextureSamplerBinding sourceFroxelSampler{volumeTextures_[stagedWriteHistoryIndex_],
                                                           nearestClampSampler_};
    SDL_BindGPUComputeSamplers(integratePass, 0U, &sourceFroxelSampler, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &currentCameraFrameUniforms_, sizeof(currentCameraFrameUniforms_));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &currentIntegrateUniforms_, sizeof(currentIntegrateUniforms_));
    SDL_DispatchGPUCompute(
        integratePass,
        (volumetricFogGridWidthTexels + volumetricFogIntegrateThreadGroupX - 1U) / volumetricFogIntegrateThreadGroupX,
        (volumetricFogGridHeightTexels + volumetricFogIntegrateThreadGroupY - 1U) / volumetricFogIntegrateThreadGroupY,
        1U);
    SDL_EndGPUComputePass(integratePass);
    integrateRecordedThisFrame_ = true;
    lastEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    return true;
}

bool VolumetricFogRenderer::recordApplyPass(const VolumetricFogPassInputs& inputs) noexcept {
    if (!activeThisFrame_ || !integrateRecordedThisFrame_) {
        return true;
    }
    if (device_ == nullptr || graphicsDevice_ == nullptr || inputs.commandBuffer == nullptr ||
        inputs.activeSceneColorTarget == nullptr || inputs.sceneDepthTexture == nullptr) {
        return false;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    SDL_GPUGraphicsPipeline* applyPipeline =
        acquireVolumetricFogApplyPipeline(*graphicsDevice_, inputs.destinationColorFormat);
    if (applyPipeline == nullptr) {
        return false;
    }
    const SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = inputs.activeSceneColorTarget,
        .load_op = SDL_GPU_LOADOP_LOAD,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* applyPass = SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTargetInformation, 1U, nullptr);
    if (applyPass == nullptr) {
        return false;
    }
    if (inputs.activeSceneViewport && inputs.activeSceneViewport->w > 0 && inputs.activeSceneViewport->h > 0) {
        const SDL_GPUViewport viewport{
            .x = static_cast<float>(inputs.activeSceneViewport->x),
            .y = static_cast<float>(inputs.activeSceneViewport->y),
            .w = static_cast<float>(inputs.activeSceneViewport->w),
            .h = static_cast<float>(inputs.activeSceneViewport->h),
            .min_depth = 0.0f,
            .max_depth = 1.0f,
        };
        SDL_SetGPUViewport(applyPass, &viewport);
        SDL_SetGPUScissor(applyPass, &*inputs.activeSceneViewport);
    }
    SDL_BindGPUGraphicsPipeline(applyPass, applyPipeline);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> applySamplers{{
        {inputs.sceneDepthTexture, nearestClampSampler_},
        {integratedVolumeTextureOrFallback(), linearClampSampler_},
    }};
    SDL_BindGPUFragmentSamplers(applyPass, 0U, applySamplers.data(), static_cast<std::uint32_t>(applySamplers.size()));
    SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 0U, &currentApplyUniforms_, sizeof(currentApplyUniforms_));
    SDL_DrawGPUPrimitives(applyPass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(applyPass);
    lastEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    return true;
}

std::size_t VolumetricFogRenderer::allocatedGpuBytes() const noexcept {
    std::size_t totalBytes = 0U;
    for (SDL_GPUTexture* volumeTexture : volumeTextures_) {
        if (volumeTexture != nullptr) {
            totalBytes += volumetricFogSingleVolumeBytes;
        }
    }
    if (spatiotemporalBlueNoiseTexture_ != nullptr) {
        totalBytes += spatiotemporalBlueNoiseVolumeBytes;
    }
    if (localLightsBuffer_ != nullptr) {
        totalBytes += sizeof(VolumetricFogLocalLight) * volumetricFogMaximumLocalLights;
    }
    if (fallbackZero2dTexture_ != nullptr) {
        totalBytes += volumetricFogVolumeBytesPerTexel;
    }
    if (fallbackZero2dArrayTexture_ != nullptr) {
        totalBytes += volumetricFogVolumeBytesPerTexel;
    }
    if (fallbackZeroUint3dTexture_ != nullptr) {
        totalBytes += sizeof(std::uint32_t);
    }
    if (fallbackZeroStorageBuffer_ != nullptr) {
        totalBytes += detail::fallbackZeroStorageBufferByteSize;
    }
    return totalBytes;
}

VolumetricFogTelemetry VolumetricFogRenderer::telemetry() const noexcept {
    return VolumetricFogTelemetry{
        .volumetricFogPassMilliseconds = lastEncodeMilliseconds_,
        .allocatedGpuBytes = allocatedGpuBytes(),
        .activeLocalLightCount = activeThisFrame_ ? activeLocalLightCount_ : 0U,
        .volumeAllocationCount = volumeAllocationCount_,
        .volumetricFogActive = activeThisFrame_,
        .temporalHistoryReprojected = activeThisFrame_ && lastFrameTemporalReprojected_,
    };
}

} // namespace derivean::render::volumetricFog
