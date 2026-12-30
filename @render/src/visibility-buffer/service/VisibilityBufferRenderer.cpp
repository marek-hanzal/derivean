// Cohesive RAII GPU service (264 lines): owns portable 32-bit Visibility Buffer targets, draw-metadata upload,
// analytical compute resolve dispatch, and deferred fullscreen shading pipelines for unified opaque rendering.
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "visibility-buffer/fn/RecordVisibilityBufferPasses.hpp"

#include <array>
#include <chrono>
#include <cstring>

namespace derivean::render::visibilityBuffer {

VisibilityBufferRenderer::~VisibilityBufferRenderer() {
    release();
}

bool VisibilityBufferRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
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
    pipelines_ = acquireVisibilityBufferPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete() || !fallbackTextures_.create(device_)) {
        release();
        return false;
    }
    scratchDrawRecords_.reserve(initialVisibilityDrawRecordCapacity);
    return true;
}

void VisibilityBufferRenderer::release() noexcept {
    detail::releaseVisibilityBufferResources(device_, resources_);
    fallbackTextures_.release(device_);
    if (device_ != nullptr) {
        if (drawRecordTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, drawRecordTransferBuffer_);
        }
        if (drawRecordStorageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, drawRecordStorageBuffer_);
        }
    }
    device_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    pipelines_ = {};
    drawRecordStorageBuffer_ = nullptr;
    drawRecordTransferBuffer_ = nullptr;
    drawRecordCapacityCount_ = uploadedDrawRecordCount_ = 0U;
    scratchDrawRecords_.clear();
    lastVisibilityPassEncodeMilliseconds_ = lastResolvePassEncodeMilliseconds_ =
        lastDeferredShadingEncodeMilliseconds_ = 0.0;
}

void VisibilityBufferRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && fallbackTextures_.pendingInitialization) {
        fallbackTextures_.initialized = true;
    }
    fallbackTextures_.pendingInitialization = false;
}

bool VisibilityBufferRenderer::ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept {
    return detail::ensureVisibilityBufferResourcesAllocated(device_, widthPixels, heightPixels, resources_);
}

bool VisibilityBufferRenderer::ensureSurfelWinnerBuffer() noexcept {
    return detail::ensureVisibilitySurfelWinnerBufferAllocated(device_, resources_);
}

bool VisibilityBufferRenderer::uploadDrawRecords(SDL_GPUCommandBuffer* commandBuffer,
                                                 std::span<const VisibilityDrawRecord> drawRecords) noexcept {
    uploadedDrawRecordCount_ = 0U;
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    if (!fallbackTextures_.initializeOnce(device_, commandBuffer)) {
        return false;
    }
    const std::uint32_t recordCount =
        static_cast<std::uint32_t>(std::min<std::size_t>(drawRecords.size(), maximumVisibilityDrawRecordCapacity));
    if (recordCount == 0U) {
        return true;
    }
    if (!detail::ensureVisibilityDrawRecordBufferCapacity(device_, recordCount, drawRecordStorageBuffer_,
                                                          drawRecordTransferBuffer_, drawRecordCapacityCount_)) {
        return false;
    }
    const std::uint32_t byteCount = recordCount * static_cast<std::uint32_t>(sizeof(VisibilityDrawRecord));
    void* mappedPointer = SDL_MapGPUTransferBuffer(device_, drawRecordTransferBuffer_, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(mappedPointer, drawRecords.data(), byteCount);
    SDL_UnmapGPUTransferBuffer(device_, drawRecordTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{drawRecordTransferBuffer_, 0U};
    const SDL_GPUBufferRegion destinationRegion{drawRecordStorageBuffer_, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, true);
    SDL_EndGPUCopyPass(copyPass);

    uploadedDrawRecordCount_ = recordCount;
    return true;
}

SDL_GPURenderPass* VisibilityBufferRenderer::beginVisibilityRenderPass(
    SDL_GPUCommandBuffer* commandBuffer, const std::optional<SDL_Rect>& viewport) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr || resources_.visibilityPayloadTexture == nullptr ||
        resources_.visibilityHardwareDepthTexture == nullptr) {
        return nullptr;
    }
    const SDL_GPUColorTargetInfo payloadTargetInformation{
        .texture = resources_.visibilityPayloadTexture,
        .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 0.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = resources_.visibilityHardwareDepthTexture,
        .clear_depth = 0.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(commandBuffer, &payloadTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return nullptr;
    }
    if (viewport && viewport->w > 0 && viewport->h > 0) {
        const SDL_Rect& bounds = *viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(bounds.x),
                                          static_cast<float>(bounds.y),
                                          static_cast<float>(bounds.w),
                                          static_cast<float>(bounds.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &bounds);
    }
    return renderPass;
}

bool VisibilityBufferRenderer::recordSyncVisibilityDepthPass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr || pipelines_.syncVisibilityDepthPipeline == nullptr ||
        resources_.visibilityHardwareDepthTexture == nullptr || resources_.visibilityDepthBuffer == nullptr) {
        return false;
    }
    const SDL_GPUStorageBufferReadWriteBinding depthWriteBinding{resources_.visibilityDepthBuffer, true, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &depthWriteBinding, 1U);
    if (computePass == nullptr) {
        return false;
    }
    const SDL_GPUTextureSamplerBinding hardwareDepthBinding{resources_.visibilityHardwareDepthTexture,
                                                            nearestClampSampler_};
    SDL_BindGPUComputePipeline(computePass, pipelines_.syncVisibilityDepthPipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, &hardwareDepthBinding, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_DispatchGPUCompute(computePass, detail::computeVisibilityGroupCount(resources_.widthPixels),
                           detail::computeVisibilityGroupCount(resources_.heightPixels), 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

bool VisibilityBufferRenderer::recordResolveVisibilitySurfacePass(
    SDL_GPUCommandBuffer* commandBuffer, const VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const VisibilityChannelBindings& channelBindings,
    bool preservePreResolvedSamples) noexcept {
    lastResolvePassEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || resources_.visibilityPayloadTexture == nullptr ||
        resources_.visibilityDepthBuffer == nullptr || resources_.resolvedSurfaceBuffer == nullptr) {
        return false;
    }
    if (channelBindings.activeChannelMask == 0U || uploadedDrawRecordCount_ == 0U ||
        drawRecordStorageBuffer_ == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    // Preserve Channel 6 (Sparse SDF) pre-resolved samples by binding cycle=false when Sparse SDF ran earlier.
    const SDL_GPUStorageBufferReadWriteBinding resolvedWriteBinding{resources_.resolvedSurfaceBuffer,
                                                                    !preservePreResolvedSamples, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resolvedWriteBinding, 1U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    const std::uint32_t groupCountX =
        detail::computeVisibilityGroupCount(cameraFrameUniforms.viewportExtentAndReserved.x);
    const std::uint32_t groupCountY =
        detail::computeVisibilityGroupCount(cameraFrameUniforms.viewportExtentAndReserved.y);
    detail::dispatchActiveVisibilityChannelResolves(computePass, pipelines_, resources_, drawRecordStorageBuffer_,
                                                    channelBindings, groupCountX, groupCountY);
    SDL_EndGPUComputePass(computePass);
    lastResolvePassEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void VisibilityBufferRenderer::recordDeferredSurfaceShadingDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const VisibilityCameraFrameUniforms& cameraFrameUniforms, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const world::CascadeShadowRenderer* cascadeShadowRenderer,
    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
    const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer, bool useLinearHdrPipeline,
    bool useFastFroxelPipeline) const noexcept {
    lastDeferredShadingEncodeMilliseconds_ = 0.0;
    if (renderPass == nullptr || commandBuffer == nullptr || resources_.visibilityDepthBuffer == nullptr ||
        resources_.resolvedSurfaceBuffer == nullptr) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline = useFastFroxelPipeline
                                            ? (useLinearHdrPipeline ? pipelines_.deferredShadingFastFroxelHdrPipeline
                                                                    : pipelines_.deferredShadingFastFroxelSdrPipeline)
                                            : (useLinearHdrPipeline ? pipelines_.deferredShadingFullHdrPipeline
                                                                    : pipelines_.deferredShadingFullSdrPipeline);
    if (pipeline == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    detail::bindDeferredShadingSamplers(renderPass, surfaceClipmap, volumetricCloudNoise, atmosphereLookupTextures,
                                        cascadeShadowRenderer, screenSpaceOcclusion, sparseSignedDistanceRenderer,
                                        fallbackTextures_, linearClampSampler_, nearestClampSampler_);
    SDL_GPUBuffer* sparseSdfGridStateBuffer =
        (sparseSignedDistanceRenderer != nullptr && sparseSignedDistanceRenderer->isActiveForCurrentFrame() &&
         sparseSignedDistanceRenderer->gridStateStorageBuffer() != nullptr)
            ? sparseSignedDistanceRenderer->gridStateStorageBuffer()
            : fallbackTextures_.fallbackSparseSdfGridStateBuffer;
    const std::array<SDL_GPUBuffer*, 3U> fragmentStorageBuffers{
        resources_.visibilityDepthBuffer, resources_.resolvedSurfaceBuffer, sparseSdfGridStateBuffer};
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, fragmentStorageBuffers.data(), 3U);

    const world::AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : world::AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    if (useFastFroxelPipeline) {
        SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
    } else {
        SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
    }
    SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
    lastDeferredShadingEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

} // namespace derivean::render::visibilityBuffer
