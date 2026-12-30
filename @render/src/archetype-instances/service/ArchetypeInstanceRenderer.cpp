// Cohesive 263-line RAII GPU service owning the 8 instanced clutter PSOs, dirty-cached upload, and 6-bucket draw
// passes.
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"

#include "archetype-instances/fn/AcquireArchetypeInstancePipelines.hpp"
#include "archetype-instances/fn/ArchetypeInstanceBufferHelpers.hpp"
#include "archetype-instances/fn/ArchetypeInstanceGpuHelpers.hpp"
#include "archetype-instances/fn/BuildArchetypeInstanceBaseMeshes.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <span>

namespace derivean::render::archetypeInstances {

ArchetypeInstanceRenderer::~ArchetypeInstanceRenderer() {
    release();
}

bool ArchetypeInstanceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    const SDL_GPUTextureFormat swapchainFormat = graphicsDevice.swapchainFormat();
    const auto hdrFormat = world::hdrSceneTextureFormat;
    solidHdrDepthEqualPipeline_ = acquireArchetypeInstanceSolidOpaquePipeline(graphicsDevice, hdrFormat, true);
    solidSdrDepthEqualPipeline_ = acquireArchetypeInstanceSolidOpaquePipeline(graphicsDevice, swapchainFormat, true);
    solidHdrDepthWritePipeline_ = acquireArchetypeInstanceSolidOpaquePipeline(graphicsDevice, hdrFormat, false);
    solidSdrDepthWritePipeline_ = acquireArchetypeInstanceSolidOpaquePipeline(graphicsDevice, swapchainFormat, false);
    doubleSidedHdrPipeline_ = acquireArchetypeInstanceDoubleSidedOpaquePipeline(graphicsDevice, hdrFormat);
    doubleSidedSdrPipeline_ = acquireArchetypeInstanceDoubleSidedOpaquePipeline(graphicsDevice, swapchainFormat);
    shadowDepthPipeline_ =
        acquireArchetypeInstanceDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
    prepassDepthPipeline_ =
        acquireArchetypeInstanceDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);
    const std::array<SDL_GPUGraphicsPipeline*, 8U> acquiredPipelines{{
        solidHdrDepthEqualPipeline_,
        solidSdrDepthEqualPipeline_,
        solidHdrDepthWritePipeline_,
        solidSdrDepthWritePipeline_,
        doubleSidedHdrPipeline_,
        doubleSidedSdrPipeline_,
        shadowDepthPipeline_,
        prepassDepthPipeline_,
    }};
    if (std::ranges::any_of(acquiredPipelines, [](SDL_GPUGraphicsPipeline* handle) {
            return handle == nullptr;
        })) {
        release();
        return false;
    }
    static_cast<void>(acquireSharedArchetypeInstanceMeshLibrary());
    return true;
}

void ArchetypeInstanceRenderer::release() noexcept {
    detail::releaseArchetypeInstanceGpuBuffers(device_, instanceTransferBuffer_, instanceStorageBuffer_,
                                               meshVertexStorageBuffer_, meshIndexBuffer_);
    device_ = nullptr;
    solidHdrDepthEqualPipeline_ = solidSdrDepthEqualPipeline_ = solidHdrDepthWritePipeline_ = nullptr;
    solidSdrDepthWritePipeline_ = doubleSidedHdrPipeline_ = doubleSidedSdrPipeline_ = nullptr;
    shadowDepthPipeline_ = prepassDepthPipeline_ = nullptr;
    meshCategoryRanges_ = {};
    staticMeshGpuBytes_ = 0U;
    instanceCapacityCount_ = 0U;
    uploadedCameraTileSignatures_.clear();
    uploadedShadowTileSignatures_.clear();
    hasPendingStaticMeshUpload_ = hasValidGpuInstanceBuffer_ = hasPendingInstanceUpload_ = false;
    resetFrameDrawState();
}

void ArchetypeInstanceRenderer::resetFrameDrawState() noexcept {
    buckets_ = {};
    uploadedInstanceCount_ = cameraTotalInstanceCount_ = cameraSolidInstanceCount_ = shadowCastingInstanceCount_ = 0U;
    activeDrawCallCount_ = activeTriangleCount_ = lastUploadedBytes_ = 0U;
    lastUploadMilliseconds_ = lastDrawEncodeMilliseconds_ = 0.0;
}

bool ArchetypeInstanceRenderer::uploadFrameTileInstances(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const CompiledTileArchetypeInstances* const> cameraVisibleTiles,
    std::span<const CompiledTileArchetypeInstances* const> shadowOnlyTiles, glm::vec2 observerChartMeters,
    float observerAltitudeMeters) {
    lastUploadedBytes_ = 0U;
    lastUploadMilliseconds_ = lastDrawEncodeMilliseconds_ = 0.0;
    observerChartMeters_ = observerChartMeters;
    observerAltitudeMeters_ = std::max(observerAltitudeMeters, 0.0f);
    if (device_ == nullptr || commandBuffer == nullptr || (cameraVisibleTiles.empty() && shadowOnlyTiles.empty())) {
        resetFrameDrawState();
        uploadedCameraTileSignatures_.clear();
        uploadedShadowTileSignatures_.clear();
        hasValidGpuInstanceBuffer_ = false;
        return true;
    }
    if (hasValidGpuInstanceBuffer_ && instanceStorageBuffer_ != nullptr && meshVertexStorageBuffer_ != nullptr &&
        meshIndexBuffer_ != nullptr &&
        detail::matchesUploadedTileSignature(cameraVisibleTiles, uploadedCameraTileSignatures_) &&
        detail::matchesUploadedTileSignature(shadowOnlyTiles, uploadedShadowTileSignatures_)) {
        return true;
    }

    const auto uploadStarted = std::chrono::steady_clock::now();
    std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount> stagedBuckets{};
    const std::uint32_t totalRecordCount =
        detail::planCategoryInstanceBuckets(cameraVisibleTiles, shadowOnlyTiles, stagedBuckets);
    const auto abortUpload = [&]() noexcept {
        resetFrameDrawState();
        uploadedCameraTileSignatures_.clear();
        uploadedShadowTileSignatures_.clear();
        hasValidGpuInstanceBuffer_ = false;
    };
    if (totalRecordCount == 0U) {
        abortUpload();
        return true;
    }
    std::uint32_t byteCount = 0U;
    if (!detail::stageAndUploadInstanceRecordBuffer(
            device_, commandBuffer, cameraVisibleTiles, shadowOnlyTiles, stagedBuckets, totalRecordCount,
            instanceStorageBuffer_, instanceTransferBuffer_, instanceCapacityCount_, meshVertexStorageBuffer_,
            meshIndexBuffer_, meshCategoryRanges_, staticMeshGpuBytes_, hasPendingStaticMeshUpload_, byteCount)) {
        abortUpload();
        return false;
    }

    buckets_ = stagedBuckets;
    uploadedInstanceCount_ = totalRecordCount;
    lastUploadedBytes_ = byteCount;
    detail::summarizeActiveInstanceDrawCounts(buckets_, meshCategoryRanges_, cameraTotalInstanceCount_,
                                              cameraSolidInstanceCount_, shadowCastingInstanceCount_,
                                              activeDrawCallCount_, activeTriangleCount_);
    detail::recordUploadedTileSignature(cameraVisibleTiles, uploadedCameraTileSignatures_);
    detail::recordUploadedTileSignature(shadowOnlyTiles, uploadedShadowTileSignatures_);
    hasValidGpuInstanceBuffer_ = true;
    hasPendingInstanceUpload_ = true;
    lastUploadMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    return true;
}

bool ArchetypeInstanceRenderer::uploadCompiledTileInstances(SDL_GPUCommandBuffer* commandBuffer,
                                                            const CompiledTileArchetypeInstances& compiledInstances,
                                                            glm::vec2 observerChartMeters,
                                                            float observerAltitudeMeters) {
    const std::array<const CompiledTileArchetypeInstances*, 1U> singleTile{&compiledInstances};
    return uploadFrameTileInstances(commandBuffer, singleTile, {}, observerChartMeters, observerAltitudeMeters);
}

void ArchetypeInstanceRenderer::drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                              const world::PlanetSurfaceUniforms& passUniforms,
                                              world::SurfaceDepthPassMode depthPassMode) const noexcept {
    const bool isShadowCascade = depthPassMode == world::SurfaceDepthPassMode::ShadowCascade;
    if (renderPass == nullptr || commandBuffer == nullptr ||
        (isShadowCascade
             ? (!hasShadowCastingInstances() || detail::isShadowCascadeBeyondInstanceRange(passUniforms.viewProjection))
             : !hasCameraSolidInstances())) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline = isShadowCascade ? shadowDepthPipeline_ : prepassDepthPipeline_;
    if (pipeline == nullptr) {
        return;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    detail::bindArchetypeInstanceBaseGeometry(renderPass, commandBuffer, instanceStorageBuffer_,
                                              meshVertexStorageBuffer_, meshIndexBuffer_, passUniforms);
    for (const ArchetypeInstanceDrawBucket& bucket : buckets_) {
        if (isArchetypeInstanceShadowCasterCategory(bucket.categoryCode)) {
            detail::issueArchetypeInstanceCategoryDraw(
                renderPass, commandBuffer, meshCategoryRanges_, observerChartMeters_, observerAltitudeMeters_, bucket,
                isShadowCascade ? bucket.totalShadowInstanceCount() : bucket.cameraInstanceCount);
        }
    }
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
}

void ArchetypeInstanceRenderer::drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                           const world::PlanetSurfaceUniforms& surfaceUniforms,
                                           const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                           const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                                           const world::SurfaceLightingClipmap* surfaceClipmap,
                                           const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                           const world::AtmosphereLookupTextures* atmosphereLookupTextures,
                                           const world::CascadeShadowRenderer* cascadeShadowRenderer,
                                           const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
                                           const ArchetypeInstanceFragmentFallbacks& fallbacks,
                                           bool useLinearHdrPipeline, bool reusePrepassDepth) const noexcept {
    if (renderPass == nullptr || commandBuffer == nullptr || !hasCameraAnyInstances()) {
        return;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    const auto bindCommonResources = [&]() noexcept {
        detail::bindArchetypeInstanceFragmentResources(
            renderPass, commandBuffer, surfaceUniforms, atmosphereLookupUniforms, cascadeShadowUniforms, surfaceClipmap,
            volumetricCloudNoise, atmosphereLookupTextures, cascadeShadowRenderer, screenSpaceOcclusion, fallbacks);
        detail::bindArchetypeInstanceBaseGeometry(renderPass, commandBuffer, instanceStorageBuffer_,
                                                  meshVertexStorageBuffer_, meshIndexBuffer_, surfaceUniforms);
    };

    bool commonResourcesBound = false;
    if (hasCameraSolidInstances()) {
        SDL_GPUGraphicsPipeline* solidPipeline =
            reusePrepassDepth ? (useLinearHdrPipeline ? solidHdrDepthEqualPipeline_ : solidSdrDepthEqualPipeline_)
                              : (useLinearHdrPipeline ? solidHdrDepthWritePipeline_ : solidSdrDepthWritePipeline_);
        if (solidPipeline != nullptr) {
            SDL_BindGPUGraphicsPipeline(renderPass, solidPipeline);
            bindCommonResources();
            commonResourcesBound = true;
            for (const ArchetypeInstanceDrawBucket& bucket : buckets_) {
                if (!isArchetypeInstanceDoubleSidedCategory(bucket.categoryCode)) {
                    detail::issueArchetypeInstanceCategoryDraw(renderPass, commandBuffer, meshCategoryRanges_,
                                                               observerChartMeters_, observerAltitudeMeters_, bucket,
                                                               bucket.cameraInstanceCount);
                }
            }
        }
    }
    const auto& vegetationBucket =
        buckets_[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryGroundVegetationTuft)];
    if (vegetationBucket.cameraInstanceCount > 0U) {
        SDL_GPUGraphicsPipeline* doubleSidedPipeline =
            useLinearHdrPipeline ? doubleSidedHdrPipeline_ : doubleSidedSdrPipeline_;
        if (doubleSidedPipeline != nullptr) {
            SDL_BindGPUGraphicsPipeline(renderPass, doubleSidedPipeline);
            if (!commonResourcesBound) {
                bindCommonResources();
            }
            detail::issueArchetypeInstanceCategoryDraw(renderPass, commandBuffer, meshCategoryRanges_,
                                                       observerChartMeters_, observerAltitudeMeters_, vegetationBucket,
                                                       vegetationBucket.cameraInstanceCount);
        }
    }
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
}

void ArchetypeInstanceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        if (hasPendingInstanceUpload_) {
            resetFrameDrawState();
            uploadedCameraTileSignatures_.clear();
            uploadedShadowTileSignatures_.clear();
            hasValidGpuInstanceBuffer_ = false;
        }
        if (hasPendingStaticMeshUpload_ && device_ != nullptr) {
            SDL_GPUTransferBuffer* unusedTransfer = nullptr;
            SDL_GPUBuffer* unusedStorage = nullptr;
            detail::releaseArchetypeInstanceGpuBuffers(device_, unusedTransfer, unusedStorage, meshVertexStorageBuffer_,
                                                       meshIndexBuffer_);
            meshCategoryRanges_ = {};
            staticMeshGpuBytes_ = 0U;
        }
    }
    hasPendingInstanceUpload_ = hasPendingStaticMeshUpload_ = false;
}

} // namespace derivean::render::archetypeInstances
