// Cohesive RAII GPU service (285 lines): owns static 6-category instanced clutter mesh buffers, per-frame instance
// bucket compaction & upload, shadow-cascade depth draws, and Unified Visibility Buffer Pass A submission.
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"

#include "archetype-instances/fn/AcquireArchetypeInstancePipelines.hpp"
#include "archetype-instances/fn/ArchetypeInstanceBufferHelpers.hpp"
#include "archetype-instances/fn/ArchetypeInstanceGpuHelpers.hpp"
#include "archetype-instances/fn/BuildArchetypeInstanceBaseMeshes.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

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
    shadowDepthPipeline_ =
        acquireArchetypeInstanceDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
    prepassDepthPipeline_ =
        acquireArchetypeInstanceDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);
    if (shadowDepthPipeline_ == nullptr || prepassDepthPipeline_ == nullptr) {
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

std::uint32_t ArchetypeInstanceRenderer::collectVisibilityDraws(
    std::vector<visibilityBuffer::VisibilityDrawRecord>& drawRecordsInOut,
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut) const {
    const auto firstDrawIdentifier = static_cast<std::uint32_t>(drawRecordsInOut.size());
    if (!hasCameraAnyInstances()) {
        return firstDrawIdentifier;
    }
    const auto appendBucketRecord = [&](const ArchetypeInstanceDrawBucket& bucket) {
        const std::uint32_t categoryIndex = resolveArchetypeInstanceCategoryIndex(bucket.categoryCode);
        if (bucket.cameraInstanceCount == 0U || categoryIndex >= archetypeInstanceCategoryCount) {
            return;
        }
        const ArchetypeInstanceMeshRange& meshRange = meshCategoryRanges_[categoryIndex];
        if (meshRange.indexCount < 3U) {
            return;
        }
        drawRecordsInOut.push_back(visibilityBuffer::VisibilityDrawRecord{
            .firstVertexOrInstanceOffset = bucket.firstInstance,
            .firstIndexOffset = meshRange.firstIndex,
            .channelAndCategoryCode =
                static_cast<std::uint32_t>(visibilityBuffer::VisibilityChannelIdentifier::ArchetypeInstance) |
                (static_cast<std::uint32_t>(bucket.categoryCode) << 8U),
            .observerAltitudeMeters = observerAltitudeMeters_,
            .observerChartEastMeters = observerChartMeters_.x,
            .observerChartSouthMeters = observerChartMeters_.y,
        });
    };
    for (const ArchetypeInstanceDrawBucket& bucket : buckets_) {
        if (!isArchetypeInstanceDoubleSidedCategory(bucket.categoryCode)) {
            appendBucketRecord(bucket);
        }
    }
    appendBucketRecord(buckets_[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryGroundVegetationTuft)]);
    if (drawRecordsInOut.size() > firstDrawIdentifier) {
        channelBindingsInOut.activeChannelMask |= visibilityBuffer::visibilityChannelBitMask(
            visibilityBuffer::VisibilityChannelIdentifier::ArchetypeInstance);
        channelBindingsInOut.archetypeInstanceRecordBuffer = instanceStorageBuffer_;
        channelBindingsInOut.archetypeInstanceVertexBuffer = meshVertexStorageBuffer_;
        channelBindingsInOut.archetypeInstanceIndexBuffer = meshIndexBuffer_;
    }
    return firstDrawIdentifier;
}

void ArchetypeInstanceRenderer::drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                               const world::PlanetSurfaceUniforms& surfaceUniforms,
                                               SDL_GPUGraphicsPipeline* solidVisibilityPipeline,
                                               SDL_GPUGraphicsPipeline* doubleSidedVisibilityPipeline,
                                               std::uint32_t firstDrawIdentifier) const noexcept {
    if (renderPass == nullptr || commandBuffer == nullptr || !hasCameraAnyInstances()) {
        return;
    }
    const auto encodeStarted = std::chrono::steady_clock::now();
    std::uint32_t drawIdentifier = firstDrawIdentifier;
    bool baseGeometryBound = false;
    const auto ensureBaseGeometryBound = [&]() noexcept {
        if (!baseGeometryBound) {
            detail::bindArchetypeInstanceBaseGeometry(renderPass, commandBuffer, instanceStorageBuffer_,
                                                      meshVertexStorageBuffer_, meshIndexBuffer_, surfaceUniforms);
            baseGeometryBound = true;
        }
    };
    const auto issueVisibilityBucket = [&](const ArchetypeInstanceDrawBucket& bucket) noexcept {
        const std::uint32_t categoryIndex = resolveArchetypeInstanceCategoryIndex(bucket.categoryCode);
        if (bucket.cameraInstanceCount == 0U || categoryIndex >= archetypeInstanceCategoryCount) {
            return;
        }
        const ArchetypeInstanceMeshRange& meshRange = meshCategoryRanges_[categoryIndex];
        if (meshRange.indexCount < 3U) {
            return;
        }
        const visibilityBuffer::VisibilityDrawPushUniforms pushUniforms{
            .packedChannelAndDrawHeader = visibilityBuffer::packVisibilityChannelHeader(
                visibilityBuffer::VisibilityChannelIdentifier::ArchetypeInstance, drawIdentifier++),
            .firstVertexOrInstanceOffset = bucket.firstInstance,
            .categoryCodeOrPrimitiveBits = bucket.categoryCode,
            .observerAltitudeMeters = observerAltitudeMeters_,
            .observerChartEastMeters = observerChartMeters_.x,
            .observerChartSouthMeters = observerChartMeters_.y,
        };
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &pushUniforms, sizeof(pushUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, meshRange.indexCount, bucket.cameraInstanceCount, meshRange.firstIndex,
                                     0, 0U);
    };

    if (hasCameraSolidInstances() && solidVisibilityPipeline != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, solidVisibilityPipeline);
        ensureBaseGeometryBound();
        for (const ArchetypeInstanceDrawBucket& bucket : buckets_) {
            if (!isArchetypeInstanceDoubleSidedCategory(bucket.categoryCode)) {
                issueVisibilityBucket(bucket);
            }
        }
    }
    const auto& vegetationBucket =
        buckets_[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryGroundVegetationTuft)];
    if (vegetationBucket.cameraInstanceCount > 0U && doubleSidedVisibilityPipeline != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, doubleSidedVisibilityPipeline);
        ensureBaseGeometryBound();
        issueVisibilityBucket(vegetationBucket);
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
