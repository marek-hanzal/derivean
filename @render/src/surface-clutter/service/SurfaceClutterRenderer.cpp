#include "surface-clutter/service/SurfaceClutterRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/SelectVisibleRockFormationTiles.hpp"
#include "surface-clutter/fn/BuildSurfaceClutterArchetypeAtlas.hpp"
#include "surface-clutter/fn/PackSurfaceClutterGpuInstances.hpp"
#include "surface-clutter/fn/SelectVisibleSurfaceClutterTiles.hpp"
#include "surface-clutter/fn/SurfaceClutterGpuPipelineHelpers.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include <array>
#include <utility>

namespace derivean::render::world {
namespace {

struct alignas(16) SurfaceClutterBatchUniforms {
    std::uint32_t baseVertexOffset = 0U;
    std::uint32_t firstInstanceOffset = 0U;
    std::uint32_t reservedZero = 0U;
    std::uint32_t reservedOne = 0U;
};

static_assert(sizeof(SurfaceClutterBatchUniforms) == 16U);

void releaseBufferHandle(SDL_GPUDevice* gpuDevice, SDL_GPUBuffer*& bufferHandle) noexcept {
    if (gpuDevice != nullptr && bufferHandle != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, bufferHandle);
    }
    bufferHandle = nullptr;
}

} // namespace

SurfaceClutterRenderer::~SurfaceClutterRenderer() {
    release();
}

bool SurfaceClutterRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    hdrPipeline_ = acquireSurfaceClutterGraphicsPipeline(graphicsDevice, hdrSceneTextureFormat);
    sdrPipeline_ = acquireSurfaceClutterGraphicsPipeline(graphicsDevice, graphicsDevice.swapchainFormat());
    if (hdrPipeline_ == nullptr || sdrPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void SurfaceClutterRenderer::release() noexcept {
    if (device_ != nullptr && instanceTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, instanceTransferBuffer_);
    }
    releaseBufferHandle(device_, instanceStorageBuffer_);
    releaseBufferHandle(device_, atlasVertexBuffer_);
    releaseBufferHandle(device_, atlasIndexBuffer_);
    device_ = nullptr;
    hdrPipeline_ = sdrPipeline_ = nullptr;
    instanceTransferBuffer_ = nullptr;
    instanceCapacityBytes_ = 0U;
    tileCache_.invalidate();
    requestedTileKeys_.clear();
    clearActiveDraws();
    hasCachedFrameIdentity_ = hasPendingAtlasUpload_ = false;
    cachedPlanetRevision_ = 0U;
    cachedRadiusMeters_ = 0.0;
}

void SurfaceClutterRenderer::clearActiveDraws(bool resetPendingProgressive) noexcept {
    activeDrawBatches_.clear();
    committedUploadedTiles_.clear();
    pendingUploadedTiles_.clear();
    visibleTileCount_ = 0U;
    uploadedInstanceCount_ = 0U;
    if (resetPendingProgressive) {
        pendingProgressiveTileCount_ = 0U;
    }
    hasCommittedGpuUpload_ = false;
    hasPendingGpuUpload_ = false;
}

bool SurfaceClutterRenderer::prepareAndUpload(SDL_GPUCommandBuffer* commands,
                                              const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              const engine::surfaceExplorer::SurfaceExplorerView& view,
                                              double radiusMeters, const engine::surfaceExplorer::SurfaceRelief* relief,
                                              core::WorkQueue* workQueue, bool allowProgressiveStreaming,
                                              std::size_t& uploadedGeometryBytesOut) {
    using namespace engine::surfaceClutter;
    using namespace engine::surfaceExplorer;

    if (device_ == nullptr || commands == nullptr || relief == nullptr || !relief->planetaryCells ||
        !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        clearActiveDraws();
        return true;
    }

    const PlanetarySurfaceRelief& planetary = *relief->planetaryCells;
    const std::uint64_t planetRevision = computeRockFormationPlanetRevision(*relief, planetary);
    if (!hasCachedFrameIdentity_ || cachedPlanetRevision_ != planetRevision || cachedChartUp_ != explorer.up ||
        cachedChartEast_ != explorer.east || cachedRadiusMeters_ != radiusMeters) {
        tileCache_.invalidate();
        clearActiveDraws();
        cachedPlanetRevision_ = planetRevision;
        cachedChartUp_ = explorer.up;
        cachedChartEast_ = explorer.east;
        cachedRadiusMeters_ = radiusMeters;
        hasCachedFrameIdentity_ = true;
    }

    selectVisibleSurfaceClutterTileKeys(explorer, view, radiusMeters, planetary, tileCache_.capacity(),
                                        requestedTileKeys_);
    if (requestedTileKeys_.empty()) {
        clearActiveDraws();
        return true;
    }

    const std::uint32_t buildBudget = allowProgressiveStreaming ? surfaceClutterMaximumAsynchronousBuildsPerFrame
                                                                : static_cast<std::uint32_t>(requestedTileKeys_.size());
    std::size_t remainingUnbuiltCount = 0U;
    auto residentTiles =
        tileCache_.requestVisibleTiles(explorer, planetary, radiusMeters, planetRevision, requestedTileKeys_, workQueue,
                                       buildBudget, &remainingUnbuiltCount);
    pendingProgressiveTileCount_ = remainingUnbuiltCount;
    sortResidentSurfaceClutterTilesCanonical(residentTiles);
    if (residentTiles.empty()) {
        clearActiveDraws(false);
        return true;
    }

    const glm::i64vec2 levelOfDetailBucket = quantizeSurfaceClutterLevelOfDetailBucket(explorer.chartMeters);
    const bool atlasReady = atlasVertexBuffer_ != nullptr && atlasIndexBuffer_ != nullptr;
    if (atlasReady && hasCommittedGpuUpload_ && residentTiles == committedUploadedTiles_ &&
        levelOfDetailBucket == committedLevelOfDetailBucket_) {
        hasPendingGpuUpload_ = false;
        pendingUploadedTiles_.clear();
        return true;
    }

    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const glm::dvec2 bucketCenterChartMeters = computeSurfaceClutterBucketCenterChartMeters(levelOfDetailBucket);
    std::array<std::uint32_t, surfaceClutterMaximumDrawBatchCount> bucketCounts{};
    const std::uint32_t totalInstanceCount =
        countSurfaceClutterInstancesByBucket(residentTiles, atlas, bucketCenterChartMeters, bucketCounts);
    if (totalInstanceCount == 0U) {
        clearActiveDraws(false);
        return true;
    }

    const std::size_t requiredBytesLong =
        static_cast<std::size_t>(totalInstanceCount) * sizeof(SurfaceClutterGpuInstance);
    if (requiredBytesLong > 0x3FFFFFFFU) {
        clearActiveDraws(false);
        return false;
    }
    const auto requiredBytes = static_cast<std::uint32_t>(requiredBytesLong);
    if (!ensureSurfaceClutterInstanceBufferCapacity(device_, requiredBytes, instanceStorageBuffer_,
                                                    instanceTransferBuffer_, instanceCapacityBytes_)) {
        clearActiveDraws(false);
        return false;
    }

    auto* mappedInstances =
        static_cast<SurfaceClutterGpuInstance*>(SDL_MapGPUTransferBuffer(device_, instanceTransferBuffer_, true));
    if (mappedInstances == nullptr) {
        clearActiveDraws(false);
        return false;
    }
    std::vector<SurfaceClutterDrawBatch> stagedDrawBatches;
    stageSurfaceClutterInstancesToMappedBuffer(residentTiles, atlas, bucketCenterChartMeters, bucketCounts,
                                               mappedInstances, stagedDrawBatches);
    SDL_UnmapGPUTransferBuffer(device_, instanceTransferBuffer_);

    if (!recordSurfaceClutterGpuUpload(device_, commands, atlas, instanceTransferBuffer_, instanceStorageBuffer_,
                                       requiredBytes, atlasVertexBuffer_, atlasIndexBuffer_, hasPendingAtlasUpload_,
                                       uploadedGeometryBytesOut)) {
        clearActiveDraws(false);
        return false;
    }

    activeDrawBatches_ = std::move(stagedDrawBatches);
    visibleTileCount_ = residentTiles.size();
    uploadedInstanceCount_ = totalInstanceCount;
    pendingUploadedTiles_ = std::move(residentTiles);
    pendingLevelOfDetailBucket_ = levelOfDetailBucket;
    hasPendingGpuUpload_ = true;
    hasCommittedGpuUpload_ = false;
    return true;
}

void SurfaceClutterRenderer::draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                  const PlanetSurfaceUniforms& uniforms, bool useLinearHdrPipeline) const noexcept {
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrPipeline_ : sdrPipeline_;
    if (activeDrawBatches_.empty() || atlasVertexBuffer_ == nullptr || atlasIndexBuffer_ == nullptr ||
        instanceStorageBuffer_ == nullptr || pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    const std::array<SDL_GPUBuffer*, 2U> vertexStorageBuffers{atlasVertexBuffer_, instanceStorageBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers.data(),
                                    static_cast<std::uint32_t>(vertexStorageBuffers.size()));
    const SDL_GPUBufferBinding indexBinding{atlasIndexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    for (const SurfaceClutterDrawBatch& batch : activeDrawBatches_) {
        const SurfaceClutterBatchUniforms batchUniforms{
            .baseVertexOffset = batch.baseVertex,
            .firstInstanceOffset = batch.firstInstance,
        };
        SDL_PushGPUVertexUniformData(commands, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, batch.instanceCount, batch.firstIndex, 0, 0U);
    }
}

void SurfaceClutterRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (hasPendingGpuUpload_) {
            committedUploadedTiles_ = std::move(pendingUploadedTiles_);
            committedLevelOfDetailBucket_ = pendingLevelOfDetailBucket_;
            hasCommittedGpuUpload_ = true;
        }
        hasPendingGpuUpload_ = false;
        hasPendingAtlasUpload_ = false;
        return;
    }
    if (hasPendingGpuUpload_) {
        clearActiveDraws(false);
    }
    if (hasPendingAtlasUpload_) {
        releaseBufferHandle(device_, atlasVertexBuffer_);
        releaseBufferHandle(device_, atlasIndexBuffer_);
        hasPendingAtlasUpload_ = false;
    }
}

} // namespace derivean::render::world
