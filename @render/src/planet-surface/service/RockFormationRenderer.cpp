#include "planet-surface/service/RockFormationRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/PackRockFormationGpuVertices.hpp"
#include "planet-surface/fn/RockFormationGpuBufferHelpers.hpp"
#include "planet-surface/fn/SelectVisibleRockFormationTiles.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>
#include <utility>

namespace derivean::render::world {
namespace {

struct alignas(16) RockFormationBatchUniforms {
    glm::vec4 geologicalStructure{};
    std::uint32_t baseVertexOffset = 0U;
    std::uint32_t reservedZero = 0U;
    std::uint32_t reservedOne = 0U;
    std::uint32_t reservedTwo = 0U;
};

static_assert(sizeof(RockFormationBatchUniforms) == 32U);

constexpr double rockFormationVerticalFieldOfViewRadians = 62.0 * std::numbers::pi / 180.0;

} // namespace

RockFormationRenderer::~RockFormationRenderer() {
    release();
}

bool RockFormationRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    hdrPipeline_ = acquireRockFormationGraphicsPipeline(graphicsDevice, hdrSceneTextureFormat);
    sdrPipeline_ = acquireRockFormationGraphicsPipeline(graphicsDevice, graphicsDevice.swapchainFormat());
    if (hdrPipeline_ == nullptr || sdrPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void RockFormationRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (vertexTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, vertexTransferBuffer_);
        }
        if (vertexStorageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, vertexStorageBuffer_);
        }
        if (indexTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, indexTransferBuffer_);
        }
        if (indexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, indexBuffer_);
        }
    }
    device_ = nullptr;
    hdrPipeline_ = sdrPipeline_ = nullptr;
    vertexStorageBuffer_ = indexBuffer_ = nullptr;
    vertexTransferBuffer_ = indexTransferBuffer_ = nullptr;
    vertexCapacityBytes_ = indexCapacityBytes_ = 0U;
    meshCache_.invalidate();
    requestedTileKeys_.clear();
    clearActiveDraws();
    hasCachedFrameIdentity_ = false;
    cachedPlanetRevision_ = 0U;
    cachedRadiusMeters_ = 0.0;
}

void RockFormationRenderer::clearActiveDraws(bool resetPendingProgressive) noexcept {
    uploadedTileBatches_.clear();
    activeDrawBatches_.clear();
    committedUploadedMeshes_.clear();
    pendingUploadedMeshes_.clear();
    visibleTileCount_ = 0U;
    uploadedTriangleCount_ = 0U;
    if (resetPendingProgressive) {
        pendingProgressiveTileCount_ = 0U;
    }
    hasCommittedGpuUpload_ = hasPendingGpuUpload_ = false;
}

bool RockFormationRenderer::prepareAndUpload(SDL_GPUCommandBuffer* commands,
                                             const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                             const engine::surfaceExplorer::SurfaceExplorerView& view,
                                             double radiusMeters, float aspectRatio,
                                             const engine::surfaceExplorer::SurfaceRelief* relief,
                                             core::WorkQueue* workQueue, bool allowProgressiveStreaming,
                                             std::size_t& uploadedGeometryBytesOut) {
    using namespace engine::surfaceExplorer;
    using namespace engine::surfaceRockFormations;

    if (device_ == nullptr || commands == nullptr || relief == nullptr || !relief->planetaryCells ||
        !hasValidPlanetarySurfaceRelief(*relief->planetaryCells) || !relief->planetaryCells->processFields.valid ||
        !relief->planetaryCells->processFields.hasActiveMultiscaleLandforms) {
        clearActiveDraws();
        return true;
    }

    const PlanetarySurfaceRelief& planetary = *relief->planetaryCells;
    const std::uint64_t planetRevision = computeRockFormationPlanetRevision(*relief, planetary);
    if (!hasCachedFrameIdentity_ || cachedPlanetRevision_ != planetRevision || cachedChartUp_ != explorer.up ||
        cachedChartEast_ != explorer.east || cachedRadiusMeters_ != radiusMeters) {
        meshCache_.invalidate();
        clearActiveDraws();
        cachedPlanetRevision_ = planetRevision;
        cachedChartUp_ = explorer.up;
        cachedChartEast_ = explorer.east;
        cachedRadiusMeters_ = radiusMeters;
        hasCachedFrameIdentity_ = true;
    }

    const double tangentHalfAngle = std::tan(0.5 * rockFormationVerticalFieldOfViewRadians);
    selectVisibleRockFormationTileKeys(explorer, view, radiusMeters, static_cast<double>(aspectRatio), tangentHalfAngle,
                                       planetary, planetRevision, meshCache_, meshCache_.capacity(),
                                       requestedTileKeys_);
    if (requestedTileKeys_.empty()) {
        clearActiveDraws();
        return true;
    }

    const std::uint32_t buildBudget = allowProgressiveStreaming ? rockFormationMaximumAsynchronousBuildsPerFrame
                                                                : static_cast<std::uint32_t>(requestedTileKeys_.size());
    std::size_t remainingUnbuiltCount = 0U;
    auto residentMeshes =
        meshCache_.requestVisibleTiles(explorer, planetary, radiusMeters, planetRevision, requestedTileKeys_, workQueue,
                                       buildBudget, &remainingUnbuiltCount);
    pendingProgressiveTileCount_ = remainingUnbuiltCount;
    if (residentMeshes.empty()) {
        clearActiveDraws(false);
        return true;
    }

    sortVisibleRockFormationMeshesForEarlyZ(residentMeshes, explorer.chartMeters);
    const RockFormationFrustumPlanes frustum =
        buildRockFormationFrustumPlanes(view, tangentHalfAngle, static_cast<double>(aspectRatio));
    if (hasCommittedGpuUpload_ && residentMeshes == committedUploadedMeshes_) {
        hasPendingGpuUpload_ = false;
        pendingUploadedMeshes_.clear();
        collectVisibleRockFormationDrawBatches(uploadedTileBatches_, frustum, view.eyeMeters, activeDrawBatches_,
                                               visibleTileCount_);
        return true;
    }

    std::uint32_t vertexByteCount = 0U;
    std::uint32_t indexByteCount = 0U;
    bool useSixteenBitIndices = true;
    if (!computeRockFormationBufferByteCounts(residentMeshes, vertexByteCount, indexByteCount, useSixteenBitIndices)) {
        clearActiveDraws();
        return true;
    }
    if (!ensureRockFormationGpuBufferPairCapacity(device_, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, vertexByteCount,
                                                  vertexStorageBuffer_, vertexTransferBuffer_, vertexCapacityBytes_) ||
        !ensureRockFormationGpuBufferPairCapacity(device_, SDL_GPU_BUFFERUSAGE_INDEX, indexByteCount, indexBuffer_,
                                                  indexTransferBuffer_, indexCapacityBytes_)) {
        clearActiveDraws(false);
        return false;
    }

    auto* mappedVertices = static_cast<glm::vec4*>(SDL_MapGPUTransferBuffer(device_, vertexTransferBuffer_, true));
    void* mappedIndices =
        mappedVertices != nullptr ? SDL_MapGPUTransferBuffer(device_, indexTransferBuffer_, true) : nullptr;
    if (mappedVertices == nullptr || mappedIndices == nullptr) {
        if (mappedVertices != nullptr) {
            SDL_UnmapGPUTransferBuffer(device_, vertexTransferBuffer_);
        }
        clearActiveDraws(false);
        return false;
    }
    const std::uint32_t triangleCount = stageRockFormationResidentTilesToMappedBuffers(
        residentMeshes, radiusMeters, mappedVertices, mappedIndices, useSixteenBitIndices, uploadedTileBatches_);
    SDL_UnmapGPUTransferBuffer(device_, vertexTransferBuffer_);
    SDL_UnmapGPUTransferBuffer(device_, indexTransferBuffer_);

    if (!recordRockFormationGpuBufferUpload(commands, vertexTransferBuffer_, vertexStorageBuffer_, vertexByteCount,
                                            indexTransferBuffer_, indexBuffer_, indexByteCount)) {
        clearActiveDraws(false);
        return false;
    }

    useSixteenBitIndices_ = useSixteenBitIndices;
    uploadedTriangleCount_ = triangleCount;
    uploadedGeometryBytesOut += static_cast<std::size_t>(vertexByteCount) + static_cast<std::size_t>(indexByteCount);
    pendingUploadedMeshes_ = std::move(residentMeshes);
    hasPendingGpuUpload_ = true;
    hasCommittedGpuUpload_ = false;
    collectVisibleRockFormationDrawBatches(uploadedTileBatches_, frustum, view.eyeMeters, activeDrawBatches_,
                                           visibleTileCount_);
    return true;
}

void RockFormationRenderer::draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                 const PlanetSurfaceUniforms& uniforms, bool useLinearHdrPipeline) const noexcept {
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrPipeline_ : sdrPipeline_;
    if (activeDrawBatches_.empty() || vertexStorageBuffer_ == nullptr || indexBuffer_ == nullptr ||
        pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer_, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding,
                           useSixteenBitIndices_ ? SDL_GPU_INDEXELEMENTSIZE_16BIT : SDL_GPU_INDEXELEMENTSIZE_32BIT);
    PlanetSurfaceUniforms rockFormationUniforms = uniforms;
    rockFormationUniforms.surfaceGrid.w |= 0x20U;
    SDL_PushGPUVertexUniformData(commands, 0U, &rockFormationUniforms, sizeof(rockFormationUniforms));
    SDL_PushGPUFragmentUniformData(commands, 0U, &rockFormationUniforms, sizeof(rockFormationUniforms));
    for (const RockFormationTileDrawBatch& batch : activeDrawBatches_) {
        const RockFormationBatchUniforms batchUniforms{
            .geologicalStructure = batch.geologicalStructure,
            .baseVertexOffset = batch.baseVertexOffset,
        };
        SDL_PushGPUVertexUniformData(commands, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

void RockFormationRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (hasPendingGpuUpload_) {
            committedUploadedMeshes_ = std::move(pendingUploadedMeshes_);
            hasCommittedGpuUpload_ = true;
        }
        hasPendingGpuUpload_ = false;
    } else if (hasPendingGpuUpload_) {
        clearActiveDraws(false);
    }
}

} // namespace derivean::render::world
