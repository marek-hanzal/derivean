#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"

#include "adaptive-terrain/fn/AcquireAdaptiveTerrainPipelines.hpp"
#include "adaptive-terrain/fn/RecordAdaptiveTerrainPasses.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/BuildStaticMeshletIndexTable.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletVertex.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <chrono>
#include <cstdint>
#include <cstring>

namespace derivean::render::adaptiveTerrain {

namespace {

void releaseBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

[[nodiscard]] SDL_GPUBuffer* createStorageBuffer(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usage,
                                                 std::uint32_t byteSize) noexcept {
    const SDL_GPUBufferCreateInfo createInfo{
        .usage = usage,
        .size = byteSize,
        .props = 0U,
    };
    return SDL_CreateGPUBuffer(device, &createInfo);
}

} // namespace

AdaptiveTerrainRenderer::~AdaptiveTerrainRenderer() {
    release();
}

bool AdaptiveTerrainRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    pipelines_ = acquireAdaptiveTerrainPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void AdaptiveTerrainRenderer::releaseBufferResources() noexcept {
    for (AdaptiveTerrainFrameSlot& slot : resources_.frameSlots) {
        releaseBufferIfValid(device_, slot.nodeQueueBufferA);
        releaseBufferIfValid(device_, slot.nodeQueueBufferB);
        releaseBufferIfValid(device_, slot.nodeDecisionsBuffer);
        releaseBufferIfValid(device_, slot.leafPatchNodesBuffer);
        releaseBufferIfValid(device_, slot.quadtreeCountersBuffer);
        releaseBufferIfValid(device_, slot.patchVerticesBuffer);
    }
    releaseBufferIfValid(device_, resources_.staticPatchIndexBuffer);
    resources_ = {};
    staticResourcesUploaded_ = false;
    pendingStaticUpload_ = false;
    readyForCurrentFrame_ = false;
}

void AdaptiveTerrainRenderer::release() noexcept {
    releaseBufferResources();
    pipelines_ = {};
    device_ = nullptr;
    activeFrameSlotIndex_ = 0U;
    lastBuildEncodeMilliseconds_ = 0.0;
}

void AdaptiveTerrainRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingStaticUpload_) {
        staticResourcesUploaded_ = true;
    } else if (!wasSubmitted) {
        if (pendingStaticUpload_) {
            staticResourcesUploaded_ = false;
        }
        readyForCurrentFrame_ = false;
    }
    pendingStaticUpload_ = false;
}

bool AdaptiveTerrainRenderer::ensureResourcesUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (staticResourcesUploaded_ || pendingStaticUpload_) {
        return resources_.isComplete();
    }
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    const std::uint32_t queueBytes = adaptiveTerrainMaximumQueueNodes * adaptiveTerrainQuadtreeNodeByteSize;
    const std::uint32_t decisionBytes = adaptiveTerrainMaximumQueueNodes * sizeof(std::uint32_t);
    const std::uint32_t leafBytes = adaptiveTerrainMaximumLeafPatches * adaptiveTerrainQuadtreeNodeByteSize;
    const std::uint32_t counterBytes = adaptiveTerrainCounterWordCount * sizeof(std::uint32_t);
    const std::uint32_t vertexBytes = adaptiveTerrainMaximumLeafPatches *
                                      gpuMeshlets::gpuTerrainMeshletTotalVertexCount *
                                      static_cast<std::uint32_t>(sizeof(gpuMeshlets::GpuTerrainMeshletVertex));
    const std::uint32_t index16Bytes = gpuMeshlets::gpuTerrainMeshletTotalIndexCount * sizeof(std::uint16_t);

    // Allocate transient GPU buffers once and reuse them across cancelled cold-start retries (zero VRAM leak, and
    // transient allocation failures preserve initialized device_ and pipelines_ for clean recovery on the next frame).
    if (!resources_.isComplete()) {
        releaseBufferResources();
        const SDL_GPUBufferUsageFlags queueUsage =
            SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
        const SDL_GPUBufferUsageFlags counterUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                     SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                     SDL_GPU_BUFFERUSAGE_INDIRECT;
        const SDL_GPUBufferUsageFlags vertexUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                    SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                    SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
        for (AdaptiveTerrainFrameSlot& slot : resources_.frameSlots) {
            slot.nodeQueueBufferA = createStorageBuffer(device_, queueUsage, queueBytes);
            slot.nodeQueueBufferB = createStorageBuffer(device_, queueUsage, queueBytes);
            slot.nodeDecisionsBuffer = createStorageBuffer(device_, queueUsage, decisionBytes);
            slot.leafPatchNodesBuffer = createStorageBuffer(device_, queueUsage, leafBytes);
            slot.quadtreeCountersBuffer = createStorageBuffer(device_, counterUsage, counterBytes);
            slot.patchVerticesBuffer = createStorageBuffer(device_, vertexUsage, vertexBytes);
        }
        resources_.staticPatchIndexBuffer = createStorageBuffer(
            device_, SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, index16Bytes);
        if (!resources_.isComplete()) {
            releaseBufferResources();
            return false;
        }
        const std::size_t bytesPerSlot =
            static_cast<std::size_t>(queueBytes) * 2U + decisionBytes + leafBytes + counterBytes + vertexBytes;
        resources_.allocatedGpuBytes = bytesPerSlot * adaptiveTerrainFrameSlotCount + index16Bytes;
    }

    const std::array<std::uint16_t, gpuMeshlets::gpuTerrainMeshletTotalIndexCount> indices16 =
        gpuMeshlets::buildStaticMeshletIndexTable();
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = index16Bytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(device_, &transferInfo);
    if (stagingBuffer == nullptr) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(device_, stagingBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, stagingBuffer);
        return false;
    }
    std::memcpy(mappedPointer, indices16.data(), index16Bytes);
    SDL_UnmapGPUTransferBuffer(device_, stagingBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, stagingBuffer);
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{.transfer_buffer = stagingBuffer, .offset = 0U};
    const SDL_GPUBufferRegion destinationRegion{
        .buffer = resources_.staticPatchIndexBuffer,
        .offset = 0U,
        .size = index16Bytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device_, stagingBuffer);

    pendingStaticUpload_ = true;
    return true;
}

bool AdaptiveTerrainRenderer::prepareAndBuildFrame(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings, double planetRadiusMeters,
    float verticalFieldOfViewRadians, std::uint32_t /*viewportHeightPixels*/, float observerAltitudeMeters) noexcept {
    readyForCurrentFrame_ = false;
    lastBuildEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || columnContextClipmapBuffer == nullptr ||
        !pipelines_.isComplete() || liveMesoBindings.elevationDeltaMetersArray == nullptr ||
        liveMesoBindings.linearClampSampler == nullptr) {
        return true;
    }
    if (!ensureResourcesUploaded(commandBuffer)) {
        return false;
    }
    activeFrameSlotIndex_ = (activeFrameSlotIndex_ + 1U) % adaptiveTerrainFrameSlotCount;
    const AdaptiveTerrainFrameSlot& frameSlot = resources_.frameSlots[activeFrameSlotIndex_];

    const auto started = std::chrono::steady_clock::now();
    if (!recordAdaptiveTerrainSubdivideAndBuildPasses(
            commandBuffer, pipelines_, frameSlot, surfaceUniforms, gridUniforms, columnContextClipmapBuffer,
            liveMesoBindings, planetRadiusMeters, verticalFieldOfViewRadians, observerAltitudeMeters)) {
        return false;
    }
    readyForCurrentFrame_ = true;
    lastBuildEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void AdaptiveTerrainRenderer::drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const world::PlanetSurfaceUniforms& surfaceUniforms) const noexcept {
    if (!readyForCurrentFrame_ || renderPass == nullptr || commandBuffer == nullptr ||
        pipelines_.visibilityPipeline == nullptr) {
        return;
    }
    recordAdaptiveTerrainIndirectDraw(renderPass, commandBuffer, pipelines_.visibilityPipeline,
                                      resources_.frameSlots[activeFrameSlotIndex_], resources_.staticPatchIndexBuffer,
                                      surfaceUniforms);
}

void AdaptiveTerrainRenderer::drawShadowCascade(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                                const world::PlanetSurfaceUniforms& cascadeUniforms) const noexcept {
    if (!readyForCurrentFrame_ || renderPass == nullptr || commandBuffer == nullptr ||
        pipelines_.shadowDepthPipeline == nullptr) {
        return;
    }
    recordAdaptiveTerrainIndirectDraw(renderPass, commandBuffer, pipelines_.shadowDepthPipeline,
                                      resources_.frameSlots[activeFrameSlotIndex_], resources_.staticPatchIndexBuffer,
                                      cascadeUniforms);
}

void AdaptiveTerrainRenderer::attachVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, SDL_GPUBuffer* stratigraphyRecordsBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept {
    if (!readyForCurrentFrame_ || columnContextClipmapBuffer == nullptr || stackRecipesBuffer == nullptr ||
        stratigraphyRecordsBuffer == nullptr) {
        return;
    }
    const AdaptiveTerrainFrameSlot& frameSlot = resources_.frameSlots[activeFrameSlotIndex_];
    channelBindingsInOut.activeChannelMask |=
        visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::GpuTerrainMeshlet);
    channelBindingsInOut.gpuTerrainMeshletVertexBuffer = frameSlot.patchVerticesBuffer;
    channelBindingsInOut.gpuTerrainMeshletIndexBuffer = resources_.staticPatchIndexBuffer;
    channelBindingsInOut.columnContextClipmapBuffer = columnContextClipmapBuffer;
    channelBindingsInOut.stackRecipesBuffer = stackRecipesBuffer;
    channelBindingsInOut.stratigraphyRecordsBuffer = stratigraphyRecordsBuffer;
    channelBindingsInOut.sparseSdfGridUniforms = &gridUniforms;
}

} // namespace derivean::render::adaptiveTerrain
