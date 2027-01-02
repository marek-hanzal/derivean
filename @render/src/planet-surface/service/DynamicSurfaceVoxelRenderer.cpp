// Cohesive RAII GPU service (292 lines): owns dynamic boulder atlas buffers, per-frame instance ring upload,
// shadow-cascade depth draws, and Unified Visibility Buffer Pass A submission for dynamic surface voxels.
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/UploadDeviceBuffers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireDynamicSurfaceVoxelPipeline.hpp"
#include "planet-surface/fn/BuildDynamicBoulderAtlas.hpp"
#include "planet-surface/fn/PackDynamicBoulderInstances.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <glm/vec4.hpp>

namespace derivean::render::world {

DynamicSurfaceVoxelRenderer::~DynamicSurfaceVoxelRenderer() {
    release();
}

bool DynamicSurfaceVoxelRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    shadowDepthPipeline_ = acquireDynamicSurfaceVoxelDepthPipeline(graphicsDevice, SurfaceDepthPassMode::ShadowCascade);
    prepassDepthPipeline_ =
        acquireDynamicSurfaceVoxelDepthPipeline(graphicsDevice, SurfaceDepthPassMode::CameraDepthPrepass);
    if (shadowDepthPipeline_ == nullptr || prepassDepthPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void DynamicSurfaceVoxelRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (transferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
        }
        if (storageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, storageBuffer_);
        }
        if (boulderVertexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, boulderVertexBuffer_);
        }
        if (boulderIndexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, boulderIndexBuffer_);
        }
    }
    device_ = nullptr;
    shadowDepthPipeline_ = prepassDepthPipeline_ = nullptr;
    storageBuffer_ = boulderVertexBuffer_ = boulderIndexBuffer_ = nullptr;
    transferBuffer_ = nullptr;
    archetypeRanges_ = {};
    archetypeBuckets_ = {};
    capacityBytes_ = uploadedInstanceCount_ = 0U;
    boulderAtlasGpuBytes_ = 0U;
    hasPendingBoulderAtlasUpload_ = false;
}

bool DynamicSurfaceVoxelRenderer::ensureBufferCapacity(std::uint32_t requiredBytes) {
    if (capacityBytes_ >= requiredBytes) {
        return true;
    }
    const std::uint32_t nextCapacity = std::bit_ceil(std::max(requiredBytes, 4096U));
    const SDL_GPUBufferCreateInfo storageInformation{
        SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, nextCapacity, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, nextCapacity, 0U};
    auto* storage = SDL_CreateGPUBuffer(device_, &storageInformation);
    if (storage == nullptr) {
        return false;
    }
    auto* transfer = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
    if (transfer == nullptr) {
        SDL_ReleaseGPUBuffer(device_, storage);
        return false;
    }
    if (transferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
    }
    if (storageBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, storageBuffer_);
    }
    storageBuffer_ = storage;
    transferBuffer_ = transfer;
    capacityBytes_ = nextCapacity;
    return true;
}

bool DynamicSurfaceVoxelRenderer::ensureBoulderAtlasUploaded(SDL_GPUCopyPass* copyPass) {
    if (boulderVertexBuffer_ != nullptr && boulderIndexBuffer_ != nullptr) {
        return true;
    }
    const DynamicBoulderAtlasData& atlas = acquireSharedDynamicBoulderAtlas();
    if (atlas.packedVertexWords.empty() || atlas.triangleIndices.empty()) {
        return false;
    }

    SDL_GPUBuffer* vertexBuffer = device::uploadGpuBuffer(
        device_, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        std::as_bytes(std::span{atlas.packedVertexWords}), copyPass);
    if (vertexBuffer == nullptr) {
        return false;
    }
    SDL_GPUBuffer* indexBuffer =
        device::uploadGpuBuffer(device_, SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
                                std::as_bytes(std::span{atlas.triangleIndices}), copyPass);
    if (indexBuffer == nullptr) {
        SDL_ReleaseGPUBuffer(device_, vertexBuffer);
        return false;
    }
    boulderVertexBuffer_ = vertexBuffer;
    boulderIndexBuffer_ = indexBuffer;
    boulderAtlasGpuBytes_ = std::as_bytes(std::span{atlas.packedVertexWords}).size() +
                            std::as_bytes(std::span{atlas.triangleIndices}).size();
    archetypeRanges_ = atlas.archetypeRanges;
    hasPendingBoulderAtlasUpload_ = true;
    return true;
}

bool DynamicSurfaceVoxelRenderer::uploadInstances(
    SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> instances) {
    uploadedInstanceCount_ = 0U;
    archetypeBuckets_ = {};
    if (device_ == nullptr || commands == nullptr || instances.empty()) {
        return true;
    }

    const std::uint32_t instanceCount = static_cast<std::uint32_t>(instances.size());
    const std::uint32_t byteCount =
        instanceCount * wordsPerDynamicBoulderInstance * static_cast<std::uint32_t>(sizeof(glm::vec4));
    if (!ensureBufferCapacity(byteCount)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device_, transferBuffer_, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    const auto stagedBuckets = packBucketedDynamicBoulderInstances(explorer, view, radiusMeters, instances,
                                                                   static_cast<glm::vec4*>(mappedMemory));
    SDL_UnmapGPUTransferBuffer(device_, transferBuffer_);

    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    if (!ensureBoulderAtlasUploaded(copyPass)) {
        SDL_EndGPUCopyPass(copyPass);
        return false;
    }
    const SDL_GPUTransferBufferLocation source{transferBuffer_, 0U};
    const SDL_GPUBufferRegion destination{storageBuffer_, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);

    archetypeBuckets_ = stagedBuckets;
    uploadedInstanceCount_ = instanceCount;
    return true;
}

void DynamicSurfaceVoxelRenderer::drawArchetypeBatches(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                                       const PlanetSurfaceUniforms& uniforms) const noexcept {
    const std::array<SDL_GPUBuffer*, 2U> vertexStorageBuffers{storageBuffer_, boulderVertexBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers.data(),
                                    static_cast<std::uint32_t>(vertexStorageBuffers.size()));
    const SDL_GPUBufferBinding indexBinding{boulderIndexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));

    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < dynamicBoulderArchetypeCount; ++archetypeIndex) {
        const DynamicBoulderInstanceBucket& bucket = archetypeBuckets_[archetypeIndex];
        const DynamicBoulderArchetypeRange& range = archetypeRanges_[archetypeIndex];
        if (bucket.instanceCount == 0U || range.indexCount == 0U) {
            continue;
        }
        const DynamicSurfaceVoxelBatchUniforms batchUniforms{.firstInstanceOffset = bucket.firstInstance};
        SDL_PushGPUVertexUniformData(commands, 1U, &batchUniforms, sizeof(batchUniforms));
        device::drawGpuIndexedPrimitives(renderPass, range.indexCount, bucket.instanceCount, range.firstIndex, 0, 0U);
    }
}

void DynamicSurfaceVoxelRenderer::drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                                const PlanetSurfaceUniforms& uniforms,
                                                SurfaceDepthPassMode depthPassMode) const noexcept {
    if (uploadedInstanceCount_ == 0U || storageBuffer_ == nullptr || boulderVertexBuffer_ == nullptr ||
        boulderIndexBuffer_ == nullptr) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline =
        depthPassMode == SurfaceDepthPassMode::ShadowCascade ? shadowDepthPipeline_ : prepassDepthPipeline_;
    if (pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    drawArchetypeBatches(renderPass, commands, uniforms);
}

std::uint32_t DynamicSurfaceVoxelRenderer::collectVisibilityDraws(
    std::vector<visibilityBuffer::VisibilityDrawRecord>& drawRecordsInOut,
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut) const {
    const auto firstDrawIdentifier = static_cast<std::uint32_t>(drawRecordsInOut.size());
    if (uploadedInstanceCount_ == 0U || storageBuffer_ == nullptr || boulderVertexBuffer_ == nullptr ||
        boulderIndexBuffer_ == nullptr) {
        return firstDrawIdentifier;
    }
    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < dynamicBoulderArchetypeCount; ++archetypeIndex) {
        const DynamicBoulderInstanceBucket& bucket = archetypeBuckets_[archetypeIndex];
        const DynamicBoulderArchetypeRange& range = archetypeRanges_[archetypeIndex];
        if (bucket.instanceCount == 0U || range.indexCount == 0U) {
            continue;
        }
        drawRecordsInOut.push_back(visibilityBuffer::VisibilityDrawRecord{
            .firstVertexOrInstanceOffset = bucket.firstInstance,
            .firstIndexOffset = range.firstIndex,
            .channelAndCategoryCode =
                static_cast<std::uint32_t>(visibilityBuffer::VisibilityChannelIdentifier::DynamicSurfaceVoxel),
        });
    }
    if (drawRecordsInOut.size() > firstDrawIdentifier) {
        channelBindingsInOut.activeChannelMask |= visibilityBuffer::visibilityChannelBitMask(
            visibilityBuffer::VisibilityChannelIdentifier::DynamicSurfaceVoxel);
        channelBindingsInOut.dynamicVoxelRecordBuffer = storageBuffer_;
        channelBindingsInOut.dynamicVoxelVertexBuffer = boulderVertexBuffer_;
        channelBindingsInOut.dynamicVoxelIndexBuffer = boulderIndexBuffer_;
    }
    return firstDrawIdentifier;
}

void DynamicSurfaceVoxelRenderer::drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                                 const PlanetSurfaceUniforms& uniforms,
                                                 SDL_GPUGraphicsPipeline* visibilityPipeline,
                                                 std::uint32_t firstDrawIdentifier) const noexcept {
    if (renderPass == nullptr || commands == nullptr || visibilityPipeline == nullptr || uploadedInstanceCount_ == 0U ||
        storageBuffer_ == nullptr || boulderVertexBuffer_ == nullptr || boulderIndexBuffer_ == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, visibilityPipeline);
    const std::array<SDL_GPUBuffer*, 2U> vertexStorageBuffers{storageBuffer_, boulderVertexBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers.data(),
                                    static_cast<std::uint32_t>(vertexStorageBuffers.size()));
    const SDL_GPUBufferBinding indexBinding{boulderIndexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));

    std::uint32_t drawIdentifier = firstDrawIdentifier;
    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < dynamicBoulderArchetypeCount; ++archetypeIndex) {
        const DynamicBoulderInstanceBucket& bucket = archetypeBuckets_[archetypeIndex];
        const DynamicBoulderArchetypeRange& range = archetypeRanges_[archetypeIndex];
        if (bucket.instanceCount == 0U || range.indexCount == 0U) {
            continue;
        }
        const visibilityBuffer::VisibilityDrawPushUniforms pushUniforms{
            .packedChannelAndDrawHeader = visibilityBuffer::packVisibilityChannelHeader(
                visibilityBuffer::VisibilityChannelIdentifier::DynamicSurfaceVoxel, drawIdentifier++),
            .firstVertexOrInstanceOffset = bucket.firstInstance,
            .categoryCodeOrPrimitiveBits = visibilityBuffer::dynamicVoxelPrimitiveBitCount,
        };
        SDL_PushGPUVertexUniformData(commands, 1U, &pushUniforms, sizeof(pushUniforms));
        device::drawGpuIndexedPrimitives(renderPass, range.indexCount, bucket.instanceCount, range.firstIndex, 0, 0U);
    }
}

void DynamicSurfaceVoxelRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        uploadedInstanceCount_ = 0U;
        archetypeBuckets_ = {};
        if (hasPendingBoulderAtlasUpload_ && device_ != nullptr) {
            if (boulderVertexBuffer_ != nullptr) {
                SDL_ReleaseGPUBuffer(device_, boulderVertexBuffer_);
            }
            if (boulderIndexBuffer_ != nullptr) {
                SDL_ReleaseGPUBuffer(device_, boulderIndexBuffer_);
            }
            boulderVertexBuffer_ = boulderIndexBuffer_ = nullptr;
            boulderAtlasGpuBytes_ = 0U;
            archetypeRanges_ = {};
        }
    }
    hasPendingBoulderAtlasUpload_ = false;
}

} // namespace derivean::render::world
