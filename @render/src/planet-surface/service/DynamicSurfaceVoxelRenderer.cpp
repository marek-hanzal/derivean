// RAII GPU service owning dynamic boulder atlas buffers, coalesced UnifiedMemoryUploadRing instance + indirect-command
// direct-write upload, and zero-CPU-loop single indirect Visibility Buffer submission for dynamic surface voxels.
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/BuildDynamicBoulderAtlas.hpp"
#include "planet-surface/fn/PackDynamicBoulderInstances.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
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
    uploadRing_ = &graphicsDevice.unifiedMemoryUploadRing();
    return device_ != nullptr && uploadRing_ != nullptr;
}

void DynamicSurfaceVoxelRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (storageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, storageBuffer_);
        }
        if (indirectCommandBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, indirectCommandBuffer_);
        }
        if (boulderVertexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, boulderVertexBuffer_);
        }
        if (boulderIndexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, boulderIndexBuffer_);
        }
    }
    device_ = nullptr;
    uploadRing_ = nullptr;
    storageBuffer_ = indirectCommandBuffer_ = boulderVertexBuffer_ = boulderIndexBuffer_ = nullptr;
    archetypeRanges_ = {};
    maximumArchetypeIndexCount_ = 0U;
    capacityBytes_ = uploadedInstanceCount_ = 0U;
    boulderAtlasGpuBytes_ = 0U;
    hasPendingBoulderAtlasUpload_ = false;
}

bool DynamicSurfaceVoxelRenderer::ensureBufferCapacity(std::uint32_t requiredBytes) {
    if (indirectCommandBuffer_ == nullptr) {
        const SDL_GPUBufferCreateInfo indirectInformation{
            SDL_GPU_BUFFERUSAGE_INDIRECT, static_cast<std::uint32_t>(sizeof(SDL_GPUIndirectDrawCommand)), 0U};
        indirectCommandBuffer_ = SDL_CreateGPUBuffer(device_, &indirectInformation);
        if (indirectCommandBuffer_ == nullptr) {
            return false;
        }
    }
    if (capacityBytes_ >= requiredBytes) {
        return true;
    }
    const std::uint32_t nextCapacity = std::bit_ceil(std::max(requiredBytes, 4096U));
    const SDL_GPUBufferCreateInfo storageInformation{
        SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, nextCapacity, 0U};
    auto* storage = SDL_CreateGPUBuffer(device_, &storageInformation);
    if (storage == nullptr) {
        return false;
    }
    if (storageBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, storageBuffer_);
    }
    storageBuffer_ = storage;
    capacityBytes_ = nextCapacity;
    return true;
}

bool DynamicSurfaceVoxelRenderer::ensureBoulderAtlasStaged(unifiedMemory::UnifiedMemoryUploadBatch& uploadBatch) {
    if (boulderVertexBuffer_ != nullptr && boulderIndexBuffer_ != nullptr) {
        return true;
    }
    const DynamicBoulderAtlasData& atlas = acquireSharedDynamicBoulderAtlas();
    if (atlas.packedVertexWords.empty() || atlas.triangleIndices.empty() || atlas.maximumArchetypeIndexCount == 0U) {
        return false;
    }
    const auto vertexBytes = static_cast<std::uint32_t>(std::as_bytes(std::span{atlas.packedVertexWords}).size());
    const auto indexBytes = static_cast<std::uint32_t>(std::as_bytes(std::span{atlas.triangleIndices}).size());
    constexpr SDL_GPUBufferUsageFlags atlasBufferUsage =
        SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ;
    const SDL_GPUBufferCreateInfo vertexDescription{atlasBufferUsage, vertexBytes, 0U};
    const SDL_GPUBufferCreateInfo indexDescription{atlasBufferUsage, indexBytes, 0U};
    SDL_GPUBuffer* vertexBuffer = SDL_CreateGPUBuffer(device_, &vertexDescription);
    SDL_GPUBuffer* indexBuffer = vertexBuffer != nullptr ? SDL_CreateGPUBuffer(device_, &indexDescription) : nullptr;
    if (vertexBuffer == nullptr || indexBuffer == nullptr ||
        !uploadBatch.queueBufferUploadCopy(vertexBuffer, 0U, atlas.packedVertexWords.data(), vertexBytes, false) ||
        !uploadBatch.queueBufferUploadCopy(indexBuffer, 0U, atlas.triangleIndices.data(), indexBytes, false)) {
        if (indexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device_, indexBuffer);
        }
        if (vertexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device_, vertexBuffer);
        }
        return false;
    }
    boulderVertexBuffer_ = vertexBuffer;
    boulderIndexBuffer_ = indexBuffer;
    boulderAtlasGpuBytes_ = static_cast<std::size_t>(vertexBytes) + static_cast<std::size_t>(indexBytes);
    archetypeRanges_ = atlas.archetypeRanges;
    maximumArchetypeIndexCount_ = atlas.maximumArchetypeIndexCount;
    hasPendingBoulderAtlasUpload_ = true;
    return true;
}

bool DynamicSurfaceVoxelRenderer::uploadInstances(
    SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> instances) {
    uploadedInstanceCount_ = 0U;
    if (device_ == nullptr || uploadRing_ == nullptr || commands == nullptr || instances.empty()) {
        return true;
    }

    const DynamicBoulderAtlasData& atlas = acquireSharedDynamicBoulderAtlas();
    if (atlas.packedVertexWords.empty() || atlas.triangleIndices.empty() || atlas.maximumArchetypeIndexCount == 0U) {
        return false;
    }
    const auto instanceCount = static_cast<std::uint32_t>(instances.size());
    const std::uint32_t instanceBytes =
        instanceCount * wordsPerDynamicBoulderInstance * static_cast<std::uint32_t>(sizeof(glm::vec4));
    const auto indirectBytes = static_cast<std::uint32_t>(sizeof(SDL_GPUIndirectDrawCommand));
    if (!ensureBufferCapacity(instanceBytes)) {
        return false;
    }

    unifiedMemory::UnifiedMemoryUploadBatch uploadBatch = uploadRing_->beginBatch();
    if (!uploadBatch.isActive() || !ensureBoulderAtlasStaged(uploadBatch)) {
        return false;
    }
    void* const instanceWritePointer = uploadBatch.reserveBufferUpload(storageBuffer_, 0U, instanceBytes, true);
    if (instanceWritePointer == nullptr) {
        return false;
    }
    packDynamicBoulderInstances(explorer, view, radiusMeters, atlas.archetypeRanges, instances,
                                static_cast<glm::vec4*>(instanceWritePointer));
    uploadRing_->recordDirectStagingBytesSaved(instanceBytes);

    const SDL_GPUIndirectDrawCommand indirectCommand{
        .num_vertices = atlas.maximumArchetypeIndexCount,
        .num_instances = instanceCount,
        .first_vertex = 0U,
        .first_instance = 0U,
    };
    if (!uploadBatch.queueBufferUploadCopy(indirectCommandBuffer_, 0U, &indirectCommand, indirectBytes, true) ||
        !uploadBatch.flush(commands)) {
        return false;
    }

    uploadedInstanceCount_ = instanceCount;
    return true;
}

void DynamicSurfaceVoxelRenderer::attachVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut) const noexcept {
    if (uploadedInstanceCount_ == 0U || storageBuffer_ == nullptr || boulderVertexBuffer_ == nullptr ||
        boulderIndexBuffer_ == nullptr || indirectCommandBuffer_ == nullptr) {
        return;
    }
    channelBindingsInOut.activeChannelMask |=
        visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::DynamicSurfaceVoxel);
    channelBindingsInOut.dynamicVoxelRecordBuffer = storageBuffer_;
    channelBindingsInOut.dynamicVoxelVertexBuffer = boulderVertexBuffer_;
    channelBindingsInOut.dynamicVoxelIndexBuffer = boulderIndexBuffer_;
}

void DynamicSurfaceVoxelRenderer::drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                                 const PlanetSurfaceUniforms& uniforms,
                                                 SDL_GPUGraphicsPipeline* visibilityPipeline) const noexcept {
    if (renderPass == nullptr || commands == nullptr || visibilityPipeline == nullptr || uploadedInstanceCount_ == 0U ||
        storageBuffer_ == nullptr || boulderVertexBuffer_ == nullptr || boulderIndexBuffer_ == nullptr ||
        indirectCommandBuffer_ == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, visibilityPipeline);
    const std::array<SDL_GPUBuffer*, 3U> vertexStorageBuffers{storageBuffer_, boulderVertexBuffer_,
                                                              boulderIndexBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers.data(),
                                    static_cast<std::uint32_t>(vertexStorageBuffers.size()));
    SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    device::drawGpuPrimitivesIndirect(renderPass, indirectCommandBuffer_, 0U, 1U);
}

void DynamicSurfaceVoxelRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        uploadedInstanceCount_ = 0U;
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
            maximumArchetypeIndexCount_ = 0U;
        }
    }
    hasPendingBoulderAtlasUpload_ = false;
}

} // namespace derivean::render::world
