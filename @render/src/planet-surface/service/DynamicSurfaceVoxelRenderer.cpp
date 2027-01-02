// RAII GPU service owning dynamic boulder atlas buffers, single-pass instance + indirect-command staging upload, and
// zero-CPU-loop single indirect Visibility Buffer submission for dynamic surface voxels.
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/UploadDeviceBuffers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/BuildDynamicBoulderAtlas.hpp"
#include "planet-surface/fn/PackDynamicBoulderInstances.hpp"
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
    return device_ != nullptr;
}

void DynamicSurfaceVoxelRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (transferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
        }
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
    storageBuffer_ = indirectCommandBuffer_ = boulderVertexBuffer_ = boulderIndexBuffer_ = nullptr;
    transferBuffer_ = nullptr;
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
    if (atlas.packedVertexWords.empty() || atlas.triangleIndices.empty() || atlas.maximumArchetypeIndexCount == 0U) {
        return false;
    }

    SDL_GPUBuffer* vertexBuffer = device::uploadGpuBuffer(
        device_, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        std::as_bytes(std::span{atlas.packedVertexWords}), copyPass);
    if (vertexBuffer == nullptr) {
        return false;
    }
    SDL_GPUBuffer* indexBuffer = device::uploadGpuBuffer(
        device_, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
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
    maximumArchetypeIndexCount_ = atlas.maximumArchetypeIndexCount;
    hasPendingBoulderAtlasUpload_ = true;
    return true;
}

bool DynamicSurfaceVoxelRenderer::uploadInstances(
    SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> instances) {
    uploadedInstanceCount_ = 0U;
    if (device_ == nullptr || commands == nullptr || instances.empty()) {
        return true;
    }

    const DynamicBoulderAtlasData& atlas = acquireSharedDynamicBoulderAtlas();
    if (atlas.packedVertexWords.empty() || atlas.triangleIndices.empty() || atlas.maximumArchetypeIndexCount == 0U) {
        return false;
    }
    const std::uint32_t instanceCount = static_cast<std::uint32_t>(instances.size());
    const std::uint32_t instanceBytes =
        instanceCount * wordsPerDynamicBoulderInstance * static_cast<std::uint32_t>(sizeof(glm::vec4));
    const std::uint32_t indirectBytes = static_cast<std::uint32_t>(sizeof(SDL_GPUIndirectDrawCommand));
    if (!ensureBufferCapacity(instanceBytes + indirectBytes)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device_, transferBuffer_, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    packDynamicBoulderInstances(explorer, view, radiusMeters, atlas.archetypeRanges, instances,
                                static_cast<glm::vec4*>(mappedMemory));
    const SDL_GPUIndirectDrawCommand indirectCommand{
        .num_vertices = atlas.maximumArchetypeIndexCount,
        .num_instances = instanceCount,
        .first_vertex = 0U,
        .first_instance = 0U,
    };
    std::memcpy(static_cast<std::byte*>(mappedMemory) + instanceBytes, &indirectCommand, indirectBytes);
    SDL_UnmapGPUTransferBuffer(device_, transferBuffer_);

    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    if (!ensureBoulderAtlasUploaded(copyPass)) {
        SDL_EndGPUCopyPass(copyPass);
        return false;
    }
    const SDL_GPUTransferBufferLocation instanceSource{transferBuffer_, 0U};
    const SDL_GPUBufferRegion instanceDestination{storageBuffer_, 0U, instanceBytes};
    SDL_UploadToGPUBuffer(copyPass, &instanceSource, &instanceDestination, true);
    const SDL_GPUTransferBufferLocation indirectSource{transferBuffer_, instanceBytes};
    const SDL_GPUBufferRegion indirectDestination{indirectCommandBuffer_, 0U, indirectBytes};
    SDL_UploadToGPUBuffer(copyPass, &indirectSource, &indirectDestination, true);
    SDL_EndGPUCopyPass(copyPass);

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
