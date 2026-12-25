#pragma once

#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/schema/BakedGlobeTileData.hpp"
#include "globe-tiles/schema/GlobeTileNodeRecord.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::render::world {

inline constexpr std::uint32_t globeTileQuadtreeNodeBufferBytes = globeTileMaximumNodes * sizeof(GlobeTileNodeRecord);
inline constexpr std::uint32_t globeTileStagingBufferBytes =
    globeTileMaximumUploadsPerFrame * globeTileTotalTransferSliceBytes;

struct GlobeTileAtlasGpuHandles {
    SDL_GPUTexture* albedoAtlasTexture = nullptr;
    SDL_GPUTexture* elevationThermalAtlasTexture = nullptr;
    SDL_GPUSampler* linearClampSampler = nullptr;
    SDL_GPUBuffer* quadtreeNodeBuffer = nullptr;
    SDL_GPUTransferBuffer* tileTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* nodeTransferBuffer = nullptr;
};

struct StagedGlobeTileSliceUpload {
    std::uint32_t sliceIndex = 0U;
    std::uint32_t albedoOffsetBytes = 0U;
    std::uint32_t elevationThermalOffsetBytes = 0U;
};

[[nodiscard]] inline SDL_GPUTexture* createGlobeTileTextureArray(SDL_GPUDevice* graphicsDevice,
                                                                 SDL_GPUTextureFormat textureFormat) noexcept {
    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
    textureInformation.format = textureFormat;
    textureInformation.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInformation.width = globeTileTotalTexelsPerSide;
    textureInformation.height = globeTileTotalTexelsPerSide;
    textureInformation.layer_count_or_depth = globeTileAtlasSliceCapacity;
    textureInformation.num_levels = 1U;
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return SDL_CreateGPUTexture(graphicsDevice, &textureInformation);
}

inline void releaseGlobeTileAtlasGpuHandles(SDL_GPUDevice* graphicsDevice, GlobeTileAtlasGpuHandles& handles) noexcept {
    if (graphicsDevice != nullptr) {
        if (handles.nodeTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(graphicsDevice, handles.nodeTransferBuffer);
        }
        if (handles.tileTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(graphicsDevice, handles.tileTransferBuffer);
        }
        if (handles.quadtreeNodeBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(graphicsDevice, handles.quadtreeNodeBuffer);
        }
        if (handles.linearClampSampler != nullptr) {
            SDL_ReleaseGPUSampler(graphicsDevice, handles.linearClampSampler);
        }
        if (handles.elevationThermalAtlasTexture != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice, handles.elevationThermalAtlasTexture);
        }
        if (handles.albedoAtlasTexture != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice, handles.albedoAtlasTexture);
        }
    }
    handles = {};
}

[[nodiscard]] inline bool initializeGlobeTileAtlasGpuHandles(SDL_GPUDevice* graphicsDevice,
                                                             std::span<const GlobeTileNodeRecord> initialRootNodes,
                                                             GlobeTileAtlasGpuHandles& handlesOut) noexcept {
    handlesOut = {};
    handlesOut.albedoAtlasTexture = createGlobeTileTextureArray(graphicsDevice, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM);
    handlesOut.elevationThermalAtlasTexture =
        createGlobeTileTextureArray(graphicsDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT);

    SDL_GPUSamplerCreateInfo samplerInformation{};
    samplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    handlesOut.linearClampSampler = SDL_CreateGPUSampler(graphicsDevice, &samplerInformation);

    const SDL_GPUBufferCreateInfo nodeBufferInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                                        globeTileQuadtreeNodeBufferBytes, 0U};
    handlesOut.quadtreeNodeBuffer = SDL_CreateGPUBuffer(graphicsDevice, &nodeBufferInformation);

    const SDL_GPUTransferBufferCreateInfo tileTransferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
                                                                  globeTileStagingBufferBytes, 0U};
    handlesOut.tileTransferBuffer = SDL_CreateGPUTransferBuffer(graphicsDevice, &tileTransferInformation);

    const SDL_GPUTransferBufferCreateInfo nodeTransferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
                                                                  globeTileQuadtreeNodeBufferBytes, 0U};
    handlesOut.nodeTransferBuffer = SDL_CreateGPUTransferBuffer(graphicsDevice, &nodeTransferInformation);

    if (handlesOut.albedoAtlasTexture == nullptr || handlesOut.elevationThermalAtlasTexture == nullptr ||
        handlesOut.linearClampSampler == nullptr || handlesOut.quadtreeNodeBuffer == nullptr ||
        handlesOut.tileTransferBuffer == nullptr || handlesOut.nodeTransferBuffer == nullptr) {
        releaseGlobeTileAtlasGpuHandles(graphicsDevice, handlesOut);
        return false;
    }

    const std::uint32_t initialNodeBytes =
        static_cast<std::uint32_t>(initialRootNodes.size() * sizeof(GlobeTileNodeRecord));
    void* mappedNodes = SDL_MapGPUTransferBuffer(graphicsDevice, handlesOut.nodeTransferBuffer, false);
    if (mappedNodes == nullptr) {
        releaseGlobeTileAtlasGpuHandles(graphicsDevice, handlesOut);
        return false;
    }
    std::memcpy(mappedNodes, initialRootNodes.data(), initialNodeBytes);
    SDL_UnmapGPUTransferBuffer(graphicsDevice, handlesOut.nodeTransferBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        releaseGlobeTileAtlasGpuHandles(graphicsDevice, handlesOut);
        return false;
    }
    const SDL_GPUTransferBufferLocation nodeSource{handlesOut.nodeTransferBuffer, 0U};
    const SDL_GPUBufferRegion nodeDestination{handlesOut.quadtreeNodeBuffer, 0U, initialNodeBytes};
    SDL_UploadToGPUBuffer(copyPass, &nodeSource, &nodeDestination, false);
    SDL_EndGPUCopyPass(copyPass);
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        releaseGlobeTileAtlasGpuHandles(graphicsDevice, handlesOut);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool stageGlobeTileSlicesIntoTransferBuffer(
    SDL_GPUDevice* graphicsDevice, SDL_GPUTransferBuffer* tileTransferBuffer,
    std::span<const BakedGlobeTileData> tilesToUpload,
    std::span<const StagedGlobeTileSliceUpload> sliceUploads) noexcept {
    if (tilesToUpload.empty()) {
        return true;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(graphicsDevice, tileTransferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* stagingBytes = static_cast<std::byte*>(mappedMemory);
    for (std::size_t index = 0U; index < tilesToUpload.size(); ++index) {
        const BakedGlobeTileData& tile = tilesToUpload[index];
        const StagedGlobeTileSliceUpload& upload = sliceUploads[index];
        std::memcpy(stagingBytes + upload.albedoOffsetBytes, tile.albedoAndDryLandMaskRgba8.data(),
                    globeTileAlbedoSliceBytes);
        std::memcpy(stagingBytes + upload.elevationThermalOffsetBytes, tile.elevationThermalWaterHalf4.data(),
                    globeTileElevationThermalSliceBytes);
    }
    SDL_UnmapGPUTransferBuffer(graphicsDevice, tileTransferBuffer);
    return true;
}

inline void recordGlobeTileAtlasCopyPass(SDL_GPUCopyPass* copyPass, const GlobeTileAtlasGpuHandles& handles,
                                         std::span<const StagedGlobeTileSliceUpload> sliceUploads,
                                         std::uint32_t pendingNodeUploadBytes) noexcept {
    if (copyPass == nullptr) {
        return;
    }
    for (const StagedGlobeTileSliceUpload& upload : sliceUploads) {
        const SDL_GPUTextureTransferInfo albedoSource{handles.tileTransferBuffer, upload.albedoOffsetBytes,
                                                      globeTileTotalTexelsPerSide, globeTileTotalTexelsPerSide};
        const SDL_GPUTextureRegion albedoDestination{
            handles.albedoAtlasTexture,  0U, upload.sliceIndex, 0U, 0U, 0U, globeTileTotalTexelsPerSide,
            globeTileTotalTexelsPerSide, 1U};
        SDL_UploadToGPUTexture(copyPass, &albedoSource, &albedoDestination, false);

        const SDL_GPUTextureTransferInfo elevationSource{handles.tileTransferBuffer, upload.elevationThermalOffsetBytes,
                                                         globeTileTotalTexelsPerSide, globeTileTotalTexelsPerSide};
        const SDL_GPUTextureRegion elevationDestination{
            handles.elevationThermalAtlasTexture, 0U, upload.sliceIndex, 0U, 0U, 0U, globeTileTotalTexelsPerSide,
            globeTileTotalTexelsPerSide,          1U};
        SDL_UploadToGPUTexture(copyPass, &elevationSource, &elevationDestination, false);
    }
    if (pendingNodeUploadBytes > 0U) {
        const SDL_GPUTransferBufferLocation nodeSource{handles.nodeTransferBuffer, 0U};
        const SDL_GPUBufferRegion nodeDestination{handles.quadtreeNodeBuffer, 0U, pendingNodeUploadBytes};
        SDL_UploadToGPUBuffer(copyPass, &nodeSource, &nodeDestination, true);
    }
}

} // namespace derivean::render::world
