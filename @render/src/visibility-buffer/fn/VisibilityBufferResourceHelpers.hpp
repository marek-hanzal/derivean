// Cohesive Visibility Buffer GPU resource & fallback allocator (529 lines): owns fallback textures/buffers and
// resize-safe allocation/release for payload, hardware depth, merged uint depth, resolved surface, surfel, and
// 32x32 TBDR SIMD tile-classification indirect draw buffers.
#pragma once

#include "aurora-airglow/constant/AuroraAirglowConstants.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/fn/GpuStorageBufferHelpers.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityDrawRecord.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>

namespace derivean::render::visibilityBuffer::detail {

struct VisibilityFallbackTextures {
    SDL_GPUTexture* fallbackColorTexture2d = nullptr;
    SDL_GPUTexture* fallbackTexture2dArray = nullptr;
    SDL_GPUTexture* fallbackTexture3d = nullptr;
    SDL_GPUTexture* fallbackShadowDepthTexture2d = nullptr;
    SDL_GPUBuffer* fallbackSparseSdfGridStateBuffer = nullptr;
    SDL_GPUBuffer* fallbackVirtualShadowPageTableBuffer = nullptr;
    SDL_GPUBuffer* fallbackVirtualTerrainStateBuffer = nullptr;
    SDL_GPUBuffer* fallbackVirtualTerrainPageTableBuffer = nullptr;
    SDL_GPUBuffer* fallbackAuroraIrradianceBuffer = nullptr;
    SDL_GPUBuffer* fallbackSoftwareVisibilityBuffer = nullptr;
    SDL_GPUBuffer* fallbackVolumetricBeerShadowBuffer = nullptr;
    SDL_GPUTransferBuffer* fallbackUploadTransferBuffer = nullptr;
    bool initialized = false;
    bool pendingInitialization = false;

    [[nodiscard]] bool create(SDL_GPUDevice* device) noexcept {
        if (device == nullptr) {
            return false;
        }
        constexpr SDL_GPUTextureUsageFlags usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        fallbackColorTexture2d =
            device::createTexture2d(device, 1U, 1U, filmicPostProcess::hdrSceneTextureFormat, usage);
        fallbackTexture2dArray = device::createFallbackTexture2dArray(device, filmicPostProcess::hdrSceneTextureFormat);
        fallbackTexture3d = device::createFallbackTexture3d(device, filmicPostProcess::hdrSceneTextureFormat);
        const SDL_GPUTextureCreateInfo shadowDepthDescription{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
            .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
            .width = 1U,
            .height = 1U,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        fallbackShadowDepthTexture2d = SDL_CreateGPUTexture(device, &shadowDepthDescription);
        const SDL_GPUBufferCreateInfo gridStateBufferDescription{
            .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            .size = static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::SparseSdfGridUniforms)),
            .props = 0U,
        };
        fallbackSparseSdfGridStateBuffer = SDL_CreateGPUBuffer(device, &gridStateBufferDescription);
        const SDL_GPUBufferCreateInfo shadowPageTableDescription{
            .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            .size = static_cast<std::uint32_t>(sizeof(std::uint32_t)),
            .props = 0U,
        };
        fallbackVirtualShadowPageTableBuffer = SDL_CreateGPUBuffer(device, &shadowPageTableDescription);
        const SDL_GPUBufferCreateInfo terrainStateDescription{
            .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = static_cast<std::uint32_t>(sizeof(virtualTerrainTexturing::VirtualTerrainTexturingUniforms)),
            .props = 0U,
        };
        const SDL_GPUBufferCreateInfo terrainPageTableDescription{
            .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = static_cast<std::uint32_t>(sizeof(std::uint32_t)),
            .props = 0U,
        };
        const SDL_GPUBufferCreateInfo auroraFallbackDescription{
            .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            .size = auroraAirglow::auroraIrradianceLobesBufferByteSize,
            .props = 0U,
        };
        const SDL_GPUBufferCreateInfo softwareFallbackDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = 80U,
            .props = 0U,
        };
        const SDL_GPUBufferCreateInfo volumetricBeerShadowFallbackDescription{
            .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = volumetricShadows::volumetricBeerShadowFallbackBufferByteSize,
            .props = 0U,
        };
        fallbackVirtualTerrainStateBuffer = SDL_CreateGPUBuffer(device, &terrainStateDescription);
        fallbackVirtualTerrainPageTableBuffer = SDL_CreateGPUBuffer(device, &terrainPageTableDescription);
        fallbackAuroraIrradianceBuffer = SDL_CreateGPUBuffer(device, &auroraFallbackDescription);
        fallbackSoftwareVisibilityBuffer = SDL_CreateGPUBuffer(device, &softwareFallbackDescription);
        fallbackVolumetricBeerShadowBuffer = SDL_CreateGPUBuffer(device, &volumetricBeerShadowFallbackDescription);
        const std::uint32_t fallbackUploadSize = static_cast<std::uint32_t>(
            std::max({sizeof(terrain::sparseSdf::SparseSdfGridUniforms),
                      sizeof(virtualTerrainTexturing::VirtualTerrainTexturingUniforms),
                      static_cast<std::size_t>(auroraAirglow::auroraIrradianceLobesBufferByteSize), std::size_t{80U},
                      static_cast<std::size_t>(volumetricShadows::volumetricBeerShadowFallbackBufferByteSize)}));
        const SDL_GPUTransferBufferCreateInfo uploadTransferDescription{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
            .size = fallbackUploadSize,
            .props = 0U,
        };
        fallbackUploadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &uploadTransferDescription);
        initialized = pendingInitialization = false;
        return fallbackColorTexture2d != nullptr && fallbackTexture2dArray != nullptr && fallbackTexture3d != nullptr &&
               fallbackShadowDepthTexture2d != nullptr && fallbackSparseSdfGridStateBuffer != nullptr &&
               fallbackVirtualShadowPageTableBuffer != nullptr && fallbackVirtualTerrainStateBuffer != nullptr &&
               fallbackVirtualTerrainPageTableBuffer != nullptr && fallbackAuroraIrradianceBuffer != nullptr &&
               fallbackSoftwareVisibilityBuffer != nullptr && fallbackVolumetricBeerShadowBuffer != nullptr &&
               fallbackUploadTransferBuffer != nullptr;
    }

    [[nodiscard]] bool initializeOnce(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer) noexcept {
        if (initialized || pendingInitialization) {
            return true;
        }
        if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackColorTexture2d, 0.0f) ||
            !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackTexture2dArray, 1.0f) ||
            !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackTexture3d, 0.0f)) {
            return false;
        }
        const SDL_GPUDepthStencilTargetInfo shadowClearTarget{
            .texture = fallbackShadowDepthTexture2d,
            .clear_depth = 1.0f,
            .load_op = SDL_GPU_LOADOP_CLEAR,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        if (SDL_GPURenderPass* shadowClearPass = SDL_BeginGPURenderPass(commandBuffer, nullptr, 0U, &shadowClearTarget);
            shadowClearPass != nullptr) {
            SDL_EndGPURenderPass(shadowClearPass);
        } else {
            return false;
        }
        if (void* mapped = SDL_MapGPUTransferBuffer(device, fallbackUploadTransferBuffer, true); mapped != nullptr) {
            const std::size_t uploadByteCount = std::max(
                {sizeof(terrain::sparseSdf::SparseSdfGridUniforms),
                 sizeof(virtualTerrainTexturing::VirtualTerrainTexturingUniforms),
                 static_cast<std::size_t>(auroraAirglow::auroraIrradianceLobesBufferByteSize), std::size_t{80U},
                 static_cast<std::size_t>(volumetricShadows::volumetricBeerShadowFallbackBufferByteSize)});
            std::memset(mapped, 0, uploadByteCount);
            SDL_UnmapGPUTransferBuffer(device, fallbackUploadTransferBuffer);
            if (SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer); copyPass != nullptr) {
                const SDL_GPUTransferBufferLocation sourceLocation{fallbackUploadTransferBuffer, 0U};
                const SDL_GPUBufferRegion destinationRegion{
                    fallbackSparseSdfGridStateBuffer, 0U,
                    static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::SparseSdfGridUniforms))};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
                const SDL_GPUBufferRegion pageTableRegion{fallbackVirtualShadowPageTableBuffer, 0U,
                                                          static_cast<std::uint32_t>(sizeof(std::uint32_t))};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &pageTableRegion, false);
                const SDL_GPUBufferRegion terrainStateRegion{
                    fallbackVirtualTerrainStateBuffer, 0U,
                    static_cast<std::uint32_t>(sizeof(virtualTerrainTexturing::VirtualTerrainTexturingUniforms))};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &terrainStateRegion, false);
                const SDL_GPUBufferRegion terrainPageTableRegion{fallbackVirtualTerrainPageTableBuffer, 0U,
                                                                 static_cast<std::uint32_t>(sizeof(std::uint32_t))};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &terrainPageTableRegion, false);
                const SDL_GPUBufferRegion auroraFallbackRegion{fallbackAuroraIrradianceBuffer, 0U,
                                                               auroraAirglow::auroraIrradianceLobesBufferByteSize};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &auroraFallbackRegion, false);
                const SDL_GPUBufferRegion softwareFallbackRegion{fallbackSoftwareVisibilityBuffer, 0U, 80U};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &softwareFallbackRegion, false);
                const SDL_GPUBufferRegion volumetricBeerShadowRegion{
                    fallbackVolumetricBeerShadowBuffer, 0U,
                    volumetricShadows::volumetricBeerShadowFallbackBufferByteSize};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &volumetricBeerShadowRegion, false);
                SDL_EndGPUCopyPass(copyPass);
            } else {
                return false;
            }
        } else {
            return false;
        }
        pendingInitialization = true;
        return true;
    }

    void release(SDL_GPUDevice* device) noexcept {
        device::releaseTextureIfValid(device, fallbackColorTexture2d);
        device::releaseTextureIfValid(device, fallbackTexture2dArray);
        device::releaseTextureIfValid(device, fallbackTexture3d);
        device::releaseTextureIfValid(device, fallbackShadowDepthTexture2d);
        if (device != nullptr) {
            if (fallbackSparseSdfGridStateBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackSparseSdfGridStateBuffer);
            }
            if (fallbackVirtualShadowPageTableBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackVirtualShadowPageTableBuffer);
            }
            if (fallbackVirtualTerrainStateBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackVirtualTerrainStateBuffer);
            }
            if (fallbackVirtualTerrainPageTableBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackVirtualTerrainPageTableBuffer);
            }
            if (fallbackAuroraIrradianceBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackAuroraIrradianceBuffer);
            }
            if (fallbackSoftwareVisibilityBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackSoftwareVisibilityBuffer);
            }
            if (fallbackVolumetricBeerShadowBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, fallbackVolumetricBeerShadowBuffer);
            }
            if (fallbackUploadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, fallbackUploadTransferBuffer);
            }
        }
        fallbackSparseSdfGridStateBuffer = nullptr;
        fallbackVirtualShadowPageTableBuffer = nullptr;
        fallbackVirtualTerrainStateBuffer = nullptr;
        fallbackVirtualTerrainPageTableBuffer = nullptr;
        fallbackAuroraIrradianceBuffer = nullptr;
        fallbackSoftwareVisibilityBuffer = nullptr;
        fallbackVolumetricBeerShadowBuffer = nullptr;
        fallbackUploadTransferBuffer = nullptr;
        initialized = pendingInitialization = false;
    }
};

inline void releaseVisibilityBufferResources(SDL_GPUDevice* device, VisibilityBufferResources& resources) noexcept {
    if (device != nullptr) {
        if (resources.visibilityPayloadTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.visibilityPayloadTexture);
        }
        if (resources.ownsHardwareDepthTexture && resources.visibilityHardwareDepthTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.visibilityHardwareDepthTexture);
        }
        if (resources.ownsCoarseVrsRadianceTexture && resources.coarseVrsRadianceTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.coarseVrsRadianceTexture);
        }
        if (resources.visibilityDepthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.visibilityDepthBuffer);
        }
        if (resources.resolvedSurfaceBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.resolvedSurfaceBuffer);
        }
        if (resources.ownsSoftwareVisibilityBuffer && resources.softwareVisibilityBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.softwareVisibilityBuffer);
        }
        if (resources.visibilitySurfelWinnerBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.visibilitySurfelWinnerBuffer);
        }
        if (resources.ownsDeferredTileIndirectDrawBuffer && resources.deferredTileIndirectDrawBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.deferredTileIndirectDrawBuffer);
        }
        if (resources.ownsDeferredClassifiedTileRecordsBuffer &&
            resources.deferredClassifiedTileRecordsBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.deferredClassifiedTileRecordsBuffer);
        }
        if (resources.vrsTelemetrySnapshotBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.vrsTelemetrySnapshotBuffer);
        }
        for (VariableRateShadingTelemetryReadbackSlot& slot : resources.vrsTelemetryRingSlots) {
            if (slot.pendingFence != nullptr) {
                SDL_WaitForGPUFences(device, true, &slot.pendingFence, 1U);
                SDL_ReleaseGPUFence(device, slot.pendingFence);
            }
            if (slot.downloadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, slot.downloadTransferBuffer);
            }
        }
    }
    resources = {};
}

[[nodiscard]] inline bool ensureVisibilityPersistentCoreBuffersAllocated(
    SDL_GPUDevice* device, std::uint32_t widthPixels, std::uint32_t heightPixels,
    VisibilityBufferResources& resources) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    const bool coreBuffersMatch =
        resources.visibilityPayloadTexture != nullptr && resources.visibilityDepthBuffer != nullptr &&
        resources.resolvedSurfaceBuffer != nullptr && resources.vrsTelemetrySnapshotBuffer != nullptr &&
        resources.widthPixels == widthPixels && resources.heightPixels == heightPixels;
    if (coreBuffersMatch) {
        return true;
    }

    releaseVisibilityBufferResources(device, resources);

    const SDL_GPUTextureCreateInfo payloadTextureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = visibilityPayloadTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER |
                 SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    const std::uint32_t pixelCount = widthPixels * heightPixels;
    const SDL_GPUBufferCreateInfo depthBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                 SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint32_t)),
        .props = 0U,
    };
    const SDL_GPUBufferCreateInfo resolvedSurfaceBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                 SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = pixelCount * resolvedSurfaceSampleByteSize,
        .props = 0U,
    };
    constexpr std::uint32_t telemetrySnapshotByteSize = deferredTileBinCount * deferredIndirectDrawCommandByteSize;
    const SDL_GPUBufferCreateInfo telemetrySnapshotDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = telemetrySnapshotByteSize,
        .props = 0U,
    };
    const SDL_GPUTransferBufferCreateInfo telemetryDownloadDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = telemetrySnapshotByteSize,
        .props = 0U,
    };
    resources.visibilityPayloadTexture = SDL_CreateGPUTexture(device, &payloadTextureDescription);
    resources.visibilityDepthBuffer = SDL_CreateGPUBuffer(device, &depthBufferDescription);
    resources.resolvedSurfaceBuffer = SDL_CreateGPUBuffer(device, &resolvedSurfaceBufferDescription);
    resources.vrsTelemetrySnapshotBuffer = SDL_CreateGPUBuffer(device, &telemetrySnapshotDescription);
    bool telemetrySlotsCreated = true;
    for (VariableRateShadingTelemetryReadbackSlot& slot : resources.vrsTelemetryRingSlots) {
        slot.downloadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &telemetryDownloadDescription);
        slot.pendingFence = nullptr;
        slot.inFlight = false;
        telemetrySlotsCreated &= (slot.downloadTransferBuffer != nullptr);
    }
    if (resources.visibilityPayloadTexture == nullptr || resources.visibilityDepthBuffer == nullptr ||
        resources.resolvedSurfaceBuffer == nullptr || resources.vrsTelemetrySnapshotBuffer == nullptr ||
        !telemetrySlotsCreated) {
        releaseVisibilityBufferResources(device, resources);
        return false;
    }
    resources.widthPixels = widthPixels;
    resources.heightPixels = heightPixels;
    return true;
}

[[nodiscard]] inline bool ensureVisibilityBufferResourcesAllocated(
    SDL_GPUDevice* device, std::uint32_t widthPixels, std::uint32_t heightPixels, VisibilityBufferResources& resources,
    const VisibilityBufferTransientOverrides& overrides = {}) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (resources.isAllocatedFor(widthPixels, heightPixels, overrides)) {
        return true;
    }

    const std::uint32_t tileGridWidth =
        (widthPixels + deferredShadingTileSizePixels - 1U) / deferredShadingTileSizePixels;
    const std::uint32_t tileGridHeight =
        (heightPixels + deferredShadingTileSizePixels - 1U) / deferredShadingTileSizePixels;
    const std::uint32_t tileCapacityPerBin = std::max(tileGridWidth * tileGridHeight, 1U);
    const std::uint32_t halfWidthPixels = std::max(1U, (widthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (heightPixels + 1U) / 2U);

    if (!ensureVisibilityPersistentCoreBuffersAllocated(device, widthPixels, heightPixels, resources)) {
        return false;
    }

    if (overrides.softwareVisibilityBuffer != nullptr) {
        if (resources.ownsSoftwareVisibilityBuffer && resources.softwareVisibilityBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.softwareVisibilityBuffer);
        }
        resources.softwareVisibilityBuffer = overrides.softwareVisibilityBuffer;
        resources.ownsSoftwareVisibilityBuffer = false;
    } else if (!resources.ownsSoftwareVisibilityBuffer) {
        resources.softwareVisibilityBuffer = nullptr;
    }

    if (overrides.visibilityHardwareDepthTexture != nullptr) {
        if (resources.ownsHardwareDepthTexture && resources.visibilityHardwareDepthTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.visibilityHardwareDepthTexture);
        }
        resources.visibilityHardwareDepthTexture = overrides.visibilityHardwareDepthTexture;
        resources.ownsHardwareDepthTexture = false;
    } else if (!resources.ownsHardwareDepthTexture || resources.visibilityHardwareDepthTexture == nullptr) {
        const SDL_GPUTextureCreateInfo hardwareDepthTextureDescription{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = visibilityHardwareDepthFormat,
            .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
            .width = widthPixels,
            .height = heightPixels,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        resources.visibilityHardwareDepthTexture = SDL_CreateGPUTexture(device, &hardwareDepthTextureDescription);
        resources.ownsHardwareDepthTexture = resources.visibilityHardwareDepthTexture != nullptr;
    }

    if (overrides.coarseVrsRadianceTexture != nullptr) {
        if (resources.ownsCoarseVrsRadianceTexture && resources.coarseVrsRadianceTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.coarseVrsRadianceTexture);
        }
        resources.coarseVrsRadianceTexture = overrides.coarseVrsRadianceTexture;
        resources.coarseVrsWidthPixels = halfWidthPixels;
        resources.coarseVrsHeightPixels = halfHeightPixels;
        resources.ownsCoarseVrsRadianceTexture = false;
    } else if (!resources.ownsCoarseVrsRadianceTexture || resources.coarseVrsRadianceTexture == nullptr ||
               resources.coarseVrsWidthPixels != halfWidthPixels ||
               resources.coarseVrsHeightPixels != halfHeightPixels) {
        if (resources.ownsCoarseVrsRadianceTexture && resources.coarseVrsRadianceTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.coarseVrsRadianceTexture);
        }
        const SDL_GPUTextureCreateInfo coarseRadianceDescription{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = filmicPostProcess::hdrSceneTextureFormat,
            .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
            .width = halfWidthPixels,
            .height = halfHeightPixels,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        resources.coarseVrsRadianceTexture = SDL_CreateGPUTexture(device, &coarseRadianceDescription);
        resources.coarseVrsWidthPixels = halfWidthPixels;
        resources.coarseVrsHeightPixels = halfHeightPixels;
        resources.ownsCoarseVrsRadianceTexture = resources.coarseVrsRadianceTexture != nullptr;
    }

    if (overrides.deferredTileIndirectDrawBuffer != nullptr) {
        if (resources.ownsDeferredTileIndirectDrawBuffer && resources.deferredTileIndirectDrawBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.deferredTileIndirectDrawBuffer);
        }
        resources.deferredTileIndirectDrawBuffer = overrides.deferredTileIndirectDrawBuffer;
        resources.ownsDeferredTileIndirectDrawBuffer = false;
    } else if (!resources.ownsDeferredTileIndirectDrawBuffer || resources.deferredTileIndirectDrawBuffer == nullptr) {
        const SDL_GPUBufferCreateInfo tileIndirectDrawBufferDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT,
            .size = deferredTileBinCount * deferredIndirectDrawCommandByteSize,
            .props = 0U,
        };
        resources.deferredTileIndirectDrawBuffer = SDL_CreateGPUBuffer(device, &tileIndirectDrawBufferDescription);
        resources.ownsDeferredTileIndirectDrawBuffer = resources.deferredTileIndirectDrawBuffer != nullptr;
    }

    if (overrides.deferredClassifiedTileRecordsBuffer != nullptr) {
        if (resources.ownsDeferredClassifiedTileRecordsBuffer &&
            resources.deferredClassifiedTileRecordsBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, resources.deferredClassifiedTileRecordsBuffer);
        }
        resources.deferredClassifiedTileRecordsBuffer = overrides.deferredClassifiedTileRecordsBuffer;
        resources.ownsDeferredClassifiedTileRecordsBuffer = false;
    } else if (!resources.ownsDeferredClassifiedTileRecordsBuffer ||
               resources.deferredClassifiedTileRecordsBuffer == nullptr) {
        const SDL_GPUBufferCreateInfo tileRecordsBufferDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            .size = deferredTileBinCount * tileCapacityPerBin * static_cast<std::uint32_t>(sizeof(std::uint32_t)),
            .props = 0U,
        };
        resources.deferredClassifiedTileRecordsBuffer = SDL_CreateGPUBuffer(device, &tileRecordsBufferDescription);
        resources.ownsDeferredClassifiedTileRecordsBuffer = resources.deferredClassifiedTileRecordsBuffer != nullptr;
    }

    if (resources.visibilityHardwareDepthTexture == nullptr || resources.coarseVrsRadianceTexture == nullptr ||
        resources.deferredTileIndirectDrawBuffer == nullptr ||
        resources.deferredClassifiedTileRecordsBuffer == nullptr) {
        releaseVisibilityBufferResources(device, resources);
        return false;
    }
    resources.deferredTileCapacityPerBin = tileCapacityPerBin;
    return true;
}

[[nodiscard]] inline bool ensureVisibilitySoftwareVisibilityBufferAllocated(
    SDL_GPUDevice* device, VisibilityBufferResources& resources) noexcept {
    if (device == nullptr || resources.widthPixels == 0U || resources.heightPixels == 0U) {
        return false;
    }
    if (resources.softwareVisibilityBuffer != nullptr) {
        return true;
    }
    const std::uint32_t pixelCount = resources.widthPixels * resources.heightPixels;
    const SDL_GPUBufferCreateInfo softwareBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        .size = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint64_t)),
        .props = 0U,
    };
    resources.softwareVisibilityBuffer = SDL_CreateGPUBuffer(device, &softwareBufferDescription);
    resources.ownsSoftwareVisibilityBuffer = resources.softwareVisibilityBuffer != nullptr;
    return resources.softwareVisibilityBuffer != nullptr;
}

[[nodiscard]] inline bool ensureVisibilitySurfelWinnerBufferAllocated(SDL_GPUDevice* device,
                                                                      VisibilityBufferResources& resources) noexcept {
    if (device == nullptr || resources.widthPixels == 0U || resources.heightPixels == 0U) {
        return false;
    }
    if (resources.visibilitySurfelWinnerBuffer != nullptr) {
        return true;
    }
    const std::uint32_t pixelCount = resources.widthPixels * resources.heightPixels;
    const SDL_GPUBufferCreateInfo winnerBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        .size = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint32_t)),
        .props = 0U,
    };
    resources.visibilitySurfelWinnerBuffer = SDL_CreateGPUBuffer(device, &winnerBufferDescription);
    return resources.visibilitySurfelWinnerBuffer != nullptr;
}

[[nodiscard]] inline bool ensureVisibilityDrawRecordBufferCapacity(SDL_GPUDevice* device,
                                                                   std::uint32_t requiredRecordCount,
                                                                   SDL_GPUBuffer*& storageBufferInOut,
                                                                   SDL_GPUTransferBuffer*& transferBufferInOut,
                                                                   std::uint32_t& capacityCountInOut) noexcept {
    return device::ensureGrowingUploadStorageBuffer(
        device, SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, static_cast<std::uint32_t>(sizeof(VisibilityDrawRecord)),
        initialVisibilityDrawRecordCapacity, maximumVisibilityDrawRecordCapacity, requiredRecordCount,
        storageBufferInOut, transferBufferInOut, capacityCountInOut);
}

} // namespace derivean::render::visibilityBuffer::detail
