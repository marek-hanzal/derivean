#pragma once

#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Screen-sized GPU resources for the portable Visibility Buffer:
// - visibilityPayloadTexture (R32G32_UINT): written by Pass A hardware rasterizers & future SDF/Surfel compute passes.
// - visibilityHardwareDepthTexture (D32_FLOAT): reversed-Z hardware depth buffer synced to visibilityDepthBuffer.
// - visibilityDepthBuffer (RWStructuredBuffer<uint>): exact IEEE-754 asuint(reversedZDepth) for compute merge & Hi-Z.
// - resolvedSurfaceBuffer (RWStructuredBuffer<ResolvedSurfaceSample>): compact 32 B/px unified surface payload.
// - visibilitySurfelWinnerBuffer (RWStructuredBuffer<uint>): lazily allocated deterministic 32-bit winner buffer for
//   Phase 3 3D Surfels (zero VRAM consumed until requested).
// Non-owning transient GPU handles optionally supplied by the Render-Graph TransientGpuResourcePool.
struct VisibilityBufferTransientOverrides {
    SDL_GPUTexture* visibilityHardwareDepthTexture = nullptr;
    SDL_GPUBuffer* deferredTileIndirectDrawBuffer = nullptr;
    SDL_GPUBuffer* deferredClassifiedTileRecordsBuffer = nullptr;
    SDL_GPUBuffer* hierarchicalDepthScratchBufferA = nullptr;
    SDL_GPUBuffer* hierarchicalDepthScratchBufferB = nullptr;
};

struct VisibilityBufferResources {
    SDL_GPUTexture* visibilityPayloadTexture = nullptr;
    SDL_GPUTexture* visibilityHardwareDepthTexture = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* resolvedSurfaceBuffer = nullptr;
    SDL_GPUBuffer* visibilitySurfelWinnerBuffer = nullptr;
    SDL_GPUBuffer* deferredTileIndirectDrawBuffer = nullptr;
    SDL_GPUBuffer* deferredClassifiedTileRecordsBuffer = nullptr;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::uint32_t deferredTileCapacityPerBin = 0U;
    bool ownsHardwareDepthTexture = false;
    bool ownsDeferredTileIndirectDrawBuffer = false;
    bool ownsDeferredClassifiedTileRecordsBuffer = false;

    [[nodiscard]] bool isAllocatedFor(std::uint32_t requestedWidthPixels, std::uint32_t requestedHeightPixels,
                                      const VisibilityBufferTransientOverrides& overrides = {}) const noexcept {
        const bool hardwareDepthMatches =
            overrides.visibilityHardwareDepthTexture != nullptr
                ? (!ownsHardwareDepthTexture &&
                   visibilityHardwareDepthTexture == overrides.visibilityHardwareDepthTexture)
                : (ownsHardwareDepthTexture && visibilityHardwareDepthTexture != nullptr);
        const bool tileIndirectMatches =
            overrides.deferredTileIndirectDrawBuffer != nullptr
                ? (!ownsDeferredTileIndirectDrawBuffer &&
                   deferredTileIndirectDrawBuffer == overrides.deferredTileIndirectDrawBuffer)
                : (ownsDeferredTileIndirectDrawBuffer && deferredTileIndirectDrawBuffer != nullptr);
        const bool tileRecordsMatches =
            overrides.deferredClassifiedTileRecordsBuffer != nullptr
                ? (!ownsDeferredClassifiedTileRecordsBuffer &&
                   deferredClassifiedTileRecordsBuffer == overrides.deferredClassifiedTileRecordsBuffer)
                : (ownsDeferredClassifiedTileRecordsBuffer && deferredClassifiedTileRecordsBuffer != nullptr);
        return visibilityPayloadTexture != nullptr && visibilityDepthBuffer != nullptr &&
               resolvedSurfaceBuffer != nullptr && hardwareDepthMatches && tileIndirectMatches && tileRecordsMatches &&
               widthPixels == requestedWidthPixels && heightPixels == requestedHeightPixels;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (widthPixels == 0U || heightPixels == 0U) {
            return 0U;
        }
        const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
        std::size_t totalBytes = 0U;
        if (visibilityPayloadTexture != nullptr) {
            totalBytes += pixelCount * 8U;
        }
        if (ownsHardwareDepthTexture && visibilityHardwareDepthTexture != nullptr) {
            totalBytes += pixelCount * 4U;
        }
        if (visibilityDepthBuffer != nullptr) {
            totalBytes += pixelCount * sizeof(std::uint32_t);
        }
        if (resolvedSurfaceBuffer != nullptr) {
            totalBytes += pixelCount * static_cast<std::size_t>(resolvedSurfaceSampleByteSize);
        }
        if (visibilitySurfelWinnerBuffer != nullptr) {
            totalBytes += pixelCount * sizeof(std::uint32_t);
        }
        if (ownsDeferredTileIndirectDrawBuffer && deferredTileIndirectDrawBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(deferredTileBinCount) * deferredIndirectDrawCommandByteSize;
        }
        if (ownsDeferredClassifiedTileRecordsBuffer && deferredClassifiedTileRecordsBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(deferredTileBinCount) *
                          static_cast<std::size_t>(deferredTileCapacityPerBin) * sizeof(std::uint32_t);
        }
        return totalBytes;
    }
};

} // namespace derivean::render::visibilityBuffer
