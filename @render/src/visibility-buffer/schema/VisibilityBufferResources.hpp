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

    [[nodiscard]] bool isAllocatedFor(std::uint32_t requestedWidthPixels,
                                      std::uint32_t requestedHeightPixels) const noexcept {
        return visibilityPayloadTexture != nullptr && visibilityHardwareDepthTexture != nullptr &&
               visibilityDepthBuffer != nullptr && resolvedSurfaceBuffer != nullptr &&
               deferredTileIndirectDrawBuffer != nullptr && deferredClassifiedTileRecordsBuffer != nullptr &&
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
        if (visibilityHardwareDepthTexture != nullptr) {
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
        if (deferredTileIndirectDrawBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(deferredTileBinCount) * deferredIndirectDrawCommandByteSize;
        }
        if (deferredClassifiedTileRecordsBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(deferredTileBinCount) *
                          static_cast<std::size_t>(deferredTileCapacityPerBin) * sizeof(std::uint32_t);
        }
        return totalBytes;
    }
};

} // namespace derivean::render::visibilityBuffer
