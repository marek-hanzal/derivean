#pragma once

#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Non-owning transient GPU handles optionally supplied by the Render-Graph TransientGpuResourcePool.
struct VisibilityBufferTransientOverrides {
    SDL_GPUTexture* visibilityHardwareDepthTexture = nullptr;
    SDL_GPUTexture* coarseVrsRadianceTexture = nullptr;
    SDL_GPUBuffer* softwareVisibilityBuffer = nullptr;
    SDL_GPUBuffer* deferredTileIndirectDrawBuffer = nullptr;
    SDL_GPUBuffer* deferredClassifiedTileRecordsBuffer = nullptr;
    SDL_GPUBuffer* hierarchicalDepthScratchBufferA = nullptr;
    SDL_GPUBuffer* hierarchicalDepthScratchBufferB = nullptr;
};

// One asynchronous ring-buffer slot downloading the 13 classified indirect tile draw commands for VRS telemetry.
struct VariableRateShadingTelemetryReadbackSlot {
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    SDL_GPUFence* pendingFence = nullptr;
    bool inFlight = false;
};

// Screen-sized GPU resources for the portable Visibility Buffer, 32x32 TBDR SIMD tile classification, and half-res
// 2x2 coarse VRS shading target (aliases cleanly into the Render-Graph transient pool with 0 extra VRAM).
struct VisibilityBufferResources {
    SDL_GPUTexture* visibilityPayloadTexture = nullptr;
    SDL_GPUTexture* visibilityHardwareDepthTexture = nullptr;
    SDL_GPUTexture* coarseVrsRadianceTexture = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* resolvedSurfaceBuffer = nullptr;
    SDL_GPUBuffer* softwareVisibilityBuffer = nullptr;
    SDL_GPUBuffer* visibilitySurfelWinnerBuffer = nullptr;
    SDL_GPUBuffer* deferredTileIndirectDrawBuffer = nullptr;
    SDL_GPUBuffer* deferredClassifiedTileRecordsBuffer = nullptr;
    SDL_GPUBuffer* vrsTelemetrySnapshotBuffer = nullptr;
    std::array<VariableRateShadingTelemetryReadbackSlot, variableRateShadingTelemetryRingSlotCount>
        vrsTelemetryRingSlots{};
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::uint32_t coarseVrsWidthPixels = 0U;
    std::uint32_t coarseVrsHeightPixels = 0U;
    std::uint32_t deferredTileCapacityPerBin = 0U;
    bool ownsHardwareDepthTexture = false;
    bool ownsCoarseVrsRadianceTexture = false;
    bool ownsSoftwareVisibilityBuffer = false;
    bool ownsDeferredTileIndirectDrawBuffer = false;
    bool ownsDeferredClassifiedTileRecordsBuffer = false;

    [[nodiscard]] bool isAllocatedFor(std::uint32_t requestedWidthPixels, std::uint32_t requestedHeightPixels,
                                      const VisibilityBufferTransientOverrides& overrides = {}) const noexcept {
        const std::uint32_t requestedHalfWidth = std::max(1U, (requestedWidthPixels + 1U) / 2U);
        const std::uint32_t requestedHalfHeight = std::max(1U, (requestedHeightPixels + 1U) / 2U);
        const bool hardwareDepthMatches =
            overrides.visibilityHardwareDepthTexture != nullptr
                ? (!ownsHardwareDepthTexture &&
                   visibilityHardwareDepthTexture == overrides.visibilityHardwareDepthTexture)
                : (ownsHardwareDepthTexture && visibilityHardwareDepthTexture != nullptr);
        const bool coarseRadianceMatches =
            overrides.coarseVrsRadianceTexture != nullptr
                ? (!ownsCoarseVrsRadianceTexture && coarseVrsRadianceTexture == overrides.coarseVrsRadianceTexture)
                : (ownsCoarseVrsRadianceTexture && coarseVrsRadianceTexture != nullptr &&
                   coarseVrsWidthPixels == requestedHalfWidth && coarseVrsHeightPixels == requestedHalfHeight);
        const bool softwareVisibilityMatches =
            overrides.softwareVisibilityBuffer != nullptr
                ? (!ownsSoftwareVisibilityBuffer && softwareVisibilityBuffer == overrides.softwareVisibilityBuffer)
                : (ownsSoftwareVisibilityBuffer || softwareVisibilityBuffer == nullptr);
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
               resolvedSurfaceBuffer != nullptr && vrsTelemetrySnapshotBuffer != nullptr && hardwareDepthMatches &&
               coarseRadianceMatches && softwareVisibilityMatches && tileIndirectMatches && tileRecordsMatches &&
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
        if (ownsCoarseVrsRadianceTexture && coarseVrsRadianceTexture != nullptr) {
            totalBytes +=
                static_cast<std::size_t>(coarseVrsWidthPixels) * static_cast<std::size_t>(coarseVrsHeightPixels) * 8U;
        }
        if (visibilityDepthBuffer != nullptr) {
            totalBytes += pixelCount * sizeof(std::uint32_t);
        }
        if (resolvedSurfaceBuffer != nullptr) {
            totalBytes += pixelCount * static_cast<std::size_t>(resolvedSurfaceSampleByteSize);
        }
        if (ownsSoftwareVisibilityBuffer && softwareVisibilityBuffer != nullptr) {
            totalBytes += pixelCount * sizeof(std::uint64_t);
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
        if (vrsTelemetrySnapshotBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(deferredTileBinCount) * deferredIndirectDrawCommandByteSize;
        }
        return totalBytes;
    }
};

} // namespace derivean::render::visibilityBuffer
