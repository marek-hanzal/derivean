#pragma once

#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] inline std::uint32_t alignUpToSixteenBytes(std::uint32_t byteCount) noexcept {
    return (byteCount + 15U) & ~15U;
}

// Single-pass coalesced GPU upload streamer backed by ONE shared <= 4 MiB SDL_GPUTransferBuffer.
// Coalesces buffer-growth SDL_CopyGPUBufferToBuffer commands and all 4 arena vertex/index uploads into ONE CopyPass.
class CoalescedGpuUploadStreamer {
  public:
    CoalescedGpuUploadStreamer(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                               TerrainTileGpuArenaState& arenaState) noexcept
        : device_(device), commandBuffer_(commandBuffer), arenaState_(arenaState) {
    }

    ~CoalescedGpuUploadStreamer() {
        if (mappedPointer_ != nullptr && arenaState_.sharedUploadTransferBuffer != nullptr) {
            SDL_UnmapGPUTransferBuffer(device_, arenaState_.sharedUploadTransferBuffer);
            mappedPointer_ = nullptr;
        }
        if (activeCopyPass_ != nullptr) {
            SDL_EndGPUCopyPass(activeCopyPass_);
            activeCopyPass_ = nullptr;
        }
    }

    CoalescedGpuUploadStreamer(const CoalescedGpuUploadStreamer&) = delete;
    CoalescedGpuUploadStreamer& operator=(const CoalescedGpuUploadStreamer&) = delete;

    [[nodiscard]] SDL_GPUCopyPass* ensureCopyPassOpen() noexcept {
        if (activeCopyPass_ == nullptr) {
            activeCopyPass_ = SDL_BeginGPUCopyPass(commandBuffer_);
        }
        return activeCopyPass_;
    }

    [[nodiscard]] bool copyBufferOnGpu(SDL_GPUBuffer* sourceBuffer, SDL_GPUBuffer* destinationBuffer,
                                       std::uint32_t byteCount) noexcept {
        if (byteCount == 0U || sourceBuffer == nullptr || destinationBuffer == nullptr) {
            return true;
        }
        if (!flushPendingUploads()) {
            return false;
        }
        SDL_GPUCopyPass* copyPass = ensureCopyPassOpen();
        if (copyPass == nullptr) {
            return false;
        }
        const SDL_GPUBufferLocation sourceLocation{sourceBuffer, 0U};
        const SDL_GPUBufferLocation destinationLocation{destinationBuffer, 0U};
        SDL_CopyGPUBufferToBuffer(copyPass, &sourceLocation, &destinationLocation, byteCount, false);
        return true;
    }

    [[nodiscard]] bool stageUpload(SDL_GPUBuffer* destinationBuffer, std::uint32_t destinationByteOffset,
                                   const void* sourceBytes, std::uint32_t byteCount) {
        if (byteCount == 0U) {
            return true;
        }
        if (destinationBuffer == nullptr || sourceBytes == nullptr) {
            return false;
        }
        if (!ensureSharedTransferBuffer(std::min(byteCount, maximumSharedTerrainTileTransferBytes))) {
            return false;
        }

        const auto* cursor = static_cast<const std::uint8_t*>(sourceBytes);
        std::uint32_t remainingBytes = byteCount;
        std::uint32_t currentDestinationOffset = destinationByteOffset;
        while (remainingBytes > 0U) {
            const std::uint32_t alignedOffset = alignUpToSixteenBytes(stagingCursorBytes_);
            if (mappedPointer_ != nullptr && alignedOffset >= arenaState_.sharedUploadTransferCapacityBytes) {
                if (!flushPendingUploads()) {
                    return false;
                }
            }
            if (mappedPointer_ == nullptr) {
                mappedPointer_ = static_cast<std::uint8_t*>(
                    SDL_MapGPUTransferBuffer(device_, arenaState_.sharedUploadTransferBuffer, true));
                if (mappedPointer_ == nullptr) {
                    return false;
                }
                stagingCursorBytes_ = 0U;
            }
            const std::uint32_t writeOffset = alignUpToSixteenBytes(stagingCursorBytes_);
            const std::uint32_t availableBytes = arenaState_.sharedUploadTransferCapacityBytes - writeOffset;
            const std::uint32_t chunkBytes = std::min(remainingBytes, availableBytes & ~3U);
            if (chunkBytes == 0U) {
                if (!flushPendingUploads()) {
                    return false;
                }
                continue;
            }
            std::memcpy(mappedPointer_ + writeOffset, cursor, chunkBytes);
            pendingRegions_.push_back(PendingCopyRegion{
                .destinationBuffer = destinationBuffer,
                .destinationOffsetBytes = currentDestinationOffset,
                .transferOffsetBytes = writeOffset,
                .byteCount = chunkBytes,
            });
            stagingCursorBytes_ = writeOffset + chunkBytes;
            cursor += chunkBytes;
            currentDestinationOffset += chunkBytes;
            remainingBytes -= chunkBytes;
            totalUploadedBytes_ += chunkBytes;
        }
        return true;
    }

    [[nodiscard]] bool finalize() noexcept {
        if (!flushPendingUploads()) {
            return false;
        }
        if (activeCopyPass_ != nullptr) {
            SDL_EndGPUCopyPass(activeCopyPass_);
            activeCopyPass_ = nullptr;
        }
        return true;
    }

    [[nodiscard]] std::size_t totalUploadedBytes() const noexcept {
        return totalUploadedBytes_;
    }

  private:
    struct PendingCopyRegion {
        SDL_GPUBuffer* destinationBuffer = nullptr;
        std::uint32_t destinationOffsetBytes = 0U;
        std::uint32_t transferOffsetBytes = 0U;
        std::uint32_t byteCount = 0U;
    };

    [[nodiscard]] bool ensureSharedTransferBuffer(std::uint32_t minimumRequiredBytes) noexcept {
        const std::uint32_t targetCapacity =
            std::min(maximumSharedTerrainTileTransferBytes,
                     std::bit_ceil(std::max<std::uint32_t>(minimumRequiredBytes, 262'144U)));
        if (arenaState_.sharedUploadTransferBuffer != nullptr &&
            arenaState_.sharedUploadTransferCapacityBytes >= targetCapacity) {
            return true;
        }
        if (!flushPendingUploads()) {
            return false;
        }
        const SDL_GPUTransferBufferCreateInfo createInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, targetCapacity, 0U};
        SDL_GPUTransferBuffer* replacement = SDL_CreateGPUTransferBuffer(device_, &createInformation);
        if (replacement == nullptr) {
            return false;
        }
        if (arenaState_.sharedUploadTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, arenaState_.sharedUploadTransferBuffer);
        }
        arenaState_.sharedUploadTransferBuffer = replacement;
        arenaState_.sharedUploadTransferCapacityBytes = targetCapacity;
        return true;
    }

    [[nodiscard]] bool flushPendingUploads() noexcept {
        if (mappedPointer_ != nullptr) {
            SDL_UnmapGPUTransferBuffer(device_, arenaState_.sharedUploadTransferBuffer);
            mappedPointer_ = nullptr;
        }
        if (pendingRegions_.empty()) {
            stagingCursorBytes_ = 0U;
            return true;
        }
        SDL_GPUCopyPass* copyPass = ensureCopyPassOpen();
        if (copyPass == nullptr) {
            pendingRegions_.clear();
            stagingCursorBytes_ = 0U;
            return false;
        }
        for (const PendingCopyRegion& region : pendingRegions_) {
            const SDL_GPUTransferBufferLocation source{arenaState_.sharedUploadTransferBuffer,
                                                       region.transferOffsetBytes};
            const SDL_GPUBufferRegion destination{region.destinationBuffer, region.destinationOffsetBytes,
                                                  region.byteCount};
            SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
        }
        pendingRegions_.clear();
        stagingCursorBytes_ = 0U;
        return true;
    }

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUCommandBuffer* commandBuffer_ = nullptr;
    TerrainTileGpuArenaState& arenaState_;
    SDL_GPUCopyPass* activeCopyPass_ = nullptr;
    std::uint8_t* mappedPointer_ = nullptr;
    std::uint32_t stagingCursorBytes_ = 0U;
    std::size_t totalUploadedBytes_ = 0U;
    std::vector<PendingCopyRegion> pendingRegions_;
};

} // namespace derivean::render::terrainTileManager::detail
