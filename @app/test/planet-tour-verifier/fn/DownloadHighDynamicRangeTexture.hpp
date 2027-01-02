#pragma once

#include "planet-tour-verifier/fn/AuditHighDynamicRangePixels.hpp"
#include "planet-tour-verifier/schema/HighDynamicRangeBufferAudit.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <string>
#include <string_view>

namespace derivean::application::planetTour {

// Downloads a GPU HDR texture with 256-byte row pitch alignment (Metal + D3D12 + Vulkan compatible) and audits every
// texel via auditHighDynamicRangePixelBuffer.
[[nodiscard]] inline HighDynamicRangeBufferAudit downloadAndAuditHighDynamicRangeTexture(
    SDL_GPUDevice* gpuDevice, SDL_GPUTexture* texture, SDL_GPUTextureFormat textureFormat, std::uint32_t widthPixels,
    std::uint32_t heightPixels, std::string_view bufferLabel) {
    HighDynamicRangeBufferAudit audit{};
    audit.bufferLabel = std::string(bufferLabel);
    audit.pixelFormatName = std::string(detail::highDynamicRangeFormatName(textureFormat));
    audit.widthPixels = widthPixels;
    audit.heightPixels = heightPixels;
    audit.present = texture != nullptr;

    const std::size_t bytesPerPixel = detail::highDynamicRangeBytesPerPixel(textureFormat);
    if (gpuDevice == nullptr || texture == nullptr || bytesPerPixel == 0U || widthPixels == 0U || heightPixels == 0U) {
        return audit;
    }

    const std::uint64_t rowAlignmentPixels = bytesPerPixel == 8U ? 32U : 64U;
    const std::uint64_t alignedRowPixels =
        (static_cast<std::uint64_t>(widthPixels) + (rowAlignmentPixels - 1U)) & ~(rowAlignmentPixels - 1U);
    const std::uint64_t rowStrideBytes = alignedRowPixels * bytesPerPixel;
    if (rowStrideBytes == 0U ||
        static_cast<std::uint64_t>(heightPixels) > std::numeric_limits<std::uint32_t>::max() / rowStrideBytes) {
        return audit;
    }
    const auto transferByteCount = static_cast<std::uint32_t>(rowStrideBytes * heightPixels);

    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = transferByteCount,
        .props = 0U,
    };
    const auto releaseTransferBuffer = [gpuDevice](SDL_GPUTransferBuffer* transferBuffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> transferBuffer(
        SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation), releaseTransferBuffer);
    if (!transferBuffer) {
        return audit;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        return audit;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return audit;
    }
    SDL_GPUTextureRegion sourceRegion{};
    sourceRegion.texture = texture;
    sourceRegion.w = widthPixels;
    sourceRegion.h = heightPixels;
    sourceRegion.d = 1U;
    const SDL_GPUTextureTransferInfo destinationTransfer{
        .transfer_buffer = transferBuffer.get(),
        .offset = 0U,
        .pixels_per_row = static_cast<std::uint32_t>(alignedRowPixels),
        .rows_per_layer = heightPixels,
    };
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationTransfer);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return audit;
    }
    const bool completed = SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(gpuDevice, fence);
    if (!completed) {
        return audit;
    }

    const auto* const mappedBytes =
        static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer.get(), false));
    if (mappedBytes == nullptr) {
        return audit;
    }
    audit = auditHighDynamicRangePixelBuffer(
        std::span<const std::uint8_t>{mappedBytes, static_cast<std::size_t>(transferByteCount)}, textureFormat,
        widthPixels, heightPixels, static_cast<std::size_t>(rowStrideBytes), bufferLabel);
    SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer.get());
    return audit;
}

} // namespace derivean::application::planetTour
