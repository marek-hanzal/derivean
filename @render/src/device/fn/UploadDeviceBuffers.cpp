#include "device/fn/UploadDeviceBuffers.hpp"

#include "device/fn/StageDeviceUpload.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include <cstdint>
#include <limits>

namespace derivean::render::device {

SDL_GPUBuffer* uploadGpuBuffer(SDL_GPUDevice* gpuDevice, SDL_GPUBufferUsageFlags usage,
                               std::span<const std::byte> bytes, SDL_GPUCopyPass* copies) noexcept {
    if (gpuDevice == nullptr || bytes.empty() || bytes.size() > std::numeric_limits<std::uint32_t>::max()) {
        SDL_SetError("Invalid GPU buffer upload");
        return nullptr;
    }
    const auto byteCount = static_cast<std::uint32_t>(bytes.size());
    const SDL_GPUBufferCreateInfo allocation{usage, byteCount, 0U};
    SDL_GPUBuffer* bufferHandle = SDL_CreateGPUBuffer(gpuDevice, &allocation);
    if (bufferHandle == nullptr) {
        return nullptr;
    }

    bool uploaded = false;
    if (auto* const uploadRing = unifiedMemory::findUnifiedMemoryUploadRingForDevice(gpuDevice);
        uploadRing != nullptr) {
        if (copies != nullptr) {
            uploaded = uploadRing->uploadBuffer(nullptr, bufferHandle, 0U, bytes.data(), byteCount, false, copies);
        } else {
            SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
            if (commandBuffer != nullptr) {
                if (uploadRing->uploadBuffer(commandBuffer, bufferHandle, 0U, bytes.data(), byteCount, false)) {
                    uploaded = SDL_SubmitGPUCommandBuffer(commandBuffer);
                    if (uploaded) {
                        uploadRing->markActiveSlotSubmittedWithoutFence();
                    }
                } else {
                    SDL_CancelGPUCommandBuffer(commandBuffer);
                }
            }
        }
    }
    if (!uploaded) {
        uploaded = stageDeviceUpload(gpuDevice, bytes.data(), byteCount, copies,
                                     [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* transferBuffer) noexcept {
                                         const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
                                         const SDL_GPUBufferRegion destinationRegion{bufferHandle, 0U, byteCount};
                                         SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
                                     });
    }
    if (!uploaded) {
        SDL_ReleaseGPUBuffer(gpuDevice, bufferHandle);
        return nullptr;
    }
    return bufferHandle;
}

SDL_GPUBuffer* uploadVertexBuffer(SDL_GPUDevice* gpuDevice, std::span<const std::byte> bytes,
                                  SDL_GPUCopyPass* copies) noexcept {
    return uploadGpuBuffer(gpuDevice, SDL_GPU_BUFFERUSAGE_VERTEX, bytes, copies);
}

} // namespace derivean::render::device
