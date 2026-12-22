#include "device/fn/UploadDeviceBuffers.hpp"

#include "device/fn/StageDeviceUpload.hpp"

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
    const bool uploaded =
        stageDeviceUpload(gpuDevice, bytes.data(), byteCount, copies,
                          [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* transferBuffer) noexcept {
                              const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
                              const SDL_GPUBufferRegion destinationRegion{bufferHandle, 0U, byteCount};
                              SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
                          });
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
