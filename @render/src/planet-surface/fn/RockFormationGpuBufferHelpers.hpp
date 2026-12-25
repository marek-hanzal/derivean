#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstdint>

namespace derivean::render::world {

// Acquires the reversed-Z opaque 3D rock-formation pipeline reusing PlanetSurface.frag directly (zero fragment cheat).
[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireRockFormationGraphicsPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath = "shader/planet-surface/RockFormation.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 2U,
    };
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = "shader/planet-surface/PlanetSurface.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 10U,
        .uniformBufferCount = 2U,
    };
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-rock-formations", requestedColorFormat,
                                               vertexShaderSpecification, fragmentShaderSpecification, true,
                                               SDL_GPU_COMPAREOP_GREATER, SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline bool ensureRockFormationGpuBufferPairCapacity(
    SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usageFlags, std::uint32_t requiredBytes,
    SDL_GPUBuffer*& deviceBuffer, SDL_GPUTransferBuffer*& transferBuffer, std::uint32_t& capacityBytes) {
    if (capacityBytes >= requiredBytes && deviceBuffer != nullptr && transferBuffer != nullptr) {
        return true;
    }
    const std::uint32_t nextCapacity = std::bit_ceil(std::max(requiredBytes, 16'384U));
    const SDL_GPUBufferCreateInfo bufferInformation{usageFlags, nextCapacity, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, nextCapacity, 0U};
    auto* createdBuffer = SDL_CreateGPUBuffer(device, &bufferInformation);
    if (createdBuffer == nullptr) {
        return false;
    }
    auto* createdTransfer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
    if (createdTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(device, createdBuffer);
        return false;
    }
    if (transferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    }
    if (deviceBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, deviceBuffer);
    }
    deviceBuffer = createdBuffer;
    transferBuffer = createdTransfer;
    capacityBytes = nextCapacity;
    return true;
}

[[nodiscard]] inline bool recordRockFormationGpuBufferUpload(
    SDL_GPUCommandBuffer* commands, SDL_GPUTransferBuffer* vertexTransferBuffer, SDL_GPUBuffer* vertexStorageBuffer,
    std::uint32_t vertexByteCount, SDL_GPUTransferBuffer* indexTransferBuffer, SDL_GPUBuffer* indexBuffer,
    std::uint32_t indexByteCount) noexcept {
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation vertexSource{vertexTransferBuffer, 0U};
    const SDL_GPUBufferRegion vertexDestination{vertexStorageBuffer, 0U, vertexByteCount};
    SDL_UploadToGPUBuffer(copyPass, &vertexSource, &vertexDestination, true);
    const SDL_GPUTransferBufferLocation indexSource{indexTransferBuffer, 0U};
    const SDL_GPUBufferRegion indexDestination{indexBuffer, 0U, indexByteCount};
    SDL_UploadToGPUBuffer(copyPass, &indexSource, &indexDestination, true);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::world
