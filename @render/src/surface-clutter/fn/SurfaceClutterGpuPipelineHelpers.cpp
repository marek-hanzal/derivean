#include "surface-clutter/fn/SurfaceClutterGpuPipelineHelpers.hpp"

#include "device/fn/UploadDeviceBuffers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "surface-clutter/fn/PackSurfaceClutterGpuInstances.hpp"

#include <algorithm>
#include <bit>
#include <span>
#include <vector>

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquireSurfaceClutterGraphicsPipeline(const device::GraphicsDevice& graphicsDevice,
                                                               SDL_GPUTextureFormat requestedColorFormat) {
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath = "shader/planet-surface/SurfaceClutter.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = "shader/planet-surface/SurfaceClutter.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 12U,
        .uniformBufferCount = 2U,
    };
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-clutter", requestedColorFormat,
                                               vertexShaderSpecification, fragmentShaderSpecification, true,
                                               SDL_GPU_COMPAREOP_GREATER, SDL_GPU_CULLMODE_BACK);
}

bool ensureSurfaceClutterInstanceBufferCapacity(SDL_GPUDevice* gpuDevice, std::uint32_t requiredBytes,
                                                SDL_GPUBuffer*& storageBufferInOut,
                                                SDL_GPUTransferBuffer*& transferBufferInOut,
                                                std::uint32_t& capacityBytesInOut) noexcept {
    if (gpuDevice == nullptr) {
        return false;
    }
    if (storageBufferInOut != nullptr && transferBufferInOut != nullptr && capacityBytesInOut >= requiredBytes) {
        return true;
    }
    constexpr std::uint32_t minimumInstanceCapacityBytes = 32'768U;
    const std::uint32_t targetCapacityBytes = std::bit_ceil(std::max(requiredBytes, minimumInstanceCapacityBytes));
    const SDL_GPUBufferCreateInfo storageDescription{
        .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = targetCapacityBytes,
        .props = 0U,
    };
    SDL_GPUBuffer* replacementStorage = SDL_CreateGPUBuffer(gpuDevice, &storageDescription);
    if (replacementStorage == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo transferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = targetCapacityBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* replacementTransfer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (replacementTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, replacementStorage);
        return false;
    }
    if (transferBufferInOut != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBufferInOut);
    }
    if (storageBufferInOut != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, storageBufferInOut);
    }
    storageBufferInOut = replacementStorage;
    transferBufferInOut = replacementTransfer;
    capacityBytesInOut = targetCapacityBytes;
    return true;
}

bool uploadStaticSurfaceClutterAtlasBuffers(SDL_GPUDevice* gpuDevice, SDL_GPUCopyPass* copyPass,
                                            const engine::surfaceClutter::SurfaceClutterArchetypeAtlas& atlas,
                                            SDL_GPUBuffer*& vertexBufferOut, SDL_GPUBuffer*& indexBufferOut,
                                            std::size_t& uploadedBytesOut) {
    if (gpuDevice == nullptr || copyPass == nullptr || atlas.vertices.empty() || atlas.indices.empty()) {
        return false;
    }
    const std::vector<SurfaceClutterGpuVertex> packedVertices = packSurfaceClutterArchetypeVertices(atlas.vertices);
    const auto vertexBytes = std::as_bytes(std::span{packedVertices});
    const auto indexBytes = std::as_bytes(std::span{atlas.indices});

    SDL_GPUBuffer* createdVertexBuffer =
        device::uploadGpuBuffer(gpuDevice, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, vertexBytes, copyPass);
    if (createdVertexBuffer == nullptr) {
        return false;
    }
    SDL_GPUBuffer* createdIndexBuffer =
        device::uploadGpuBuffer(gpuDevice, SDL_GPU_BUFFERUSAGE_INDEX, indexBytes, copyPass);
    if (createdIndexBuffer == nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, createdVertexBuffer);
        return false;
    }
    vertexBufferOut = createdVertexBuffer;
    indexBufferOut = createdIndexBuffer;
    uploadedBytesOut += vertexBytes.size() + indexBytes.size();
    return true;
}

bool recordSurfaceClutterGpuUpload(SDL_GPUDevice* gpuDevice, SDL_GPUCommandBuffer* commands,
                                   const engine::surfaceClutter::SurfaceClutterArchetypeAtlas& atlas,
                                   SDL_GPUTransferBuffer* instanceTransferBuffer, SDL_GPUBuffer* instanceStorageBuffer,
                                   std::uint32_t instanceByteCount, SDL_GPUBuffer*& atlasVertexBufferInOut,
                                   SDL_GPUBuffer*& atlasIndexBufferInOut, bool& hasPendingAtlasUploadOut,
                                   std::size_t& uploadedBytesOut) {
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    if (atlasVertexBufferInOut == nullptr || atlasIndexBufferInOut == nullptr) {
        if (!uploadStaticSurfaceClutterAtlasBuffers(gpuDevice, copyPass, atlas, atlasVertexBufferInOut,
                                                    atlasIndexBufferInOut, uploadedBytesOut)) {
            SDL_EndGPUCopyPass(copyPass);
            return false;
        }
        hasPendingAtlasUploadOut = true;
    }
    const SDL_GPUTransferBufferLocation instanceSource{instanceTransferBuffer, 0U};
    const SDL_GPUBufferRegion instanceDestination{instanceStorageBuffer, 0U, instanceByteCount};
    SDL_UploadToGPUBuffer(copyPass, &instanceSource, &instanceDestination, true);
    SDL_EndGPUCopyPass(copyPass);
    uploadedBytesOut += static_cast<std::size_t>(instanceByteCount);
    return true;
}

} // namespace derivean::render::world
