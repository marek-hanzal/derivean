#pragma once

#include "surface-clutter/schema/SurfaceClutterArchetypeAtlas.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// Acquires the reversed-Z opaque GPU-instanced clutter graphics pipeline matching PlanetSurface fragment slots 0..11.
[[nodiscard]] SDL_GPUGraphicsPipeline* acquireSurfaceClutterGraphicsPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat);

// Ensures the dynamic clutter instance storage/transfer GPU buffer pair holds at least requiredBytes.
[[nodiscard]] bool ensureSurfaceClutterInstanceBufferCapacity(SDL_GPUDevice* gpuDevice, std::uint32_t requiredBytes,
                                                              SDL_GPUBuffer*& storageBufferInOut,
                                                              SDL_GPUTransferBuffer*& transferBufferInOut,
                                                              std::uint32_t& capacityBytesInOut) noexcept;

// Uploads the static 16 x 3 clutter archetype vertex storage buffer and 16-bit index buffer once in copyPass.
[[nodiscard]] bool uploadStaticSurfaceClutterAtlasBuffers(
    SDL_GPUDevice* gpuDevice, SDL_GPUCopyPass* copyPass,
    const engine::surfaceClutter::SurfaceClutterArchetypeAtlas& atlas, SDL_GPUBuffer*& vertexBufferOut,
    SDL_GPUBuffer*& indexBufferOut, std::size_t& uploadedBytesOut);

// Records one GPU copy pass uploading the staged clutter instance buffer and lazily uploading the static atlas once.
[[nodiscard]] bool recordSurfaceClutterGpuUpload(SDL_GPUDevice* gpuDevice, SDL_GPUCommandBuffer* commands,
                                                 const engine::surfaceClutter::SurfaceClutterArchetypeAtlas& atlas,
                                                 SDL_GPUTransferBuffer* instanceTransferBuffer,
                                                 SDL_GPUBuffer* instanceStorageBuffer, std::uint32_t instanceByteCount,
                                                 SDL_GPUBuffer*& atlasVertexBufferInOut,
                                                 SDL_GPUBuffer*& atlasIndexBufferInOut, bool& hasPendingAtlasUploadOut,
                                                 std::size_t& uploadedBytesOut);

} // namespace world
} // namespace derivean::render
