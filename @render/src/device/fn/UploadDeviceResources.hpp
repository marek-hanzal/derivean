#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::render::device {

// Allocates a 2D R8G8B8A8_UNORM sampled texture and uploads initial pixel bytes via a one-shot staging transfer pass.
[[nodiscard]] SDL_GPUTexture* uploadTextureRgba8(SDL_GPUDevice* gpuDevice, const std::uint8_t* pixelData,
                                                 std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;

// Allocates a mipmapped 3D R8G8B8A8_UNORM sampled volume texture and uploads all mip levels in one staging copy pass.
// mipLevelBytes[level] must contain (width >> level) * (height >> level) * (depth >> level) * 4 RGBA8 bytes.
[[nodiscard]] SDL_GPUTexture* uploadTexture3dRgba8Mipmapped(
    SDL_GPUDevice* gpuDevice, std::span<const std::span<const std::uint8_t>> mipLevelBytes, std::uint32_t widthPixels,
    std::uint32_t heightPixels, std::uint32_t depthPixels, SDL_GPUCopyPass* copies = nullptr) noexcept;

// With a borrowed copy pass the caller submits all uploads before publishing the new resources.
[[nodiscard]] SDL_GPUTexture* uploadFourChannelFloatTexture(SDL_GPUDevice* gpuDevice, std::span<const float> channels,
                                                            std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                            SDL_GPUCopyPass* copies = nullptr) noexcept;
[[nodiscard]] SDL_GPUBuffer* uploadGpuBuffer(SDL_GPUDevice* gpuDevice, SDL_GPUBufferUsageFlags usage,
                                             std::span<const std::byte> bytes,
                                             SDL_GPUCopyPass* copies = nullptr) noexcept;
[[nodiscard]] SDL_GPUBuffer* uploadVertexBuffer(SDL_GPUDevice* gpuDevice, std::span<const std::byte> bytes,
                                                SDL_GPUCopyPass* copies = nullptr) noexcept;

} // namespace derivean::render::device
