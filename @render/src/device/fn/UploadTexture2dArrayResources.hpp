#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <span>

namespace derivean::render::device {

// Allocates a mipmapped 2D array R8G8B8A8_UNORM sampled texture and uploads every (layer, mip) slice in one staged
// transfer buffer. layerMipLevelBytes must contain layerCount * mipLevelCount slices indexed by
// layerIndex * mipLevelCount + mipLevel, each matching (width >> mipLevel) * (height >> mipLevel) * 4 bytes.
[[nodiscard]] SDL_GPUTexture* uploadTexture2dArrayRgba8Mipmapped(
    SDL_GPUDevice* gpuDevice, std::span<const std::span<const std::uint8_t>> layerMipLevelBytes,
    std::uint32_t widthPixels, std::uint32_t heightPixels, std::uint32_t layerCount,
    SDL_GPUCopyPass* copies = nullptr) noexcept;

} // namespace derivean::render::device
