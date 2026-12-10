#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::device {

// Allocates a GPU buffer and optionally uploads initial bytes via a one-shot staging transfer pass.
[[nodiscard]] SDL_GPUBuffer* uploadInitializedStorageBuffer(SDL_GPUDevice* gpuDevice,
                                                            SDL_GPUBufferUsageFlags usageFlags,
                                                            const void* initialDataPointer,
                                                            std::uint32_t byteCount) noexcept;

// Allocates a 2D R8G8B8A8_UNORM sampled texture and uploads initial pixel bytes via a one-shot staging transfer pass.
[[nodiscard]] SDL_GPUTexture* uploadTextureRgba8(SDL_GPUDevice* gpuDevice, const std::uint8_t* pixelData,
                                                 std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;

} // namespace derivean::render::device
