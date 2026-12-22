#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <span>

namespace derivean::render::device {

// Allocates a GPU buffer and uploads initial bytes via either a borrowed copy pass or a one-shot staging submission.
[[nodiscard]] SDL_GPUBuffer* uploadGpuBuffer(SDL_GPUDevice* gpuDevice, SDL_GPUBufferUsageFlags usage,
                                             std::span<const std::byte> bytes,
                                             SDL_GPUCopyPass* copies = nullptr) noexcept;

[[nodiscard]] SDL_GPUBuffer* uploadVertexBuffer(SDL_GPUDevice* gpuDevice, std::span<const std::byte> bytes,
                                                SDL_GPUCopyPass* copies = nullptr) noexcept;

} // namespace derivean::render::device
