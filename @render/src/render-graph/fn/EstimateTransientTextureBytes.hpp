#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"
#include "render-graph/schema/TransientTextureDescriptor.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::render::renderGraph {

[[nodiscard]] constexpr std::size_t estimateTransientTextureFormatBytesPerTexel(
    SDL_GPUTextureFormat textureFormat) noexcept {
    switch (textureFormat) {
    case SDL_GPU_TEXTUREFORMAT_R8_UNORM:
    case SDL_GPU_TEXTUREFORMAT_R8_SNORM:
    case SDL_GPU_TEXTUREFORMAT_R8_UINT:
    case SDL_GPU_TEXTUREFORMAT_R8_INT:
    case SDL_GPU_TEXTUREFORMAT_A8_UNORM:
        return 1ULL;
    case SDL_GPU_TEXTUREFORMAT_R16_UNORM:
    case SDL_GPU_TEXTUREFORMAT_R16_SNORM:
    case SDL_GPU_TEXTUREFORMAT_R16_UINT:
    case SDL_GPU_TEXTUREFORMAT_R16_INT:
    case SDL_GPU_TEXTUREFORMAT_R16_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_R8G8_UNORM:
    case SDL_GPU_TEXTUREFORMAT_R8G8_SNORM:
    case SDL_GPU_TEXTUREFORMAT_R8G8_UINT:
    case SDL_GPU_TEXTUREFORMAT_R8G8_INT:
    case SDL_GPU_TEXTUREFORMAT_D16_UNORM:
        return 2ULL;
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM:
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM_SRGB:
    case SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM:
    case SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB:
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_SNORM:
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UINT:
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_INT:
    case SDL_GPU_TEXTUREFORMAT_R16G16_UNORM:
    case SDL_GPU_TEXTUREFORMAT_R16G16_SNORM:
    case SDL_GPU_TEXTUREFORMAT_R16G16_UINT:
    case SDL_GPU_TEXTUREFORMAT_R16G16_INT:
    case SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_R32_UINT:
    case SDL_GPU_TEXTUREFORMAT_R32_INT:
    case SDL_GPU_TEXTUREFORMAT_R32_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_D24_UNORM:
    case SDL_GPU_TEXTUREFORMAT_D32_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_D24_UNORM_S8_UINT:
    case SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT:
    case SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM:
        return 4ULL;
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_UNORM:
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_SNORM:
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_UINT:
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_INT:
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_R32G32_UINT:
    case SDL_GPU_TEXTUREFORMAT_R32G32_INT:
    case SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT:
    case SDL_GPU_TEXTUREFORMAT_D32_FLOAT_S8_UINT:
        return 8ULL;
    case SDL_GPU_TEXTUREFORMAT_R32G32B32A32_UINT:
    case SDL_GPU_TEXTUREFORMAT_R32G32B32A32_INT:
    case SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT:
        return 16ULL;
    default:
        return 0ULL;
    }
}

[[nodiscard]] constexpr std::uint32_t resolveSampleCountMultiplier(SDL_GPUSampleCount sampleCount) noexcept {
    switch (sampleCount) {
    case SDL_GPU_SAMPLECOUNT_2:
        return 2U;
    case SDL_GPU_SAMPLECOUNT_4:
        return 4U;
    case SDL_GPU_SAMPLECOUNT_8:
        return 8U;
    case SDL_GPU_SAMPLECOUNT_1:
    default:
        return 1U;
    }
}

[[nodiscard]] constexpr std::size_t estimateTransientTextureBytes(
    const TransientTextureDescriptor& descriptor) noexcept {
    const std::size_t bytesPerTexel = estimateTransientTextureFormatBytesPerTexel(descriptor.format);
    if (bytesPerTexel == 0ULL || descriptor.widthPixels == 0U || descriptor.heightPixels == 0U ||
        descriptor.mipLevelCount == 0U) {
        return 0ULL;
    }
    const std::size_t sampleMultiplier = static_cast<std::size_t>(resolveSampleCountMultiplier(descriptor.sampleCount));
    std::size_t totalBytes = 0ULL;
    std::uint32_t levelWidthPixels = descriptor.widthPixels;
    std::uint32_t levelHeightPixels = descriptor.heightPixels;
    for (std::uint32_t mipLevelIndex = 0U; mipLevelIndex < descriptor.mipLevelCount; ++mipLevelIndex) {
        totalBytes += static_cast<std::size_t>(levelWidthPixels) * static_cast<std::size_t>(levelHeightPixels) *
                      bytesPerTexel * sampleMultiplier;
        levelWidthPixels = std::max(levelWidthPixels / 2U, 1U);
        levelHeightPixels = std::max(levelHeightPixels / 2U, 1U);
    }
    return totalBytes;
}

[[nodiscard]] constexpr std::uint32_t alignTransientBufferSizeBytes(std::uint32_t requestedSizeBytes) noexcept {
    if (requestedSizeBytes == 0U) {
        return 0U;
    }
    const std::uint32_t remainder = requestedSizeBytes % minimumTransientBufferAlignmentBytes;
    if (remainder == 0U) {
        return requestedSizeBytes;
    }
    return requestedSizeBytes + (minimumTransientBufferAlignmentBytes - remainder);
}

} // namespace derivean::render::renderGraph
