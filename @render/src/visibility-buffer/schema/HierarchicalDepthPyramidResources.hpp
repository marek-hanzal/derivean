#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render::visibilityBuffer {

// Matches Slang HierarchicalDepthBuildUniforms (32 bytes, 2 x 16B std140).
struct alignas(16) HierarchicalDepthBuildUniforms {
    glm::uvec4 sourceAndDestinationDimensions{0U, 0U, 0U, 0U};
    glm::uvec4 buildOptionsAndReserved{0U, 0U, 0U, 0U};
};

static_assert(sizeof(HierarchicalDepthBuildUniforms) == 32U && alignof(HierarchicalDepthBuildUniforms) == 16U);

// Full-resolution reversed-Z R32_FLOAT Hi-Z occlusion pyramid shared cleanly between #617 Band B/C GPU Meshlets and
// #616 3D Surfels. Ping/pong half- and quarter-res scratch textures guarantee zero same-texture read/write aliasing.
struct HierarchicalDepthPyramidResources {
    SDL_GPUTexture* pyramidTexture = nullptr;
    SDL_GPUTexture* pingScratchTexture = nullptr;
    SDL_GPUTexture* pongScratchTexture = nullptr;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::uint32_t mipCount = 0U;

    glm::mat4 previousViewProjectionMatrix{1.0f};
    glm::vec3 previousEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 previousCameraLookUnit{0.0f, 0.0f, -1.0f};
    world::SurfaceFrameIdentity previousFrameIdentity{};
    std::optional<SDL_Rect> previousViewport{};
    bool hasValidPreviousFrame = false;
    bool hasPendingCommit = false;
    glm::mat4 pendingViewProjectionMatrix{1.0f};
    glm::vec3 pendingEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 pendingCameraLookUnit{0.0f, 0.0f, -1.0f};
    world::SurfaceFrameIdentity pendingFrameIdentity{};
    std::optional<SDL_Rect> pendingViewport{};

    double lastBuildEncodeMilliseconds = 0.0;

    [[nodiscard]] bool isAllocatedFor(std::uint32_t requestedWidthPixels,
                                      std::uint32_t requestedHeightPixels) const noexcept {
        return pyramidTexture != nullptr && pingScratchTexture != nullptr && pongScratchTexture != nullptr &&
               widthPixels == requestedWidthPixels && heightPixels == requestedHeightPixels && mipCount > 0U;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (widthPixels == 0U || heightPixels == 0U || pyramidTexture == nullptr) {
            return 0U;
        }
        std::size_t pyramidBytes = 0U;
        std::uint32_t mipWidth = widthPixels;
        std::uint32_t mipHeight = heightPixels;
        for (std::uint32_t level = 0U; level < mipCount; ++level) {
            pyramidBytes += static_cast<std::size_t>(mipWidth) * static_cast<std::size_t>(mipHeight) * 4ULL;
            mipWidth = mipWidth > 1U ? (mipWidth / 2U) : 1U;
            mipHeight = mipHeight > 1U ? (mipHeight / 2U) : 1U;
        }
        const std::size_t pingBytes = static_cast<std::size_t>(widthPixels > 1U ? (widthPixels / 2U) : 1U) *
                                      static_cast<std::size_t>(heightPixels > 1U ? (heightPixels / 2U) : 1U) * 4ULL;
        const std::size_t pongBytes = static_cast<std::size_t>(widthPixels > 3U ? (widthPixels / 4U) : 1U) *
                                      static_cast<std::size_t>(heightPixels > 3U ? (heightPixels / 4U) : 1U) * 4ULL;
        return pyramidBytes + pingBytes + pongBytes;
    }
};

} // namespace derivean::render::visibilityBuffer
