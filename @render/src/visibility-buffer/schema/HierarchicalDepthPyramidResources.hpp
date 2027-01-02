#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render::visibilityBuffer {

// Matches Slang HierarchicalDepthMultiMipUniforms (64 bytes, 4 x uint4 std140).
struct alignas(16) HierarchicalDepthMultiMipUniforms {
    glm::uvec4 sourceDimensionsAndOptions{0U, 0U, 0U, 0U};
    glm::uvec4 destinationDimensions12{0U, 0U, 0U, 0U};
    glm::uvec4 destinationDimensions34{0U, 0U, 0U, 0U};
    glm::uvec4 scratchOptionsAndReserved{0U, 0U, 0U, 0U};
};

static_assert(sizeof(HierarchicalDepthMultiMipUniforms) == 64U && alignof(HierarchicalDepthMultiMipUniforms) == 16U);

// Full-resolution reversed-Z R32_FLOAT Hi-Z occlusion pyramid shared cleanly between #617 Band B/C GPU Meshlets and
// #616 3D Surfels. Multi-mip groupshared downsampler uses a tiny 1/16-res intermediate uint buffer (~56 KB @ 1440p)
// instead of 4.40 MiB half/quarter scratch textures and guarantees zero same-texture read/write aliasing.
struct HierarchicalDepthPyramidResources {
    SDL_GPUTexture* pyramidTexture = nullptr;
    // Four tiny 1x1 R32_FLOAT dummy textures (16 bytes total) bound to unused mip output slots so no two bindings
    // alias.
    std::array<SDL_GPUTexture*, 4U> dummyOutputTextures{};
    SDL_GPUBuffer* scratchDepthBufferA = nullptr;
    SDL_GPUBuffer* scratchDepthBufferB = nullptr;
    std::uint32_t scratchBufferABytes = 0U;
    std::uint32_t scratchBufferBBytes = 0U;
    bool ownsScratchDepthBufferA = false;
    bool ownsScratchDepthBufferB = false;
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

    [[nodiscard]] bool isAllocatedFor(std::uint32_t requestedWidthPixels, std::uint32_t requestedHeightPixels,
                                      SDL_GPUBuffer* externalScratchBufferA = nullptr,
                                      SDL_GPUBuffer* externalScratchBufferB = nullptr) const noexcept {
        const bool scratchAMatches = externalScratchBufferA != nullptr
                                         ? (!ownsScratchDepthBufferA && scratchDepthBufferA == externalScratchBufferA)
                                         : (ownsScratchDepthBufferA && scratchDepthBufferA != nullptr);
        const bool scratchBMatches = externalScratchBufferB != nullptr
                                         ? (!ownsScratchDepthBufferB && scratchDepthBufferB == externalScratchBufferB)
                                         : (ownsScratchDepthBufferB && scratchDepthBufferB != nullptr);
        return pyramidTexture != nullptr && scratchAMatches && scratchBMatches && dummyOutputTextures[0U] != nullptr &&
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
        const std::size_t ownedScratchABytes =
            ownsScratchDepthBufferA ? static_cast<std::size_t>(scratchBufferABytes) : 0ULL;
        const std::size_t ownedScratchBBytes =
            ownsScratchDepthBufferB ? static_cast<std::size_t>(scratchBufferBBytes) : 0ULL;
        return pyramidBytes + ownedScratchABytes + ownedScratchBBytes + 16ULL;
    }
};

} // namespace derivean::render::visibilityBuffer
