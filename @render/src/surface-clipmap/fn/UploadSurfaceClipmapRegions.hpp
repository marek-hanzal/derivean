#pragma once

#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <vector>

namespace derivean::render::world {

constexpr std::uint32_t surfaceClipmapBytesPerHalfFloatTexel = 8U;
constexpr std::uint32_t surfaceClipmapBytesPerAlbedoTexel = 4U;
constexpr std::uint32_t surfaceClipmapTransferAlignmentBytes = 16U;

struct SurfaceClipmapRectangleStagingOffsets {
    std::uint32_t heightEmissionOffsetBytes = 0U;
    std::uint32_t albedoOffsetBytes = 0U;
};

[[nodiscard]] inline std::uint32_t alignSurfaceClipmapTransferBytes(std::uint32_t byteOffset) noexcept {
    return (byteOffset + surfaceClipmapTransferAlignmentBytes - 1U) & ~(surfaceClipmapTransferAlignmentBytes - 1U);
}

[[nodiscard]] inline bool planSurfaceClipmapStagingOffsets(
    std::span<const SurfaceClipmapDirtyRectangle> dirtyRectangles,
    std::vector<SurfaceClipmapRectangleStagingOffsets>& offsetsOut, std::uint32_t& totalStagingBytesOut,
    std::uint32_t& highestDirtyRingOut) {
    offsetsOut.clear();
    offsetsOut.reserve(dirtyRectangles.size());
    std::uint32_t totalStagingBytes = 0U;
    std::uint32_t highestDirtyRing = 0U;
    for (const auto& rectangle : dirtyRectangles) {
        const std::uint32_t texelCount = rectangle.widthTexels * rectangle.heightTexels;
        totalStagingBytes = alignSurfaceClipmapTransferBytes(totalStagingBytes);
        const std::uint32_t heightOffset = totalStagingBytes;
        totalStagingBytes += texelCount * surfaceClipmapBytesPerHalfFloatTexel;

        totalStagingBytes = alignSurfaceClipmapTransferBytes(totalStagingBytes);
        const std::uint32_t albedoOffset = totalStagingBytes;
        totalStagingBytes += texelCount * surfaceClipmapBytesPerAlbedoTexel;

        offsetsOut.push_back({heightOffset, albedoOffset});
        highestDirtyRing = std::max(highestDirtyRing, rectangle.ringIndex);
    }
    totalStagingBytesOut = totalStagingBytes;
    highestDirtyRingOut = highestDirtyRing;
    return totalStagingBytes > 0U;
}

inline void copyClipmapRectangleRows(std::byte* destination, const std::byte* sourceBase,
                                     const SurfaceClipmapDirtyRectangle& rectangle,
                                     std::uint32_t bytesPerTexel) noexcept {
    const std::size_t rowBytes = static_cast<std::size_t>(rectangle.widthTexels) * bytesPerTexel;
    for (std::uint32_t rowOffset = 0U; rowOffset < rectangle.heightTexels; ++rowOffset) {
        const std::size_t sourceRow = static_cast<std::size_t>(rectangle.originTexelY) + rowOffset;
        const std::size_t sourceByteOffset =
            (sourceRow * surfaceClipmapResolution + rectangle.originTexelX) * bytesPerTexel;
        std::memcpy(destination, sourceBase + sourceByteOffset, rowBytes);
        destination += rowBytes;
    }
}

[[nodiscard]] inline bool uploadSurfaceClipmapDirtyRectangles(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* heightEmissionTexture,
    SDL_GPUTexture* albedoTexture, SDL_GPUTransferBuffer* transferBuffer,
    const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings,
    std::span<const SurfaceClipmapDirtyRectangle> dirtyRectangles,
    std::span<const SurfaceClipmapRectangleStagingOffsets> rectangleOffsets) {
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* stagingBase = static_cast<std::byte*>(mappedMemory);
    for (std::size_t index = 0U; index < dirtyRectangles.size(); ++index) {
        const auto& rectangle = dirtyRectangles[index];
        const auto& ring = rings[rectangle.ringIndex];
        copyClipmapRectangleRows(stagingBase + rectangleOffsets[index].heightEmissionOffsetBytes,
                                 reinterpret_cast<const std::byte*>(ring.texelsHalfFloat.data()), rectangle,
                                 surfaceClipmapBytesPerHalfFloatTexel);
        copyClipmapRectangleRows(stagingBase + rectangleOffsets[index].albedoOffsetBytes,
                                 reinterpret_cast<const std::byte*>(ring.albedoRgba8.data()), rectangle,
                                 surfaceClipmapBytesPerAlbedoTexel);
    }
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    for (std::size_t index = 0U; index < dirtyRectangles.size(); ++index) {
        const auto& rectangle = dirtyRectangles[index];
        const SDL_GPUTextureTransferInfo heightTransfer{transferBuffer,
                                                        rectangleOffsets[index].heightEmissionOffsetBytes,
                                                        rectangle.widthTexels, rectangle.heightTexels};
        const SDL_GPUTextureRegion heightRegion{heightEmissionTexture,
                                                0U,
                                                rectangle.ringIndex,
                                                rectangle.originTexelX,
                                                rectangle.originTexelY,
                                                0U,
                                                rectangle.widthTexels,
                                                rectangle.heightTexels,
                                                1U};
        SDL_UploadToGPUTexture(copyPass, &heightTransfer, &heightRegion, false);

        const SDL_GPUTextureTransferInfo albedoTransfer{transferBuffer, rectangleOffsets[index].albedoOffsetBytes,
                                                        rectangle.widthTexels, rectangle.heightTexels};
        const SDL_GPUTextureRegion albedoRegion{albedoTexture,
                                                0U,
                                                rectangle.ringIndex,
                                                rectangle.originTexelX,
                                                rectangle.originTexelY,
                                                0U,
                                                rectangle.widthTexels,
                                                rectangle.heightTexels,
                                                1U};
        SDL_UploadToGPUTexture(copyPass, &albedoTransfer, &albedoRegion, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::world
