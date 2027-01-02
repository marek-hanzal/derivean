#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstring>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::application::test {

struct AdaptiveTerrainReadbackSnapshot {
    std::array<std::uint32_t, render::adaptiveTerrain::adaptiveTerrainCounterWordCount> counters{};
    std::vector<glm::vec4> leafPatchNodes{};
    std::uint32_t activeLeafCount = 0U;
    bool valid = false;
};

[[nodiscard]] inline bool downloadAdaptiveTerrainBufferRange(SDL_GPUDevice* device, SDL_GPUBuffer* sourceBuffer,
                                                             std::uint32_t byteOffset, std::uint32_t byteSize,
                                                             void* destinationBytes) noexcept {
    if (device == nullptr || sourceBuffer == nullptr || byteSize == 0U || destinationBytes == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
    if (transferBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUBufferRegion sourceRegion{sourceBuffer, byteOffset, byteSize};
    const SDL_GPUTransferBufferLocation destinationLocation{transferBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    bool copied = false;
    if (fence != nullptr) {
        const bool fenceSignaled = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        if (fenceSignaled) {
            if (const void* mappedPointer = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
                mappedPointer != nullptr) {
                std::memcpy(destinationBytes, mappedPointer, byteSize);
                SDL_UnmapGPUTransferBuffer(device, transferBuffer);
                copied = true;
            }
        }
    }
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return copied;
}

[[nodiscard]] inline AdaptiveTerrainReadbackSnapshot downloadAdaptiveTerrainQuadtreeSnapshot(
    render::device::GraphicsDevice& graphicsDevice,
    const render::adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveRenderer) {
    AdaptiveTerrainReadbackSnapshot snapshot{};
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    SDL_GPUBuffer* countersBuffer = adaptiveRenderer.activeQuadtreeCountersBuffer();
    SDL_GPUBuffer* leafNodesBuffer = adaptiveRenderer.activeLeafPatchNodesBuffer();
    if (device == nullptr || countersBuffer == nullptr || leafNodesBuffer == nullptr) {
        return snapshot;
    }
    constexpr std::uint32_t countersBytes =
        render::adaptiveTerrain::adaptiveTerrainCounterWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    if (!downloadAdaptiveTerrainBufferRange(device, countersBuffer, 0U, countersBytes, snapshot.counters.data())) {
        return snapshot;
    }
    snapshot.activeLeafCount = snapshot.counters[1U];
    if (snapshot.activeLeafCount == 0U ||
        snapshot.activeLeafCount > render::adaptiveTerrain::adaptiveTerrainMaximumLeafPatches) {
        return snapshot;
    }
    snapshot.leafPatchNodes.resize(snapshot.activeLeafCount);
    const std::uint32_t leafBytes =
        snapshot.activeLeafCount * render::adaptiveTerrain::adaptiveTerrainQuadtreeNodeByteSize;
    if (!downloadAdaptiveTerrainBufferRange(device, leafNodesBuffer, 0U, leafBytes, snapshot.leafPatchNodes.data())) {
        return snapshot;
    }
    snapshot.valid = true;
    return snapshot;
}

} // namespace derivean::application::test
