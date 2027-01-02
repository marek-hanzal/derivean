#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "planet-surface/schema/GpuDrivenSceneTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstring>

namespace derivean::render::world {

// Synchronously downloads the tiny GPU-driven counter buffers (256 B AdaptiveTerrain quadtree counters + 64 B
// AdaptiveTerrain HW/SW raster queue counters + 16 B GpuFluid cull counters) for diagnostic verification and tests
// without stalling normal live play frames.
[[nodiscard]] inline bool readGpuDrivenSceneCounters(SDL_GPUDevice* device,
                                                     const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrain,
                                                     const gpuFluid::GpuFluidRenderer& gpuFluid,
                                                     GpuDrivenSceneTelemetry& telemetryInOut) noexcept {
    telemetryInOut.gpuCountersSynchronized = false;
    telemetryInOut.activeTerrainLeafCount = 0U;
    telemetryInOut.cameraVisibleTerrainLeafCount = 0U;
    telemetryInOut.hardwareRasterizedMeshletCount = 0U;
    telemetryInOut.softwareRasterizedMeshletCount = 0U;
    telemetryInOut.hizCulledTerrainLeafCount = 0U;
    telemetryInOut.hizCulledFluidMeshletCount = 0U;
    if (device == nullptr) {
        return false;
    }

    SDL_GPUBuffer* terrainCountersBuffer = adaptiveTerrain.activeQuadtreeCountersBuffer();
    SDL_GPUBuffer* rasterQueueCountersBuffer = adaptiveTerrain.activeRasterQueueIndirectCommandsBuffer();
    SDL_GPUBuffer* fluidCountersBuffer = gpuFluid.cullCountersBuffer();
    if (terrainCountersBuffer == nullptr && rasterQueueCountersBuffer == nullptr && fluidCountersBuffer == nullptr) {
        telemetryInOut.gpuCountersSynchronized = true;
        return true;
    }

    constexpr std::uint32_t terrainCounterBytes =
        adaptiveTerrain::adaptiveTerrainCounterWordCount * sizeof(std::uint32_t);
    constexpr std::uint32_t rasterQueueCounterBytes =
        adaptiveTerrain::adaptiveTerrainRasterQueueCommandWordCount * sizeof(std::uint32_t);
    constexpr std::uint32_t fluidCounterBytes = 4U * sizeof(std::uint32_t);
    const std::uint32_t totalDownloadBytes = (terrainCountersBuffer != nullptr ? terrainCounterBytes : 0U) +
                                             (rasterQueueCountersBuffer != nullptr ? rasterQueueCounterBytes : 0U) +
                                             (fluidCountersBuffer != nullptr ? fluidCounterBytes : 0U);

    const SDL_GPUTransferBufferCreateInfo downloadInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = totalDownloadBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* downloadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &downloadInfo);
    if (downloadTransferBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, downloadTransferBuffer);
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        SDL_ReleaseGPUTransferBuffer(device, downloadTransferBuffer);
        return false;
    }

    std::uint32_t downloadOffset = 0U;
    std::uint32_t terrainOffset = 0U;
    std::uint32_t rasterQueueOffset = 0U;
    std::uint32_t fluidOffset = 0U;
    if (terrainCountersBuffer != nullptr) {
        terrainOffset = downloadOffset;
        const SDL_GPUBufferRegion source{terrainCountersBuffer, 0U, terrainCounterBytes};
        const SDL_GPUTransferBufferLocation destination{downloadTransferBuffer, terrainOffset};
        SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
        downloadOffset += terrainCounterBytes;
    }
    if (rasterQueueCountersBuffer != nullptr) {
        rasterQueueOffset = downloadOffset;
        const SDL_GPUBufferRegion source{rasterQueueCountersBuffer, 0U, rasterQueueCounterBytes};
        const SDL_GPUTransferBufferLocation destination{downloadTransferBuffer, rasterQueueOffset};
        SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
        downloadOffset += rasterQueueCounterBytes;
    }
    if (fluidCountersBuffer != nullptr) {
        fluidOffset = downloadOffset;
        const SDL_GPUBufferRegion source{fluidCountersBuffer, 0U, fluidCounterBytes};
        const SDL_GPUTransferBufferLocation destination{downloadTransferBuffer, fluidOffset};
        SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
    }
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, downloadTransferBuffer);
        return false;
    }
    const bool waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    if (!waited) {
        SDL_ReleaseGPUTransferBuffer(device, downloadTransferBuffer);
        return false;
    }

    const auto* mappedBytes =
        static_cast<const std::byte*>(SDL_MapGPUTransferBuffer(device, downloadTransferBuffer, false));
    if (mappedBytes == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, downloadTransferBuffer);
        return false;
    }
    if (terrainCountersBuffer != nullptr) {
        std::array<std::uint32_t, adaptiveTerrain::adaptiveTerrainCounterWordCount> terrainWords{};
        std::memcpy(terrainWords.data(), mappedBytes + terrainOffset, terrainCounterBytes);
        telemetryInOut.activeTerrainLeafCount = terrainWords[1U];
        telemetryInOut.hizCulledTerrainLeafCount =
            terrainWords[adaptiveTerrain::adaptiveTerrainHiZCulledCountWordOffset];
    }
    if (rasterQueueCountersBuffer != nullptr) {
        std::array<std::uint32_t, adaptiveTerrain::adaptiveTerrainRasterQueueCommandWordCount> rasterWords{};
        std::memcpy(rasterWords.data(), mappedBytes + rasterQueueOffset, rasterQueueCounterBytes);
        telemetryInOut.hardwareRasterizedMeshletCount =
            rasterWords[adaptiveTerrain::adaptiveTerrainRasterQueueHardwareInstanceWordOffset];
        telemetryInOut.softwareRasterizedMeshletCount =
            rasterWords[adaptiveTerrain::adaptiveTerrainRasterQueueSoftwareDispatchWordOffset];
        telemetryInOut.cameraVisibleTerrainLeafCount =
            telemetryInOut.hardwareRasterizedMeshletCount + telemetryInOut.softwareRasterizedMeshletCount;
    }
    if (fluidCountersBuffer != nullptr) {
        std::array<std::uint32_t, 4U> fluidWords{};
        std::memcpy(fluidWords.data(), mappedBytes + fluidOffset, fluidCounterBytes);
        telemetryInOut.hizCulledFluidMeshletCount = fluidWords[0U] + fluidWords[1U];
    }
    SDL_UnmapGPUTransferBuffer(device, downloadTransferBuffer);
    SDL_ReleaseGPUTransferBuffer(device, downloadTransferBuffer);
    telemetryInOut.gpuCountersSynchronized = true;
    return true;
}

} // namespace derivean::render::world
