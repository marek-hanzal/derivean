#pragma once

#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/schema/VariableRateShadingTelemetry.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityPreviousCameraHistory.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::render::visibilityBuffer::detail {

inline constexpr std::uint32_t deferredTileIndirectWordCount = deferredTileBinCount * 4U;

[[nodiscard]] inline bool isPreviousCameraHistoryValidForMotion(const VisibilityPreviousCameraHistory& history,
                                                                const world::SurfaceFrameIdentity& currentFrameIdentity,
                                                                const glm::vec3& currentEyeProjectedMeters,
                                                                const glm::vec3& currentCameraLookUnit) noexcept {
    if (!history.hasValidPreviousFrame || !history.previousFrameIdentity.initialized ||
        !history.previousFrameIdentity.matchesChartFrame(currentFrameIdentity)) {
        return false;
    }
    const float eyeJumpMeters = glm::length(currentEyeProjectedMeters - history.previousEyeProjectedMeters);
    const float lookAlignment =
        glm::dot(glm::normalize(currentCameraLookUnit), glm::normalize(history.previousCameraLookUnit));
    return eyeJumpMeters <= 250.0f && lookAlignment >= 0.70f;
}

inline void applyDeferredTileIndirectCountersToTelemetry(
    const std::array<std::uint32_t, deferredTileIndirectWordCount>& indirectCommandWords,
    VariableRateShadingTelemetry& telemetryInOut) noexcept {
    std::uint32_t fullRateTiles = 0U;
    for (std::uint32_t binIndex = 0U; binIndex < deferredFullRateTileBinCount; ++binIndex) {
        fullRateTiles += indirectCommandWords[binIndex * 4U + 1U];
    }
    const std::uint32_t coarseTiles = indirectCommandWords[deferredTileBinCoarseVrsComposite * 4U + 1U];
    const std::uint32_t totalActiveTiles = fullRateTiles + coarseTiles;
    telemetryInOut.fullRateTileCount = fullRateTiles;
    telemetryInOut.coarseVrsTileCount = coarseTiles;
    telemetryInOut.coarseVrsCoverageFraction =
        totalActiveTiles > 0U ? (static_cast<double>(coarseTiles) / static_cast<double>(totalActiveTiles)) : 0.0;
}

inline void harvestVariableRateTelemetryReadbackSlot(SDL_GPUDevice* device,
                                                     VariableRateShadingTelemetryReadbackSlot& slot,
                                                     VariableRateShadingTelemetry& telemetryInOut) noexcept {
    if (device == nullptr || slot.downloadTransferBuffer == nullptr) {
        return;
    }
    if (const void* mapped = SDL_MapGPUTransferBuffer(device, slot.downloadTransferBuffer, false); mapped != nullptr) {
        std::array<std::uint32_t, deferredTileIndirectWordCount> counterWords{};
        std::memcpy(counterWords.data(), mapped, sizeof(counterWords));
        SDL_UnmapGPUTransferBuffer(device, slot.downloadTransferBuffer);
        applyDeferredTileIndirectCountersToTelemetry(counterWords, telemetryInOut);
    }
    if (slot.pendingFence != nullptr) {
        SDL_ReleaseGPUFence(device, slot.pendingFence);
        slot.pendingFence = nullptr;
    }
    slot.inFlight = false;
}

inline void pollVariableRateTelemetryReadbacks(SDL_GPUDevice* device, VisibilityBufferResources& resources,
                                               VariableRateShadingTelemetry& telemetryInOut) noexcept {
    if (device == nullptr) {
        return;
    }
    for (VariableRateShadingTelemetryReadbackSlot& slot : resources.vrsTelemetryRingSlots) {
        if (slot.inFlight && slot.pendingFence != nullptr && SDL_QueryGPUFence(device, slot.pendingFence)) {
            harvestVariableRateTelemetryReadbackSlot(device, slot, telemetryInOut);
        }
    }
}

inline void enqueueVariableRateTelemetryReadback(SDL_GPUDevice* device, VisibilityBufferResources& resources,
                                                 std::uint32_t& nextSlotIndexInOut,
                                                 VariableRateShadingTelemetry& telemetryInOut) noexcept {
    if (device == nullptr || resources.vrsTelemetrySnapshotBuffer == nullptr) {
        return;
    }
    pollVariableRateTelemetryReadbacks(device, resources, telemetryInOut);
    VariableRateShadingTelemetryReadbackSlot& targetSlot = resources.vrsTelemetryRingSlots[nextSlotIndexInOut];
    if (targetSlot.inFlight || targetSlot.downloadTransferBuffer == nullptr) {
        return;
    }
    SDL_GPUCommandBuffer* const downloadCommands = SDL_AcquireGPUCommandBuffer(device);
    if (downloadCommands == nullptr) {
        return;
    }
    if (SDL_GPUCopyPass* const copyPass = SDL_BeginGPUCopyPass(downloadCommands); copyPass != nullptr) {
        constexpr std::uint32_t byteSize = deferredTileBinCount * deferredIndirectDrawCommandByteSize;
        const SDL_GPUBufferRegion sourceRegion{resources.vrsTelemetrySnapshotBuffer, 0U, byteSize};
        const SDL_GPUTransferBufferLocation destinationLocation{targetSlot.downloadTransferBuffer, 0U};
        SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
        SDL_EndGPUCopyPass(copyPass);
        targetSlot.pendingFence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCommands);
        targetSlot.inFlight = (targetSlot.pendingFence != nullptr);
        if (targetSlot.inFlight) {
            nextSlotIndexInOut = (nextSlotIndexInOut + 1U) % variableRateShadingTelemetryRingSlotCount;
        }
    } else {
        SDL_CancelGPUCommandBuffer(downloadCommands);
    }
}

inline void waitAllVariableRateTelemetryReadbacks(SDL_GPUDevice* device, VisibilityBufferResources& resources,
                                                  VariableRateShadingTelemetry& telemetryInOut) noexcept {
    if (device == nullptr) {
        return;
    }
    for (VariableRateShadingTelemetryReadbackSlot& slot : resources.vrsTelemetryRingSlots) {
        if (slot.inFlight && slot.pendingFence != nullptr) {
            SDL_WaitForGPUFences(device, true, &slot.pendingFence, 1U);
            harvestVariableRateTelemetryReadbackSlot(device, slot, telemetryInOut);
        }
    }
}

} // namespace derivean::render::visibilityBuffer::detail
