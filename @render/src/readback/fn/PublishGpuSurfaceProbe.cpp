#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "gpu/fn/DecodeGpuSurfaceProbeReadback.hpp"
#include "simulation/fn/GpuSubmissionFences.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include <array>
#include <cstdio>
#include <optional>

namespace derivean::render::simulation {

void applyAuthoritativeSurfaceResetGrounding(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState
) noexcept {
    worldState.cameraState.surfacePositionMeters.y =
        worldState.latestSurfaceProbeResult.playerFootSurfaceHeightMeters +
        worldState.cameraState.eyeHeightAboveSurfaceMeters;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;
    resources.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
    worldState.requiresGpuSurfaceReset = false;
}

bool harvestCompletedProbeSlots(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion,
    std::uint32_t singleSlot
) noexcept {
    if (resources.gpuDevice == nullptr) {
        return false;
    }

    const std::uint32_t startSlot =
        (singleSlot < GpuSimulationResources::kProbeRingSlotCount) ? singleSlot : 0U;
    const std::uint32_t endSlot =
        (singleSlot < GpuSimulationResources::kProbeRingSlotCount)
            ? (singleSlot + 1U)
            : static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount);

    std::array<bool, GpuSimulationResources::kProbeRingSlotCount> readyMask{};
    std::array<std::uint32_t, GpuSimulationResources::kProbeRingSlotCount> publishableSlots{};
    std::size_t publishableSlotCount = 0U;

    for (std::uint32_t slot = startSlot; slot < endSlot; ++slot) {
        SDL_GPUFence* fence = resources.probeFences[slot];
        if (fence == nullptr) {
            continue;
        }
        readyMask[slot] = waitForCompletion
            ? SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U)
            : SDL_QueryGPUFence(resources.gpuDevice, fence);
        if (readyMask[slot] &&
            resources.probeSlotMeta[slot].anchorGeneration == worldState.surfaceAnchorGeneration &&
            resources.probeSequences[slot] > resources.publishedProbeSequence) {
            publishableSlots[publishableSlotCount++] = slot;
        }
    }

    std::sort(
        publishableSlots.begin(), publishableSlots.begin() + publishableSlotCount,
        [&](std::uint32_t leftSlot, std::uint32_t rightSlot) {
            return resources.probeSequences[leftSlot] > resources.probeSequences[rightSlot];
        }
    );
    bool published = false;
    for (std::size_t candidateIndex = 0U; candidateIndex < publishableSlotCount; ++candidateIndex) {
        const auto slot = publishableSlots[candidateIndex];
        SDL_GPUTransferBuffer* downloadBuffer = resources.probeDownloadBuffers[slot];
        const void* mappedProbe = downloadBuffer != nullptr
            ? SDL_MapGPUTransferBuffer(resources.gpuDevice, downloadBuffer, false)
            : nullptr;
        if (mappedProbe == nullptr) {
            continue;
        }

        auto& probe = resources.latestProbeResult;
        const bool decoded = engine::gpu::decodeGpuSurfaceProbeReadback(mappedProbe, probe);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, downloadBuffer);
        if (!decoded) {
            continue;
        }
        const auto& metadata = resources.probeSlotMeta[slot];
        probe.hasRayMetadata = true;
        probe.hasCrosshairRaySample = true;
        probe.probeAnchorGeneration = metadata.anchorGeneration;
        probe.probeRayOriginX = metadata.rayOriginMeters.x;
        probe.probeRayOriginY = metadata.rayOriginMeters.y;
        probe.probeRayOriginZ = metadata.rayOriginMeters.z;
        probe.probeRayDirX = metadata.rayDirectionUnit.x;
        probe.probeRayDirY = metadata.rayDirectionUnit.y;
        probe.probeRayDirZ = metadata.rayDirectionUnit.z;
        probe.domain3RemainderEastMeters = metadata.domain3RemainderEastMeters;
        probe.domain3RemainderNorthMeters = metadata.domain3RemainderNorthMeters;
        resources.publishedProbeSequence = resources.probeSequences[slot];
        worldState.latestSurfaceProbeResult = probe;
        if (worldState.requiresGpuSurfaceReset &&
            resources.surfaceResetDomainsInitializedAnchorGeneration == worldState.surfaceAnchorGeneration) {
            applyAuthoritativeSurfaceResetGrounding(resources, worldState);
        }
        published = true;
        break;
    }

    for (std::uint32_t slot = startSlot; slot < endSlot; ++slot) {
        // A failed map leaves the copy owned by the ring until retry, supersession, or a new anchor.
        const bool stillPublishable =
            resources.probeSlotMeta[slot].anchorGeneration == worldState.surfaceAnchorGeneration &&
            resources.probeSequences[slot] > resources.publishedProbeSequence;
        if (!readyMask[slot] || stillPublishable) {
            continue;
        }
        SDL_GPUFence* fence = resources.probeFences[slot];
        resources.probeFences[slot] = nullptr;
        resources.probeSequences[slot] = 0ULL;
        if (fence != nullptr &&
            fence != resources.pendingPlanetReadbackFence &&
            !isFenceReferencedByProbeRing(resources, fence) &&
            !isFenceReferencedByReplayTiming(resources, fence)) {
            if (!waitForCompletion) {
                // Zero-stall wait on an already-signaled fence so SDL3 D3D12 purges completed
                // submittedCommandBuffers before returning the fence to availableFences (#107).
                SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
            }
            SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        }
    }
    return published;
}

} // namespace derivean::render::simulation
