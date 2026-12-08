#include "readback/fn/RecordGpuSimulationReadbacks.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "surface/fn/DispatchSurfaceProbe.hpp"

namespace derivean::render::simulation {

void recordGpuSimulationReadbacks(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool activeSurfaceReady,
    bool hasUnsyncedLiveSurfaceShift,
    bool forcePlanetDiagnosticsReadback
) {
    constexpr auto ringSlotCount = static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount);
    std::uint32_t probeSlot = resources.nextProbeBufferIndex;
    const bool shouldDispatchProbe =
        activeSurfaceReady &&
        !persistence.replayState.isActive &&
        !hasUnsyncedLiveSurfaceShift &&
        resources.probeOutputBuffer != nullptr;
    if (shouldDispatchProbe && resources.probeFences[probeSlot] != nullptr) {
        const auto cursorSlot = resources.nextProbeBufferIndex;
        // A wrapped cursor waits for its slot before trying to reuse it (#110).
        harvestCompletedProbeSlots(resources, worldState, true, cursorSlot);
        if (resources.probeFences[cursorSlot] != nullptr) {
            const auto findWritableProbeSlot = [&] {
                for (std::uint32_t offset = 0U; offset < ringSlotCount; ++offset) {
                    const std::uint32_t slot = (cursorSlot + offset) % ringSlotCount;
                    if (resources.probeFences[slot] == nullptr && resources.probeDownloadBuffers[slot] != nullptr) {
                        return slot;
                    }
                }
                return ringSlotCount;
            };
            probeSlot = findWritableProbeSlot();
            if (probeSlot == ringSlotCount) {
                // A newer readable copy can supersede the unread cursor slot when the whole ring is occupied.
                harvestCompletedProbeSlots(resources, worldState, true);
                probeSlot = findWritableProbeSlot();
            }
        }
    }
    const bool probeDispatched = shouldDispatchProbe &&
        probeSlot < ringSlotCount &&
        resources.probeFences[probeSlot] == nullptr &&
        resources.probeDownloadBuffers[probeSlot] != nullptr &&
        dispatchSurfaceRaymarchProbe(commandBuffer, resources, worldState, cameraRayOriginMeters, cameraRayDirectionUnit);

    const bool wantsPlanetReadback = forcePlanetDiagnosticsReadback || resources.deferredPlanetReadbackRequested;
    const bool canCopyPlanetSnapshot =
        wantsPlanetReadback &&
        (resources.pendingPlanetReadbackFence == nullptr) &&
        (resources.planetCellCount > 0U) &&
        (resources.planetCellStateBuffers[resources.activePlanetBufferIndex] != nullptr) &&
        (resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex] != nullptr) &&
        (resources.planetDownloadBuffer != nullptr) &&
        (resources.planetMantleLayerDownloadBuffer != nullptr);
    if (wantsPlanetReadback && !canCopyPlanetSnapshot && forcePlanetDiagnosticsReadback) {
        resources.deferredPlanetReadbackRequested = true;
    }

    if (probeDispatched || canCopyPlanetSnapshot) {
        SDL_GPUCopyPass* readbackCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (readbackCopyPass != nullptr) {
            if (probeDispatched) {
                SDL_GPUBufferRegion probeSource{
                    resources.probeOutputBuffer,
                    0U,
                    static_cast<std::uint32_t>(engine::gpu::kGpuSurfaceProbeGpuByteSize)
                };
                SDL_GPUTransferBufferLocation probeDestination{resources.probeDownloadBuffers[probeSlot], 0U};
                SDL_DownloadFromGPUBuffer(readbackCopyPass, &probeSource, &probeDestination);
                resources.probeSlotMeta[probeSlot] = ProbeSlotDispatchMetadata{
                    worldState.surfaceAnchorGeneration,
                    cameraRayOriginMeters,
                    cameraRayDirectionUnit,
                    static_cast<float>(resources.domainShiftRemainderEastMeters[3U]),
                    static_cast<float>(resources.domainShiftRemainderNorthMeters[3U]),
                };
                resources.lastDispatchedProbeSlot = probeSlot;
                resources.lastDispatchedIncludedProbe = true;
                resources.nextProbeBufferIndex =
                    static_cast<std::uint32_t>((probeSlot + 1U) % GpuSimulationResources::kProbeRingSlotCount);
            }
            if (canCopyPlanetSnapshot) {
                const std::uint32_t planetBytes =
                    resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
                const std::uint32_t mantleLayerBytes =
                    resources.planetCellCount *
                    static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
                SDL_GPUBufferRegion planetSource{
                    resources.planetCellStateBuffers[resources.activePlanetBufferIndex], 0U, planetBytes
                };
                SDL_GPUTransferBufferLocation planetDestination{resources.planetDownloadBuffer, 0U};
                SDL_DownloadFromGPUBuffer(readbackCopyPass, &planetSource, &planetDestination);
                SDL_GPUBufferRegion mantleLayerSource{
                    resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex], 0U, mantleLayerBytes
                };
                SDL_GPUTransferBufferLocation mantleLayerDestination{resources.planetMantleLayerDownloadBuffer, 0U};
                SDL_DownloadFromGPUBuffer(readbackCopyPass, &mantleLayerSource, &mantleLayerDestination);
                resources.deferredPlanetReadbackRequested = false;
                resources.recordedPlanetReadback = PlanetReadbackMetadata{
                    resources.gpuPlanetCommittedClock,
                    resources.gpuPlanetCommittedStepCount,
                    resources.planetContinuumStepDurationSeconds,
                };
            }
            SDL_EndGPUCopyPass(readbackCopyPass);
        } else if (canCopyPlanetSnapshot) {
            resources.deferredPlanetReadbackRequested = true;
        }
    }
}

} // namespace derivean::render::simulation
