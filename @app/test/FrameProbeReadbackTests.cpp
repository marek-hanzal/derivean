#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "GpuContractTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

bool verifyFrameProbeReadbacks(
    render::simulation::GpuSimulationResources& resources,
    render::simulation::SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    using namespace render::simulation;
    constexpr glm::vec3 firstRayOriginMeters{1.0f, 10000.0f, -0.5f};
    constexpr glm::vec3 secondRayOriginMeters{2.0f, 10000.0f, 0.75f};
    constexpr glm::vec3 downwardRayDirectionUnit{0.0f, -1.0f, 0.0f};
    const auto recordProbe = [&](SDL_GPUCommandBuffer* commandBuffer, const glm::vec3& originMeters) {
        dispatchFrameSimulation(
            commandBuffer, resources, persistence, worldState, 0.0, originMeters, downwardRayDirectionUnit, false
        );
    };
    const auto recordWithoutDownload = [&](SDL_GPUCommandBuffer* commandBuffer, const glm::vec3& originMeters) {
        auto& nextDownloadBuffer = resources.probeDownloadBuffers[resources.nextProbeBufferIndex];
        SDL_GPUTransferBuffer* availableDownloadBuffer = nextDownloadBuffer;
        nextDownloadBuffer = nullptr;
        recordProbe(commandBuffer, originMeters);
        nextDownloadBuffer = availableDownloadBuffer;
    };
    const auto verifySubmittedProbe = [&](bool skipSecondCopy) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#238 acquire frame): %s\n", SDL_GetError());
            return false;
        }
        const auto firstSlot = resources.nextProbeBufferIndex;
        recordProbe(commandBuffer, firstRayOriginMeters);
        const auto secondSlot = resources.nextProbeBufferIndex;
        if (skipSecondCopy) {
            recordWithoutDownload(commandBuffer, secondRayOriginMeters);
        } else {
            recordProbe(commandBuffer, secondRayOriginMeters);
        }
        const auto expectedSlot = skipSecondCopy ? firstSlot : secondSlot;
        const auto& expectedOriginMeters = skipSecondCopy ? firstRayOriginMeters : secondRayOriginMeters;
        const auto expectedSequence = resources.nextProbeSequence;
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        trackSubmittedFence(resources, persistence, fence, false, &worldState);
        const bool trackedExpectedSlot = fence != nullptr && resources.probeFences[expectedSlot] == fence &&
            resources.probeSequences[expectedSlot] == expectedSequence &&
            resources.probeFences[skipSecondCopy ? secondSlot : firstSlot] == nullptr;
        const bool published = harvestCompletedProbeSlots(resources, worldState, true);
        const auto& probe = worldState.latestSurfaceProbeResult;
        const bool matchesRecordedRay =
            probe.hasCrosshairRaySample && probe.hasRayMetadata && probe.hitFoundFlag > 0.5f &&
            probe.probeAnchorGeneration == worldState.surfaceAnchorGeneration &&
            probe.probeRayOriginX == expectedOriginMeters.x &&
            probe.probeRayOriginY == expectedOriginMeters.y &&
            probe.probeRayOriginZ == expectedOriginMeters.z &&
            probe.probeRayDirX == downwardRayDirectionUnit.x &&
            probe.probeRayDirY == downwardRayDirectionUnit.y &&
            probe.probeRayDirZ == downwardRayDirectionUnit.z &&
            std::abs(probe.hitEastMeters - expectedOriginMeters.x) <= 0.001f &&
            std::abs(probe.hitNorthMeters + expectedOriginMeters.z) <= 0.001f;
        const bool passed = firstSlot != secondSlot && trackedExpectedSlot && published && matchesRecordedRay;
        std::printf("[test-gpu] #238 second copy %s: slot=%u tracked=%d published=%d hit=(%.3f, %.3f) %s\n",
            skipSecondCopy ? "skipped" : "recorded", expectedSlot, trackedExpectedSlot, published,
            probe.hitEastMeters, probe.hitNorthMeters, passed ? "PASS" : "FAIL");
        return passed;
    };

    const bool retainedFirstCopy = verifySubmittedProbe(true);
    const bool selectedLastCopy = verifySubmittedProbe(false);

    const auto slotBeforeCancellation = resources.nextProbeBufferIndex;
    const auto sequenceBeforeCancellation = resources.nextProbeSequence;
    SDL_GPUCommandBuffer* cancelledCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (cancelledCommandBuffer == nullptr) {
        return false;
    }
    recordProbe(cancelledCommandBuffer, firstRayOriginMeters);
    recordWithoutDownload(cancelledCommandBuffer, secondRayOriginMeters);
    const bool cancelled = SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
    trackSubmittedFence(resources, persistence, nullptr, false, &worldState);

    SDL_GPUCommandBuffer* emptyCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (emptyCommandBuffer == nullptr) {
        return false;
    }
    recordWithoutDownload(emptyCommandBuffer, secondRayOriginMeters);
    SDL_GPUFence* emptyFence = SDL_SubmitGPUCommandBufferAndAcquireFence(emptyCommandBuffer);
    trackSubmittedFence(resources, persistence, emptyFence, false, &worldState);
    const bool cancellationDiscardedCopy =
        cancelled && emptyFence != nullptr && resources.nextProbeBufferIndex == slotBeforeCancellation &&
        resources.nextProbeSequence == sequenceBeforeCancellation &&
        !harvestCompletedProbeSlots(resources, worldState, true);
    std::printf("[test-gpu] #238 cancelled copy discarded before next frame: %s\n",
        cancellationDiscardedCopy ? "PASS" : "FAIL");
    return retainedFirstCopy && selectedLastCopy && cancellationDiscardedCopy;
}

} // namespace

bool verifyProbeReadbackAcrossFramePasses(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    using namespace render::simulation;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    GpuSimulationResources resources{};
    if (!initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    SurfaceRegionPersistenceState persistence{};
    resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
    const bool passed = verifyFrameProbeReadbacks(resources, persistence, worldState);
    releaseGpuSimulationResources(resources);
    return passed;
}

} // namespace derivean::application::test
