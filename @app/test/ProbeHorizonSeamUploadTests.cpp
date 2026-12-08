#include "GpuContractTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "gpu/fn/BuildHorizonSeamPatch.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace derivean::application::test {

namespace {

using ProbeTriangles = std::array<engine::gpu::GpuHorizonSeamTriangle, engine::gpu::kMaxHorizonSeamTriangles>;

// Inside the 64 m D3 outer collar, a vertical ray must have the same hit coordinates on either retry.
constexpr glm::vec3 collarRayOriginMeters{16338.0f, 6000.0f, 10531.25f};
constexpr glm::vec3 downwardRayDirection{0.0f, -1.0f, 0.0f};

bool verifyProbeSeamTransfers(
    render::simulation::GpuSimulationResources& resources,
    render::simulation::SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUTransferBuffer* triangleReadback
) {
    const auto recordProbe = [&](SDL_GPUCommandBuffer* commandBuffer) {
        render::simulation::dispatchFrameSimulation(
            commandBuffer, resources, persistence, worldState, 0.0,
            collarRayOriginMeters, downwardRayDirection, false
        );
    };
    const auto submitAndTrack = [&](SDL_GPUCommandBuffer* commandBuffer) {
        SDL_GPUFence* submissionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        render::simulation::trackSubmittedFence(resources, persistence, submissionFence, false, &worldState);
        return submissionFence != nullptr;
    };
    const auto verifyCurrentProbe = [&](const char* scenario) {
        ProbeTriangles expectedTriangles{};
        ProbeTriangles actualTriangles{};
        const std::uint32_t expectedCount = engine::gpu::buildHorizonSeamPatchTriangles(
            worldState.planetGrid, worldState.surfaceAnchor, expectedTriangles
        );
        const auto triangleBytes = static_cast<std::uint32_t>(expectedCount * sizeof(expectedTriangles.front()));
        const bool available = render::simulation::downloadBufferBlocking(
            resources.gpuDevice, resources.probeHorizonSeamPatchBuffer, triangleReadback,
            actualTriangles.data(), triangleBytes
        );
        const bool exactGeometry = expectedCount == expectedTriangles.size() && available &&
            std::memcmp(actualTriangles.data(), expectedTriangles.data(), triangleBytes) == 0;
        const bool published = render::simulation::harvestCompletedProbeSlots(resources, worldState, true);
        const auto& hit = worldState.latestSurfaceProbeResult;
        const bool hitsCollar = published && hit.hasCrosshairRaySample && hit.hitFoundFlag > 0.5f &&
            hit.probeAnchorGeneration == worldState.surfaceAnchorGeneration && hit.hitDomainIndex == 3.0f &&
            std::abs(hit.hitEastMeters - collarRayOriginMeters.x) <= 0.01f &&
            std::abs(hit.hitNorthMeters + collarRayOriginMeters.z) <= 0.01f &&
            std::isfinite(hit.hitSurfaceHeightMeters);
        std::printf(
            "[test-155] %s: %u triangles byte-exact=%d D3 hit=%d elevation=%.3f m\n",
            scenario, expectedCount, exactGeometry, hitsCollar, hit.hitSurfaceHeightMeters
        );
        return exactGeometry && hitsCollar;
    };
    const auto submitProbe = [&] {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (commandBuffer == nullptr) {
            return false;
        }
        recordProbe(commandBuffer);
        return submitAndTrack(commandBuffer);
    };

    if (!submitProbe() || !verifyCurrentProbe("first anchor")) {
        return false;
    }

    SDL_GPUTransferBuffer* savedUploadBuffer = resources.probeHorizonSeamPatchUploadBuffer;
    resources.probeHorizonSeamPatchUploadBuffer = nullptr;
    const bool reusedCommittedPatch = submitProbe();
    resources.probeHorizonSeamPatchUploadBuffer = savedUploadBuffer;
    if (!reusedCommittedPatch || !verifyCurrentProbe("reuse after submission")) {
        return false;
    }

    SDL_GPUCommandBuffer* cancelledCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (cancelledCommandBuffer == nullptr) {
        return false;
    }
    // Bind the previous backing in the same frame so the replacement upload must cycle it.
    recordProbe(cancelledCommandBuffer);
    engine::world::moveSurfaceCameraAndReanchor(worldState, 4.0f, 0.0f, 0.0f);
    const double reanchorShiftEastMeters = worldState.pendingGpuShiftEastMeters;
    recordProbe(cancelledCommandBuffer);
    const bool recordedWithNewAnchor = worldState.pendingGpuShiftEastMeters == 0.0 &&
        resources.lastDispatchedIncludedProbe && reanchorShiftEastMeters == 4.0;
    const bool cancelled = SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
    render::simulation::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
    if (!recordedWithNewAnchor || !cancelled) {
        return false;
    }

    // The camera is already at the new anchor. Its outstanding GPU shift is retried in the next frame.
    worldState.pendingGpuShiftEastMeters = reanchorShiftEastMeters;
    if (!submitProbe() || !verifyCurrentProbe("retry after cancellation")) {
        return false;
    }

    engine::world::moveSurfaceCameraAndReanchor(worldState, 4.0f, 0.0f, 0.0f);
    SDL_GPUCommandBuffer* failedUploadCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (failedUploadCommandBuffer == nullptr) {
        return false;
    }
    resources.probeHorizonSeamPatchUploadBuffer = nullptr;
    recordProbe(failedUploadCommandBuffer);
    resources.probeHorizonSeamPatchUploadBuffer = savedUploadBuffer;
    const bool copiedProbeAfterUploadFailure = resources.lastDispatchedIncludedProbe;
    if (!submitAndTrack(failedUploadCommandBuffer) || copiedProbeAfterUploadFailure) {
        std::fprintf(stderr, "[test-155] A probe readback was scheduled despite the unavailable upload.\n");
        return false;
    }
    return submitProbe() && verifyCurrentProbe("retry after unavailable upload");
}

} // namespace

bool verifyProbeHorizonSeamUpload(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.isWalkModeEnabled = false;

    render::simulation::GpuSimulationResources resources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    render::simulation::SurfaceRegionPersistenceState persistence{};
    render::simulation::resetSurfaceRegionPersistence(persistence, worldState, true, &resources);

    SDL_GPUTransferBufferCreateInfo readbackConfiguration{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, static_cast<std::uint32_t>(sizeof(ProbeTriangles)), 0U
    };
    SDL_GPUTransferBuffer* triangleReadback = SDL_CreateGPUTransferBuffer(resources.gpuDevice, &readbackConfiguration);
    const bool passed = triangleReadback != nullptr &&
        verifyProbeSeamTransfers(resources, persistence, worldState, triangleReadback);
    if (triangleReadback != nullptr) {
        SDL_ReleaseGPUTransferBuffer(resources.gpuDevice, triangleReadback);
    }
    render::simulation::releaseGpuSimulationResources(resources);
    return passed;
}

} // namespace derivean::application::test
