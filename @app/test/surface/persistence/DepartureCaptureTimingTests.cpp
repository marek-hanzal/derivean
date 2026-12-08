// One departure capture and replay fixture measures the budget, then checks the captured snapshot and interrupted landing (276 lines).
#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "simulation/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyDepartureCaptureTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayShiftTiming& timing) {
    // Regression A (#74, #111 review): Evicted site with 256 same-epoch 4 m shifts at t = 0 must NOT
    // drain all 256 shifts synchronously OR stall on a full departing-region cache download/copy inside
    // preparePendingSurfaceTransition. Measure initial startup, per-frame prep/harvest, GPU dispatch+sync,
    // and total replay frame separately, and verify async capture roundtrip + early-interruption parity.
    engine::world::SimulationWorldState shiftWorld = engine::world::createInitialSimulationWorld(42ULL);
    shiftWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine shiftEngine;
    if (!shiftEngine.initialize(graphicsDevice, shiftWorld)) {
        return false;
    }

    for (int shiftIndex = 0; shiftIndex < 256; ++shiftIndex) {
        shiftWorld.surfaceAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            shiftWorld.planetGrid, shiftWorld.surfaceAnchor, 4.0, 0.0
        );
        shiftWorld.pendingGpuShiftEastMeters += 4.0;
        stepEngineDesktopOrder(graphicsDevice, shiftEngine, shiftWorld, 0.0);
    }
    const auto movedSiteADirection = shiftWorld.surfaceAnchor.anchorDirection;
    std::vector<engine::gpu::GpuSurfaceCellState> expectedShiftedStates;
    if (!shiftEngine.downloadActiveSurfaceStates(expectedShiftedStates)) {
        shiftEngine.shutdown();
        return false;
    }

    // Visit 5 distant sites (> 12 km apart) to evict moved Site A from the 4-slot RAM cache.
    const derivean::simulation::math::Vector3Double distantSites[5] = {
        derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
    };
    for (const auto& distantDir : distantSites) {
        engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(shiftWorld, distantDir);
        shiftEngine.preparePendingSurfaceTransition(shiftWorld);
    }
    std::vector<engine::gpu::GpuSurfaceCellState> expectedDepartingSiteStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        expectedDepartingSiteLedger{};
    if (!shiftEngine.downloadActiveSurfaceStates(expectedDepartingSiteStates) ||
        !shiftEngine.downloadSurfaceBoundaryLedger(expectedDepartingSiteLedger)) {
        shiftEngine.shutdown();
        return false;
    }

    // Return to evicted Site A at t = 0 (0 simulation events, 256 recorded shifts).
    engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(shiftWorld, movedSiteADirection);
    const auto transitionStart = std::chrono::steady_clock::now();
    shiftEngine.preparePendingSurfaceTransition(shiftWorld);
    const auto transitionEnd = std::chrono::steady_clock::now();
    timing.transitionMilliseconds = std::chrono::duration<double, std::milli>(transitionEnd - transitionStart).count();
    const bool startedAsyncCapture = shiftEngine.isAsyncSurfaceCacheCaptureInProgress();

    if (!shiftEngine.isSurfaceTransitionInProgress() ||
        !startedAsyncCapture ||
        shiftWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#74/#111 256-shift evicted): replay=%d asyncCapture=%d viewMode=%d\n",
            shiftEngine.isSurfaceTransitionInProgress() ? 1 : 0,
            startedAsyncCapture ? 1 : 0,
            static_cast<int>(shiftWorld.activeViewMode)
        );
        shiftEngine.shutdown();
        return false;
    }

    // Exercise exact desktop frame order (pollCompletedReadbacks(false) -> preparePendingSurfaceTransition ->
    // dispatchFrameSimulation -> submit/wait -> trackSubmittedFence) and verify that BOTH pollCompletedReadbacks
    // and preparePendingSurfaceTransition share one unified 8 MiB/frame harvest budget (#111 P3).
    constexpr std::size_t kMaximumAsyncHarvestBytesPerFrame = 8U * 1024U * 1024U;
    constexpr std::size_t kExpectedAsyncHarvestBytesPerFrame =
        kMaximumAsyncHarvestBytesPerFrame - kMaximumAsyncHarvestBytesPerFrame % sizeof(engine::gpu::GpuSurfaceCellState);
    std::size_t worstAsyncHarvestBytesInOneFrame = 0U;
    std::size_t previousAsyncCopiedBytes = shiftEngine.pendingAsyncSurfaceCacheCopiedBytes();
    bool verifiedSignaledSingleSliceDesktopFrame = false;

    while (shiftEngine.isSurfaceTransitionInProgress() && timing.frameCount < 100) {
        if (timing.frameCount == 0) {
            // Ensure the async departure download fence is already signaled before Frame 0 runs
            // pollCompletedReadbacks(false) + preparePendingSurfaceTransition in the same frame (#111 P3).
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const auto frameStart = std::chrono::steady_clock::now();
        shiftEngine.pollCompletedReadbacks(shiftWorld, false);
        const std::size_t copiedBytesAfterPoll = shiftEngine.pendingAsyncSurfaceCacheCopiedBytes();
        shiftEngine.preparePendingSurfaceTransition(shiftWorld);
        const std::size_t copiedBytesAfterPrepare = shiftEngine.pendingAsyncSurfaceCacheCopiedBytes();
        const auto prepEnd = std::chrono::steady_clock::now();

        if (shiftEngine.isAsyncSurfaceCacheCaptureInProgress()) {
            const std::size_t frameHarvestDeltaBytes =
                (copiedBytesAfterPrepare >= previousAsyncCopiedBytes)
                    ? (copiedBytesAfterPrepare - previousAsyncCopiedBytes)
                    : 0U;
            worstAsyncHarvestBytesInOneFrame = std::max(worstAsyncHarvestBytesInOneFrame, frameHarvestDeltaBytes);
            if (timing.frameCount == 0) {
                verifiedSignaledSingleSliceDesktopFrame =
                    (copiedBytesAfterPoll == kExpectedAsyncHarvestBytesPerFrame) &&
                    (copiedBytesAfterPrepare == kExpectedAsyncHarvestBytesPerFrame);
            }
            previousAsyncCopiedBytes = copiedBytesAfterPrepare;
        } else if (previousAsyncCopiedBytes > 0U) {
            const std::size_t finalSliceBytes =
                (engine::gpu::gpuSurfaceTotalCellCount * sizeof(engine::gpu::GpuSurfaceCellState)) -
                previousAsyncCopiedBytes;
            worstAsyncHarvestBytesInOneFrame = std::max(worstAsyncHarvestBytesInOneFrame, finalSliceBytes);
            previousAsyncCopiedBytes = 0U;
        }

        const double consumedSeconds = engine::world::consumeFrameSimulationDeltaSeconds(shiftWorld, 0.0);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        shiftEngine.dispatchFrameSimulation(
            commandBuffer,
            shiftWorld,
            consumedSeconds,
            glm::vec3{0.0f, 2.0f, 0.0f},
            glm::vec3{0.0f, -0.5f, -0.866f},
            false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        }
        shiftEngine.trackSubmittedFence(fence, false);
        const auto frameEnd = std::chrono::steady_clock::now();

        const double prepMs = std::chrono::duration<double, std::milli>(prepEnd - frameStart).count();
        const double gpuStepMs = std::chrono::duration<double, std::milli>(frameEnd - prepEnd).count();
        const double totalFrameMs = std::chrono::duration<double, std::milli>(frameEnd - frameStart).count();
        timing.worstPreparationMilliseconds = std::max(timing.worstPreparationMilliseconds, prepMs);
        timing.worstGpuStepMilliseconds = std::max(timing.worstGpuStepMilliseconds, gpuStepMs);
        timing.worstFrameMilliseconds = std::max(timing.worstFrameMilliseconds, totalFrameMs);
        timing.frameCount += 1;
    }

    const bool completedAsyncCaptureDuringReplay = !shiftEngine.isAsyncSurfaceCacheCaptureInProgress();
    const bool respectedSingleSlicePerFrameBudget =
        verifiedSignaledSingleSliceDesktopFrame &&
        (worstAsyncHarvestBytesInOneFrame <= kMaximumAsyncHarvestBytesPerFrame);
    std::vector<engine::gpu::GpuSurfaceCellState> replayedShiftedStates;
    const bool downloaded = shiftEngine.downloadActiveSurfaceStates(replayedShiftedStates);
    const bool replayedSiteAMatched =
        downloaded &&
        completedAsyncCaptureDuringReplay &&
        respectedSingleSlicePerFrameBudget &&
        shiftWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        std::memcmp(
            expectedShiftedStates.data(),
            replayedShiftedStates.data(),
            expectedShiftedStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    // Verify the asynchronously harvested departing site (distantSites[4]) hits Path A RAM cache bit-exact.
    engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(shiftWorld, distantSites[4]);
    shiftEngine.preparePendingSurfaceTransition(shiftWorld);
    std::vector<engine::gpu::GpuSurfaceCellState> returnedDepartingStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        returnedDepartingLedger{};
    const bool returnedDepartingOk =
        !shiftEngine.isSurfaceTransitionInProgress() &&
        !shiftEngine.isAsyncSurfaceCacheCaptureInProgress() &&
        shiftWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        shiftEngine.downloadActiveSurfaceStates(returnedDepartingStates) &&
        shiftEngine.downloadSurfaceBoundaryLedger(returnedDepartingLedger) &&
        std::memcmp(
            expectedDepartingSiteStates.data(),
            returnedDepartingStates.data(),
            expectedDepartingSiteStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0 &&
        std::memcmp(
            expectedDepartingSiteLedger.data(),
            returnedDepartingLedger.data(),
            sizeof(expectedDepartingSiteLedger)
        ) == 0;

    // Verify early interruption: depart distantSites[4] toward Site A (cached now -> evict Site A again via
    // distantSites[0] so Site A enters multi-frame Path B with active async capture), run only 2 replay
    // frames (two slices harvested), then immediately return to distantSites[4] and verify bit-exactness.
    for (int revisitIndex = 0; revisitIndex < 4; ++revisitIndex) {
        engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(shiftWorld, distantSites[revisitIndex]);
        shiftEngine.preparePendingSurfaceTransition(shiftWorld);
    }
    engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(shiftWorld, distantSites[4]);
    shiftEngine.preparePendingSurfaceTransition(shiftWorld);
    engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(shiftWorld, movedSiteADirection);
    shiftEngine.preparePendingSurfaceTransition(shiftWorld);
    for (int earlyFrame = 0; earlyFrame < 2; ++earlyFrame) {
        stepEngineDesktopOrder(graphicsDevice, shiftEngine, shiftWorld, 0.0);
    }
    const bool stillHarvestingAfterTwoFrames = shiftEngine.isAsyncSurfaceCacheCaptureInProgress();
    engine::world::switchActiveViewMode(shiftWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(shiftWorld, distantSites[4]);
    shiftEngine.preparePendingSurfaceTransition(shiftWorld);
    std::vector<engine::gpu::GpuSurfaceCellState> interruptedReturnStates;
    const bool interruptedReturnOk =
        stillHarvestingAfterTwoFrames &&
        !shiftEngine.isSurfaceTransitionInProgress() &&
        !shiftEngine.isAsyncSurfaceCacheCaptureInProgress() &&
        shiftEngine.downloadActiveSurfaceStates(interruptedReturnStates) &&
        std::memcmp(
            expectedDepartingSiteStates.data(),
            interruptedReturnStates.data(),
            expectedDepartingSiteStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    shiftEngine.shutdown();
    if (!replayedSiteAMatched || !returnedDepartingOk || !interruptedReturnOk) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#74/#111 256-shift evicted/async-cache): siteAMatched=%d asyncDone=%d budget8MiB=%d (worstBytes=%zu signaledFrame0=%d) cacheReturn=%d earlyInterrupt=%d (stillHarvesting2=%d)\n",
            replayedSiteAMatched ? 1 : 0,
            completedAsyncCaptureDuringReplay ? 1 : 0,
            respectedSingleSlicePerFrameBudget ? 1 : 0,
            worstAsyncHarvestBytesInOneFrame,
            verifiedSignaledSingleSliceDesktopFrame ? 1 : 0,
            returnedDepartingOk ? 1 : 0,
            interruptedReturnOk ? 1 : 0,
            stillHarvestingAfterTwoFrames ? 1 : 0
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
