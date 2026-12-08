// Cohesive GPU contract test suite for #74/#111/#112/#130/#137 frame-budgeted replay, async departing-region capture, transactional Path A-D & live-shift rollback, authoritative GPU origin foot height parity, crosshair separation, deferred reset grounding, and bounded event ledger verification (3821 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"
#include "SurfaceHostBoundaryFixture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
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

namespace derivean::application::test {

bool verifyBudgetedReplayFrameTime74(const render::device::GraphicsDevice& graphicsDevice) {
    auto runDetourTimingScenario = [&](int detourSteps, double& outTransitionMs, double& outWorstFrameMs, int& outReplayFrames) -> bool {
        engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::SimulationWorldState detourWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::SurfaceVoxels);
        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine referenceEngine;
        render::simulation::GpuSimulationEngine detourEngine;
        if (!referenceEngine.initialize(graphicsDevice, referenceWorld) ||
            !detourEngine.initialize(graphicsDevice, detourWorld)) {
            return false;
        }

        const auto siteADirection = detourWorld.surfaceAnchor.anchorDirection;
        const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

        for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
            stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
            stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
        }

        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(detourWorld, siteBDirection);
        detourEngine.preparePendingSurfaceTransition(detourWorld);

        for (int batchStart = 0; batchStart < detourSteps; batchStart += 64) {
            const int batchEnd = std::min(batchStart + 64, detourSteps);
            SDL_GPUCommandBuffer* refCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            SDL_GPUCommandBuffer* detCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepIndex = batchStart; stepIndex < batchEnd; ++stepIndex) {
                const double refDt = engine::world::consumeFrameSimulationDeltaSeconds(referenceWorld, 0.016);
                const double detDt = engine::world::consumeFrameSimulationDeltaSeconds(detourWorld, 0.016);
                referenceEngine.dispatchFrameSimulation(refCmd, referenceWorld, refDt, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false);
                detourEngine.dispatchFrameSimulation(detCmd, detourWorld, detDt, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false);
            }
            SDL_SubmitGPUCommandBuffer(refCmd);
            SDL_SubmitGPUCommandBuffer(detCmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(detourWorld, siteADirection);
        const auto transitionStart = std::chrono::steady_clock::now();
        detourEngine.preparePendingSurfaceTransition(detourWorld);
        const auto transitionEnd = std::chrono::steady_clock::now();
        outTransitionMs = std::chrono::duration<double, std::milli>(transitionEnd - transitionStart).count();

        if (!detourEngine.isSurfaceTransitionInProgress() ||
            detourWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            std::fprintf(stderr, "[test-gpu] FAILED (#74 %d steps): expected budgeted multi-frame replay!\n", detourSteps);
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }

        outWorstFrameMs = 0.0;
        outReplayFrames = 0;
        while (detourEngine.isSurfaceTransitionInProgress() && outReplayFrames < 400) {
            const auto frameStart = std::chrono::steady_clock::now();
            stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
            const auto frameEnd = std::chrono::steady_clock::now();
            const double frameMs = std::chrono::duration<double, std::milli>(frameEnd - frameStart).count();
            outWorstFrameMs = std::max(outWorstFrameMs, frameMs);
            stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
            outReplayFrames += 1;
        }

        std::vector<engine::gpu::GpuSurfaceCellState> refStates;
        std::vector<engine::gpu::GpuSurfaceCellState> detStates;
        const bool downloaded =
            referenceEngine.downloadActiveSurfaceStates(refStates) &&
            detourEngine.downloadActiveSurfaceStates(detStates);
        referenceEngine.shutdown();
        detourEngine.shutdown();
        if (!downloaded ||
            detourWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
            std::memcmp(refStates.data(), detStates.data(), refStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
            std::fprintf(stderr, "[test-gpu] FAILED (#74 %d steps): replayed surface diverged from reference!\n", detourSteps);
            return false;
        }
        return true;
    };

    double transition320Ms = 0.0, worstFrame320Ms = 0.0;
    double transition1280Ms = 0.0, worstFrame1280Ms = 0.0;
    int frames320 = 0, frames1280 = 0;
    if (!runDetourTimingScenario(320, transition320Ms, worstFrame320Ms, frames320) ||
        !runDetourTimingScenario(1280, transition1280Ms, worstFrame1280Ms, frames1280)) {
        return false;
    }

    // Regression A (#74, #111 review): Evicted site with 256 same-epoch 4 m shifts at t = 0 must NOT
    // drain all 256 shifts synchronously OR stall on a full departing-region cache download/copy inside
    // preparePendingSurfaceTransition. Measure initial startup, per-frame prep/harvest, GPU dispatch+sync,
    // and total replay frame separately, and verify async capture roundtrip + early-interruption parity.
    double shift256TransitionMs = 0.0;
    double shift256WorstPrepMs = 0.0;
    double shift256WorstGpuStepMs = 0.0;
    double shift256WorstFrameMs = 0.0;
    int shift256Frames = 0;
    {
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
        shift256TransitionMs = std::chrono::duration<double, std::milli>(transitionEnd - transitionStart).count();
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

        while (shiftEngine.isSurfaceTransitionInProgress() && shift256Frames < 100) {
            if (shift256Frames == 0) {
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
                if (shift256Frames == 0) {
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
            shift256WorstPrepMs = std::max(shift256WorstPrepMs, prepMs);
            shift256WorstGpuStepMs = std::max(shift256WorstGpuStepMs, gpuStepMs);
            shift256WorstFrameMs = std::max(shift256WorstFrameMs, totalFrameMs);
            shift256Frames += 1;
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
    }

    // Regression B (#74, #111 review): 120 trailing nearby redirects queued during a paused 1280-step replay
    // must keep redirect preparation, GPU dispatch+sync, and total frame time individually <= 30 ms.
    double redirect120WorstPrepMs = 0.0;
    double redirect120WorstGpuStepMs = 0.0;
    double redirect120WorstFrameMs = 0.0;
    int redirect120WorstFrameIndex = -1;
    std::uint32_t redirect120WorstFrameEvents = 0U;
    double redirect120WorstFrameEncodeMs = 0.0;
    double redirect120WorstFrameSubmitMs = 0.0;
    double redirect120WorstFrameWaitMs = 0.0;
    double redirect120WorstFrameTrackMs = 0.0;
    int redirect120TotalFrames = 0;
    {
        engine::world::SimulationWorldState redirectWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(redirectWorld, engine::camera::ViewMode::SurfaceVoxels);
        render::simulation::GpuSimulationEngine redirectEngine;
        if (!redirectEngine.initialize(graphicsDevice, redirectWorld)) {
            return false;
        }

        const auto siteADirection = redirectWorld.surfaceAnchor.anchorDirection;
        const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);
        engine::world::switchActiveViewMode(redirectWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(redirectWorld, siteBDirection);
        redirectEngine.preparePendingSurfaceTransition(redirectWorld);

        for (int batchStart = 0; batchStart < 1280; batchStart += 64) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepIndex = 0; stepIndex < 64; ++stepIndex) {
                const double dt = engine::world::consumeFrameSimulationDeltaSeconds(redirectWorld, 0.016);
                redirectEngine.dispatchFrameSimulation(cmd, redirectWorld, dt, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false);
            }
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        redirectWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(redirectWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(redirectWorld, siteADirection);
        redirectEngine.preparePendingSurfaceTransition(redirectWorld);

        int queuedRedirects = 0;
        while (redirectEngine.isSurfaceTransitionInProgress() && redirect120TotalFrames < 1600) {
            if (queuedRedirects < 120) {
                const auto nextRedirectAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
                    redirectWorld.planetGrid, redirectWorld.surfaceAnchor, 8.0, 0.0
                );
                engine::world::landAtPlanetDirection(redirectWorld, nextRedirectAnchor.anchorDirection);
                queuedRedirects += 1;
            }
            const auto frameStart = std::chrono::steady_clock::now();
            redirectEngine.preparePendingSurfaceTransition(redirectWorld);
            const auto prepEnd = std::chrono::steady_clock::now();

            const double consumedSeconds = engine::world::consumeFrameSimulationDeltaSeconds(redirectWorld, 0.0);
            const auto encodeStart = std::chrono::steady_clock::now();
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            redirectEngine.dispatchFrameSimulation(
                commandBuffer,
                redirectWorld,
                consumedSeconds,
                glm::vec3{0.0f, 2.0f, 0.0f},
                glm::vec3{0.0f, -0.5f, -0.866f},
                false
            );
            const std::uint32_t recordedEventsThisFrame = redirectEngine.lastRecordedReplayEventCount();
            const auto submitStart = std::chrono::steady_clock::now();
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            const auto waitStart = std::chrono::steady_clock::now();
            if (fence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            }
            const auto trackStart = std::chrono::steady_clock::now();
            redirectEngine.trackSubmittedFence(fence, false);
            const auto frameEnd = std::chrono::steady_clock::now();

            const double prepMs = std::chrono::duration<double, std::milli>(prepEnd - frameStart).count();
            const double encodeMs = std::chrono::duration<double, std::milli>(submitStart - encodeStart).count();
            const double submitMs = std::chrono::duration<double, std::milli>(waitStart - submitStart).count();
            const double waitMs = std::chrono::duration<double, std::milli>(trackStart - waitStart).count();
            const double trackMs = std::chrono::duration<double, std::milli>(frameEnd - trackStart).count();
            const double gpuStepMs = std::chrono::duration<double, std::milli>(frameEnd - prepEnd).count();
            const double totalFrameMs = std::chrono::duration<double, std::milli>(frameEnd - frameStart).count();
            redirect120WorstPrepMs = std::max(redirect120WorstPrepMs, prepMs);
            redirect120WorstGpuStepMs = std::max(redirect120WorstGpuStepMs, gpuStepMs);
            if (totalFrameMs > redirect120WorstFrameMs) {
                redirect120WorstFrameMs = totalFrameMs;
                redirect120WorstFrameIndex = redirect120TotalFrames;
                redirect120WorstFrameEvents = recordedEventsThisFrame;
                redirect120WorstFrameEncodeMs = encodeMs;
                redirect120WorstFrameSubmitMs = submitMs;
                redirect120WorstFrameWaitMs = waitMs;
                redirect120WorstFrameTrackMs = trackMs;
            }
            redirect120TotalFrames += 1;
        }
        const bool completedCleanly =
            !redirectEngine.isSurfaceTransitionInProgress() &&
            redirectWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
        redirectEngine.shutdown();
        if (!completedCleanly || queuedRedirects != 120) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#74 120-redirect replay): completed=%d redirects=%d frames=%d\n",
                completedCleanly ? 1 : 0, queuedRedirects, redirect120TotalFrames
            );
            return false;
        }
    }

    // Regression C (#111 P1/P2): Real landAtPlanetDirection + failed GPU transition in Path A/B/C/D
    // must keep worldState.surfaceAnchor, surfaceAnchorGeneration, activeSurfaceBufferIndex, and VRAM
    // identical to an untouched orbital reference both immediately and after a subsequent 16 ms live frame.
    {
        // C1: Path A & Path B failure via real landAtPlanetDirection.
        engine::world::SimulationWorldState failWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(failWorld, engine::camera::ViewMode::OrbitalGlobe);
        const auto startAnchor = failWorld.surfaceAnchor;
        const auto targetDir = derivean::simulation::math::scaleVector(startAnchor.anchorDirection, -1.0);
        const auto targetAnchor = engine::voxel::buildSurfaceAnchorAtDirection(failWorld.planetGrid, targetDir);

        render::simulation::GpuSimulationResources brokenResources{};
        brokenResources.gpuDevice = graphicsDevice.deviceHandle();
        brokenResources.gpuPlanetCommittedElapsedSeconds = failWorld.lastSyncedPlanetTimeSeconds;
        brokenResources.gpuPlanetCommittedStepCount = failWorld.currentPlanetState.completedStepCount;

        // Path A failure (null surfaceUploadStagingBuffer / surfaceCellStateBuffers).
        {
            render::simulation::SurfaceRegionPersistenceState persistence{};
            render::simulation::resetSurfaceRegionPersistence(persistence, failWorld, true);
            render::simulation::appendCommittedSimulationEvent(
                persistence.committedSimulationEvents,
                render::simulation::CommittedSimulationEvent{0.0, 0.016, false}
            );
            render::simulation::CachedSurfaceRegion cachedTarget{};
            cachedTarget.surfaceAnchor = targetAnchor;
            cachedTarget.savedCompletedStepCount = 0ULL;
            cachedTarget.surfaceCellStates.resize(engine::gpu::gpuSurfaceTotalCellCount);
            persistence.surfaceRegionCache.push_back(std::move(cachedTarget));

            failWorld.surfaceAnchor = startAnchor;
            failWorld.surfaceAnchorGeneration = 7ULL;
            failWorld.pendingSurfaceTransition = engine::world::SurfaceLandingTransition{};
            engine::world::landAtPlanetDirection(failWorld, targetDir);
            render::simulation::preparePendingSurfaceTransition(brokenResources, persistence, failWorld);
            if (!failWorld.pendingSurfaceTransition.pendingRegionSwitch ||
                failWorld.surfaceAnchorGeneration != 7ULL ||
                failWorld.surfaceAnchor.hostingPlanetCellIndex != startAnchor.hostingPlanetCellIndex ||
                persistence.replayState.isActive) {
                std::fprintf(stderr, "[test-gpu] FAILED (#111 Path A): failed upload corrupted anchor/transition/replay!\n");
                return false;
            }
        }

        // Path B failure (evicted history present, GPU initialize pipeline null).
        {
            render::simulation::SurfaceRegionPersistenceState persistence{};
            render::simulation::resetSurfaceRegionPersistence(persistence, failWorld, true);
            render::simulation::appendCommittedSimulationEvent(
                persistence.committedSimulationEvents,
                render::simulation::CommittedSimulationEvent{0.0, 0.016, false}
            );
            render::simulation::VisitedSurfaceRegionHistory evictedHistory = persistence.activeRegionHistory;
            evictedHistory.creationAnchor = targetAnchor;
            evictedHistory.currentAnchor = targetAnchor;
            evictedHistory.creationEventIndex = 0ULL;
            persistence.visitedRegionHistories.push_back(evictedHistory);

            failWorld.surfaceAnchor = startAnchor;
            failWorld.surfaceAnchorGeneration = 11ULL;
            failWorld.pendingSurfaceTransition = engine::world::SurfaceLandingTransition{};
            engine::world::landAtPlanetDirection(failWorld, targetDir);
            render::simulation::preparePendingSurfaceTransition(brokenResources, persistence, failWorld);
            if (!failWorld.pendingSurfaceTransition.pendingRegionSwitch ||
                failWorld.surfaceAnchorGeneration != 11ULL ||
                failWorld.surfaceAnchor.hostingPlanetCellIndex != startAnchor.hostingPlanetCellIndex ||
                persistence.replayState.isActive) {
                std::fprintf(stderr, "[test-gpu] FAILED (#111 Path B): failed GPU init corrupted anchor/transition/replay!\n");
                return false;
            }
        }

        // C2: Real GPU Path D & Path C failure + subsequent 16 ms live step bit-identical to orbital reference (#111 P1).
        auto verifyRealGpuFailureMatchesReference = [&](bool isNearbyPathC) -> bool {
            engine::world::SimulationWorldState refWorld = engine::world::createInitialSimulationWorld(42ULL);
            engine::world::SimulationWorldState testWorld = engine::world::createInitialSimulationWorld(42ULL);
            engine::world::switchActiveViewMode(refWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::switchActiveViewMode(testWorld, engine::camera::ViewMode::OrbitalGlobe);

            render::simulation::GpuSimulationResources refResources{};
            render::simulation::GpuSimulationResources testResources{};
            if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, refWorld, refResources) ||
                !render::simulation::initializeGpuSimulationResources(graphicsDevice, testWorld, testResources)) {
                render::simulation::releaseGpuSimulationResources(refResources);
                render::simulation::releaseGpuSimulationResources(testResources);
                return false;
            }
            render::simulation::SurfaceRegionPersistenceState testPersistence{};
            render::simulation::resetSurfaceRegionPersistence(testPersistence, testWorld, true);

            const std::uint32_t initialCell = testWorld.surfaceAnchor.hostingPlanetCellIndex;
            const std::uint64_t initialGen = testWorld.surfaceAnchorGeneration;
            const std::uint32_t initialBufIdx = testResources.activeSurfaceBufferIndex;

            const auto landingDir = isNearbyPathC
                ? engine::voxel::advanceSurfaceAnchorByLocalMeters(
                      testWorld.planetGrid, testWorld.surfaceAnchor, 80.0, 0.0
                  ).anchorDirection
                : derivean::simulation::math::scaleVector(testWorld.surfaceAnchor.anchorDirection, -1.0);

            engine::world::landAtPlanetDirection(testWorld, landingDir);
            if (testWorld.surfaceAnchor.hostingPlanetCellIndex != initialCell ||
                testWorld.surfaceAnchorGeneration != initialGen) {
                std::fprintf(stderr, "[test-gpu] FAILED (#111 P1): landAtPlanetDirection mutated anchor/gen before GPU transition!\n");
                render::simulation::releaseGpuSimulationResources(refResources);
                render::simulation::releaseGpuSimulationResources(testResources);
                return false;
            }

            // Inject transient GPU pipeline failure on Path D (init) or Path C (shift).
            SDL_GPUComputePipeline* savedInitPipe = testResources.surfaceInitializeDomainsPipeline;
            SDL_GPUComputePipeline* savedShiftPipe = testResources.surfaceFluidShiftPipeline;
            if (isNearbyPathC) {
                testResources.surfaceFluidShiftPipeline = nullptr;
            } else {
                testResources.surfaceInitializeDomainsPipeline = nullptr;
            }
            render::simulation::preparePendingSurfaceTransition(testResources, testPersistence, testWorld);
            testResources.surfaceInitializeDomainsPipeline = savedInitPipe;
            testResources.surfaceFluidShiftPipeline = savedShiftPipe;

            if (!testWorld.pendingSurfaceTransition.pendingRegionSwitch ||
                testWorld.surfaceAnchor.hostingPlanetCellIndex != initialCell ||
                testWorld.surfaceAnchorGeneration != initialGen ||
                testResources.activeSurfaceBufferIndex != initialBufIdx ||
                testWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe ||
                testPersistence.replayState.isActive) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P1 %s): failed GPU transition leaked anchor/buffer/replay state!\n",
                    isNearbyPathC ? "Path C" : "Path D"
                );
                render::simulation::releaseGpuSimulationResources(refResources);
                render::simulation::releaseGpuSimulationResources(testResources);
                return false;
            }

            std::vector<engine::gpu::GpuSurfaceCellState> refImmediate;
            std::vector<engine::gpu::GpuSurfaceCellState> testImmediate;
            if (!render::simulation::downloadActiveSurfaceStates(refResources, refImmediate) ||
                !render::simulation::downloadActiveSurfaceStates(testResources, testImmediate) ||
                std::memcmp(
                    refImmediate.data(),
                    testImmediate.data(),
                    refImmediate.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                ) != 0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P1 %s): active VRAM surface diverged immediately after failure!\n",
                    isNearbyPathC ? "Path C" : "Path D"
                );
                render::simulation::releaseGpuSimulationResources(refResources);
                render::simulation::releaseGpuSimulationResources(testResources);
                return false;
            }

            // Advance both reference and failed-transition world by one 16 ms live frame while keeping failure.
            auto stepLive16ms = [&](render::simulation::GpuSimulationResources& res,
                                    engine::world::SimulationWorldState& w) {
                const double dt = engine::world::consumeFrameSimulationDeltaSeconds(w, 0.016);
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                render::simulation::dispatchSurfacePhysicsSubsteps(cmd, res, w, w.surfaceAnchor, 0.0, dt);
                render::simulation::dispatchSurfaceRadiativeCoolingPassWithClock(cmd, res, w, w.surfaceAnchor, {}, dt);
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
                if (fence != nullptr) {
                    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                    SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
                }
            };
            stepLive16ms(refResources, refWorld);
            stepLive16ms(testResources, testWorld);

            std::vector<engine::gpu::GpuSurfaceCellState> refAfterStep;
            std::vector<engine::gpu::GpuSurfaceCellState> testAfterStep;
            const bool okAfterStep =
                render::simulation::downloadActiveSurfaceStates(refResources, refAfterStep) &&
                render::simulation::downloadActiveSurfaceStates(testResources, testAfterStep) &&
                std::memcmp(
                    refAfterStep.data(),
                    testAfterStep.data(),
                    refAfterStep.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                ) == 0;
            render::simulation::releaseGpuSimulationResources(refResources);
            render::simulation::releaseGpuSimulationResources(testResources);
            if (!okAfterStep) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P1 %s): live 16 ms step after failed transition diverged from reference!\n",
                    isNearbyPathC ? "Path C" : "Path D"
                );
                return false;
            }
            return true;
        };

        if (!verifyRealGpuFailureMatchesReference(false) || !verifyRealGpuFailureMatchesReference(true)) {
            return false;
        }

        // C3 (#111 P2 review repro): A nearby landing across a host boundary must roll back cleanly when
        // surfaceAnchorInteriorUploadBuffer is unavailable (preserving departing 32-byte GPU interior column,
        // anchor, generation, and pending transition), then commit the +120 K target interior column on retry.
        {
            engine::world::SimulationWorldState pathCWorld = engine::world::createInitialSimulationWorld(42ULL);
            pathCWorld.surfaceAnchor = anchorBeforeEastwardHostBoundary(pathCWorld, 40.0);
            pathCWorld.isSimulationPaused = true;
            engine::world::switchActiveViewMode(pathCWorld, engine::camera::ViewMode::OrbitalGlobe);

            render::simulation::GpuSimulationResources pathCResources{};
            if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, pathCWorld, pathCResources)) {
                return false;
            }
            pathCResources.gpuPlanetCommittedElapsedSeconds = pathCWorld.elapsedSimulationSeconds;
            pathCResources.gpuPlanetCommittedStepCount = pathCWorld.currentPlanetState.completedStepCount;
            render::simulation::SurfaceRegionPersistenceState pathCPersistence{};
            render::simulation::resetSurfaceRegionPersistence(pathCPersistence, pathCWorld, true);

            render::simulation::SurfaceAnchorInteriorColumn departingColumn{};
            if (!render::simulation::downloadBufferBlocking(
                    pathCResources.gpuDevice,
                    render::simulation::activeSurfaceAnchorInteriorBuffer(pathCResources),
                    pathCResources.surfaceAnchorInteriorDownloadBuffer,
                    &departingColumn,
                    static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceAnchorInteriorColumn))
                )) {
                render::simulation::releaseGpuSimulationResources(pathCResources);
                return false;
            }

            // Inject +120 K mantle temperature anomaly into the host planet snapshot so target != departing column.
            for (double& mantleDelta : pathCWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
                mantleDelta += 120.0;
            }
            const auto initialAnchor = pathCWorld.surfaceAnchor;
            const std::uint64_t initialGeneration = pathCWorld.surfaceAnchorGeneration;
            const std::uint32_t initialBufferIndex = pathCResources.activeSurfaceBufferIndex;
            const auto targetAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
                pathCWorld.planetGrid, pathCWorld.surfaceAnchor, 80.0, 0.0
            );
            if (targetAnchor.hostingPlanetCellIndex == initialAnchor.hostingPlanetCellIndex) {
                std::fprintf(stderr, "[test-gpu] #111 Path C upload fixture did not cross a host boundary\n");
                render::simulation::releaseGpuSimulationResources(pathCResources);
                return false;
            }
            const render::simulation::SurfaceAnchorInteriorColumn expectedTargetColumn =
                render::simulation::sampleAuthoritativeHostInteriorColumn(pathCWorld, targetAnchor);

            engine::world::landAtPlanetDirection(pathCWorld, targetAnchor.anchorDirection);
            SDL_GPUTransferBuffer* savedInteriorUpload = pathCResources.surfaceAnchorInteriorUploadBuffer;
            pathCResources.surfaceAnchorInteriorUploadBuffer = nullptr;
            render::simulation::preparePendingSurfaceTransition(pathCResources, pathCPersistence, pathCWorld);
            pathCResources.surfaceAnchorInteriorUploadBuffer = savedInteriorUpload;

            render::simulation::SurfaceAnchorInteriorColumn afterFailureColumn{};
            const bool downloadedAfterFailure = render::simulation::downloadBufferBlocking(
                pathCResources.gpuDevice,
                render::simulation::activeSurfaceAnchorInteriorBuffer(pathCResources),
                pathCResources.surfaceAnchorInteriorDownloadBuffer,
                &afterFailureColumn,
                static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceAnchorInteriorColumn))
            );
            if (!downloadedAfterFailure ||
                !pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ||
                pathCWorld.surfaceAnchorGeneration != initialGeneration ||
                pathCWorld.surfaceAnchor.hostingPlanetCellIndex != initialAnchor.hostingPlanetCellIndex ||
                pathCResources.activeSurfaceBufferIndex != initialBufferIndex ||
                pathCWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe ||
                std::memcmp(&afterFailureColumn, &departingColumn, sizeof(departingColumn)) != 0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P2 Path C interior upload rollback): pending=%d gen=%llu view=%d\n",
                    pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
                    static_cast<unsigned long long>(pathCWorld.surfaceAnchorGeneration),
                    static_cast<int>(pathCWorld.activeViewMode)
                );
                render::simulation::releaseGpuSimulationResources(pathCResources);
                return false;
            }

            // Retry with restored upload buffer: must commit landing and update GPU interior column to +120 K target.
            render::simulation::preparePendingSurfaceTransition(pathCResources, pathCPersistence, pathCWorld);
            render::simulation::SurfaceAnchorInteriorColumn afterRetryColumn{};
            const bool downloadedAfterRetry = render::simulation::downloadBufferBlocking(
                pathCResources.gpuDevice,
                render::simulation::activeSurfaceAnchorInteriorBuffer(pathCResources),
                pathCResources.surfaceAnchorInteriorDownloadBuffer,
                &afterRetryColumn,
                static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceAnchorInteriorColumn))
            );
            render::simulation::releaseGpuSimulationResources(pathCResources);

            const double retryAnomaly =
                static_cast<double>(afterRetryColumn.mantleTemperatureDeltaHigh) +
                static_cast<double>(afterRetryColumn.mantleTemperatureDeltaLow);
            const double expectedAnomaly =
                static_cast<double>(expectedTargetColumn.mantleTemperatureDeltaHigh) +
                static_cast<double>(expectedTargetColumn.mantleTemperatureDeltaLow);
            if (!downloadedAfterRetry ||
                pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ||
                pathCWorld.surfaceAnchorGeneration != initialGeneration + 1ULL ||
                pathCWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
                std::memcmp(&afterRetryColumn, &expectedTargetColumn, sizeof(expectedTargetColumn)) != 0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P2 Path C interior upload retry): pending=%d gen=%llu anomaly=%.6f (exp %.6f)\n",
                    pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
                    static_cast<unsigned long long>(pathCWorld.surfaceAnchorGeneration),
                    retryAnomaly,
                    expectedAnomaly
                );
                return false;
            }
        }

        // C4 (#111 P2 review repro): A nearby landing across a host boundary (+120 K mantle) must roll back
        // the entire transaction when the mandatory 48-triangle Delaunay spatial patch upload fails
        // (surfacePlanetPatchUploadBuffer unavailable while surfaceAnchorInteriorUploadBuffer stays valid),
        // preserving departing Domain 3 GPU hash, full surface VRAM, anchor, generation, boundary ledger, interior
        // column, and pending landing request, then matching a clean reference run bit-for-bit after retry.
        {
            auto computeDomain3StateHash = [](const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates) noexcept {
                const std::size_t domain3Offset =
                    3U * static_cast<std::size_t>(engine::gpu::gpuSurfaceCellsPerDomain);
                const auto* bytePointer =
                    reinterpret_cast<const std::uint8_t*>(surfaceStates.data() + domain3Offset);
                const std::size_t byteCount =
                    static_cast<std::size_t>(engine::gpu::gpuSurfaceCellsPerDomain) *
                    sizeof(engine::gpu::GpuSurfaceCellState);
                std::uint64_t hashValue = 14695981039346656037ULL;
                for (std::size_t byteIndex = 0U; byteIndex < byteCount; ++byteIndex) {
                    hashValue ^= static_cast<std::uint64_t>(bytePointer[byteIndex]);
                    hashValue *= 1099511628211ULL;
                }
                return hashValue;
            };

            auto anchorsMatchExactly = [](const engine::voxel::SurfaceAnchor& leftAnchor,
                                          const engine::voxel::SurfaceAnchor& rightAnchor) noexcept {
                return leftAnchor.hostingPlanetCellIndex == rightAnchor.hostingPlanetCellIndex &&
                       leftAnchor.anchorDirection.coordinateX == rightAnchor.anchorDirection.coordinateX &&
                       leftAnchor.anchorDirection.coordinateY == rightAnchor.anchorDirection.coordinateY &&
                       leftAnchor.anchorDirection.coordinateZ == rightAnchor.anchorDirection.coordinateZ;
            };

            engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
            engine::world::SimulationWorldState patchFailureWorld = engine::world::createInitialSimulationWorld(42ULL);
            referenceWorld.surfaceAnchor = anchorBeforeEastwardHostBoundary(referenceWorld, 40.0);
            patchFailureWorld.surfaceAnchor = referenceWorld.surfaceAnchor;
            referenceWorld.isSimulationPaused = true;
            patchFailureWorld.isSimulationPaused = true;
            engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::switchActiveViewMode(patchFailureWorld, engine::camera::ViewMode::OrbitalGlobe);

            render::simulation::GpuSimulationResources referenceResources{};
            render::simulation::GpuSimulationResources patchFailureResources{};
            if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, referenceWorld, referenceResources) ||
                !render::simulation::initializeGpuSimulationResources(graphicsDevice, patchFailureWorld, patchFailureResources)) {
                render::simulation::releaseGpuSimulationResources(referenceResources);
                render::simulation::releaseGpuSimulationResources(patchFailureResources);
                return false;
            }
            referenceResources.gpuPlanetCommittedElapsedSeconds = referenceWorld.elapsedSimulationSeconds;
            referenceResources.gpuPlanetCommittedStepCount = referenceWorld.currentPlanetState.completedStepCount;
            patchFailureResources.gpuPlanetCommittedElapsedSeconds = patchFailureWorld.elapsedSimulationSeconds;
            patchFailureResources.gpuPlanetCommittedStepCount = patchFailureWorld.currentPlanetState.completedStepCount;

            render::simulation::SurfaceRegionPersistenceState referencePersistence{};
            render::simulation::SurfaceRegionPersistenceState patchFailurePersistence{};
            render::simulation::resetSurfaceRegionPersistence(referencePersistence, referenceWorld, true);
            render::simulation::resetSurfaceRegionPersistence(patchFailurePersistence, patchFailureWorld, true);

            for (double& mantleTemperatureDelta : referenceWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
                mantleTemperatureDelta += 120.0;
            }
            for (double& mantleTemperatureDelta : patchFailureWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
                mantleTemperatureDelta += 120.0;
            }

            const auto initialAnchor = patchFailureWorld.surfaceAnchor;
            const std::uint64_t initialGeneration = patchFailureWorld.surfaceAnchorGeneration;
            const std::uint32_t initialBufferIndex = patchFailureResources.activeSurfaceBufferIndex;
            const auto initialRemainderEastMeters = patchFailureResources.domainShiftRemainderEastMeters;
            const auto initialRemainderNorthMeters = patchFailureResources.domainShiftRemainderNorthMeters;
            const std::size_t initialAppliedShiftCount = patchFailurePersistence.activeRegionHistory.appliedShifts.size();
            const bool initialHasDepartureBoundaryLedger =
                patchFailurePersistence.activeRegionHistory.hasDepartureBoundaryLedger;

            const auto targetAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
                patchFailureWorld.planetGrid, patchFailureWorld.surfaceAnchor, 80.0, 0.0
            );
            const engine::gpu::SurfacePlanetSpatialPatch expectedSpatialPatch =
                engine::gpu::sampleSurfacePlanetSpatialPatch(
                    patchFailureWorld.planetGrid,
                    patchFailureWorld.planetConfiguration,
                    patchFailureWorld.currentPlanetState,
                    targetAnchor
                );
            if (!expectedSpatialPatch.hasSpatialSamples || expectedSpatialPatch.triangleCount != 48U) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P2 Path C spatial patch): expected 48 triangles, got %u (hasSamples=%d)\n",
                    expectedSpatialPatch.triangleCount,
                    expectedSpatialPatch.hasSpatialSamples ? 1 : 0
                );
                render::simulation::releaseGpuSimulationResources(referenceResources);
                render::simulation::releaseGpuSimulationResources(patchFailureResources);
                return false;
            }

            std::vector<engine::gpu::GpuSurfaceCellState> departingSurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                departingBoundaryLedger{};
            render::simulation::SurfaceAnchorInteriorColumn departingInteriorColumn{};
            if (!render::simulation::downloadActiveSurfaceAndLedger(
                    patchFailureResources,
                    departingSurfaceStates,
                    departingBoundaryLedger,
                    departingInteriorColumn
                )) {
                render::simulation::releaseGpuSimulationResources(referenceResources);
                render::simulation::releaseGpuSimulationResources(patchFailureResources);
                return false;
            }
            const std::uint64_t departingDomain3Hash = computeDomain3StateHash(departingSurfaceStates);

            // Clean reference Path C run without fault injection.
            engine::world::landAtPlanetDirection(referenceWorld, targetAnchor.anchorDirection);
            render::simulation::preparePendingSurfaceTransition(
                referenceResources, referencePersistence, referenceWorld
            );
            std::vector<engine::gpu::GpuSurfaceCellState> referenceSurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                referenceBoundaryLedger{};
            render::simulation::SurfaceAnchorInteriorColumn referenceInteriorColumn{};
            if (referenceWorld.pendingSurfaceTransition.pendingRegionSwitch ||
                referenceWorld.surfaceAnchorGeneration != initialGeneration + 1ULL ||
                referenceWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
                !render::simulation::downloadActiveSurfaceAndLedger(
                    referenceResources,
                    referenceSurfaceStates,
                    referenceBoundaryLedger,
                    referenceInteriorColumn
                )) {
                std::fprintf(stderr, "[test-gpu] FAILED (#111 P2 Path C spatial patch): clean reference landing failed!\n");
                render::simulation::releaseGpuSimulationResources(referenceResources);
                render::simulation::releaseGpuSimulationResources(patchFailureResources);
                return false;
            }
            const std::uint64_t referenceDomain3Hash = computeDomain3StateHash(referenceSurfaceStates);
            if (referenceDomain3Hash == departingDomain3Hash ||
                std::memcmp(&referenceInteriorColumn, &departingInteriorColumn, sizeof(referenceInteriorColumn)) == 0) {
                std::fprintf(stderr,
                    "[test-gpu] FAILED (#111 P2 Path C spatial patch): reference did not update Domain 3 and interior\n");
                render::simulation::releaseGpuSimulationResources(referenceResources);
                render::simulation::releaseGpuSimulationResources(patchFailureResources);
                return false;
            }

            // Fault-injected Path C run: hide ONLY surfacePlanetPatchUploadBuffer for the 48-triangle patch upload.
            engine::world::landAtPlanetDirection(patchFailureWorld, targetAnchor.anchorDirection);
            SDL_GPUTransferBuffer* savedSpatialPatchUploadBuffer =
                patchFailureResources.surfacePlanetPatchUploadBuffer;
            patchFailureResources.surfacePlanetPatchUploadBuffer = nullptr;
            render::simulation::preparePendingSurfaceTransition(
                patchFailureResources, patchFailurePersistence, patchFailureWorld
            );
            patchFailureResources.surfacePlanetPatchUploadBuffer = savedSpatialPatchUploadBuffer;

            std::vector<engine::gpu::GpuSurfaceCellState> afterFailureSurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                afterFailureBoundaryLedger{};
            render::simulation::SurfaceAnchorInteriorColumn afterFailureInteriorColumn{};
            const bool downloadedAfterFailure = render::simulation::downloadActiveSurfaceAndLedger(
                patchFailureResources,
                afterFailureSurfaceStates,
                afterFailureBoundaryLedger,
                afterFailureInteriorColumn
            );
            const std::uint64_t afterFailureDomain3Hash =
                downloadedAfterFailure ? computeDomain3StateHash(afterFailureSurfaceStates) : 0ULL;
            if (!downloadedAfterFailure ||
                !patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch ||
                !anchorsMatchExactly(patchFailureWorld.surfaceAnchor, initialAnchor) ||
                patchFailureWorld.surfaceAnchorGeneration != initialGeneration ||
                patchFailureWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe ||
                patchFailureResources.activeSurfaceBufferIndex != initialBufferIndex ||
                patchFailureResources.domainShiftRemainderEastMeters != initialRemainderEastMeters ||
                patchFailureResources.domainShiftRemainderNorthMeters != initialRemainderNorthMeters ||
                patchFailurePersistence.activeRegionHistory.appliedShifts.size() != initialAppliedShiftCount ||
                patchFailurePersistence.activeRegionHistory.hasDepartureBoundaryLedger != initialHasDepartureBoundaryLedger ||
                patchFailurePersistence.replayState.isActive ||
                afterFailureDomain3Hash != departingDomain3Hash ||
                std::memcmp(
                    afterFailureSurfaceStates.data(),
                    departingSurfaceStates.data(),
                    departingSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                ) != 0 ||
                std::memcmp(
                    afterFailureBoundaryLedger.data(),
                    departingBoundaryLedger.data(),
                    sizeof(departingBoundaryLedger)
                ) != 0 ||
                std::memcmp(
                    &afterFailureInteriorColumn,
                    &departingInteriorColumn,
                    sizeof(departingInteriorColumn)
                ) != 0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P2 Path C spatial patch rollback): pending=%d gen=%llu (exp %llu) D3=%016llx (exp %016llx)\n",
                    patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
                    static_cast<unsigned long long>(patchFailureWorld.surfaceAnchorGeneration),
                    static_cast<unsigned long long>(initialGeneration),
                    static_cast<unsigned long long>(afterFailureDomain3Hash),
                    static_cast<unsigned long long>(departingDomain3Hash)
                );
                render::simulation::releaseGpuSimulationResources(referenceResources);
                render::simulation::releaseGpuSimulationResources(patchFailureResources);
                return false;
            }

            // Retry Path C with restored spatial patch upload buffer: must match clean reference bit-for-bit.
            render::simulation::preparePendingSurfaceTransition(
                patchFailureResources, patchFailurePersistence, patchFailureWorld
            );
            std::vector<engine::gpu::GpuSurfaceCellState> afterRetrySurfaceStates;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                afterRetryBoundaryLedger{};
            render::simulation::SurfaceAnchorInteriorColumn afterRetryInteriorColumn{};
            const bool downloadedAfterRetry = render::simulation::downloadActiveSurfaceAndLedger(
                patchFailureResources,
                afterRetrySurfaceStates,
                afterRetryBoundaryLedger,
                afterRetryInteriorColumn
            );
            const std::uint64_t afterRetryDomain3Hash =
                downloadedAfterRetry ? computeDomain3StateHash(afterRetrySurfaceStates) : 0ULL;
            const bool retryMatchesReference =
                downloadedAfterRetry &&
                !patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch &&
                patchFailureWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
                anchorsMatchExactly(patchFailureWorld.surfaceAnchor, referenceWorld.surfaceAnchor) &&
                patchFailureWorld.surfaceAnchorGeneration == referenceWorld.surfaceAnchorGeneration &&
                patchFailureResources.domainShiftRemainderEastMeters == referenceResources.domainShiftRemainderEastMeters &&
                patchFailureResources.domainShiftRemainderNorthMeters == referenceResources.domainShiftRemainderNorthMeters &&
                afterRetryDomain3Hash == referenceDomain3Hash &&
                std::memcmp(
                    afterRetrySurfaceStates.data(),
                    referenceSurfaceStates.data(),
                    referenceSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                ) == 0 &&
                std::memcmp(
                    afterRetryBoundaryLedger.data(),
                    referenceBoundaryLedger.data(),
                    sizeof(referenceBoundaryLedger)
                ) == 0 &&
                std::memcmp(
                    &afterRetryInteriorColumn,
                    &referenceInteriorColumn,
                    sizeof(referenceInteriorColumn)
                ) == 0;
            render::simulation::releaseGpuSimulationResources(referenceResources);
            render::simulation::releaseGpuSimulationResources(patchFailureResources);
            if (!retryMatchesReference) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#111 P2 Path C spatial patch retry): pending=%d gen=%llu (exp %llu) D3=%016llx (exp %016llx)\n",
                    patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
                    static_cast<unsigned long long>(patchFailureWorld.surfaceAnchorGeneration),
                    static_cast<unsigned long long>(referenceWorld.surfaceAnchorGeneration),
                    static_cast<unsigned long long>(afterRetryDomain3Hash),
                    static_cast<unsigned long long>(referenceDomain3Hash)
                );
                return false;
            }
        }

        // C5 (#111 P2 live-move review repro): Normal player locomotion (+4 m East) triggering reanchor
        // (generation 1 -> 2) when ONLY surfacePlanetPatchUploadBuffer is unavailable must:
        //  (a) defer the +4 m live shift without publishing a generation-2 SurfaceProbe readback from the
        //      unshifted GPU surface (keeping generation 1 and the translated -4 m collision patch intact),
        //      then commit the +4 m shift and publish exact 8.0 m foot + ray-hit heights for generation 2 on retry;
        //  (b) keep unpaused local surface physics (dt = 0.016 s) strictly on the committed old anchor until
        //      retry succeeds, matching a reference run bit-for-bit across both frames and shift history.
        {
            auto anchorsMatchExactly = [](const engine::voxel::SurfaceAnchor& leftAnchor,
                                          const engine::voxel::SurfaceAnchor& rightAnchor) noexcept {
                return leftAnchor.hostingPlanetCellIndex == rightAnchor.hostingPlanetCellIndex &&
                       leftAnchor.anchorDirection.coordinateX == rightAnchor.anchorDirection.coordinateX &&
                       leftAnchor.anchorDirection.coordinateY == rightAnchor.anchorDirection.coordinateY &&
                       leftAnchor.anchorDirection.coordinateZ == rightAnchor.anchorDirection.coordinateZ;
            };

            auto dispatchSubmitAndHarvestProbe = [&](render::simulation::GpuSimulationResources& targetResources,
                                                     render::simulation::SurfaceRegionPersistenceState& targetPersistence,
                                                     engine::world::SimulationWorldState& targetWorld,
                                                     double stepDeltaSeconds,
                                                     const glm::vec3& probeRayOriginMeters,
                                                     const glm::vec3& probeRayDirectionUnit,
                                                     bool& outIncludedProbe) -> bool {
                outIncludedProbe = false;
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (commandBuffer == nullptr) {
                    return false;
                }
                render::simulation::dispatchFrameSimulation(
                    commandBuffer,
                    targetResources,
                    targetPersistence,
                    targetWorld,
                    stepDeltaSeconds,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    false
                );
                outIncludedProbe = targetResources.lastDispatchedIncludedProbe;
                SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                targetResources.activeRecordingCommandBuffer = nullptr;
                targetResources.lastDispatchedIncludedProbe = false;
                targetResources.recordedPlanetReadback.reset();
                if (submittedFence == nullptr) {
                    return false;
                }
                if (outIncludedProbe) {
                    const std::uint32_t probeSlot = targetResources.lastDispatchedProbeSlot;
                    if (targetResources.probeFences[probeSlot] != nullptr) {
                        SDL_ReleaseGPUFence(targetResources.gpuDevice, targetResources.probeFences[probeSlot]);
                    }
                    targetResources.probeFences[probeSlot] = submittedFence;
                    targetResources.probeSequences[probeSlot] = targetResources.nextProbeSequence++;
                } else {
                    SDL_WaitForGPUFences(targetResources.gpuDevice, true, &submittedFence, 1U);
                    SDL_ReleaseGPUFence(targetResources.gpuDevice, submittedFence);
                }
                render::simulation::harvestCompletedProbeSlots(targetResources, targetWorld, true);
                return true;
            };

            // C5a: Paused seed-42 solid 8.0 m D0 step with normal +4.0 m East player movement reanchor.
            {
                engine::world::SimulationWorldState liveMoveWorld = engine::world::createInitialSimulationWorld(42ULL);
                liveMoveWorld.isSimulationPaused = true;
                engine::world::switchActiveViewMode(liveMoveWorld, engine::camera::ViewMode::SurfaceVoxels);

                render::simulation::GpuSimulationResources liveMoveResources{};
                if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, liveMoveWorld, liveMoveResources)) {
                    return false;
                }
                liveMoveWorld.requiresGpuPlanetReset = false;
                liveMoveWorld.requiresGpuSurfaceReset = false;
                liveMoveResources.gpuPlanetCommittedElapsedSeconds = liveMoveWorld.elapsedSimulationSeconds;
                liveMoveResources.gpuPlanetCommittedStepCount = liveMoveWorld.currentPlanetState.completedStepCount;
                render::simulation::SurfaceRegionPersistenceState liveMovePersistence{};
                render::simulation::resetSurfaceRegionPersistence(liveMovePersistence, liveMoveWorld, true);

                std::vector<engine::gpu::GpuSurfaceCellState> stepSurfaceCells;
                if (!render::simulation::downloadActiveSurfaceStates(liveMoveResources, stepSurfaceCells)) {
                    render::simulation::releaseGpuSimulationResources(liveMoveResources);
                    return false;
                }
                const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
                const float planetReferenceDepthMeters =
                    static_cast<float>(liveMoveWorld.planetConfiguration.referenceFluidDepthMeters);
                for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
                    for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
                        auto& surfaceCell = stepSurfaceCells[flatSurfaceIndex(0U, eastCell, northCell)];
                        // Step rises from 0.0 m at E = 0 m (eastCell = 256) to 8.0 m for E >= +2.0 m (eastCell >= 272),
                        // placing +4.0 m East (eastCell = 288) solidly on the 8.0 m plateau.
                        surfaceCell.bedrockElevationMeters = (eastCell >= 272U) ? 8.0f : 0.0f;
                        surfaceCell.fluidDepthMeters = domain0ReferenceDepthMeters;
                        surfaceCell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                        surfaceCell.solidFraction = 1.0f;
                    }
                }
                if (!render::simulation::uploadActiveSurfaceStatesBlocking(liveMoveResources, stepSurfaceCells)) {
                    render::simulation::releaseGpuSimulationResources(liveMoveResources);
                    return false;
                }

                liveMoveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 20.0f, 0.0f};
                const glm::vec3 probeRayOriginMeters{0.0f, 20.0f, 0.0f};
                const glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};

                // Baseline frame at anchor generation 1: both foot height and straight-down ray hit must be 0.0 m.
                bool baselineIncludedProbe = false;
                if (!dispatchSubmitAndHarvestProbe(
                        liveMoveResources,
                        liveMovePersistence,
                        liveMoveWorld,
                        0.0,
                        probeRayOriginMeters,
                        probeRayDirectionUnit,
                        baselineIncludedProbe
                    ) ||
                    !baselineIncludedProbe ||
                    !liveMoveWorld.latestSurfaceProbeResult.hasRayMetadata ||
                    liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration != 1ULL ||
                    std::abs(liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters) > 1.0e-4f ||
                    std::abs(liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters) > 1.0e-4f ||
                    std::abs(liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters) > 1.0e-4f) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 P2 live-move baseline): included=%d gen=%llu foot=%.4f hit=%.4f\n",
                        baselineIncludedProbe ? 1 : 0,
                        static_cast<unsigned long long>(liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration),
                        liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
                        liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters
                    );
                    render::simulation::releaseGpuSimulationResources(liveMoveResources);
                    return false;
                }

                const auto initialAnchor = liveMoveWorld.surfaceAnchor;
                const std::uint32_t initialBufferIndex = liveMoveResources.activeSurfaceBufferIndex;

                // Normal player movement +4.0 m East triggers reanchor (generation 1 -> 2, pending shift +4.0 m).
                engine::world::moveSurfaceCameraAndReanchor(liveMoveWorld, 4.0f, 0.0f, 0.0f);
                if (liveMoveWorld.surfaceAnchorGeneration != 2ULL ||
                    std::abs(liveMoveWorld.pendingGpuShiftEastMeters - 4.0) > 1.0e-9 ||
                    std::abs(liveMoveWorld.cameraState.surfacePositionMeters.x) > 1.0e-5f ||
                    std::abs(liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters - (-4.0f)) > 1.0e-4f) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 P2 live-move reanchor): gen=%llu pendingEast=%.4f patchCenterEast=%.4f\n",
                        static_cast<unsigned long long>(liveMoveWorld.surfaceAnchorGeneration),
                        liveMoveWorld.pendingGpuShiftEastMeters,
                        liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters
                    );
                    render::simulation::releaseGpuSimulationResources(liveMoveResources);
                    return false;
                }

                // Frame 1 fault injection: hide ONLY surfacePlanetPatchUploadBuffer during the live shift attempt.
                SDL_GPUTransferBuffer* savedSpatialPatchUploadBuffer =
                    liveMoveResources.surfacePlanetPatchUploadBuffer;
                liveMoveResources.surfacePlanetPatchUploadBuffer = nullptr;
                bool failedFrameIncludedProbe = true;
                const bool failedFrameDispatched = dispatchSubmitAndHarvestProbe(
                    liveMoveResources,
                    liveMovePersistence,
                    liveMoveWorld,
                    0.0,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    failedFrameIncludedProbe
                );
                liveMoveResources.surfacePlanetPatchUploadBuffer = savedSpatialPatchUploadBuffer;

                std::vector<engine::gpu::GpuSurfaceCellState> afterFailureSurfaceCells;
                const bool downloadedAfterFailure =
                    render::simulation::downloadActiveSurfaceStates(liveMoveResources, afterFailureSurfaceCells);
                if (!failedFrameDispatched ||
                    failedFrameIncludedProbe ||
                    !downloadedAfterFailure ||
                    std::abs(liveMoveWorld.pendingGpuShiftEastMeters - 4.0) > 1.0e-9 ||
                    liveMoveResources.activeSurfaceBufferIndex != initialBufferIndex ||
                    !liveMovePersistence.activeRegionHistory.appliedShifts.empty() ||
                    !anchorsMatchExactly(liveMovePersistence.activeRegionHistory.currentAnchor, initialAnchor) ||
                    liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration != 1ULL ||
                    std::abs(liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters - (-4.0f)) > 1.0e-4f ||
                    std::memcmp(
                        afterFailureSurfaceCells.data(),
                        stepSurfaceCells.data(),
                        stepSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                    ) != 0) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 P2 live-move deferred shift): includedProbe=%d pendingEast=%.4f probeGen=%llu patchCenterEast=%.4f shifts=%zu\n",
                        failedFrameIncludedProbe ? 1 : 0,
                        liveMoveWorld.pendingGpuShiftEastMeters,
                        static_cast<unsigned long long>(liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration),
                        liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters,
                        liveMovePersistence.activeRegionHistory.appliedShifts.size()
                    );
                    render::simulation::releaseGpuSimulationResources(liveMoveResources);
                    return false;
                }

                // Frame 2 retry with restored staging buffer: shift must commit and publish exact 8.0 m for generation 2.
                bool retryFrameIncludedProbe = false;
                const bool retryFrameDispatched = dispatchSubmitAndHarvestProbe(
                    liveMoveResources,
                    liveMovePersistence,
                    liveMoveWorld,
                    0.0,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    retryFrameIncludedProbe
                );
                render::simulation::releaseGpuSimulationResources(liveMoveResources);
                if (!retryFrameDispatched ||
                    !retryFrameIncludedProbe ||
                    std::abs(liveMoveWorld.pendingGpuShiftEastMeters) > 1.0e-9 ||
                    liveMovePersistence.activeRegionHistory.appliedShifts.size() != 1U ||
                    !anchorsMatchExactly(
                        liveMovePersistence.activeRegionHistory.currentAnchor, liveMoveWorld.surfaceAnchor
                    ) ||
                    !liveMoveWorld.latestSurfaceProbeResult.hasRayMetadata ||
                    liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration != 2ULL ||
                    std::abs(liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f) > 1.0e-4f ||
                    std::abs(liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters - 8.0f) > 1.0e-4f) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 P2 live-move retry): includedProbe=%d pendingEast=%.4f probeGen=%llu foot=%.4f hit=%.4f shifts=%zu\n",
                        retryFrameIncludedProbe ? 1 : 0,
                        liveMoveWorld.pendingGpuShiftEastMeters,
                        static_cast<unsigned long long>(liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration),
                        liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
                        liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters,
                        liveMovePersistence.activeRegionHistory.appliedShifts.size()
                    );
                    return false;
                }
            }

            // C5b: Unpaused live physics (dt = 0.016 s) during a deferred live shift must evolve the unshifted GPU
            // surface strictly on the committed old anchor (never the uncommitted new anchor), matching a reference
            // world that delays the same move until Frame 2 bit-for-bit across both frames and shift history.
            {
                engine::world::SimulationWorldState referenceStepWorld = engine::world::createInitialSimulationWorld(42ULL);
                engine::world::SimulationWorldState deferredStepWorld = engine::world::createInitialSimulationWorld(42ULL);
                engine::world::switchActiveViewMode(referenceStepWorld, engine::camera::ViewMode::SurfaceVoxels);
                engine::world::switchActiveViewMode(deferredStepWorld, engine::camera::ViewMode::SurfaceVoxels);

                render::simulation::GpuSimulationResources referenceStepResources{};
                render::simulation::GpuSimulationResources deferredStepResources{};
                if (!render::simulation::initializeGpuSimulationResources(
                        graphicsDevice, referenceStepWorld, referenceStepResources
                    ) ||
                    !render::simulation::initializeGpuSimulationResources(
                        graphicsDevice, deferredStepWorld, deferredStepResources
                    )) {
                    render::simulation::releaseGpuSimulationResources(referenceStepResources);
                    render::simulation::releaseGpuSimulationResources(deferredStepResources);
                    return false;
                }
                referenceStepWorld.requiresGpuPlanetReset = false;
                referenceStepWorld.requiresGpuSurfaceReset = false;
                deferredStepWorld.requiresGpuPlanetReset = false;
                deferredStepWorld.requiresGpuSurfaceReset = false;
                referenceStepResources.gpuPlanetCommittedElapsedSeconds = referenceStepWorld.elapsedSimulationSeconds;
                referenceStepResources.gpuPlanetCommittedStepCount = referenceStepWorld.currentPlanetState.completedStepCount;
                deferredStepResources.gpuPlanetCommittedElapsedSeconds = deferredStepWorld.elapsedSimulationSeconds;
                deferredStepResources.gpuPlanetCommittedStepCount = deferredStepWorld.currentPlanetState.completedStepCount;

                render::simulation::SurfaceRegionPersistenceState referenceStepPersistence{};
                render::simulation::SurfaceRegionPersistenceState deferredStepPersistence{};
                render::simulation::resetSurfaceRegionPersistence(referenceStepPersistence, referenceStepWorld, true);
                render::simulation::resetSurfaceRegionPersistence(deferredStepPersistence, deferredStepWorld, true);

                // Move deferredStepWorld by (+4 m East, +400 m North) so Coriolis latitude and solar zenith
                // differ measurably between the committed old anchor and uncommitted new anchor.
                engine::world::moveSurfaceCameraAndReanchor(deferredStepWorld, 4.0f, 400.0f, 0.0f);

                const glm::vec3 probeRayOriginMeters{0.0f, 20.0f, 0.0f};
                const glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};
                const double frame1ReferenceDeltaSeconds =
                    engine::world::consumeFrameSimulationDeltaSeconds(referenceStepWorld, 0.016);
                const double frame1DeferredDeltaSeconds =
                    engine::world::consumeFrameSimulationDeltaSeconds(deferredStepWorld, 0.016);

                bool referenceFrame1IncludedProbe = false;
                bool deferredFrame1IncludedProbe = true;
                const bool referenceFrame1Dispatched = dispatchSubmitAndHarvestProbe(
                    referenceStepResources,
                    referenceStepPersistence,
                    referenceStepWorld,
                    frame1ReferenceDeltaSeconds,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    referenceFrame1IncludedProbe
                );
                SDL_GPUTransferBuffer* savedSpatialPatchUploadBuffer =
                    deferredStepResources.surfacePlanetPatchUploadBuffer;
                deferredStepResources.surfacePlanetPatchUploadBuffer = nullptr;
                const bool deferredFrame1Dispatched = dispatchSubmitAndHarvestProbe(
                    deferredStepResources,
                    deferredStepPersistence,
                    deferredStepWorld,
                    frame1DeferredDeltaSeconds,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    deferredFrame1IncludedProbe
                );
                deferredStepResources.surfacePlanetPatchUploadBuffer = savedSpatialPatchUploadBuffer;

                std::vector<engine::gpu::GpuSurfaceCellState> referenceFrame1SurfaceCells;
                std::vector<engine::gpu::GpuSurfaceCellState> deferredFrame1SurfaceCells;
                const bool frame1MatchesReference =
                    referenceFrame1Dispatched &&
                    deferredFrame1Dispatched &&
                    referenceFrame1IncludedProbe &&
                    !deferredFrame1IncludedProbe &&
                    deferredStepWorld.latestSurfaceProbeResult.probeAnchorGeneration !=
                        deferredStepWorld.surfaceAnchorGeneration &&
                    deferredStepPersistence.activeRegionHistory.appliedShifts.empty() &&
                    render::simulation::downloadActiveSurfaceStates(referenceStepResources, referenceFrame1SurfaceCells) &&
                    render::simulation::downloadActiveSurfaceStates(deferredStepResources, deferredFrame1SurfaceCells) &&
                    std::memcmp(
                        referenceFrame1SurfaceCells.data(),
                        deferredFrame1SurfaceCells.data(),
                        referenceFrame1SurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                    ) == 0;
                if (!frame1MatchesReference) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 P2 live-move unpaused frame 1): deferred surface diverged or published new-anchor probe!\n"
                    );
                    render::simulation::releaseGpuSimulationResources(referenceStepResources);
                    render::simulation::releaseGpuSimulationResources(deferredStepResources);
                    return false;
                }

                // Frame 2: reference performs the exact same move now, while deferred retries with restored staging buffer.
                engine::world::moveSurfaceCameraAndReanchor(referenceStepWorld, 4.0f, 400.0f, 0.0f);
                const double frame2ReferenceDeltaSeconds =
                    engine::world::consumeFrameSimulationDeltaSeconds(referenceStepWorld, 0.016);
                const double frame2DeferredDeltaSeconds =
                    engine::world::consumeFrameSimulationDeltaSeconds(deferredStepWorld, 0.016);

                bool referenceFrame2IncludedProbe = false;
                bool deferredFrame2IncludedProbe = false;
                const bool referenceFrame2Dispatched = dispatchSubmitAndHarvestProbe(
                    referenceStepResources,
                    referenceStepPersistence,
                    referenceStepWorld,
                    frame2ReferenceDeltaSeconds,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    referenceFrame2IncludedProbe
                );
                const bool deferredFrame2Dispatched = dispatchSubmitAndHarvestProbe(
                    deferredStepResources,
                    deferredStepPersistence,
                    deferredStepWorld,
                    frame2DeferredDeltaSeconds,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    deferredFrame2IncludedProbe
                );

                std::vector<engine::gpu::GpuSurfaceCellState> referenceFrame2SurfaceCells;
                std::vector<engine::gpu::GpuSurfaceCellState> deferredFrame2SurfaceCells;
                const bool frame2MatchesReference =
                    referenceFrame2Dispatched &&
                    deferredFrame2Dispatched &&
                    referenceFrame2IncludedProbe &&
                    deferredFrame2IncludedProbe &&
                    std::abs(deferredStepWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
                    std::abs(deferredStepWorld.pendingGpuShiftNorthMeters) < 1.0e-9 &&
                    deferredStepPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
                    referenceStepPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
                    deferredStepPersistence.activeRegionHistory.appliedShifts[0U].eventIndex == 1ULL &&
                    referenceStepPersistence.activeRegionHistory.appliedShifts[0U].eventIndex == 1ULL &&
                    deferredStepWorld.latestSurfaceProbeResult.probeAnchorGeneration ==
                        deferredStepWorld.surfaceAnchorGeneration &&
                    render::simulation::downloadActiveSurfaceStates(referenceStepResources, referenceFrame2SurfaceCells) &&
                    render::simulation::downloadActiveSurfaceStates(deferredStepResources, deferredFrame2SurfaceCells) &&
                    std::memcmp(
                        referenceFrame2SurfaceCells.data(),
                        deferredFrame2SurfaceCells.data(),
                        referenceFrame2SurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                    ) == 0;
                render::simulation::releaseGpuSimulationResources(referenceStepResources);
                render::simulation::releaseGpuSimulationResources(deferredStepResources);
                if (!frame2MatchesReference) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 P2 live-move unpaused frame 2): retried surface or history diverged from reference!\n"
                    );
                    return false;
                }
            }

            // C5c (#111 review P2 live counterpart of C4): A 4 m eastward shift crossing an SCVT host boundary
            // over a 0->8 m step, with +120 K in the destination mantle and its upload buffer hidden.
            // Must defer the shift, anchor commit, ledger update, interior upload, and probe dispatch
            // until Frame 2 retry, then match a clean uninterrupted reference run bit-for-bit across
            // GPU interior column, GPU boundary ledger, GPU surface VRAM, probe, and shift history.
            {
                auto prepareSteppedInteriorWorld = [&](engine::world::SimulationWorldState& targetWorld,
                                                       render::simulation::GpuSimulationResources& targetResources,
                                                       render::simulation::SurfaceRegionPersistenceState& targetPersistence,
                                                       std::vector<engine::gpu::GpuSurfaceCellState>& initialCellsOut) -> bool {
                    targetWorld = engine::world::createInitialSimulationWorld(42ULL);
                    targetWorld.surfaceAnchor = anchorBeforeEastwardHostBoundary(targetWorld, 2.0);
                    const auto shiftedAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
                        targetWorld.planetGrid, targetWorld.surfaceAnchor, 4.0, 0.0
                    );
                    if (shiftedAnchor.hostingPlanetCellIndex == targetWorld.surfaceAnchor.hostingPlanetCellIndex) {
                        std::fprintf(stderr, "[test-gpu] #111 interior upload fixture did not cross a host boundary\n");
                        return false;
                    }
                    targetWorld.isSimulationPaused = true;
                    engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::SurfaceVoxels);
                    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, targetWorld, targetResources)) {
                        return false;
                    }
                    targetWorld.requiresGpuPlanetReset = false;
                    targetWorld.requiresGpuSurfaceReset = false;
                    targetResources.gpuPlanetCommittedElapsedSeconds = targetWorld.elapsedSimulationSeconds;
                    targetResources.gpuPlanetCommittedStepCount = targetWorld.currentPlanetState.completedStepCount;
                    render::simulation::resetSurfaceRegionPersistence(targetPersistence, targetWorld, true);

                    if (!render::simulation::downloadActiveSurfaceStates(targetResources, initialCellsOut)) {
                        return false;
                    }
                    const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
                    const float planetReferenceDepthMeters =
                        static_cast<float>(targetWorld.planetConfiguration.referenceFluidDepthMeters);
                    for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
                        for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
                            auto& surfaceCell = initialCellsOut[flatSurfaceIndex(0U, eastCell, northCell)];
                            surfaceCell.bedrockElevationMeters = (eastCell >= 272U) ? 8.0f : 0.0f;
                            surfaceCell.fluidDepthMeters = domain0ReferenceDepthMeters;
                            surfaceCell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                            surfaceCell.solidFraction = 1.0f;
                        }
                    }
                    if (!render::simulation::uploadActiveSurfaceStatesBlocking(targetResources, initialCellsOut)) {
                        return false;
                    }
                    for (double& mantleTemperatureDelta : targetWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
                        mantleTemperatureDelta += 120.0;
                    }
                    targetWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 20.0f, 0.0f};
                    return true;
                };

                engine::world::SimulationWorldState cleanInteriorWorld{};
                engine::world::SimulationWorldState faultInteriorWorld{};
                render::simulation::GpuSimulationResources cleanInteriorResources{};
                render::simulation::GpuSimulationResources faultInteriorResources{};
                render::simulation::SurfaceRegionPersistenceState cleanInteriorPersistence{};
                render::simulation::SurfaceRegionPersistenceState faultInteriorPersistence{};
                std::vector<engine::gpu::GpuSurfaceCellState> cleanInitialCells;
                std::vector<engine::gpu::GpuSurfaceCellState> faultInitialCells;
                if (!prepareSteppedInteriorWorld(
                        cleanInteriorWorld, cleanInteriorResources, cleanInteriorPersistence, cleanInitialCells
                    ) ||
                    !prepareSteppedInteriorWorld(
                        faultInteriorWorld, faultInteriorResources, faultInteriorPersistence, faultInitialCells
                    )) {
                    render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
                    render::simulation::releaseGpuSimulationResources(faultInteriorResources);
                    return false;
                }

                const glm::vec3 probeRayOriginMeters{0.0f, 20.0f, 0.0f};
                const glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};
                bool cleanBaselineProbe = false;
                bool faultBaselineProbe = false;
                if (!dispatchSubmitAndHarvestProbe(
                        cleanInteriorResources, cleanInteriorPersistence, cleanInteriorWorld,
                        0.0, probeRayOriginMeters, probeRayDirectionUnit, cleanBaselineProbe
                    ) ||
                    !dispatchSubmitAndHarvestProbe(
                        faultInteriorResources, faultInteriorPersistence, faultInteriorWorld,
                        0.0, probeRayOriginMeters, probeRayDirectionUnit, faultBaselineProbe
                    ) ||
                    !cleanBaselineProbe || !faultBaselineProbe) {
                    render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
                    render::simulation::releaseGpuSimulationResources(faultInteriorResources);
                    return false;
                }

                std::vector<engine::gpu::GpuSurfaceCellState> preShiftSurfaceCells;
                render::simulation::SurfaceAnchorInteriorColumn preShiftInteriorColumn{};
                std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                    preShiftBoundaryLedger{};
                if (!render::simulation::downloadActiveSurfaceAndLedger(
                        faultInteriorResources,
                        preShiftSurfaceCells,
                        preShiftBoundaryLedger,
                        preShiftInteriorColumn
                    )) {
                    render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
                    render::simulation::releaseGpuSimulationResources(faultInteriorResources);
                    return false;
                }

                const auto initialAnchor = faultInteriorWorld.surfaceAnchor;
                const std::uint32_t initialBufferIndex = faultInteriorResources.activeSurfaceBufferIndex;

                engine::world::moveSurfaceCameraAndReanchor(cleanInteriorWorld, 4.0f, 0.0f, 0.0f);
                engine::world::moveSurfaceCameraAndReanchor(faultInteriorWorld, 4.0f, 0.0f, 0.0f);

                // Clean reference commits immediately on Frame 1.
                bool cleanShiftProbe = false;
                if (!dispatchSubmitAndHarvestProbe(
                        cleanInteriorResources, cleanInteriorPersistence, cleanInteriorWorld,
                        0.0, probeRayOriginMeters, probeRayDirectionUnit, cleanShiftProbe
                    ) ||
                    !cleanShiftProbe) {
                    render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
                    render::simulation::releaseGpuSimulationResources(faultInteriorResources);
                    return false;
                }

                // Fault Frame 1: hide ONLY surfaceAnchorInteriorUploadBuffer during live shift attempt.
                SDL_GPUTransferBuffer* savedInteriorUploadBuffer =
                    faultInteriorResources.surfaceAnchorInteriorUploadBuffer;
                faultInteriorResources.surfaceAnchorInteriorUploadBuffer = nullptr;
                bool faultFrame1Probe = true;
                const bool faultFrame1Dispatched = dispatchSubmitAndHarvestProbe(
                    faultInteriorResources, faultInteriorPersistence, faultInteriorWorld,
                    0.0, probeRayOriginMeters, probeRayDirectionUnit, faultFrame1Probe
                );
                faultInteriorResources.surfaceAnchorInteriorUploadBuffer = savedInteriorUploadBuffer;

                render::simulation::SurfaceAnchorInteriorColumn afterFaultInteriorColumn{};
                std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                    afterFaultBoundaryLedger{};
                std::vector<engine::gpu::GpuSurfaceCellState> afterFaultSurfaceCells;
                const bool faultFrame1Untouched =
                    faultFrame1Dispatched &&
                    !faultFrame1Probe &&
                    std::abs(faultInteriorWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
                    faultInteriorResources.activeSurfaceBufferIndex == initialBufferIndex &&
                    faultInteriorPersistence.activeRegionHistory.appliedShifts.empty() &&
                    anchorsMatchExactly(faultInteriorPersistence.activeRegionHistory.currentAnchor, initialAnchor) &&
                    faultInteriorWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
                    render::simulation::downloadActiveSurfaceAndLedger(
                        faultInteriorResources,
                        afterFaultSurfaceCells,
                        afterFaultBoundaryLedger,
                        afterFaultInteriorColumn
                    ) &&
                    std::memcmp(&afterFaultInteriorColumn, &preShiftInteriorColumn, sizeof(preShiftInteriorColumn)) == 0 &&
                    std::memcmp(
                        afterFaultBoundaryLedger.data(),
                        preShiftBoundaryLedger.data(),
                        sizeof(preShiftBoundaryLedger)
                    ) == 0 &&
                    std::memcmp(
                        afterFaultSurfaceCells.data(),
                        preShiftSurfaceCells.data(),
                        preShiftSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                    ) == 0;

                if (!faultFrame1Untouched) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 review P2 C5c interior-upload fault frame 1): probe=%d pendingEast=%.4f shifts=%zu probeGen=%llu\n",
                        faultFrame1Probe ? 1 : 0,
                        faultInteriorWorld.pendingGpuShiftEastMeters,
                        faultInteriorPersistence.activeRegionHistory.appliedShifts.size(),
                        static_cast<unsigned long long>(faultInteriorWorld.latestSurfaceProbeResult.probeAnchorGeneration)
                    );
                    render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
                    render::simulation::releaseGpuSimulationResources(faultInteriorResources);
                    return false;
                }

                // Fault Frame 2 retry with restored interior staging buffer: must match clean reference bit-for-bit.
                bool faultFrame2Probe = false;
                const bool faultFrame2Dispatched = dispatchSubmitAndHarvestProbe(
                    faultInteriorResources, faultInteriorPersistence, faultInteriorWorld,
                    0.0, probeRayOriginMeters, probeRayDirectionUnit, faultFrame2Probe
                );
                render::simulation::SurfaceAnchorInteriorColumn cleanFinalInteriorColumn{};
                render::simulation::SurfaceAnchorInteriorColumn faultFinalInteriorColumn{};
                std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                    cleanFinalBoundaryLedger{};
                std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                    faultFinalBoundaryLedger{};
                std::vector<engine::gpu::GpuSurfaceCellState> cleanFinalSurfaceCells;
                std::vector<engine::gpu::GpuSurfaceCellState> faultFinalSurfaceCells;

                const bool retryMatchesCleanBitExact =
                    faultFrame2Dispatched &&
                    faultFrame2Probe &&
                    std::abs(faultInteriorWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
                    faultInteriorPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
                    faultInteriorPersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn &&
                    anchorsMatchExactly(
                        faultInteriorPersistence.activeRegionHistory.currentAnchor,
                        faultInteriorWorld.surfaceAnchor
                    ) &&
                    faultInteriorWorld.latestSurfaceProbeResult.probeAnchorGeneration == 2ULL &&
                    std::abs(faultInteriorWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f) < 1.0e-4f &&
                    render::simulation::downloadActiveSurfaceAndLedger(
                        cleanInteriorResources,
                        cleanFinalSurfaceCells,
                        cleanFinalBoundaryLedger,
                        cleanFinalInteriorColumn
                    ) &&
                    render::simulation::downloadActiveSurfaceAndLedger(
                        faultInteriorResources,
                        faultFinalSurfaceCells,
                        faultFinalBoundaryLedger,
                        faultFinalInteriorColumn
                    ) &&
                    std::memcmp(&faultFinalInteriorColumn, &cleanFinalInteriorColumn, sizeof(cleanFinalInteriorColumn)) == 0 &&
                    std::abs(
                        (static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaHigh) +
                         static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaLow)) -
                        (static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaHigh) +
                         static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaLow)) -
                        120.0
                    ) < 1.0e-2 &&
                    std::memcmp(
                        faultFinalBoundaryLedger.data(),
                        cleanFinalBoundaryLedger.data(),
                        sizeof(cleanFinalBoundaryLedger)
                    ) == 0 &&
                    std::memcmp(
                        faultFinalSurfaceCells.data(),
                        cleanFinalSurfaceCells.data(),
                        cleanFinalSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                    ) == 0;

                std::printf(
                    "[test-gpu] #111 review P2 C5c live interior-upload failure & retry: "
                    "preMantle=%.5f K -> afterRetry=%.5f K (clean=%.5f K) | updatesInterior=%d | bitExactVsClean=%d\n",
                    static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaHigh) +
                        static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaLow),
                    static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaHigh) +
                        static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaLow),
                    static_cast<double>(cleanFinalInteriorColumn.mantleTemperatureDeltaHigh) +
                        static_cast<double>(cleanFinalInteriorColumn.mantleTemperatureDeltaLow),
                    (faultInteriorPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
                     faultInteriorPersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn)
                        ? 1
                        : 0,
                    retryMatchesCleanBitExact ? 1 : 0
                );
                render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
                render::simulation::releaseGpuSimulationResources(faultInteriorResources);
                if (!retryMatchesCleanBitExact) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#111 review P2 C5c live interior-upload retry diverged from clean reference!)\n"
                    );
                    return false;
                }

                // C5d (#111 review P2 shift-pipeline failure with both upload buffers valid):
                // The same boundary crossing with a 0->8 m step and +120 K mantle delta, hiding only
                // surfaceFluidShiftPipeline on Frame 1 while both surfacePlanetPatchUploadBuffer and
                // surfaceAnchorInteriorUploadBuffer remain valid. Verifies zero GPU copy pass is recorded to
                // surfaceAnchorInteriorBuffer on shift failure (GPU interior column stays bit-identical to
                // the departing anchor rather than jumping +120 K to the target anchor), and Frame 2 retry
                // matches a clean uninterrupted reference bit-for-bit across VRAM, interior column, ledger,
                // probe generation, and shift history.
                {
                    engine::world::SimulationWorldState cleanPipelineWorld{};
                    engine::world::SimulationWorldState faultPipelineWorld{};
                    render::simulation::GpuSimulationResources cleanPipelineResources{};
                    render::simulation::GpuSimulationResources faultPipelineResources{};
                    render::simulation::SurfaceRegionPersistenceState cleanPipelinePersistence{};
                    render::simulation::SurfaceRegionPersistenceState faultPipelinePersistence{};
                    std::vector<engine::gpu::GpuSurfaceCellState> cleanPipelineInitialCells;
                    std::vector<engine::gpu::GpuSurfaceCellState> faultPipelineInitialCells;
                    if (!prepareSteppedInteriorWorld(
                            cleanPipelineWorld,
                            cleanPipelineResources,
                            cleanPipelinePersistence,
                            cleanPipelineInitialCells
                        ) ||
                        !prepareSteppedInteriorWorld(
                            faultPipelineWorld,
                            faultPipelineResources,
                            faultPipelinePersistence,
                            faultPipelineInitialCells
                        )) {
                        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
                        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
                        return false;
                    }

                    bool cleanPipelineBaselineProbe = false;
                    bool faultPipelineBaselineProbe = false;
                    if (!dispatchSubmitAndHarvestProbe(
                            cleanPipelineResources,
                            cleanPipelinePersistence,
                            cleanPipelineWorld,
                            0.0,
                            probeRayOriginMeters,
                            probeRayDirectionUnit,
                            cleanPipelineBaselineProbe
                        ) ||
                        !dispatchSubmitAndHarvestProbe(
                            faultPipelineResources,
                            faultPipelinePersistence,
                            faultPipelineWorld,
                            0.0,
                            probeRayOriginMeters,
                            probeRayDirectionUnit,
                            faultPipelineBaselineProbe
                        ) ||
                        !cleanPipelineBaselineProbe || !faultPipelineBaselineProbe) {
                        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
                        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
                        return false;
                    }

                    std::vector<engine::gpu::GpuSurfaceCellState> departingSurfaceCells;
                    render::simulation::SurfaceAnchorInteriorColumn departingInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        departingBoundaryLedger{};
                    if (!render::simulation::downloadActiveSurfaceAndLedger(
                            faultPipelineResources,
                            departingSurfaceCells,
                            departingBoundaryLedger,
                            departingInteriorColumn
                        )) {
                        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
                        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
                        return false;
                    }

                    const auto departingAnchor = faultPipelineWorld.surfaceAnchor;
                    const std::uint32_t departingSurfaceBufferIndex = faultPipelineResources.activeSurfaceBufferIndex;

                    engine::world::moveSurfaceCameraAndReanchor(cleanPipelineWorld, 4.0f, 0.0f, 0.0f);
                    engine::world::moveSurfaceCameraAndReanchor(faultPipelineWorld, 4.0f, 0.0f, 0.0f);

                    bool cleanPipelineShiftProbe = false;
                    if (!dispatchSubmitAndHarvestProbe(
                            cleanPipelineResources,
                            cleanPipelinePersistence,
                            cleanPipelineWorld,
                            0.0,
                            probeRayOriginMeters,
                            probeRayDirectionUnit,
                            cleanPipelineShiftProbe
                        ) ||
                        !cleanPipelineShiftProbe) {
                        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
                        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
                        return false;
                    }

                    // Fault Frame 1: keep BOTH upload buffers valid and hide ONLY surfaceFluidShiftPipeline.
                    const bool bothUploadBuffersValid =
                        (faultPipelineResources.surfacePlanetPatchUploadBuffer != nullptr) &&
                        (faultPipelineResources.surfaceAnchorInteriorUploadBuffer != nullptr);
                    SDL_GPUComputePipeline* savedShiftPipeline = faultPipelineResources.surfaceFluidShiftPipeline;
                    faultPipelineResources.surfaceFluidShiftPipeline = nullptr;
                    bool faultPipelineFrame1Probe = true;
                    const bool faultPipelineFrame1Dispatched = dispatchSubmitAndHarvestProbe(
                        faultPipelineResources,
                        faultPipelinePersistence,
                        faultPipelineWorld,
                        0.0,
                        probeRayOriginMeters,
                        probeRayDirectionUnit,
                        faultPipelineFrame1Probe
                    );
                    faultPipelineResources.surfaceFluidShiftPipeline = savedShiftPipeline;

                    render::simulation::SurfaceAnchorInteriorColumn afterPipelineFaultInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        afterPipelineFaultBoundaryLedger{};
                    std::vector<engine::gpu::GpuSurfaceCellState> afterPipelineFaultSurfaceCells;
                    const bool pipelineFaultFrame1Untouched =
                        bothUploadBuffersValid &&
                        faultPipelineFrame1Dispatched &&
                        !faultPipelineFrame1Probe &&
                        std::abs(faultPipelineWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
                        faultPipelineResources.activeSurfaceBufferIndex == departingSurfaceBufferIndex &&
                        faultPipelinePersistence.activeRegionHistory.appliedShifts.empty() &&
                        anchorsMatchExactly(
                            faultPipelinePersistence.activeRegionHistory.currentAnchor, departingAnchor
                        ) &&
                        faultPipelineWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
                        render::simulation::downloadActiveSurfaceAndLedger(
                            faultPipelineResources,
                            afterPipelineFaultSurfaceCells,
                            afterPipelineFaultBoundaryLedger,
                            afterPipelineFaultInteriorColumn
                        ) &&
                        std::memcmp(
                            &afterPipelineFaultInteriorColumn,
                            &departingInteriorColumn,
                            sizeof(departingInteriorColumn)
                        ) == 0 &&
                        std::memcmp(
                            afterPipelineFaultBoundaryLedger.data(),
                            departingBoundaryLedger.data(),
                            sizeof(departingBoundaryLedger)
                        ) == 0 &&
                        std::memcmp(
                            afterPipelineFaultSurfaceCells.data(),
                            departingSurfaceCells.data(),
                            departingSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                        ) == 0;

                    if (!pipelineFaultFrame1Untouched) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#111 review P2 C5d shift-pipeline fault frame 1): "
                            "probe=%d pendingEast=%.4f shifts=%zu probeGeneration=%llu "
                            "departingMantle=%.5f K afterFaultMantle=%.5f K\n",
                            faultPipelineFrame1Probe ? 1 : 0,
                            faultPipelineWorld.pendingGpuShiftEastMeters,
                            faultPipelinePersistence.activeRegionHistory.appliedShifts.size(),
                            static_cast<unsigned long long>(
                                faultPipelineWorld.latestSurfaceProbeResult.probeAnchorGeneration
                            ),
                            static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaHigh) +
                                static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaLow),
                            static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaHigh) +
                                static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaLow)
                        );
                        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
                        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
                        return false;
                    }

                    // Fault Frame 2 retry with restored shift pipeline: must match clean reference bit-for-bit.
                    bool faultPipelineFrame2Probe = false;
                    const bool faultPipelineFrame2Dispatched = dispatchSubmitAndHarvestProbe(
                        faultPipelineResources,
                        faultPipelinePersistence,
                        faultPipelineWorld,
                        0.0,
                        probeRayOriginMeters,
                        probeRayDirectionUnit,
                        faultPipelineFrame2Probe
                    );
                    render::simulation::SurfaceAnchorInteriorColumn cleanPipelineFinalInteriorColumn{};
                    render::simulation::SurfaceAnchorInteriorColumn faultPipelineFinalInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        cleanPipelineFinalBoundaryLedger{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        faultPipelineFinalBoundaryLedger{};
                    std::vector<engine::gpu::GpuSurfaceCellState> cleanPipelineFinalSurfaceCells;
                    std::vector<engine::gpu::GpuSurfaceCellState> faultPipelineFinalSurfaceCells;

                    const bool pipelineRetryMatchesCleanBitExact =
                        faultPipelineFrame2Dispatched &&
                        faultPipelineFrame2Probe &&
                        std::abs(faultPipelineWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
                        faultPipelinePersistence.activeRegionHistory.appliedShifts.size() == 1U &&
                        faultPipelinePersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn &&
                        anchorsMatchExactly(
                            faultPipelinePersistence.activeRegionHistory.currentAnchor,
                            faultPipelineWorld.surfaceAnchor
                        ) &&
                        faultPipelineWorld.latestSurfaceProbeResult.probeAnchorGeneration == 2ULL &&
                        std::abs(faultPipelineWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f) <
                            1.0e-4f &&
                        render::simulation::downloadActiveSurfaceAndLedger(
                            cleanPipelineResources,
                            cleanPipelineFinalSurfaceCells,
                            cleanPipelineFinalBoundaryLedger,
                            cleanPipelineFinalInteriorColumn
                        ) &&
                        render::simulation::downloadActiveSurfaceAndLedger(
                            faultPipelineResources,
                            faultPipelineFinalSurfaceCells,
                            faultPipelineFinalBoundaryLedger,
                            faultPipelineFinalInteriorColumn
                        ) &&
                        std::memcmp(
                            &faultPipelineFinalInteriorColumn,
                            &cleanPipelineFinalInteriorColumn,
                            sizeof(cleanPipelineFinalInteriorColumn)
                        ) == 0 &&
                        std::abs(
                            (static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaHigh) +
                             static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaLow)) -
                            (static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaHigh) +
                             static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaLow)) -
                            120.0
                        ) < 1.0e-2 &&
                        std::memcmp(
                            faultPipelineFinalBoundaryLedger.data(),
                            cleanPipelineFinalBoundaryLedger.data(),
                            sizeof(cleanPipelineFinalBoundaryLedger)
                        ) == 0 &&
                        std::memcmp(
                            faultPipelineFinalSurfaceCells.data(),
                            cleanPipelineFinalSurfaceCells.data(),
                            cleanPipelineFinalSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                        ) == 0;

                    std::printf(
                        "[test-gpu] #111 review P2 C5d shift-pipeline failure & retry: "
                        "departingMantle=%.5f K -> afterFault=%.5f K -> afterRetry=%.5f K (clean=%.5f K) | "
                        "bitExactVsClean=%d\n",
                        static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaHigh) +
                            static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaLow),
                        static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaHigh) +
                            static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaLow),
                        static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaHigh) +
                            static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaLow),
                        static_cast<double>(cleanPipelineFinalInteriorColumn.mantleTemperatureDeltaHigh) +
                            static_cast<double>(cleanPipelineFinalInteriorColumn.mantleTemperatureDeltaLow),
                        pipelineRetryMatchesCleanBitExact ? 1 : 0
                    );
                    render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
                    render::simulation::releaseGpuSimulationResources(faultPipelineResources);
                    if (!pipelineRetryMatchesCleanBitExact) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#111 review P2 C5d shift-pipeline retry diverged from clean reference!)\n"
                        );
                        return false;
                    }
                }

                // C5e (#111 review P2 late commit copy-pass failure & scratch-ledger isolation):
                // The same host boundary crossing and mantle anomaly, keeping all
                // GPU resources valid while recording the shift compute pass + all 4 surfaceLedgerAccumulate
                // compute passes onto a real command buffer, failing ONLY the final commit copy pass, and then
                // SUBMITTING that command buffer to the GPU. Verifies that the 4 ledger accumulate passes
                // genuinely executed into domainBoundaryLedgerScratchBuffer while the live boundary ledger
                // (all 4 domains), live surface cells, and live anchor interior column remain bit-identical to
                // the departing anchor; then verifies Frame 2 retry via production dispatchFrameSimulation
                // matches the clean reference bit-for-bit with zero double-counting, plus preflight deferral
                // when domainBoundaryLedgerScratchBuffer is unavailable.
                {
                    engine::world::SimulationWorldState cleanLateCommitWorld{};
                    engine::world::SimulationWorldState faultLateCommitWorld{};
                    render::simulation::GpuSimulationResources cleanLateCommitResources{};
                    render::simulation::GpuSimulationResources faultLateCommitResources{};
                    render::simulation::SurfaceRegionPersistenceState cleanLateCommitPersistence{};
                    render::simulation::SurfaceRegionPersistenceState faultLateCommitPersistence{};
                    std::vector<engine::gpu::GpuSurfaceCellState> cleanLateCommitInitialCells;
                    std::vector<engine::gpu::GpuSurfaceCellState> faultLateCommitInitialCells;
                    if (!prepareSteppedInteriorWorld(
                            cleanLateCommitWorld,
                            cleanLateCommitResources,
                            cleanLateCommitPersistence,
                            cleanLateCommitInitialCells
                        ) ||
                        !prepareSteppedInteriorWorld(
                            faultLateCommitWorld,
                            faultLateCommitResources,
                            faultLateCommitPersistence,
                            faultLateCommitInitialCells
                        )) {
                        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
                        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
                        return false;
                    }

                    bool cleanLateBaselineProbe = false;
                    bool faultLateBaselineProbe = false;
                    if (!dispatchSubmitAndHarvestProbe(
                            cleanLateCommitResources,
                            cleanLateCommitPersistence,
                            cleanLateCommitWorld,
                            0.0,
                            probeRayOriginMeters,
                            probeRayDirectionUnit,
                            cleanLateBaselineProbe
                        ) ||
                        !dispatchSubmitAndHarvestProbe(
                            faultLateCommitResources,
                            faultLateCommitPersistence,
                            faultLateCommitWorld,
                            0.0,
                            probeRayOriginMeters,
                            probeRayDirectionUnit,
                            faultLateBaselineProbe
                        ) ||
                        !cleanLateBaselineProbe || !faultLateBaselineProbe) {
                        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
                        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
                        return false;
                    }

                    std::vector<engine::gpu::GpuSurfaceCellState> departingLateSurfaceCells;
                    render::simulation::SurfaceAnchorInteriorColumn departingLateInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        departingLateBoundaryLedger{};
                    if (!render::simulation::downloadActiveSurfaceAndLedger(
                            faultLateCommitResources,
                            departingLateSurfaceCells,
                            departingLateBoundaryLedger,
                            departingLateInteriorColumn
                        )) {
                        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
                        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
                        return false;
                    }

                    const auto departingLateAnchor = faultLateCommitWorld.surfaceAnchor;
                    const std::uint32_t departingLateSurfaceBufferIndex =
                        faultLateCommitResources.activeSurfaceBufferIndex;
                    const auto departingLateRemainderEastMeters =
                        faultLateCommitResources.domainShiftRemainderEastMeters;
                    const auto departingLateRemainderNorthMeters =
                        faultLateCommitResources.domainShiftRemainderNorthMeters;

                    engine::world::moveSurfaceCameraAndReanchor(cleanLateCommitWorld, 4.0f, 0.0f, 0.0f);
                    engine::world::moveSurfaceCameraAndReanchor(faultLateCommitWorld, 4.0f, 0.0f, 0.0f);

                    bool cleanLateShiftProbe = false;
                    std::vector<engine::gpu::GpuSurfaceCellState> cleanLateFinalSurfaceCells;
                    render::simulation::SurfaceAnchorInteriorColumn cleanLateFinalInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        cleanLateFinalBoundaryLedger{};
                    if (!dispatchSubmitAndHarvestProbe(
                            cleanLateCommitResources,
                            cleanLateCommitPersistence,
                            cleanLateCommitWorld,
                            0.0,
                            probeRayOriginMeters,
                            probeRayDirectionUnit,
                            cleanLateShiftProbe
                        ) ||
                        !cleanLateShiftProbe ||
                        !render::simulation::downloadActiveSurfaceAndLedger(
                            cleanLateCommitResources,
                            cleanLateFinalSurfaceCells,
                            cleanLateFinalBoundaryLedger,
                            cleanLateFinalInteriorColumn
                        ) ||
                        std::abs(cleanLateFinalBoundaryLedger[0U].accountingEventCount - 1.0f) > 1.0e-5f ||
                        std::abs(cleanLateFinalBoundaryLedger[1U].accountingEventCount - 1.0f) > 1.0e-5f ||
                        std::abs(readSurfaceBoundaryEnthalpyKelvinCubicMeters(cleanLateFinalBoundaryLedger[0U])) <
                            1.0f) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#111 review P2 C5e clean reference): D0 events=%.1f enthalpy=%.3f\n",
                            cleanLateFinalBoundaryLedger[0U].accountingEventCount,
                            readSurfaceBoundaryEnthalpyKelvinCubicMeters(cleanLateFinalBoundaryLedger[0U])
                        );
                        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
                        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
                        return false;
                    }

                    // Fault Frame 1a: Keep ALL GPU resources valid, record the full shift compute pass + all 4
                    // ledger accumulate passes into a real command buffer, fail ONLY the final commit copy pass,
                    // and submit that command buffer so all recorded compute work actually executes on GPU.
                    const auto lateAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                        faultLateCommitWorld.planetGrid,
                        faultLateCommitWorld.planetConfiguration,
                        faultLateCommitWorld.currentPlanetState,
                        faultLateCommitWorld.surfaceAnchor.anchorDirection
                    );
                    const engine::gpu::SurfacePlanetSpatialPatch lateSpatialPatch =
                        engine::gpu::sampleSurfacePlanetSpatialPatch(
                            faultLateCommitWorld.planetGrid,
                            faultLateCommitWorld.planetConfiguration,
                            faultLateCommitWorld.currentPlanetState,
                            faultLateCommitWorld.surfaceAnchor
                        );
                    const glm::vec4 lateFallbackState{
                        0.0f,
                        static_cast<float>(lateAnchorSample.specificEnthalpyEquivalentKelvin),
                        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
                            derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
                                faultLateCommitWorld.currentPlanetState.primaryFluidMaterial
                            )
                        )),
                        static_cast<float>(lateAnchorSample.bedrockElevationMeters),
                    };
                    const render::simulation::SurfaceAnchorInteriorColumn lateHostInteriorColumn =
                        render::simulation::sampleAuthoritativeHostInteriorColumn(
                            faultLateCommitWorld, faultLateCommitWorld.surfaceAnchor
                        );
                    const engine::gpu::GpuCrustReliefParams lateCrustReliefParameters =
                        engine::gpu::buildSurfaceCrustReliefParams(
                            faultLateCommitWorld.planetConfiguration, faultLateCommitWorld.surfaceAnchor
                        );

                    SDL_GPUCommandBuffer* lateFailureCommandBuffer =
                        SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    render::simulation::PreparedSurfaceShiftTransaction preparedShiftTransaction{};
                    const double lateFallbackFloorTemperatureKelvin =
                        faultLateCommitWorld.planetConfiguration.enableRadiativeCoolingToSpace
                            ? std::min(
                                  faultLateCommitWorld.planetConfiguration.minimumTemperatureKelvin,
                                  faultLateCommitWorld.planetConfiguration.spaceBackgroundTemperatureKelvin
                              )
                            : faultLateCommitWorld.planetConfiguration.minimumTemperatureKelvin;
                    const bool preparedScratchShift =
                        (lateFailureCommandBuffer != nullptr) &&
                        render::simulation::prepareSurfaceShiftOnScratchBuffers(
                            lateFailureCommandBuffer,
                            faultLateCommitResources,
                            faultLateCommitWorld.pendingGpuShiftEastMeters,
                            faultLateCommitWorld.pendingGpuShiftNorthMeters,
                            lateFallbackState,
                            lateAnchorSample.specificEnthalpyEquivalentKelvin,
                            lateAnchorSample.fluidDepthMeters,
                            &lateSpatialPatch,
                            &lateCrustReliefParameters,
                            &lateHostInteriorColumn,
                            preparedShiftTransaction,
                            lateFallbackFloorTemperatureKelvin
                        );
                    const bool lateCommitReturnedFalse =
                        preparedScratchShift &&
                        !render::simulation::commitPreparedSurfaceShift(
                            nullptr, faultLateCommitResources, preparedShiftTransaction
                        );
                    SDL_GPUFence* lateFailureSubmittedFence =
                        (lateFailureCommandBuffer != nullptr)
                            ? SDL_SubmitGPUCommandBufferAndAcquireFence(lateFailureCommandBuffer)
                            : nullptr;
                    if (lateFailureSubmittedFence != nullptr) {
                        SDL_WaitForGPUFences(
                            faultLateCommitResources.gpuDevice, true, &lateFailureSubmittedFence, 1U
                        );
                        SDL_ReleaseGPUFence(faultLateCommitResources.gpuDevice, lateFailureSubmittedFence);
                    }

                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        scratchBoundaryLedgerAfterLateFailure{};
                    const std::uint32_t boundaryLedgerByteCount =
                        engine::gpu::gpuSurfaceDomainCount *
                        static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceDomainLedgerEntry));
                    const bool downloadedScratchLedger = render::simulation::downloadBufferBlocking(
                        faultLateCommitResources.gpuDevice,
                        faultLateCommitResources.domainBoundaryLedgerScratchBuffer,
                        faultLateCommitResources.ledgerDownloadBuffer,
                        scratchBoundaryLedgerAfterLateFailure.data(),
                        boundaryLedgerByteCount
                    );

                    std::vector<engine::gpu::GpuSurfaceCellState> afterLateFailureSurfaceCells;
                    render::simulation::SurfaceAnchorInteriorColumn afterLateFailureInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        afterLateFailureBoundaryLedger{};
                    const bool lateFailurePreservedAllLiveState =
                        preparedScratchShift &&
                        lateCommitReturnedFalse &&
                        (lateFailureSubmittedFence != nullptr) &&
                        downloadedScratchLedger &&
                        std::memcmp(
                            scratchBoundaryLedgerAfterLateFailure.data(),
                            cleanLateFinalBoundaryLedger.data(),
                            sizeof(cleanLateFinalBoundaryLedger)
                        ) == 0 &&
                        std::abs(faultLateCommitWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
                        faultLateCommitResources.activeSurfaceBufferIndex == departingLateSurfaceBufferIndex &&
                        faultLateCommitResources.domainShiftRemainderEastMeters == departingLateRemainderEastMeters &&
                        faultLateCommitResources.domainShiftRemainderNorthMeters == departingLateRemainderNorthMeters &&
                        faultLateCommitPersistence.activeRegionHistory.appliedShifts.empty() &&
                        anchorsMatchExactly(
                            faultLateCommitPersistence.activeRegionHistory.currentAnchor, departingLateAnchor
                        ) &&
                        faultLateCommitWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
                        render::simulation::downloadActiveSurfaceAndLedger(
                            faultLateCommitResources,
                            afterLateFailureSurfaceCells,
                            afterLateFailureBoundaryLedger,
                            afterLateFailureInteriorColumn
                        ) &&
                        std::memcmp(
                            &afterLateFailureInteriorColumn,
                            &departingLateInteriorColumn,
                            sizeof(departingLateInteriorColumn)
                        ) == 0 &&
                        std::memcmp(
                            afterLateFailureBoundaryLedger.data(),
                            departingLateBoundaryLedger.data(),
                            sizeof(departingLateBoundaryLedger)
                        ) == 0 &&
                        std::memcmp(
                            afterLateFailureSurfaceCells.data(),
                            departingLateSurfaceCells.data(),
                            departingLateSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                        ) == 0;

                    if (!lateFailurePreservedAllLiveState) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#111 review P2 C5e late commit copy-pass failure): "
                            "prepared=%d commitFailed=%d scratchD0Events=%.1f liveD0Events=%.1f liveD1Events=%.1f "
                            "liveD0Enthalpy=%.3f departingMantle=%.5f K afterFaultMantle=%.5f K\n",
                            preparedScratchShift ? 1 : 0,
                            lateCommitReturnedFalse ? 1 : 0,
                            scratchBoundaryLedgerAfterLateFailure[0U].accountingEventCount,
                            afterLateFailureBoundaryLedger[0U].accountingEventCount,
                            afterLateFailureBoundaryLedger[1U].accountingEventCount,
                            readSurfaceBoundaryEnthalpyKelvinCubicMeters(afterLateFailureBoundaryLedger[0U]),
                            static_cast<double>(departingLateInteriorColumn.mantleTemperatureDeltaHigh) +
                                static_cast<double>(departingLateInteriorColumn.mantleTemperatureDeltaLow),
                            static_cast<double>(afterLateFailureInteriorColumn.mantleTemperatureDeltaHigh) +
                                static_cast<double>(afterLateFailureInteriorColumn.mantleTemperatureDeltaLow)
                        );
                        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
                        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
                        return false;
                    }

                    // Fault Frame 1b: Hide ONLY domainBoundaryLedgerScratchBuffer during production
                    // dispatchFrameSimulation and confirm clean preflight deferral with zero live mutations.
                    SDL_GPUBuffer* savedScratchLedgerBuffer =
                        faultLateCommitResources.domainBoundaryLedgerScratchBuffer;
                    faultLateCommitResources.domainBoundaryLedgerScratchBuffer = nullptr;
                    bool scratchUnavailableFrameProbe = true;
                    const bool scratchUnavailableFrameDispatched = dispatchSubmitAndHarvestProbe(
                        faultLateCommitResources,
                        faultLateCommitPersistence,
                        faultLateCommitWorld,
                        0.0,
                        probeRayOriginMeters,
                        probeRayDirectionUnit,
                        scratchUnavailableFrameProbe
                    );
                    faultLateCommitResources.domainBoundaryLedgerScratchBuffer = savedScratchLedgerBuffer;

                    std::vector<engine::gpu::GpuSurfaceCellState> afterScratchFaultSurfaceCells;
                    render::simulation::SurfaceAnchorInteriorColumn afterScratchFaultInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        afterScratchFaultBoundaryLedger{};
                    const bool scratchUnavailablePreservedAllLiveState =
                        scratchUnavailableFrameDispatched &&
                        !scratchUnavailableFrameProbe &&
                        std::abs(faultLateCommitWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
                        faultLateCommitResources.activeSurfaceBufferIndex == departingLateSurfaceBufferIndex &&
                        faultLateCommitPersistence.activeRegionHistory.appliedShifts.empty() &&
                        faultLateCommitWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
                        render::simulation::downloadActiveSurfaceAndLedger(
                            faultLateCommitResources,
                            afterScratchFaultSurfaceCells,
                            afterScratchFaultBoundaryLedger,
                            afterScratchFaultInteriorColumn
                        ) &&
                        std::memcmp(
                            &afterScratchFaultInteriorColumn,
                            &departingLateInteriorColumn,
                            sizeof(departingLateInteriorColumn)
                        ) == 0 &&
                        std::memcmp(
                            afterScratchFaultBoundaryLedger.data(),
                            departingLateBoundaryLedger.data(),
                            sizeof(departingLateBoundaryLedger)
                        ) == 0 &&
                        std::memcmp(
                            afterScratchFaultSurfaceCells.data(),
                            departingLateSurfaceCells.data(),
                            departingLateSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                        ) == 0;
                    if (!scratchUnavailablePreservedAllLiveState) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#111 review P2 C5e missing scratch ledger buffer deferral): "
                            "probe=%d pendingEast=%.4f liveD0Events=%.1f\n",
                            scratchUnavailableFrameProbe ? 1 : 0,
                            faultLateCommitWorld.pendingGpuShiftEastMeters,
                            afterScratchFaultBoundaryLedger[0U].accountingEventCount
                        );
                        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
                        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
                        return false;
                    }

                    // Fault Frame 2 retry via production dispatchFrameSimulation: must match clean reference
                    // bit-for-bit across all surface cells, interior column, and all 4 domains' boundary ledgers.
                    bool lateRetryFrameProbe = false;
                    const bool lateRetryFrameDispatched = dispatchSubmitAndHarvestProbe(
                        faultLateCommitResources,
                        faultLateCommitPersistence,
                        faultLateCommitWorld,
                        0.0,
                        probeRayOriginMeters,
                        probeRayDirectionUnit,
                        lateRetryFrameProbe
                    );
                    std::vector<engine::gpu::GpuSurfaceCellState> faultLateFinalSurfaceCells;
                    render::simulation::SurfaceAnchorInteriorColumn faultLateFinalInteriorColumn{};
                    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                        faultLateFinalBoundaryLedger{};
                    const bool lateRetryMatchesCleanBitExact =
                        lateRetryFrameDispatched &&
                        lateRetryFrameProbe &&
                        std::abs(faultLateCommitWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
                        faultLateCommitPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
                        faultLateCommitPersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn &&
                        anchorsMatchExactly(
                            faultLateCommitPersistence.activeRegionHistory.currentAnchor,
                            faultLateCommitWorld.surfaceAnchor
                        ) &&
                        faultLateCommitWorld.latestSurfaceProbeResult.probeAnchorGeneration == 2ULL &&
                        std::abs(
                            faultLateCommitWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f
                        ) < 1.0e-4f &&
                        render::simulation::downloadActiveSurfaceAndLedger(
                            faultLateCommitResources,
                            faultLateFinalSurfaceCells,
                            faultLateFinalBoundaryLedger,
                            faultLateFinalInteriorColumn
                        ) &&
                        std::memcmp(
                            &faultLateFinalInteriorColumn,
                            &cleanLateFinalInteriorColumn,
                            sizeof(cleanLateFinalInteriorColumn)
                        ) == 0 &&
                        std::memcmp(
                            faultLateFinalBoundaryLedger.data(),
                            cleanLateFinalBoundaryLedger.data(),
                            sizeof(cleanLateFinalBoundaryLedger)
                        ) == 0 &&
                        std::memcmp(
                            faultLateFinalSurfaceCells.data(),
                            cleanLateFinalSurfaceCells.data(),
                            cleanLateFinalSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                        ) == 0;

                    std::printf(
                        "[test-gpu] #111 review P2 C5e late commit copy-pass failure & retry: "
                        "scratchD0=(ev=%.0f, H=%.3f) | liveAfterFaultD0=(ev=%.0f, H=%.3f) | "
                        "afterRetryD0=(ev=%.0f, H=%.3f) vs clean=(ev=%.0f, H=%.3f) | bitExactVsClean=%d\n",
                        scratchBoundaryLedgerAfterLateFailure[0U].accountingEventCount,
                        readSurfaceBoundaryEnthalpyKelvinCubicMeters(scratchBoundaryLedgerAfterLateFailure[0U]),
                        afterLateFailureBoundaryLedger[0U].accountingEventCount,
                        readSurfaceBoundaryEnthalpyKelvinCubicMeters(afterLateFailureBoundaryLedger[0U]),
                        faultLateFinalBoundaryLedger[0U].accountingEventCount,
                        readSurfaceBoundaryEnthalpyKelvinCubicMeters(faultLateFinalBoundaryLedger[0U]),
                        cleanLateFinalBoundaryLedger[0U].accountingEventCount,
                        readSurfaceBoundaryEnthalpyKelvinCubicMeters(cleanLateFinalBoundaryLedger[0U]),
                        lateRetryMatchesCleanBitExact ? 1 : 0
                    );
                    render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
                    render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
                    if (!lateRetryMatchesCleanBitExact) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#111 review P2 C5e late commit retry diverged from clean reference!)\n"
                        );
                        return false;
                    }
                }

                // C5f (#111 review P2): Partial-overwrite abort on slice 2 of a warm reused LRU cache slot
                // must permanently invalidate that slot (never re-exposing the half-overwritten old region
                // to Path A), force clean Path B reconstruction on return, and reuse the warm allocation next.
                {
                    engine::world::SimulationWorldState partialAbortWorld =
                        engine::world::createInitialSimulationWorld(42ULL);
                    partialAbortWorld.isSimulationPaused = true;
                    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::SurfaceVoxels);

                    render::simulation::GpuSimulationResources partialAbortResources{};
                    render::simulation::SurfaceRegionPersistenceState partialAbortPersistence{};
                    if (!render::simulation::initializeGpuSimulationResources(
                            graphicsDevice, partialAbortWorld, partialAbortResources
                        ) ||
                        !render::simulation::publishAuthoritativeGpuOriginFootProbe(
                            partialAbortResources, partialAbortWorld, false
                        )) {
                        render::simulation::releaseGpuSimulationResources(partialAbortResources);
                        return false;
                    }
                    render::simulation::resetSurfaceRegionPersistence(
                        partialAbortPersistence, partialAbortWorld, true, &partialAbortResources
                    );

                    // Record 256 shifts at Site A so returning to evicted Site A starts a multi-frame Path B
                    // replay with an active async departing-region capture into a warm LRU slot.
                    for (int shiftIndex = 0; shiftIndex < 256; ++shiftIndex) {
                        partialAbortWorld.surfaceAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
                            partialAbortWorld.planetGrid, partialAbortWorld.surfaceAnchor, 4.0, 0.0
                        );
                        partialAbortWorld.pendingGpuShiftEastMeters += 4.0;
                        SDL_GPUCommandBuffer* shiftCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                        render::simulation::dispatchFrameSimulation(
                            shiftCmd,
                            partialAbortResources,
                            partialAbortPersistence,
                            partialAbortWorld,
                            0.0,
                            glm::vec3{0.0f, 2.0f, 0.0f},
                            glm::vec3{0.0f, -0.5f, -0.866f},
                            false
                        );
                        SDL_GPUFence* shiftFence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCmd);
                        if (shiftFence != nullptr) {
                            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &shiftFence, 1U);
                            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), shiftFence);
                        }
                        render::simulation::commitPendingReplaySubmission(partialAbortPersistence);
                        partialAbortPersistence.pendingFrameSubmissionSnapshot =
                            render::simulation::FrameSubmissionRollbackSnapshot{};
                    }
                    const auto evictedSiteADirection = partialAbortWorld.surfaceAnchor.anchorDirection;

                    // Visit 5 distant sites so the 4-slot LRU cache holds distantSites[0..3] (evicting Site A)
                    // and we are standing on distantSites[4]. Record the clean authoritative surface of
                    // distantSites[0] (the oldest LRU slot that will be targeted next).
                    const derivean::simulation::math::Vector3Double distantDirections[5] = {
                        derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
                        derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
                        derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
                        derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
                        derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
                    };
                    std::vector<engine::gpu::GpuSurfaceCellState> cleanOldestSlotReferenceStates;
                    for (int siteIndex = 0; siteIndex < 5; ++siteIndex) {
                        engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
                        engine::world::landAtPlanetDirection(partialAbortWorld, distantDirections[siteIndex]);
                        render::simulation::preparePendingSurfaceTransition(
                            partialAbortResources, partialAbortPersistence, partialAbortWorld
                        );
                        if (siteIndex == 0 &&
                            !render::simulation::downloadActiveSurfaceStates(
                                partialAbortResources, cleanOldestSlotReferenceStates
                            )) {
                            render::simulation::discardPendingAsyncSurfaceCacheCapture(
                                partialAbortResources, partialAbortPersistence
                            );
                            render::simulation::releaseGpuSimulationResources(partialAbortResources);
                            return false;
                        }
                    }

                    // Plant a distinct +5.0 m bedrock sentinel in cell 0 of distantSites[0]'s cached RAM slot
                    // (matching the reviewer's exact repro) so any erroneous Path A hit on the half-overwritten
                    // slot would either surface the overwritten cell (0 m vs 5 m) or a hybrid buffer.
                    std::size_t oldestSlotIndex = partialAbortPersistence.surfaceRegionCache.size();
                    for (std::size_t slotIndex = 0U;
                         slotIndex < partialAbortPersistence.surfaceRegionCache.size();
                         ++slotIndex) {
                        const auto& cachedSlot = partialAbortPersistence.surfaceRegionCache[slotIndex];
                        const double alignment = std::clamp(
                            derivean::simulation::math::computeDotProduct(
                                cachedSlot.surfaceAnchor.anchorDirection, distantDirections[0]
                            ),
                            -1.0,
                            1.0
                        );
                        if (std::acos(alignment) * partialAbortWorld.planetConfiguration.planetRadiusMeters < 1.0) {
                            oldestSlotIndex = slotIndex;
                            break;
                        }
                    }
                    if (oldestSlotIndex >= partialAbortPersistence.surfaceRegionCache.size()) {
                        render::simulation::discardPendingAsyncSurfaceCacheCapture(
                            partialAbortResources, partialAbortPersistence
                        );
                        render::simulation::releaseGpuSimulationResources(partialAbortResources);
                        return false;
                    }
                    const float cleanCellZeroBedrockMeters = cleanOldestSlotReferenceStates[0U].bedrockElevationMeters;
                    partialAbortPersistence.surfaceRegionCache[oldestSlotIndex]
                        .surfaceCellStates[0U]
                        .bedrockElevationMeters = cleanCellZeroBedrockMeters + 5.0f;
                    partialAbortPersistence.surfaceRegionCache[oldestSlotIndex]
                        .surfaceCellStates[200000U]
                        .bedrockElevationMeters = cleanCellZeroBedrockMeters + 5.0f;

                    // Trigger budgeted 256-shift return to evicted Site A -> begins async capture of
                    // distantSites[4] into warm slot `oldestSlotIndex` (previously distantSites[0]).
                    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
                    engine::world::landAtPlanetDirection(partialAbortWorld, evictedSiteADirection);
                    render::simulation::preparePendingSurfaceTransition(
                        partialAbortResources, partialAbortPersistence, partialAbortWorld
                    );
                    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

                    // Slice 1 succeeds: overwrites the first 131,072 cells of warm slot `oldestSlotIndex`.
                    const std::size_t targetedWarmSlotIndex =
                        partialAbortPersistence.pendingAsyncCacheCapture.targetCacheSlotIndex;
                    render::simulation::advancePendingAsyncSurfaceCacheCapture(
                        partialAbortResources, partialAbortPersistence, false
                    );
                    const bool slice1OverwroteWarmSlot =
                        (targetedWarmSlotIndex == oldestSlotIndex) &&
                        partialAbortPersistence.pendingAsyncCacheCapture.isActive &&
                        (partialAbortPersistence.pendingAsyncCacheCapture.copiedCellCount ==
                         render::simulation::PendingAsyncSurfaceCacheCapture::kCellsPerHarvestSlice) &&
                        !partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].hasValidSnapshot;

                    // Slice 2 fails: simulate transfer-buffer map failure on the second slice.
                    partialAbortPersistence.pendingAsyncCacheCapture.harvestedSliceThisFrame = false;
                    SDL_GPUTransferBuffer* savedSurfaceDownloadBuffer = partialAbortResources.surfaceDownloadBuffer;
                    partialAbortResources.surfaceDownloadBuffer = nullptr;
                    render::simulation::advancePendingAsyncSurfaceCacheCapture(
                        partialAbortResources, partialAbortPersistence, false
                    );
                    partialAbortResources.surfaceDownloadBuffer = savedSurfaceDownloadBuffer;

                    const bool abortedSlotInvalidatedCleanly =
                        !partialAbortPersistence.pendingAsyncCacheCapture.isActive &&
                        !partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].hasValidSnapshot &&
                        !partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].isAsyncCaptureInProgress &&
                        (partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].surfaceCellStates.size() ==
                         engine::gpu::gpuSurfaceTotalCellCount);

                    // Returning to distantSites[0] MUST NOT hit the corrupted half-overwritten RAM slot via
                    // Path A (which would carry the +5.0 m sentinel in cell 200,000 and distantSites[4] in cell 0);
                    // it must rebuild distantSites[0] cleanly via Path B bit-exact with cleanOldestSlotReferenceStates.
                    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
                    engine::world::landAtPlanetDirection(partialAbortWorld, distantDirections[0]);
                    render::simulation::preparePendingSurfaceTransition(
                        partialAbortResources, partialAbortPersistence, partialAbortWorld
                    );
                    std::vector<engine::gpu::GpuSurfaceCellState> recoveredOldestSiteStates;
                    const bool recoveredOldestSiteBitExact =
                        !partialAbortPersistence.replayState.isActive &&
                        (partialAbortWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) &&
                        render::simulation::downloadActiveSurfaceStates(
                            partialAbortResources, recoveredOldestSiteStates
                        ) &&
                        (std::memcmp(
                             recoveredOldestSiteStates.data(),
                             cleanOldestSlotReferenceStates.data(),
                             cleanOldestSlotReferenceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                         ) == 0);

                    // Confirm the invalidated warm slot is reused in place on the next departure without growing > 4.
                    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
                    engine::world::landAtPlanetDirection(partialAbortWorld, evictedSiteADirection);
                    render::simulation::preparePendingSurfaceTransition(
                        partialAbortResources, partialAbortPersistence, partialAbortWorld
                    );
                    const bool reusedInvalidatedWarmSlotInPlace =
                        partialAbortPersistence.pendingAsyncCacheCapture.isActive &&
                        (partialAbortPersistence.pendingAsyncCacheCapture.targetCacheSlotIndex == oldestSlotIndex) &&
                        (partialAbortPersistence.surfaceRegionCache.size() == 4U);

                    render::simulation::discardPendingAsyncSurfaceCacheCapture(
                        partialAbortResources, partialAbortPersistence
                    );
                    render::simulation::releaseGpuSimulationResources(partialAbortResources);

                    const bool partialAbortPassed =
                        slice1OverwroteWarmSlot &&
                        abortedSlotInvalidatedCleanly &&
                        recoveredOldestSiteBitExact &&
                        reusedInvalidatedWarmSlotInPlace;
                    std::printf(
                        "[test-gpu] #111 review P2 C5f partial-overwrite slice-2 abort: "
                        "slice1=%d invalidated=%d pathBRecoveredBitExact=%d reusedWarmSlot=%d\n",
                        slice1OverwroteWarmSlot ? 1 : 0,
                        abortedSlotInvalidatedCleanly ? 1 : 0,
                        recoveredOldestSiteBitExact ? 1 : 0,
                        reusedInvalidatedWarmSlotInPlace ? 1 : 0
                    );
                    if (!partialAbortPassed) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#111 review P2 C5f partial-overwrite slice-2 abort exposed corrupted cache slot!)\n"
                        );
                        return false;
                    }
                }
            }
        }
    }

    // Regression D (#112 P1): Startup, fresh landing, Path A hot-cache restore, and multi-frame replay arrival
    // must publish playerFootSurfaceHeightMeters and grounded camera Y strictly from the production GPU
    // SurfaceProbe.comp shader (never from a 4-cell CPU bilinear average or provisional CPU estimator).
    {
        auto verifyMatchesLiveSurfaceProbe = [&](render::simulation::GpuSimulationEngine& targetEngine,
                                                 engine::world::SimulationWorldState& targetWorld,
                                                 const char* stageLabel,
                                                 double minimumExpectedFootHeightMeters,
                                                 bool checkMinimumFootHeight) -> bool {
            const double publishedFootMeters =
                static_cast<double>(targetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters);
            const std::uint64_t publishedGeneration = targetWorld.latestSurfaceProbeResult.probeAnchorGeneration;
            const double publishedCameraY = static_cast<double>(targetWorld.cameraState.surfacePositionMeters.y);
            const double expectedCameraY =
                publishedFootMeters + static_cast<double>(targetWorld.cameraState.eyeHeightAboveSurfaceMeters);

            // Dispatch one real paused frame running SurfaceProbe.comp.slang on the unchanged GPU surface
            // and harvest its readback via trackSubmittedFence + pollCompletedReadbacks.
            SDL_GPUCommandBuffer* probeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            targetEngine.dispatchFrameSimulation(
                probeCommandBuffer,
                targetWorld,
                0.0,
                targetWorld.cameraState.surfacePositionMeters,
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommandBuffer);
            if (probeFence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &probeFence, 1U);
            }
            targetEngine.trackSubmittedFence(probeFence, false);
            targetEngine.pollCompletedReadbacks(targetWorld, true);

            const double liveProbeFootMeters =
                static_cast<double>(targetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters);
            if (publishedGeneration != targetWorld.surfaceAnchorGeneration ||
                std::abs(publishedFootMeters - liveProbeFootMeters) > 1.0e-5 ||
                std::abs(publishedCameraY - expectedCameraY) > 1.0e-5 ||
                (checkMinimumFootHeight && publishedFootMeters < minimumExpectedFootHeightMeters - 1.0e-4)) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P1 %s): publishedFoot=%.6f m, liveGpuProbe=%.6f m, camY=%.6f m (exp %.6f m), gen=%llu (exp %llu)\n",
                    stageLabel,
                    publishedFootMeters,
                    liveProbeFootMeters,
                    publishedCameraY,
                    expectedCameraY,
                    static_cast<unsigned long long>(publishedGeneration),
                    static_cast<unsigned long long>(targetWorld.surfaceAnchorGeneration)
                );
                return false;
            }
            return true;
        };

        // D1: Cold 1000 K startup and fresh antipodal landing (Path D).
        engine::world::SimulationWorldState coldWorld = engine::world::createInitialSimulationWorld(42ULL);
        coldWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
        coldWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        coldWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
            coldWorld.planetGrid, coldWorld.planetConfiguration
        );
        coldWorld.currentPlanetState = coldWorld.initialPlanetState;
        coldWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
            coldWorld.planetGrid, coldWorld.planetConfiguration, coldWorld.initialPlanetState
        );
        coldWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine coldEngine;
        if (!coldEngine.initialize(graphicsDevice, coldWorld)) {
            return false;
        }
        if (!verifyMatchesLiveSurfaceProbe(coldEngine, coldWorld, "startup", 0.0, false)) {
            coldEngine.shutdown();
            return false;
        }

        const auto antipodeDir = derivean::simulation::math::scaleVector(coldWorld.surfaceAnchor.anchorDirection, -1.0);
        engine::world::switchActiveViewMode(coldWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(coldWorld, antipodeDir);
        coldEngine.preparePendingSurfaceTransition(coldWorld);
        if (!verifyMatchesLiveSurfaceProbe(coldEngine, coldWorld, "fresh-antipodal-landing", 0.0, false)) {
            coldEngine.shutdown();
            return false;
        }
        coldEngine.shutdown();

        // D2 (#112 P1 exact review repro): 4.0 m vertical step on the edge at local origin in Domain 0.
        // Old 4-cell CPU bilinear average published 2.000000 m while SurfaceProbe.comp returned 4.000000 m.
        // Verify BOTH Path A hot-cache return (0 steps) AND multi-frame replay arrival (10 steps).
        engine::world::SimulationWorldState stepWorld = engine::world::createInitialSimulationWorld(42ULL);
        stepWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
        stepWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        stepWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
            stepWorld.planetGrid, stepWorld.planetConfiguration
        );
        stepWorld.currentPlanetState = stepWorld.initialPlanetState;
        stepWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
            stepWorld.planetGrid, stepWorld.planetConfiguration, stepWorld.initialPlanetState
        );
        stepWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine stepEngine;
        if (!stepEngine.initialize(graphicsDevice, stepWorld)) {
            return false;
        }

        std::vector<engine::gpu::GpuSurfaceCellState> stepCells;
        if (!stepEngine.downloadActiveSurfaceStates(stepCells)) {
            stepEngine.shutdown();
            return false;
        }
        const float domain0RefDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
        const float planetRefDepth = static_cast<float>(stepWorld.planetConfiguration.referenceFluidDepthMeters);
        for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                auto& cell = stepCells[flatSurfaceIndex(0U, east, north)];
                cell.bedrockElevationMeters = (east >= 256U) ? 4.0f : 0.0f;
                cell.fluidDepthMeters = domain0RefDepth;
                cell.thermalColumnDepthMeters = planetRefDepth;
                cell.solidFraction = 1.0f;
            }
        }
        if (!stepEngine.uploadSurfaceStatesBlocking(stepCells)) {
            stepEngine.shutdown();
            return false;
        }

        const auto siteADirection = stepWorld.surfaceAnchor.anchorDirection;
        const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

        // Land on antipode (saving the 4 m step site into hot RAM cache A) and immediately return to Site A (Path A).
        engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(stepWorld, siteBDirection);
        stepEngine.preparePendingSurfaceTransition(stepWorld);

        engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(stepWorld, siteADirection);
        stepEngine.preparePendingSurfaceTransition(stepWorld);

        std::vector<engine::gpu::GpuSurfaceCellState> restoredStepCells;
        if (stepWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
            !stepEngine.downloadActiveSurfaceStates(restoredStepCells) ||
            std::memcmp(
                stepCells.data(),
                restoredStepCells.data(),
                stepCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) != 0) {
            std::fprintf(stderr, "[test-gpu] FAILED (#112 P1 4 m step Path A): surface cells diverged on hot-cache return!\n");
            stepEngine.shutdown();
            return false;
        }
        if (!verifyMatchesLiveSurfaceProbe(stepEngine, stepWorld, "4m-step-pathA-return", 4.0, true)) {
            stepEngine.shutdown();
            return false;
        }

        // Now land on antipode, advance 10 live steps while away so returning to Site A runs multi-frame replay,
        // pause, drain replay to completion, and verify arrival probe parity against live SurfaceProbe.comp.
        engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(stepWorld, siteBDirection);
        stepEngine.preparePendingSurfaceTransition(stepWorld);
        stepWorld.isSimulationPaused = false;
        for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
            stepEngineDesktopOrder(graphicsDevice, stepEngine, stepWorld, 0.016);
        }
        stepWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(stepWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(stepWorld, siteADirection);
        stepEngine.preparePendingSurfaceTransition(stepWorld);
        int safetyFrames = 0;
        while (stepEngine.isSurfaceTransitionInProgress() && safetyFrames < 40) {
            stepEngineDesktopOrder(graphicsDevice, stepEngine, stepWorld, 0.0);
            safetyFrames += 1;
        }
        if (stepEngine.isSurfaceTransitionInProgress() ||
            stepWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
            std::fprintf(stderr, "[test-gpu] FAILED (#112 P1 4 m step multi-frame replay): replay did not enter SurfaceVoxels!\n");
            stepEngine.shutdown();
            return false;
        }
        if (!verifyMatchesLiveSurfaceProbe(stepEngine, stepWorld, "4m-step-multiframe-replay", 3.9, true)) {
            stepEngine.shutdown();
            return false;
        }
        stepEngine.shutdown();

        // D3 (#112 P2 Finding 2): Immediately after hot-cache landing on the 4.0 m D0 step (before any
        // crosshair GPU readback), the vertical nadir origin-foot probe must publish foot/collision height
        // separately from crosshair hits:
        //   (a) HUD inspection looking at the sky (and on frame 0 before crosshair readback) reports NO hit.
        //   (b) Shift+Click before the first crosshair readback does NOT consume/reject the 0 m nadir hit;
        //       instead it queues pendingCrosshairTeleport and teleports accurately once the real GPU ray lands.
        {
            engine::world::SimulationWorldState crosshairWorld = engine::world::createInitialSimulationWorld(42ULL);
            crosshairWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
            crosshairWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            crosshairWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
                crosshairWorld.planetGrid, crosshairWorld.planetConfiguration
            );
            crosshairWorld.currentPlanetState = crosshairWorld.initialPlanetState;
            crosshairWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
                crosshairWorld.planetGrid, crosshairWorld.planetConfiguration, crosshairWorld.initialPlanetState
            );
            crosshairWorld.isSimulationPaused = true;
            engine::world::switchActiveViewMode(crosshairWorld, engine::camera::ViewMode::SurfaceVoxels);

            render::simulation::GpuSimulationEngine crosshairEngine;
            if (!crosshairEngine.initialize(graphicsDevice, crosshairWorld)) {
                return false;
            }

            std::vector<engine::gpu::GpuSurfaceCellState> stepSurfaceCells;
            if (!crosshairEngine.downloadActiveSurfaceStates(stepSurfaceCells)) {
                crosshairEngine.shutdown();
                return false;
            }
            const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
            const float planetReferenceDepthMeters =
                static_cast<float>(crosshairWorld.planetConfiguration.referenceFluidDepthMeters);
            for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
                for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
                    auto& cell = stepSurfaceCells[flatSurfaceIndex(0U, eastCell, northCell)];
                    cell.bedrockElevationMeters = (eastCell >= 256U) ? 4.0f : 0.0f;
                    cell.fluidDepthMeters = domain0ReferenceDepthMeters;
                    cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                    cell.solidFraction = 1.0f;
                }
            }
            if (!crosshairEngine.uploadSurfaceStatesBlocking(stepSurfaceCells)) {
                crosshairEngine.shutdown();
                return false;
            }

            const auto landingSiteDirection = crosshairWorld.surfaceAnchor.anchorDirection;
            const auto antipodalDirection = derivean::simulation::math::scaleVector(landingSiteDirection, -1.0);
            auto returnToStepSiteFromHotCache = [&]() -> bool {
                engine::world::switchActiveViewMode(crosshairWorld, engine::camera::ViewMode::OrbitalGlobe);
                engine::world::landAtPlanetDirection(crosshairWorld, antipodalDirection);
                crosshairEngine.preparePendingSurfaceTransition(crosshairWorld);
                engine::world::switchActiveViewMode(crosshairWorld, engine::camera::ViewMode::OrbitalGlobe);
                engine::world::landAtPlanetDirection(crosshairWorld, landingSiteDirection);
                crosshairEngine.preparePendingSurfaceTransition(crosshairWorld);
                return crosshairWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
            };

            if (!returnToStepSiteFromHotCache()) {
                crosshairEngine.shutdown();
                return false;
            }

            // Frame 0 right after landing (before any crosshair GPU readback):
            // Collision foot height must be authoritative 4.0 m, while crosshair sample is explicitly absent.
            const auto arrivalProbe = crosshairEngine.latestProbeResult();
            if (std::abs(arrivalProbe.playerFootSurfaceHeightMeters - 4.0f) > 1.0e-4f ||
                arrivalProbe.patchValidFlag < 0.5f ||
                arrivalProbe.hasCrosshairRaySample ||
                arrivalProbe.hasRayMetadata ||
                arrivalProbe.hitFoundFlag >= 0.5f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P2 arrival probe separation): foot=%.4f patchValid=%.1f hasCrosshair=%d hasRay=%d hit=%.1f\n",
                    arrivalProbe.playerFootSurfaceHeightMeters,
                    arrivalProbe.patchValidFlag,
                    arrivalProbe.hasCrosshairRaySample ? 1 : 0,
                    arrivalProbe.hasRayMetadata ? 1 : 0,
                    arrivalProbe.hitFoundFlag
                );
                crosshairEngine.shutdown();
                return false;
            }

            // Check HUD when looking into the sky BEFORE any crosshair GPU readback: must report NO hit!
            crosshairWorld.cameraState.surfacePitchRadians = 0.5f;
            const auto skyReportBeforeCrosshairProbe = engine::world::buildFrameDiagnosticReport(
                crosshairWorld, crosshairEngine.latestProbeResult(), 16.0f / 10.0f, 0.5f, 0.5f, 60.0
            );
            // Dispatch and harvest the real sky crosshair GPU probe and confirm HUD still reports NO hit.
            {
                const auto skyRay = engine::player::resolveSurfaceProbeRayForFrame(crosshairWorld, 16.0f / 10.0f);
                SDL_GPUCommandBuffer* skyCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                crosshairEngine.dispatchFrameSimulation(
                    skyCommandBuffer, crosshairWorld, 0.0, skyRay.origin, skyRay.directionUnit, false
                );
                SDL_GPUFence* skyFence = SDL_SubmitGPUCommandBufferAndAcquireFence(skyCommandBuffer);
                crosshairEngine.trackSubmittedFence(skyFence, false);
                crosshairEngine.pollCompletedReadbacks(crosshairWorld, true);
            }
            const auto skyReportAfterCrosshairProbe = engine::world::buildFrameDiagnosticReport(
                crosshairWorld, crosshairEngine.latestProbeResult(), 16.0f / 10.0f, 0.5f, 0.5f, 60.0
            );
            if (skyReportBeforeCrosshairProbe.inspectedVoxelColumn.hasValidHit ||
                skyReportAfterCrosshairProbe.inspectedVoxelColumn.hasValidHit ||
                !crosshairEngine.latestProbeResult().hasCrosshairRaySample ||
                crosshairEngine.latestProbeResult().hitFoundFlag >= 0.5f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P2 sky HUD after landing): beforeHit=%d afterHit=%d probeCrosshair=%d probeHit=%.1f\n",
                    skyReportBeforeCrosshairProbe.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                    skyReportAfterCrosshairProbe.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                    crosshairEngine.latestProbeResult().hasCrosshairRaySample ? 1 : 0,
                    crosshairEngine.latestProbeResult().hitFoundFlag
                );
                crosshairEngine.shutdown();
                return false;
            }

            // Return fresh from hot cache at default landing pitch (-0.14 rad aiming North across the 4 m step).
            if (!returnToStepSiteFromHotCache()) {
                crosshairEngine.shutdown();
                return false;
            }
            const auto frameZeroReport = engine::world::buildFrameDiagnosticReport(
                crosshairWorld, crosshairEngine.latestProbeResult(), 16.0f / 10.0f, 0.5f, 0.5f, 60.0
            );
            const auto anchorBeforeTeleport = crosshairWorld.surfaceAnchor;
            const bool immediateTeleportExecuted = engine::player::teleportPlayerToCrosshairTarget(crosshairWorld);
            if (frameZeroReport.inspectedVoxelColumn.hasValidHit ||
                immediateTeleportExecuted ||
                !crosshairWorld.pendingCrosshairTeleport) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P2 pre-readback click): frameZeroHit=%d immediate=%d queued=%d\n",
                    frameZeroReport.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                    immediateTeleportExecuted ? 1 : 0,
                    crosshairWorld.pendingCrosshairTeleport ? 1 : 0
                );
                crosshairEngine.shutdown();
                return false;
            }

            // Dispatch and poll the real crosshair GPU probe for the queued Shift+Click ray; teleport must complete!
            {
                const auto clickRay = engine::player::resolveSurfaceProbeRayForFrame(crosshairWorld, 16.0f / 10.0f);
                SDL_GPUCommandBuffer* clickCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                crosshairEngine.dispatchFrameSimulation(
                    clickCommandBuffer, crosshairWorld, 0.0, clickRay.origin, clickRay.directionUnit, false
                );
                SDL_GPUFence* clickFence = SDL_SubmitGPUCommandBufferAndAcquireFence(clickCommandBuffer);
                crosshairEngine.trackSubmittedFence(clickFence, false);
                crosshairEngine.pollCompletedReadbacks(crosshairWorld, true);
            }
            const auto crosshairProbeAfterReadback = crosshairEngine.latestProbeResult();
            const double teleportArcMeters =
                std::acos(std::clamp(
                    derivean::simulation::math::computeDotProduct(
                        anchorBeforeTeleport.anchorDirection,
                        crosshairWorld.surfaceAnchor.anchorDirection
                    ),
                    -1.0,
                    1.0
                )) *
                crosshairWorld.planetConfiguration.planetRadiusMeters;
            const double totalNorthTravelMeters =
                teleportArcMeters + static_cast<double>(-crosshairWorld.cameraState.surfacePositionMeters.z);
            crosshairEngine.shutdown();
            if (!crosshairProbeAfterReadback.hasCrosshairRaySample ||
                !crosshairProbeAfterReadback.hasRayMetadata ||
                crosshairProbeAfterReadback.hitFoundFlag < 0.5f ||
                crosshairProbeAfterReadback.hitNorthMeters < 5.0f ||
                crosshairWorld.pendingCrosshairTeleport ||
                totalNorthTravelMeters < 5.0) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P2 queued teleport completion): hasCrosshair=%d hit=%.1f hitNorth=%.3f pending=%d travel=%.3f m\n",
                    crosshairProbeAfterReadback.hasCrosshairRaySample ? 1 : 0,
                    crosshairProbeAfterReadback.hitFoundFlag,
                    crosshairProbeAfterReadback.hitNorthMeters,
                    crosshairWorld.pendingCrosshairTeleport ? 1 : 0,
                    totalNorthTravelMeters
                );
                return false;
            }
            std::printf(
                "[test-gpu] #112 P2 Finding 2 (crosshair separation): skyFrame0=0 | clickQueued=1 -> gpuHitNorth=%.3f m -> teleport=%.3f m\n",
                crosshairProbeAfterReadback.hitNorthMeters,
                totalNorthTravelMeters
            );
        }

        // D4 (#112 P2 Finding 1): Reset after hot-cache return to the 4.0 m D0 step where reset ground
        // height differs intentionally by > 10 m (~ -11.360 m vs +4.000 m). When the immediate reset origin
        // probe fails (temporarily missing readback slot), reset must stay pending and ungrounded without
        // publishing stale generation-3 camera height; once restored, both retry and normal GPU readback
        // must publish the exact generation-4 GPU height and grounded camera elevation.
        {
            auto createHotCachedStepResources = [&](engine::world::SimulationWorldState& targetWorld,
                                                    render::simulation::GpuSimulationResources& targetResources,
                                                    render::simulation::SurfaceRegionPersistenceState& targetPersistence) -> bool {
                targetWorld = engine::world::createInitialSimulationWorld(42ULL);
                targetWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
                targetWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
                targetWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
                    targetWorld.planetGrid, targetWorld.planetConfiguration
                );
                targetWorld.currentPlanetState = targetWorld.initialPlanetState;
                targetWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
                    targetWorld.planetGrid, targetWorld.planetConfiguration, targetWorld.initialPlanetState
                );
                targetWorld.isSimulationPaused = true;
                engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::SurfaceVoxels);

                if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, targetWorld, targetResources)) {
                    return false;
                }
                targetWorld.requiresGpuPlanetReset = false;
                targetWorld.requiresGpuSurfaceReset = false;
                targetResources.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
                targetResources.activeRecordingCommandBuffer = nullptr;
                targetResources.preRecordPlanetElapsedSeconds = targetWorld.elapsedSimulationSeconds;
                targetResources.preRecordPlanetStepCount = targetWorld.completedSimulationSteps;
                targetResources.gpuPlanetCommittedElapsedSeconds = targetWorld.elapsedSimulationSeconds;
                targetResources.gpuPlanetCommittedStepCount = targetWorld.completedSimulationSteps;
                if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(targetResources, targetWorld, false)) {
                    render::simulation::releaseGpuSimulationResources(targetResources);
                    return false;
                }
                render::simulation::resetSurfaceRegionPersistence(targetPersistence, targetWorld, true);

                std::vector<engine::gpu::GpuSurfaceCellState> stepSurfaceCells;
                if (!render::simulation::downloadActiveSurfaceStates(targetResources, stepSurfaceCells)) {
                    render::simulation::releaseGpuSimulationResources(targetResources);
                    return false;
                }
                const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
                const float planetReferenceDepthMeters =
                    static_cast<float>(targetWorld.planetConfiguration.referenceFluidDepthMeters);
                for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
                    for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
                        auto& cell = stepSurfaceCells[flatSurfaceIndex(0U, eastCell, northCell)];
                        cell.bedrockElevationMeters = (eastCell >= 256U) ? 4.0f : 0.0f;
                        cell.fluidDepthMeters = domain0ReferenceDepthMeters;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                        cell.solidFraction = 1.0f;
                    }
                }
                if (!render::simulation::uploadActiveSurfaceStatesBlocking(targetResources, stepSurfaceCells)) {
                    render::simulation::releaseGpuSimulationResources(targetResources);
                    return false;
                }

                const auto siteDirection = targetWorld.surfaceAnchor.anchorDirection;
                const auto antipodalDirection = derivean::simulation::math::scaleVector(siteDirection, -1.0);
                engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::OrbitalGlobe);
                engine::world::landAtPlanetDirection(targetWorld, antipodalDirection);
                render::simulation::preparePendingSurfaceTransition(targetResources, targetPersistence, targetWorld);
                engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::OrbitalGlobe);
                engine::world::landAtPlanetDirection(targetWorld, siteDirection);
                render::simulation::preparePendingSurfaceTransition(targetResources, targetPersistence, targetWorld);
                return targetWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
                       targetWorld.surfaceAnchorGeneration == 3ULL &&
                       std::abs(targetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 4.0f) < 1.0e-4f;
            };

            auto runSingleResetFrame = [&](render::simulation::GpuSimulationResources& targetResources,
                                           render::simulation::SurfaceRegionPersistenceState& targetPersistence,
                                           engine::world::SimulationWorldState& targetWorld) -> bool {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (commandBuffer == nullptr) {
                    return false;
                }
                render::simulation::dispatchFrameSimulation(
                    commandBuffer,
                    targetResources,
                    targetPersistence,
                    targetWorld,
                    0.0,
                    targetWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                const bool includedProbe = targetResources.lastDispatchedIncludedProbe;
                const std::uint32_t dispatchedSlot = targetResources.lastDispatchedProbeSlot;
                SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                targetResources.activeRecordingCommandBuffer = nullptr;
                targetResources.lastDispatchedIncludedProbe = false;
                targetResources.recordedPlanetReadback.reset();
                if (submittedFence == nullptr) {
                    return false;
                }
                if (includedProbe) {
                    if (targetResources.probeFences[dispatchedSlot] != nullptr) {
                        SDL_ReleaseGPUFence(targetResources.gpuDevice, targetResources.probeFences[dispatchedSlot]);
                    }
                    targetResources.probeFences[dispatchedSlot] = submittedFence;
                    targetResources.probeSequences[dispatchedSlot] = targetResources.nextProbeSequence++;
                    render::simulation::harvestCompletedProbeSlots(targetResources, targetWorld, true);
                } else {
                    SDL_WaitForGPUFences(targetResources.gpuDevice, true, &submittedFence, 1U);
                    SDL_ReleaseGPUFence(targetResources.gpuDevice, submittedFence);
                }
                return true;
            };

            // Control reset without fault injection establishes the authoritative generation-4 GPU ground height.
            engine::world::SimulationWorldState controlResetWorld{};
            render::simulation::GpuSimulationResources controlResetResources{};
            render::simulation::SurfaceRegionPersistenceState controlResetPersistence{};
            if (!createHotCachedStepResources(controlResetWorld, controlResetResources, controlResetPersistence)) {
                render::simulation::releaseGpuSimulationResources(controlResetResources);
                return false;
            }
            engine::world::resetSimulationWorld(controlResetWorld);
            const bool controlResetDispatched =
                runSingleResetFrame(controlResetResources, controlResetPersistence, controlResetWorld);
            const float expectedResetFootMeters =
                controlResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
            const float expectedResetCameraHeightMeters = controlResetWorld.cameraState.surfacePositionMeters.y;
            render::simulation::releaseGpuSimulationResources(controlResetResources);
            if (!controlResetDispatched ||
                controlResetWorld.requiresGpuSurfaceReset ||
                !controlResetWorld.playerLocomotion.isGrounded ||
                controlResetWorld.latestSurfaceProbeResult.probeAnchorGeneration != 4ULL ||
                std::abs(expectedResetFootMeters - 4.0f) < 10.0f ||
                std::abs(
                    expectedResetCameraHeightMeters -
                    (expectedResetFootMeters + controlResetWorld.cameraState.eyeHeightAboveSurfaceMeters)
                ) > 1.0e-4f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P2 Finding 1 control reset): reqReset=%d grounded=%d gen=%llu foot=%.3f camY=%.3f\n",
                    controlResetWorld.requiresGpuSurfaceReset ? 1 : 0,
                    controlResetWorld.playerLocomotion.isGrounded ? 1 : 0,
                    static_cast<unsigned long long>(controlResetWorld.latestSurfaceProbeResult.probeAnchorGeneration),
                    expectedResetFootMeters,
                    expectedResetCameraHeightMeters
                );
                return false;
            }

            // Fault-injected reset: disable the active probe readback slot during reset attempt 1, then restore and retry.
            engine::world::SimulationWorldState faultedResetWorld{};
            render::simulation::GpuSimulationResources faultedResetResources{};
            render::simulation::SurfaceRegionPersistenceState faultedResetPersistence{};
            if (!createHotCachedStepResources(faultedResetWorld, faultedResetResources, faultedResetPersistence)) {
                render::simulation::releaseGpuSimulationResources(faultedResetResources);
                return false;
            }
            // Start camera above the 4 m step so we also verify reset does not overwrite camera height from stale gen-3 probe.
            const float preResetCameraHeightMeters = 25.0f;
            faultedResetWorld.cameraState.surfacePositionMeters.y = preResetCameraHeightMeters;

            engine::world::resetSimulationWorld(faultedResetWorld);
            const std::uint32_t blockedProbeSlot = faultedResetResources.nextProbeBufferIndex;
            SDL_GPUTransferBuffer* savedProbeDownloadBuffer =
                faultedResetResources.probeDownloadBuffers[blockedProbeSlot];
            faultedResetResources.probeDownloadBuffers[blockedProbeSlot] = nullptr;

            const bool faultedAttemptDispatched =
                runSingleResetFrame(faultedResetResources, faultedResetPersistence, faultedResetWorld);
            faultedResetResources.probeDownloadBuffers[blockedProbeSlot] = savedProbeDownloadBuffer;

            // Stepping locomotion while the new-generation reset probe is still pending must keep the
            // player ungrounded rather than snapping onto the stale generation-3 surface height.
            engine::player::PlayerLocomotionCommand idleLocomotionCommand{};
            engine::player::stepPlayerLocomotion(faultedResetWorld, idleLocomotionCommand, 1.0 / 60.0);

            if (!faultedAttemptDispatched ||
                !faultedResetWorld.requiresGpuSurfaceReset ||
                faultedResetWorld.playerLocomotion.isGrounded ||
                faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration != 3ULL ||
                std::abs(faultedResetWorld.cameraState.surfacePositionMeters.y - preResetCameraHeightMeters) > 1.0e-4f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P2 Finding 1 faulted attempt): reqReset=%d grounded=%d probeGen=%llu camY=%.3f (exp %.3f)\n",
                    faultedResetWorld.requiresGpuSurfaceReset ? 1 : 0,
                    faultedResetWorld.playerLocomotion.isGrounded ? 1 : 0,
                    static_cast<unsigned long long>(faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration),
                    faultedResetWorld.cameraState.surfacePositionMeters.y,
                    preResetCameraHeightMeters
                );
                render::simulation::releaseGpuSimulationResources(faultedResetResources);
                return false;
            }

            // Retry with the probe download slot restored: must publish exact generation-4 GPU ground and grounded camera Y.
            const bool retryAttemptDispatched =
                runSingleResetFrame(faultedResetResources, faultedResetPersistence, faultedResetWorld);
            render::simulation::releaseGpuSimulationResources(faultedResetResources);
            if (!retryAttemptDispatched ||
                faultedResetWorld.requiresGpuSurfaceReset ||
                !faultedResetWorld.playerLocomotion.isGrounded ||
                faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration != 4ULL ||
                std::abs(
                    faultedResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - expectedResetFootMeters
                ) > 1.0e-4f ||
                std::abs(
                    faultedResetWorld.cameraState.surfacePositionMeters.y - expectedResetCameraHeightMeters
                ) > 1.0e-4f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#112 P2 Finding 1 retry): reqReset=%d grounded=%d probeGen=%llu foot=%.3f (exp %.3f) camY=%.3f (exp %.3f)\n",
                    faultedResetWorld.requiresGpuSurfaceReset ? 1 : 0,
                    faultedResetWorld.playerLocomotion.isGrounded ? 1 : 0,
                    static_cast<unsigned long long>(faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration),
                    faultedResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
                    expectedResetFootMeters,
                    faultedResetWorld.cameraState.surfacePositionMeters.y,
                    expectedResetCameraHeightMeters
                );
                return false;
            }
            std::printf(
                "[test-gpu] #112 P2 Finding 1 (reset probe fault & retry): faulted=(reqReset=1, grounded=0, gen=3) -> retry=(reqReset=0, grounded=1, gen=4, foot=%.3f m, camY=%.3f m)\n",
                faultedResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
                faultedResetWorld.cameraState.surfacePositionMeters.y
            );
        }

        // Regression D5 (#112 D3D12 RWByteAddressBuffer wire-layout contract):
        // Verify the probe header, the corners and center of the four collision height patches, and a
        // known slanted crosshair hit. The shoreline contract exercises the coarse liquid contact fields.
        // Distinct solid bedrock and liquid wave elevations distinguish the sampled locations.
        {
            engine::world::SimulationWorldState wireWorld = engine::world::createInitialSimulationWorld(42ULL);
            engine::world::switchActiveViewMode(wireWorld, engine::camera::ViewMode::SurfaceVoxels);
            render::simulation::GpuSimulationEngine wireEngine;
            if (!wireEngine.initialize(graphicsDevice, wireWorld)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#112 D5): failed to initialize wire-layout engine\n");
                return false;
            }
            std::vector<engine::gpu::GpuSurfaceCellState> surfaceCells;
            if (!wireEngine.downloadActiveSurfaceStates(surfaceCells)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#112 D5): failed to download initial surface cells\n");
                wireEngine.shutdown();
                return false;
            }

            const float referenceFluidDepthMeters =
                static_cast<float>(wireWorld.planetConfiguration.referenceFluidDepthMeters);
            const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
            const float domain0SpacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[0U];
            const float planetRadiusMeters = static_cast<float>(wireWorld.planetConfiguration.planetRadiusMeters);

            auto computeCurvatureDropMeters = [planetRadiusMeters](float eastMeters, float northMeters) noexcept -> float {
                const float distanceSquared = eastMeters * eastMeters + northMeters * northMeters;
                return (distanceSquared / (2.0f * planetRadiusMeters)) *
                       (1.0f - distanceSquared / (12.0f * planetRadiusMeters * planetRadiusMeters));
            };

            // Populate Domain 0 with a smooth baseline molten surface (bedrock 0 m, depth 4.0 m -> surface 0 m,
            // solid obstacle -4.0 m) plus distinct corner spires for both the fine (+/-2 m) and coarse (+/-16 m)
            // patches, each with a unique solid bedrock height and unique liquid wave height, plus a +5.0 m solid
            // target terrace at North in [8, 12] m for the slanted crosshair ray.
            for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                const float cellNorthMeters = (static_cast<float>(northCell) + 0.5f - 256.0f) * domain0SpacingMeters;
                for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                    const float cellEastMeters = (static_cast<float>(eastCell) + 0.5f - 256.0f) * domain0SpacingMeters;
                    auto& cell = surfaceCells[static_cast<std::size_t>(northCell) * 512U + eastCell];
                    cell.fluidDepthMeters = domain0ReferenceDepthMeters;
                    cell.thermalColumnDepthMeters = referenceFluidDepthMeters;
                    cell.bedrockElevationMeters = 0.0f;
                    cell.solidFraction = 0.0f;
                    cell.temperatureKelvin = 2110.0f;
                    cell.depthRateMetersPerSecond = 0.35f;
                    cell.momentumEastMetersSquaredPerSecond = 0.0f;
                    cell.momentumNorthMetersSquaredPerSecond = 0.0f;

                    if (cellNorthMeters >= 8.0f && cellNorthMeters <= 12.0f &&
                        std::abs(cellEastMeters) <= 2.0f) {
                        cell.bedrockElevationMeters = 5.0f;
                        cell.solidFraction = 1.0f;
                        cell.temperatureKelvin = 950.0f;
                    }
                }
            }

            auto stampDomain0Column = [&](float targetEastMeters,
                                          float targetNorthMeters,
                                          float bedrockMeters,
                                          float liquidDepthMeters,
                                          float solidFractionValue) {
                const int eastIndex = std::clamp(
                    static_cast<int>(std::floor((targetEastMeters + 32.0f) / domain0SpacingMeters)),
                    0,
                    511
                );
                const int northIndex = std::clamp(
                    static_cast<int>(std::floor((targetNorthMeters + 32.0f) / domain0SpacingMeters)),
                    0,
                    511
                );
                auto& cell = surfaceCells[static_cast<std::size_t>(northIndex) * 512U + static_cast<std::size_t>(eastIndex)];
                cell.bedrockElevationMeters = bedrockMeters;
                cell.fluidDepthMeters = liquidDepthMeters;
                cell.solidFraction = solidFractionValue;
            };

            // Stamp distinct liquid/solid heights at the 4 extreme corners of the fine 32x32 patch (+/-1.9375 m)
            // and the 4 extreme corners of the coarse 32x32 patch ([-15.5, +15.5] m), with solid < surface so
            // all 4 patches hold distinct, unmistakable values at every corner index (0, 31, 992, 1023).
            stampDomain0Column(-1.9375f, -1.9375f, 1.25f, 5.25f, 0.0f); // fine SW: surf=2.50, solid=-2.75
            stampDomain0Column(+1.9375f, -1.9375f, 2.00f, 5.50f, 0.0f); // fine SE: surf=3.50, solid=-2.00
            stampDomain0Column(-1.9375f, +1.9375f, 2.75f, 5.75f, 0.0f); // fine NW: surf=4.50, solid=-1.25
            stampDomain0Column(+1.9375f, +1.9375f, 3.50f, 6.00f, 0.0f); // fine NE: surf=5.50, solid=-0.50

            stampDomain0Column(-15.50f, -15.50f, 10.00f, 6.00f, 0.0f); // coarse SW: surf=12.00, solid=6.00
            stampDomain0Column(+15.50f, -15.50f, 12.00f, 6.50f, 0.0f); // coarse SE: surf=14.50, solid=8.00
            stampDomain0Column(-15.50f, +15.50f, 14.00f, 7.00f, 0.0f); // coarse NW: surf=17.00, solid=10.00
            stampDomain0Column(+15.50f, +15.50f, 16.00f, 7.50f, 0.0f); // coarse NE: surf=19.50, solid=12.00

            if (!wireEngine.uploadSurfaceStatesBlocking(surfaceCells)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#112 D5): failed to upload synthetic wire-layout surface\n");
                wireEngine.shutdown();
                return false;
            }

            wireWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.0f, 0.0f};
            wireWorld.cameraState.surfaceYawRadians = 0.0f;
            wireWorld.cameraState.surfacePitchRadians = -0.22f;
            const engine::camera::CameraRay wireRay = engine::camera::computeCameraRayFromNormalizedScreen(
                wireWorld.cameraState, engine::camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
            );

            SDL_GPUCommandBuffer* wireCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            wireEngine.dispatchFrameSimulation(
                wireCommandBuffer, wireWorld, 0.0, wireRay.origin, wireRay.directionUnit, false
            );
            SDL_GPUFence* wireFence = SDL_SubmitGPUCommandBufferAndAcquireFence(wireCommandBuffer);
            wireEngine.trackSubmittedFence(wireFence, false, &wireWorld);
            wireEngine.pollCompletedReadbacks(wireWorld, true);

            const auto& wireProbe = wireWorld.latestSurfaceProbeResult;
            auto verifyHeightNear = [&](const char* label, float actual, float expected, float tolerance) -> bool {
                if (!std::isfinite(actual) || std::abs(actual - expected) > tolerance) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#112 D5 %s): actual=%.4f expected=%.4f tol=%.4f\n",
                        label,
                        actual,
                        expected,
                        tolerance
                    );
                    return false;
                }
                return true;
            };

            const bool wirePayloadOk =
                (wireProbe.hitFoundFlag > 0.5f) &&
                (wireProbe.patchValidFlag > 0.5f) &&
                verifyHeightNear("hitSurfaceHeight", wireProbe.hitSurfaceHeightMeters, 5.0f, 0.05f) &&
                verifyHeightNear("hitNorth", wireProbe.hitNorthMeters, 8.94f, 1.5f) &&
                verifyHeightNear("footSurfaceHeight", wireProbe.playerFootSurfaceHeightMeters, 0.0f, 0.01f) &&
                verifyHeightNear("footCenterSurfaceHeight", wireProbe.footCenterSurfaceHeightMeters, 0.0f, 0.01f) &&
                verifyHeightNear("footMobileDepth", wireProbe.footMobileFluidDepthMeters, domain0ReferenceDepthMeters, 0.01f) &&
                verifyHeightNear("footSurfaceRate", wireProbe.footSurfaceRateMetersPerSecond, 0.35f, 0.01f) &&
                verifyHeightNear("footTemperature", wireProbe.footTemperatureKelvin, 2110.0f, 0.5f) &&
                verifyHeightNear("patchCenterEast", wireProbe.patchCenterEastMeters, 0.0f, 0.001f) &&
                verifyHeightNear("patchCenterNorth", wireProbe.patchCenterNorthMeters, 0.0f, 0.001f) &&
                verifyHeightNear("fineSolid[0,0]", wireProbe.localSolidHeightPatch[0U], -2.75f - computeCurvatureDropMeters(-1.9375f, -1.9375f), 0.01f) &&
                verifyHeightNear("fineSolid[0,31]", wireProbe.localSolidHeightPatch[31U], -2.00f - computeCurvatureDropMeters(+1.9375f, -1.9375f), 0.01f) &&
                verifyHeightNear("fineSolid[31,0]", wireProbe.localSolidHeightPatch[31U * 32U], -1.25f - computeCurvatureDropMeters(-1.9375f, +1.9375f), 0.01f) &&
                verifyHeightNear("fineSolid[31,31]", wireProbe.localSolidHeightPatch[31U * 32U + 31U], -0.50f - computeCurvatureDropMeters(+1.9375f, +1.9375f), 0.01f) &&
                verifyHeightNear("fineSurface[0,0]", wireProbe.localSurfaceHeightPatch[0U], 2.50f - computeCurvatureDropMeters(-1.9375f, -1.9375f), 0.01f) &&
                verifyHeightNear("fineSurface[0,31]", wireProbe.localSurfaceHeightPatch[31U], 3.50f - computeCurvatureDropMeters(+1.9375f, -1.9375f), 0.01f) &&
                verifyHeightNear("fineSurface[31,0]", wireProbe.localSurfaceHeightPatch[31U * 32U], 4.50f - computeCurvatureDropMeters(-1.9375f, +1.9375f), 0.01f) &&
                verifyHeightNear("fineSurface[31,31]", wireProbe.localSurfaceHeightPatch[31U * 32U + 31U], 5.50f - computeCurvatureDropMeters(+1.9375f, +1.9375f), 0.01f) &&
                verifyHeightNear("coarseSolid[0,0]", wireProbe.coarseSolidHeightPatch[0U], 6.00f - computeCurvatureDropMeters(-15.50f, -15.50f), 0.02f) &&
                verifyHeightNear("coarseSolid[0,31]", wireProbe.coarseSolidHeightPatch[31U], 8.00f - computeCurvatureDropMeters(+15.50f, -15.50f), 0.02f) &&
                verifyHeightNear("coarseSolid[31,0]", wireProbe.coarseSolidHeightPatch[31U * 32U], 10.00f - computeCurvatureDropMeters(-15.50f, +15.50f), 0.02f) &&
                verifyHeightNear("coarseSolid[31,31]", wireProbe.coarseSolidHeightPatch[31U * 32U + 31U], 12.00f - computeCurvatureDropMeters(+15.50f, +15.50f), 0.02f) &&
                verifyHeightNear("coarseSurface[0,0]", wireProbe.coarseSurfaceHeightPatch[0U], 12.00f - computeCurvatureDropMeters(-15.50f, -15.50f), 0.02f) &&
                verifyHeightNear("coarseSurface[0,31]", wireProbe.coarseSurfaceHeightPatch[31U], 14.50f - computeCurvatureDropMeters(+15.50f, -15.50f), 0.02f) &&
                verifyHeightNear("coarseSurface[31,0]", wireProbe.coarseSurfaceHeightPatch[31U * 32U], 17.00f - computeCurvatureDropMeters(-15.50f, +15.50f), 0.02f) &&
                verifyHeightNear("coarseSurface[31,31]", wireProbe.coarseSurfaceHeightPatch[31U * 32U + 31U], 19.50f - computeCurvatureDropMeters(+15.50f, +15.50f), 0.02f);

            wireEngine.shutdown();
            if (!wirePayloadOk) {
                return false;
            }
            std::printf(
                "[test-gpu] #112 D5 RWByteAddressBuffer %zu B payload verified: header(hit=%.2f m, foot=%.2f m, rate=%.2f m/s, T=%.1f K) | fineSolid=[-2.75..%.2f] fineSurf=[2.50..%.2f] | coarseSolid=[6.00..%.2f] coarseSurf=[12.00..%.2f]\n",
                engine::gpu::kGpuSurfaceProbeGpuByteSize,
                wireProbe.hitSurfaceHeightMeters,
                wireProbe.playerFootSurfaceHeightMeters,
                wireProbe.footSurfaceRateMetersPerSecond,
                wireProbe.footTemperatureKelvin,
                wireProbe.localSolidHeightPatch[31U * 32U + 31U],
                wireProbe.localSurfaceHeightPatch[31U * 32U + 31U],
                wireProbe.coarseSolidHeightPatch[31U * 32U + 31U],
                wireProbe.coarseSurfaceHeightPatch[31U * 32U + 31U]
            );
        }
    }

    // Regression E (#130 review): Desktop asynchronous fence submission order must:
    //  - delayMode=0 (immediate poll): record all per-submission GPU timing samples cleanly;
    //  - delayMode=1 (post-registration +16.667 ms VSync wait): exclude post-completion host wait;
    //  - delayMode=2 (pre-registration +16.667 ms wait / D3D12 blocking Present returning an already-
    //    signaled fence): never treat unknown pre-registration host wait as GPU physics duration.
    // All three modes are verified both with and without a shared planet diagnostics readback fence.
    for (int modeIndex = 0; modeIndex < 2; ++modeIndex) {
        const bool includePlanetReadback = (modeIndex == 1);

        for (int delayModeIndex = 0; delayModeIndex < 3; ++delayModeIndex) {
            const bool simulatePostRegistrationVsyncWait = (delayModeIndex == 1);
            const bool simulatePreRegistrationHostWait = (delayModeIndex == 2);
            engine::world::SimulationWorldState asyncWorld = engine::world::createInitialSimulationWorld(42ULL);
            engine::world::switchActiveViewMode(asyncWorld, engine::camera::ViewMode::SurfaceVoxels);
            render::simulation::GpuSimulationEngine asyncEngine;
            if (!asyncEngine.initialize(graphicsDevice, asyncWorld)) {
                return false;
            }
            const auto siteADirection = asyncWorld.surfaceAnchor.anchorDirection;
            const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);
            engine::world::switchActiveViewMode(asyncWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(asyncWorld, siteBDirection);
            asyncEngine.preparePendingSurfaceTransition(asyncWorld);

            for (int batchStart = 0; batchStart < 256; batchStart += 64) {
                SDL_GPUCommandBuffer* batchCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (int stepIndex = 0; stepIndex < 64; ++stepIndex) {
                    const double stepDelta = engine::world::consumeFrameSimulationDeltaSeconds(asyncWorld, 0.016);
                    asyncEngine.dispatchFrameSimulation(
                        batchCommandBuffer, asyncWorld, stepDelta, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
                    );
                }
                SDL_SubmitGPUCommandBuffer(batchCommandBuffer);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

            asyncWorld.isSimulationPaused = true;
            engine::world::switchActiveViewMode(asyncWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(asyncWorld, siteADirection);
            asyncEngine.preparePendingSurfaceTransition(asyncWorld);

            std::uint64_t expectedPhysicsFrames = 0ULL;
            std::uint64_t totalEventsAdvanced = 0ULL;
            const double initialEstimateMilliseconds = asyncEngine.smoothedReplayMillisecondsPerPhysicsEvent();
            double actualGpuReferenceEstimateMilliseconds = initialEstimateMilliseconds;
            std::array<double, 3> recentActualGpuSamples{
                initialEstimateMilliseconds,
                initialEstimateMilliseconds,
                initialEstimateMilliseconds
            };
            std::uint64_t actualGpuSampleCount = 0ULL;

            for (int frameIndex = 0; frameIndex < 32 && asyncEngine.isSurfaceTransitionInProgress(); ++frameIndex) {
                asyncEngine.pollCompletedReadbacks(asyncWorld, false);
                asyncEngine.preparePendingSurfaceTransition(asyncWorld);
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                const auto gpuWorkStart = std::chrono::steady_clock::now();
                asyncEngine.dispatchFrameSimulation(
                    commandBuffer,
                    asyncWorld,
                    0.0,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -0.5f, -0.866f},
                    includePlanetReadback
                );
                const std::uint32_t eventsThisFrame = asyncEngine.lastRecordedReplayEventCount();
                const std::uint32_t physicsEventsThisFrame = asyncEngine.lastRecordedReplayPhysicsEventCount();
                if (eventsThisFrame > 0U) {
                    expectedPhysicsFrames += 1ULL;
                    totalEventsAdvanced += static_cast<std::uint64_t>(eventsThisFrame);
                }
                SDL_GPUFence* frameFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                double actualGpuWorkMilliseconds = 0.0;
                if (simulatePreRegistrationHostWait) {
                    // Simulate GPU finishing before trackSubmittedFence sees the fence (e.g., SDL3
                    // D3D12_Submit blocking inside IDXGISwapChain::Present before returning the fence).
                    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                    actualGpuWorkMilliseconds = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - gpuWorkStart
                    ).count();
                    std::this_thread::sleep_for(std::chrono::microseconds(16667));
                    asyncEngine.trackSubmittedFence(frameFence, includePlanetReadback, &asyncWorld);
                } else {
                    // Desktop order: hand fence to engine immediately WITHOUT waiting beforehand.
                    asyncEngine.trackSubmittedFence(frameFence, includePlanetReadback, &asyncWorld);
                    // Deterministically simulate GPU finishing between two loop iterations before the next poll.
                    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                    actualGpuWorkMilliseconds = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - gpuWorkStart
                    ).count();
                    if (simulatePostRegistrationVsyncWait) {
                        std::this_thread::sleep_for(std::chrono::microseconds(16667));
                    }
                }
                if (physicsEventsThisFrame > 0U && actualGpuWorkMilliseconds > 0.05) {
                    const double actualPerEventMilliseconds = std::clamp(
                        actualGpuWorkMilliseconds / static_cast<double>(physicsEventsThisFrame),
                        0.25,
                        25.0
                    );
                    recentActualGpuSamples[static_cast<std::size_t>(actualGpuSampleCount % 3ULL)] =
                        actualPerEventMilliseconds;
                    actualGpuSampleCount += 1ULL;
                    double filteredActualMilliseconds = actualPerEventMilliseconds;
                    if (actualGpuSampleCount >= 3ULL) {
                        std::array<double, 3> sortedActualSamples = recentActualGpuSamples;
                        std::sort(sortedActualSamples.begin(), sortedActualSamples.end());
                        filteredActualMilliseconds = sortedActualSamples[1];
                    }
                    actualGpuReferenceEstimateMilliseconds =
                        0.65 * actualGpuReferenceEstimateMilliseconds + 0.35 * filteredActualMilliseconds;
                }
            }
            asyncEngine.pollCompletedReadbacks(asyncWorld, true);

            const std::uint64_t recordedSamples = asyncEngine.completedReplayTimingSampleCount();
            const double finalEstimateMilliseconds = asyncEngine.smoothedReplayMillisecondsPerPhysicsEvent();
            const std::size_t leftoverTimingFences = asyncEngine.pendingReplayTimingSubmissionCount();
            asyncEngine.shutdown();

            const double estimateOverheadMilliseconds =
                finalEstimateMilliseconds - actualGpuReferenceEstimateMilliseconds;
            bool modePassed = false;
            if (simulatePreRegistrationHostWait) {
                // Already-signaled fences have an unknown completion instant and must never pollute
                // smoothedMillisecondsPerPhysicsEvent or count as measured physics timing samples.
                modePassed =
                    expectedPhysicsFrames >= 20ULL &&
                    recordedSamples == 0ULL &&
                    std::abs(finalEstimateMilliseconds - initialEstimateMilliseconds) < 1.0e-12 &&
                    leftoverTimingFences == 0U;
            } else {
                // Unsignaled fences tracked asynchronously must record all samples and track true
                // pre-sleep GPU work rather than absorbing the 16.667 ms post-completion VSync wait.
                modePassed =
                    expectedPhysicsFrames >= 20ULL &&
                    recordedSamples == expectedPhysicsFrames &&
                    std::abs(finalEstimateMilliseconds - initialEstimateMilliseconds) >= 1.0e-4 &&
                    leftoverTimingFences == 0U &&
                    (!simulatePostRegistrationVsyncWait || estimateOverheadMilliseconds <= 2.5);
            }
            if (!modePassed) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#130 async replay timing planetReadback=%d delayMode=%d): samples=%llu/%llu est=%.3f->%.3f ms actualGpuRef=%.3f ms overhead=%+.3f ms events=%llu pending=%zu\n",
                    includePlanetReadback ? 1 : 0,
                    delayModeIndex,
                    static_cast<unsigned long long>(recordedSamples),
                    static_cast<unsigned long long>(expectedPhysicsFrames),
                    initialEstimateMilliseconds,
                    finalEstimateMilliseconds,
                    actualGpuReferenceEstimateMilliseconds,
                    estimateOverheadMilliseconds,
                    static_cast<unsigned long long>(totalEventsAdvanced),
                    leftoverTimingFences
                );
                return false;
            }
            std::printf(
                "[test-gpu] #130 async replay timing (planetReadback=%d delayMode=%d): samples=%llu/%llu est=%.3f->%.3f ms actualGpuRef=%.3f ms overhead=%+.3f ms events=%llu\n",
                includePlanetReadback ? 1 : 0,
                delayModeIndex,
                static_cast<unsigned long long>(recordedSamples),
                static_cast<unsigned long long>(expectedPhysicsFrames),
                initialEstimateMilliseconds,
                finalEstimateMilliseconds,
                actualGpuReferenceEstimateMilliseconds,
                estimateOverheadMilliseconds,
                static_cast<unsigned long long>(totalEventsAdvanced)
            );
        }
    }

    // Regression F (#130 supplemental audit):
    // 1. Short paused landing (<= 5 pending physics events) must obey the same adaptive paused physics
    //    budget instead of bypassing it in a synchronous 5-event preparePendingSurfaceTransition burst.
    // 2. A live desktop frame recording 3 microsteps onto ONE command buffer must share a single
    //    5-event replay budget across all 3 microsteps (never 15) and bind the exact cumulative
    //    physics-event count to that submission's GPU fence timing sample.
    {
        // F1: Short paused landing (5 pending physics events under default 2.5 ms/event estimate -> budget 1).
        engine::world::SimulationWorldState shortPausedWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(shortPausedWorld, engine::camera::ViewMode::SurfaceVoxels);
        render::simulation::GpuSimulationEngine shortPausedEngine;
        if (!shortPausedEngine.initialize(graphicsDevice, shortPausedWorld)) {
            return false;
        }
        const auto siteADirection = shortPausedWorld.surfaceAnchor.anchorDirection;
        const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);
        engine::world::switchActiveViewMode(shortPausedWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(shortPausedWorld, siteBDirection);
        shortPausedEngine.preparePendingSurfaceTransition(shortPausedWorld);

        {
            SDL_GPUCommandBuffer* batchCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepIndex = 0; stepIndex < 5; ++stepIndex) {
                const double stepDelta = engine::world::consumeFrameSimulationDeltaSeconds(shortPausedWorld, 0.016);
                shortPausedEngine.dispatchFrameSimulation(
                    batchCommandBuffer, shortPausedWorld, stepDelta, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
                );
            }
            SDL_SubmitGPUCommandBuffer(batchCommandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }

        shortPausedWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(shortPausedWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(shortPausedWorld, siteADirection);
        shortPausedEngine.preparePendingSurfaceTransition(shortPausedWorld);

        const bool stayedBudgetedAfterShortPausedPrepare =
            shortPausedEngine.isSurfaceTransitionInProgress() &&
            shortPausedWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;
        std::uint32_t firstPausedFramePhysicsEvents = 0U;
        int shortPausedFrames = 0;
        while (shortPausedEngine.isSurfaceTransitionInProgress() && shortPausedFrames < 20) {
            shortPausedEngine.pollCompletedReadbacks(shortPausedWorld, false);
            shortPausedEngine.preparePendingSurfaceTransition(shortPausedWorld);
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            shortPausedEngine.dispatchFrameSimulation(
                commandBuffer, shortPausedWorld, 0.0, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
            );
            const std::uint32_t framePhysicsEvents = shortPausedEngine.lastRecordedReplayPhysicsEventCount();
            if (firstPausedFramePhysicsEvents == 0U && framePhysicsEvents > 0U) {
                firstPausedFramePhysicsEvents = framePhysicsEvents;
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (fence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            }
            shortPausedEngine.trackSubmittedFence(fence, false, &shortPausedWorld);
            shortPausedFrames += 1;
        }
        const bool shortPausedCompleted =
            !shortPausedEngine.isSurfaceTransitionInProgress() &&
            shortPausedWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
        shortPausedEngine.shutdown();

        if (!stayedBudgetedAfterShortPausedPrepare ||
            firstPausedFramePhysicsEvents != 1U ||
            !shortPausedCompleted) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#130 F1 short paused landing): stayedBudgeted=%d firstPhysicsEvents=%u completed=%d frames=%d\n",
                stayedBudgetedAfterShortPausedPrepare ? 1 : 0,
                firstPausedFramePhysicsEvents,
                shortPausedCompleted ? 1 : 0,
                shortPausedFrames
            );
            return false;
        }

        // F2: Live 3-microstep frame sharing ONE commandBuffer must cap total replay work at 5 (never 15)
        // and report exact cumulative physics-event count as the submission's timing denominator.
        engine::world::SimulationWorldState multiMicroWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(multiMicroWorld, engine::camera::ViewMode::SurfaceVoxels);
        render::simulation::GpuSimulationEngine multiMicroEngine;
        if (!multiMicroEngine.initialize(graphicsDevice, multiMicroWorld)) {
            return false;
        }
        engine::world::switchActiveViewMode(multiMicroWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(multiMicroWorld, siteBDirection);
        multiMicroEngine.preparePendingSurfaceTransition(multiMicroWorld);

        {
            SDL_GPUCommandBuffer* batchCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepIndex = 0; stepIndex < 64; ++stepIndex) {
                const double stepDelta = engine::world::consumeFrameSimulationDeltaSeconds(multiMicroWorld, 0.016);
                multiMicroEngine.dispatchFrameSimulation(
                    batchCommandBuffer, multiMicroWorld, stepDelta, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
                );
            }
            SDL_SubmitGPUCommandBuffer(batchCommandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }

        engine::world::switchActiveViewMode(multiMicroWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(multiMicroWorld, siteADirection);
        multiMicroEngine.preparePendingSurfaceTransition(multiMicroWorld);

        // Run two consecutive 3-microstep frames on ONE commandBuffer each; every frame must cap total
        // replay work at 5 events (never 15) and bind the exact cumulative physics-event count to that
        // submission's GPU fence timing sample.
        const std::uint64_t samplesBeforeMultiMicro = multiMicroEngine.completedReplayTimingSampleCount();
        std::uint32_t multiMicroTotalEvents = 0U;
        std::uint32_t multiMicroPhysicsEvents = 0U;
        for (int multiFrame = 0; multiFrame < 2; ++multiFrame) {
            SDL_GPUCommandBuffer* multiCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int microStep = 0; microStep < 3; ++microStep) {
                multiMicroWorld.elapsedSimulationSeconds += 1.0 / 60.0;
                multiMicroWorld.completedSimulationSteps += 1ULL;
                multiMicroEngine.dispatchFrameSimulation(
                    multiCommandBuffer, multiMicroWorld, 1.0 / 60.0, {0.0f, 2.0f, 0.0f}, {0.0f, -0.5f, -0.866f}, false
                );
            }
            multiMicroTotalEvents = multiMicroEngine.lastRecordedReplayEventCount();
            multiMicroPhysicsEvents = multiMicroEngine.lastRecordedReplayPhysicsEventCount();
            SDL_GPUFence* multiFence = SDL_SubmitGPUCommandBufferAndAcquireFence(multiCommandBuffer);
            multiMicroEngine.trackSubmittedFence(multiFence, false, &multiMicroWorld);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            multiMicroEngine.pollCompletedReadbacks(multiMicroWorld, false);
            if (multiMicroTotalEvents != 5U || multiMicroPhysicsEvents != 5U) {
                multiMicroEngine.shutdown();
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#130 F2 3-microstep shared budget frame=%d): total=%u physics=%u\n",
                    multiFrame,
                    multiMicroTotalEvents,
                    multiMicroPhysicsEvents
                );
                return false;
            }
        }
        const std::uint64_t samplesAfterMultiMicro = multiMicroEngine.completedReplayTimingSampleCount();
        multiMicroEngine.shutdown();

        if (samplesAfterMultiMicro != samplesBeforeMultiMicro + 2ULL) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#130 F2 3-microstep timing samples): samples=%llu->%llu\n",
                static_cast<unsigned long long>(samplesBeforeMultiMicro),
                static_cast<unsigned long long>(samplesAfterMultiMicro)
            );
            return false;
        }
        std::printf(
            "[test-gpu] #130 shared frame budget: shortPaused(stayedBudgeted=1 firstPhysics=%u frames=%d) | live3Microsteps(total=%u/5 physics=%u/5 samples=%llu->%llu)\n",
            firstPausedFramePhysicsEvents,
            shortPausedFrames,
            multiMicroTotalEvents,
            multiMicroPhysicsEvents,
            static_cast<unsigned long long>(samplesBeforeMultiMicro),
            static_cast<unsigned long long>(samplesAfterMultiMicro)
        );
    }

    // Regression G (#130 review P3): Long replay history preparation must reject the synchronous
    // single-frame fast path in O(1) without scanning all remaining committedSimulationEvents.
    {
        constexpr std::uint64_t kLongHistoryEventCount = 8'000'000ULL;
        render::simulation::GpuSimulationResources emptyResources{};
        render::simulation::SurfaceRegionPersistenceState longHistoryPersistence{};
        render::simulation::appendCommittedSimulationEventRun(
            longHistoryPersistence.committedSimulationEvents,
            render::simulation::CommittedSimulationEvent{0.0, 1.0 / 60.0, false},
            kLongHistoryEventCount
        );
        engine::world::SimulationWorldState longHistoryWorld = engine::world::createInitialSimulationWorld(42ULL);
        longHistoryWorld.isSimulationPaused = true;

        double worstPrepareMilliseconds = 0.0;
        for (int trialIndex = 0; trialIndex < 5; ++trialIndex) {
            const auto prepareStart = std::chrono::steady_clock::now();
            render::simulation::queueOrCompleteSurfaceReplay(
                emptyResources,
                longHistoryPersistence,
                longHistoryWorld,
                longHistoryWorld.surfaceAnchor,
                0ULL,
                kLongHistoryEventCount,
                {},
                false
            );
            const double prepareMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - prepareStart).count();
            worstPrepareMilliseconds = std::max(worstPrepareMilliseconds, prepareMilliseconds);
        }
        const bool queuedBudgetedReplay =
            longHistoryPersistence.replayState.isActive &&
            longHistoryPersistence.replayState.replayEventCursor == 0ULL &&
            longHistoryWorld.pendingSurfaceTransition.isReplayInProgress &&
            longHistoryWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;
        if (!queuedBudgetedReplay || worstPrepareMilliseconds > 0.25) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#130 O(1) long-history replay prep): queued=%d worstMs=%.4f ms (events=%llu)\n",
                queuedBudgetedReplay ? 1 : 0,
                worstPrepareMilliseconds,
                static_cast<unsigned long long>(kLongHistoryEventCount)
            );
            return false;
        }
        std::printf(
            "[test-gpu] #130 O(1) long-history replay prep: events=%llu worst=%.4f ms\n",
            static_cast<unsigned long long>(kLongHistoryEventCount),
            worstPrepareMilliseconds
        );
    }

    if (!verifyBoundedReplayLedger137(graphicsDevice)) {
        return false;
    }

    std::printf(
        "[test-gpu] #74 budgeted replay timings: 320-step (tr=%.2f ms, max=%.2f ms, f=%d) | 1280-step (tr=%.2f ms, max=%.2f ms, f=%d) | 256-shift (tr=%.2f ms, prepMax=%.2f ms, gpuMax=%.2f ms, max=%.2f ms, f=%d) | 120-redirect (prepMax=%.2f ms, gpuMax=%.2f ms, totalMax=%.2f ms, f=%d, worstFrame=f%d[ev=%u enc=%.2f sub=%.2f wait=%.2f trk=%.2f])\n",
        transition320Ms, worstFrame320Ms, frames320,
        transition1280Ms, worstFrame1280Ms, frames1280,
        shift256TransitionMs, shift256WorstPrepMs, shift256WorstGpuStepMs, shift256WorstFrameMs, shift256Frames,
        redirect120WorstPrepMs, redirect120WorstGpuStepMs, redirect120WorstFrameMs, redirect120TotalFrames,
        redirect120WorstFrameIndex, redirect120WorstFrameEvents,
        redirect120WorstFrameEncodeMs, redirect120WorstFrameSubmitMs, redirect120WorstFrameWaitMs, redirect120WorstFrameTrackMs
    );
    if (transition320Ms > 80.0 || transition1280Ms > 80.0 ||
        worstFrame320Ms > 80.0 || worstFrame1280Ms > 80.0 ||
        shift256TransitionMs > 50.0 || shift256WorstFrameMs > 30.0 || shift256Frames < 30 ||
        redirect120WorstPrepMs > 30.0 || redirect120WorstGpuStepMs > 30.0 ||
        redirect120WorstFrameMs > 30.0 || redirect120TotalFrames < 170 ||
        frames320 < 10 || frames1280 < 40) {
        std::fprintf(stderr, "[test-gpu] FAILED (#74): budgeted replay exceeded frame-time bounds!\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test
