#include "surface/persistence/PostStepFlightReplayTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::persistence {

bool verifyPostStepFlightReplay(const render::device::GraphicsDevice& graphicsDevice) {
    // Part 1c (#107 P2 review repro): Run 1 production Metal live step (1/60 s, completedStepCount == 1)
    // after landing on seed 42, THEN pause and fly straight East at 25 km/s (60 Hz) for 120 and 240 frames.
    // Compaction MUST still trigger across the same-eventIndex suffix (tailEventIndex > creationEventIndex),
    // keeping retained shift-history bytes < 64 KiB at both 120f and 240f with bit-exact evicted replay!
    engine::world::SimulationWorldState flyWorld = engine::world::createInitialSimulationWorld(42ULL);
    flyWorld.isSimulationPaused = false;
    engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::SurfaceVoxels);
    flyWorld.cameraState.isWalkModeEnabled = false;
    flyWorld.cameraState.surfacePositionMeters.y = 5000.0f;

    render::simulation::GpuSimulationEngine flyEngine;
    if (!flyEngine.initialize(graphicsDevice, flyWorld)) {
        flyEngine.shutdown();
        return false;
    }

    // Execute exactly 1 production Metal live step (1/60 s) before pausing.
    stepEngineDesktopOrder(graphicsDevice, flyEngine, flyWorld, 1.0 / 60.0);
    if (flyWorld.completedSimulationSteps != 1ULL) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 post-step Fly): expected completedSimulationSteps==1, got %llu\n",
            static_cast<unsigned long long>(flyWorld.completedSimulationSteps)
        );
        flyEngine.shutdown();
        return false;
    }
    flyWorld.isSimulationPaused = true;

    const float stepMetersPerFrame = 25000.0f / 60.0f; // 25 km/s @ 60 Hz = 416.67 m/frame
    std::size_t bytesAfter120 = 0U;
    std::size_t shiftsAfter120 = 0U;
    for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
        engine::world::moveSurfaceCameraAndReanchor(
            flyWorld, stepMetersPerFrame, 0.0f, 0.0f
        );
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        flyEngine.dispatchFrameSimulation(
            commandBuffer, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        flyEngine.trackSubmittedFence(fence, false, &flyWorld);
        if (fence == nullptr) {
            return false;
        }
        if (frameIndex == 119) {
            bytesAfter120 = flyEngine.retainedShiftHistoryBytes();
            shiftsAfter120 = flyEngine.activeRegionShiftCount();
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const std::size_t bytesAfter240 = flyEngine.retainedShiftHistoryBytes();
    const std::size_t shiftsAfter240 = flyEngine.activeRegionShiftCount();
    const auto flownEndpointDirection = flyWorld.surfaceAnchor.anchorDirection;
    std::vector<engine::gpu::GpuSurfaceCellState> expectedFlownStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> expectedFlownLedger{};
    if (!flyEngine.downloadActiveSurfaceStates(expectedFlownStates) ||
        !flyEngine.downloadSurfaceBoundaryLedger(expectedFlownLedger)) {
        flyEngine.shutdown();
        return false;
    }

    // Evict flown site from the 4-slot RAM LRU cache by visiting 5 distant antipodal sites.
    const derivean::simulation::math::Vector3Double distantSites[5] = {
        derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
    };
    for (const auto& siteDir : distantSites) {
        engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(flyWorld, siteDir);
        flyEngine.preparePendingSurfaceTransition(flyWorld);
    }

    // Return to evicted flown endpoint and drain budgeted replay to completion.
    engine::world::switchActiveViewMode(flyWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(flyWorld, flownEndpointDirection);
    flyEngine.preparePendingSurfaceTransition(flyWorld);
    int replaySafetyFrames = 0;
    while (flyEngine.isSurfaceTransitionInProgress() && replaySafetyFrames < 100) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        flyEngine.dispatchFrameSimulation(
            cmd, flyWorld, 0.0, flyWorld.cameraState.surfacePositionMeters, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        flyEngine.trackSubmittedFence(fence, false);
        replaySafetyFrames += 1;
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    std::vector<engine::gpu::GpuSurfaceCellState> replayedFlownStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> replayedFlownLedger{};
    const bool downloadedReplayed =
        flyEngine.downloadActiveSurfaceStates(replayedFlownStates) &&
        flyEngine.downloadSurfaceBoundaryLedger(replayedFlownLedger);
    const bool stillInProgress = flyEngine.isSurfaceTransitionInProgress();
    flyEngine.shutdown();

    const bool replayExactMatch =
        downloadedReplayed &&
        !stillInProgress &&
        replayedFlownStates.size() == expectedFlownStates.size() &&
        std::memcmp(
            expectedFlownStates.data(),
            replayedFlownStates.data(),
            expectedFlownStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;
    const bool ledgerExactMatch =
        downloadedReplayed &&
        std::memcmp(
            expectedFlownLedger.data(),
            replayedFlownLedger.data(),
            expectedFlownLedger.size() * sizeof(render::simulation::SurfaceDomainLedgerEntry)
        ) == 0;
    if (flyWorld.currentPlanetState.completedStepCount != 1ULL ||
        bytesAfter120 >= 65536U ||
        bytesAfter240 >= 65536U ||
        shiftsAfter120 >= 120U ||
        shiftsAfter240 >= 120U ||
        !replayExactMatch ||
        !ledgerExactMatch) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 post-step 25 km/s Fly history bound/replay): planetSteps=%llu 120f=(%zu B, %zu shifts) 240f=(%zu B, %zu shifts) exactReplay=%d exactLedger=%d (D3 events %.0f vs %.0f, H %.6e vs %.6e, rad %.3f vs %.3f)\n",
            static_cast<unsigned long long>(flyWorld.currentPlanetState.completedStepCount),
            bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
            replayExactMatch ? 1 : 0, ledgerExactMatch ? 1 : 0,
            replayedFlownLedger[3].accountingEventCount, expectedFlownLedger[3].accountingEventCount,
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(expectedFlownLedger[3]),
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
            readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(expectedFlownLedger[3])
        );
        return false;
    }
    std::printf(
        "[test-gpu] #107 post-step (1 step -> pause) 25 km/s Fly history bound & evicted replay: 120f=(%zu B, %zu shifts) | 240f=(%zu B, %zu shifts) | evictedReplayBitExact=1 | ledgerBitExact=1 (D3 events=%.0f, H=%.6e, rad=%.3f)\n",
        bytesAfter120, shiftsAfter120, bytesAfter240, shiftsAfter240,
        replayedFlownLedger[3].accountingEventCount,
        readSurfaceBoundaryEnthalpyKelvinCubicMeters(replayedFlownLedger[3]),
        readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(replayedFlownLedger[3])
    );
    return true;
}

} // namespace derivean::application::test::surface::persistence
