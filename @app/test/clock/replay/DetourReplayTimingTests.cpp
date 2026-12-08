#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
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

bool verifyDetourReplayTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayDetourTiming& shortDetour, ReplayDetourTiming& longDetour) {
    auto runDetourTimingScenario = [&](int detourSteps, ReplayDetourTiming& timing) -> bool {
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
        timing.transitionMilliseconds = std::chrono::duration<double, std::milli>(transitionEnd - transitionStart).count();

        if (!detourEngine.isSurfaceTransitionInProgress() ||
            detourWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            std::fprintf(stderr, "[test-gpu] FAILED (#74 %d steps): expected budgeted multi-frame replay!\n", detourSteps);
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }

        timing.worstFrameMilliseconds = 0.0;
        timing.frameCount = 0;
        while (detourEngine.isSurfaceTransitionInProgress() && timing.frameCount < 400) {
            const auto frameStart = std::chrono::steady_clock::now();
            stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
            const auto frameEnd = std::chrono::steady_clock::now();
            const double frameMs = std::chrono::duration<double, std::milli>(frameEnd - frameStart).count();
            timing.worstFrameMilliseconds = std::max(timing.worstFrameMilliseconds, frameMs);
            stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
            timing.frameCount += 1;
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
    if (!runDetourTimingScenario(320, shortDetour) || !runDetourTimingScenario(1280, longDetour)) {
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
