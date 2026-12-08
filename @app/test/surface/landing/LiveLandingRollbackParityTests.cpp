#include "surface/landing/LiveLandingRollbackParityTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceStep.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyLiveLandingRollbackParity(const render::device::GraphicsDevice& graphicsDevice) {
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
    return true;
}

} // namespace derivean::application::test::replay_contract
