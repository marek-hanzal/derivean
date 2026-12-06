#include "GpuContractTestHelpers.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

// Regressions from #72 independent review:
// 1. Redirecting an in-progress replay to a nearby unvisited site (80 m east) while paused must finish
//    catching up the departing site to the target epoch before shifting and publishing SurfaceVoxels.
// 2. Two-way AMR coupling + reflux after a shifted landing (with 16 m Domain 3 remainder) must conserve
//    exact shifted non-overlapping composite volume and total enthalpy to < 1e-6.
bool verifyRedirectedReplayAndShiftedCouplingBudget72(const render::device::GraphicsDevice& graphicsDevice) {
    // --- Regression 1: Redirecting mid-replay to unvisited 80 m east while paused ---
    {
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
        const auto east80Anchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            detourWorld.planetGrid, detourWorld.surfaceAnchor, 80.0, 0.0
        );

        for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
            stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
            stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
        }

        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(detourWorld, siteBDirection);
        for (int stepIndex = 0; stepIndex < 320; ++stepIndex) {
            stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
            stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
        }

        // Start returning to A, pause both worlds, let 1 replay frame run on detour while globe stays active.
        engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(detourWorld, siteADirection);
        referenceWorld.isSimulationPaused = true;
        detourWorld.isSimulationPaused = true;
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
        if (!detourEngine.isSurfaceTransitionInProgress() ||
            detourWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            std::fprintf(stderr, "[test-gpu] FAILED (#72 redirect setup): expected active replay after 1 frame!\n");
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }

        // Redirect mid-replay to unvisited 80 m east of A; execute identical 80 m landing on paused reference.
        engine::world::landAtPlanetDirection(detourWorld, east80Anchor.anchorDirection);
        engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(referenceWorld, east80Anchor.anchorDirection);
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);

        // First frame after redirect must keep detour in OrbitalGlobe (still catching up, NOT publishing old lava).
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
        if (!detourEngine.isSurfaceTransitionInProgress() ||
            detourWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            std::fprintf(stderr, "[test-gpu] FAILED (#72 redirect): published partially replayed surface prematurely!\n");
            referenceEngine.shutdown();
            detourEngine.shutdown();
            return false;
        }

        int guardFrames = 0;
        while (detourEngine.isSurfaceTransitionInProgress() && guardFrames < 64) {
            stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
            guardFrames += 1;
        }

        std::vector<engine::gpu::GpuSurfaceCellState> referenceStates;
        std::vector<engine::gpu::GpuSurfaceCellState> redirectedStates;
        const bool downloaded =
            referenceEngine.downloadActiveSurfaceStates(referenceStates) &&
            detourEngine.downloadActiveSurfaceStates(redirectedStates);
        referenceEngine.shutdown();
        detourEngine.shutdown();
        if (!downloaded ||
            detourWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
            std::memcmp(
                referenceStates.data(),
                redirectedStates.data(),
                referenceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) != 0) {
            double maxDepthDiff = 0.0;
            double maxTempDiff = 0.0;
            for (std::size_t idx = 0U; idx < std::min(referenceStates.size(), redirectedStates.size()); ++idx) {
                maxDepthDiff = std::max(
                    maxDepthDiff,
                    std::abs(static_cast<double>(referenceStates[idx].fluidDepthMeters) -
                             static_cast<double>(redirectedStates[idx].fluidDepthMeters))
                );
                maxTempDiff = std::max(
                    maxTempDiff,
                    std::abs(static_cast<double>(referenceStates[idx].temperatureKelvin) -
                             static_cast<double>(redirectedStates[idx].temperatureKelvin))
                );
            }
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#72 redirect): redirected 80m surface diverged (maxDepthDiff=%.6f m, maxTempDiff=%.3f K)\n",
                maxDepthDiff,
                maxTempDiff
            );
            return false;
        }
    }

    // --- Regression 2: Shifted-domain single-coupling composite conservation (16 m Domain 3 remainder) ---
    {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world)) {
            return false;
        }

        for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
            stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
        }
        world.isSimulationPaused = true;
        const auto east80Anchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            world.planetGrid, world.surfaceAnchor, 80.0, 0.0
        );
        engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(world, east80Anchor.anchorDirection);
        engine.preparePendingSurfaceTransition(world);

        const glm::vec4 remEast = engine.domainShiftRemainderEastMeters();
        const glm::vec4 remNorth = engine.domainShiftRemainderNorthMeters();
        if (std::abs(remEast.w - 16.0f) > 0.5f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#72 shifted coupling): expected ~16m Domain 3 remainder, got %.3f m\n", remEast.w);
            engine.shutdown();
            return false;
        }

        std::vector<engine::gpu::GpuSurfaceCellState> beforeCoupling;
        if (!engine.downloadActiveSurfaceStates(beforeCoupling)) {
            engine.shutdown();
            return false;
        }
        const CompositePhysicalBudget budgetBefore =
            integrateCompositeNonOverlappingBudget(beforeCoupling, remEast, remNorth);

        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchTwoWaySurfaceCoupling(commandBuffer);
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> afterCoupling;
        if (!engine.downloadActiveSurfaceStates(afterCoupling)) {
            engine.shutdown();
            return false;
        }
        const CompositePhysicalBudget budgetAfter =
            integrateCompositeNonOverlappingBudget(afterCoupling, remEast, remNorth);
        engine.shutdown();

        const double deltaVolume = budgetAfter.volumeCubicMeters - budgetBefore.volumeCubicMeters;
        const double deltaEnthalpy = budgetAfter.enthalpyKelvinCubicMeters - budgetBefore.enthalpyKelvinCubicMeters;
        const double relVolume = std::abs(deltaVolume) / std::max(budgetBefore.volumeCubicMeters, 1.0);
        const double relEnthalpy = std::abs(deltaEnthalpy) / std::max(budgetBefore.enthalpyKelvinCubicMeters, 1.0);
        if (relVolume > 1.0e-6 || relEnthalpy > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#72 shifted coupling): composite dV=%+.4f m^3 (rel=%.3e) dH=%+.4e K*m^3 (rel=%.3e)\n",
                deltaVolume,
                relVolume,
                deltaEnthalpy,
                relEnthalpy
            );
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
