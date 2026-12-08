// The landing and coupling fixture checks coordinate continuity and conserved quantities when the active surface frame changes (305 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "math/type/Vector3Double.hpp"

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
        while (detourEngine.isSurfaceTransitionInProgress() && guardFrames < 400) {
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

    // --- Regression 3 (#72 review): Polar nearby landing (89.95 deg N, non-parallel geographic bases) ---
    // Placing a 280 m marker in Domain 3 cell (300, 256) at A=(sin 0.05 deg, cos 0.05 deg, 0) and landing
    // nearby at B=(0, cos 0.05 deg, sin 0.05 deg) (~7.86 km across the pole) must keep the marker at its
    // exact world-space direction in B's parallel-transported frame (not rotated 14.23 km away).
    {
        constexpr double degToRad = 3.14159265358979323846 / 180.0;
        const double theta = 0.05 * degToRad;
        const derivean::simulation::math::Vector3Double dirA{std::sin(theta), std::cos(theta), 0.0};
        const derivean::simulation::math::Vector3Double dirB{0.0, std::cos(theta), std::sin(theta)};

        engine::world::SimulationWorldState polarWorld = engine::world::createInitialSimulationWorld(42ULL);
        polarWorld.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(polarWorld.planetGrid, dirA);
        polarWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(polarWorld, engine::camera::ViewMode::SurfaceVoxels);

        render::simulation::GpuSimulationEngine polarEngine;
        if (!polarEngine.initialize(graphicsDevice, polarWorld)) {
            return false;
        }

        // Plant a 280 m marker in uncovered Domain 3 cell (300, 256), center = (+2848 m east, +32 m north) in A.
        std::vector<engine::gpu::GpuSurfaceCellState> markedStates;
        if (!polarEngine.downloadActiveSurfaceStates(markedStates)) {
            polarEngine.shutdown();
            return false;
        }
        auto& markerCell = markedStates[flatSurfaceIndex(3U, 300U, 256U)];
        const float specificEnthalpy = markerCell.depthTemperatureProduct / std::max(markerCell.fluidDepthMeters, 1.0f);
        markerCell.fluidDepthMeters = 280.0f;
        markerCell.depthTemperatureProduct = 280.0f * specificEnthalpy;
        if (!polarEngine.uploadSurfaceStatesBlocking(markedStates)) {
            polarEngine.shutdown();
            return false;
        }

        // Compute the marker's true world-space direction on S^2 before moving to B.
        const auto markerWorldDirection =
            engine::voxel::convertLocalOffsetToPlanetDirection(polarWorld.surfaceAnchor, 2848.0, 32.0);

        auto probeDownAt = [&](float eastMeters, float northMeters) -> engine::gpu::GpuSurfaceProbeResult {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            polarEngine.dispatchFrameSimulation(
                cmd, polarWorld, 0.0,
                glm::vec3{eastMeters, 100.0f, -northMeters},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            polarEngine.trackSubmittedFence(fence, false);
            polarEngine.pollCompletedReadbacks(polarWorld, true);
            return polarEngine.latestProbeResult();
        };

        const auto probeBefore = probeDownAt(2848.0f, 32.0f);
        if (probeBefore.hitFoundFlag < 0.5f || std::abs(probeBefore.fluidDepthMeters - 280.0f) > 0.1f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#72 polar marker setup): before depth=%.3f m\n", probeBefore.fluidDepthMeters);
            polarEngine.shutdown();
            return false;
        }

        // Perform the 7.86 km nearby landing to B across the North Pole at dt = 0.
        engine::world::switchActiveViewMode(polarWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(polarWorld, dirB);
        polarEngine.preparePendingSurfaceTransition(polarWorld);

        // Project markerWorldDirection into B's authoritative anchor basis and probe directly down there.
        const double cosMarker = std::clamp(
            derivean::simulation::math::computeDotProduct(polarWorld.surfaceAnchor.anchorDirection, markerWorldDirection),
            -1.0,
            1.0
        );
        const double markerArcMeters = std::acos(cosMarker) * polarWorld.planetConfiguration.planetRadiusMeters;
        const auto markerTangent = derivean::simulation::math::subtractVectors(
            markerWorldDirection,
            derivean::simulation::math::scaleVector(polarWorld.surfaceAnchor.anchorDirection, cosMarker)
        );
        const auto markerUnitTangent = derivean::simulation::math::normalizeVector(markerTangent);
        const float expectedEastInB = static_cast<float>(
            derivean::simulation::math::computeDotProduct(markerUnitTangent, polarWorld.surfaceAnchor.eastAxis) * markerArcMeters
        );
        const float expectedNorthInB = static_cast<float>(
            derivean::simulation::math::computeDotProduct(markerUnitTangent, polarWorld.surfaceAnchor.northAxis) * markerArcMeters
        );

        const auto probeAfter = probeDownAt(expectedEastInB, expectedNorthInB);
        polarEngine.shutdown();
        if (probeAfter.hitFoundFlag < 0.5f || std::abs(probeAfter.fluidDepthMeters - 280.0f) > 0.1f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#72 polar basis): expected 280m marker at B=(%.2f m, %.2f m), probed depth=%.3f m\n",
                expectedEastInB,
                expectedNorthInB,
                probeAfter.fluidDepthMeters
            );
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
