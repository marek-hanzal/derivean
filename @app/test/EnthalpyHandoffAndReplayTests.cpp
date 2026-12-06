#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

bool verifyEnthalpyHandoffAcrossPhaseBoundaries78(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    engine::threading::NativeThreadPool performancePool(engine::threading::ThreadQualityOfService::PerformanceCore);

    auto checkDomainEnthalpyMatchesAnchor = [&](
        const char* label,
        const sphere::VoronoiSphereGrid& grid,
        const planet::PlanetConfiguration& config,
        const planet::PlanetState& state,
        const math::Vector3Double& unitDirection,
        double expectedSolidFractionOrNegative
    ) -> bool {
        const auto location = sphere::locateDelaunayBarycentric(grid, unitDirection);
        double baryDepth = 0.0;
        double baryDepthEnthalpy = 0.0;
        for (int corner = 0; corner < 3; ++corner) {
            const std::uint32_t cell = location.vertexCellIndices[corner];
            const double weight = location.barycentricWeights[corner];
            baryDepth += weight * state.fluidDepthMeters[cell];
            baryDepthEnthalpy += weight * state.depthTemperatureProduct[cell];
        }
        const double expectedAnchorEnthalpy = baryDepthEnthalpy / std::max(baryDepth, 1.0e-6);

        const auto anchor = engine::voxel::buildSurfaceAnchorAtDirection(grid, unitDirection);
        const auto domains = engine::gpu::buildGpuInitialSurfaceDomains(
            grid, config, state, anchor, state.elapsedTimeSeconds, performancePool
        );

        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const std::size_t domainStart = static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
            double depthSum = 0.0;
            double enthalpySum = 0.0;
            double solidDepthSum = 0.0;
            for (std::size_t offset = 0U; offset < engine::gpu::gpuSurfaceCellsPerDomain; ++offset) {
                const auto& cell = domains[domainStart + offset];
                const double depth = static_cast<double>(cell.fluidDepthMeters);
                depthSum += depth;
                enthalpySum += static_cast<double>(cell.depthTemperatureProduct);
                solidDepthSum += depth * static_cast<double>(cell.solidFraction);
            }
            const double domainMeanEnthalpy = enthalpySum / std::max(depthSum, 1.0e-9);
            const double domainMeanSolid = solidDepthSum / std::max(depthSum, 1.0e-9);
            if (std::abs(domainMeanEnthalpy - expectedAnchorEnthalpy) > 5.0e-3 ||
                (expectedSolidFractionOrNegative >= 0.0 &&
                 std::abs(domainMeanSolid - expectedSolidFractionOrNegative) > 1.0e-3)) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#78 %s domain %u): meanTheta=%.6f (expected %.6f) meanSolid=%.5f (expected %.5f)\n",
                    label, domainIndex, domainMeanEnthalpy, expectedAnchorEnthalpy,
                    domainMeanSolid, expectedSolidFractionOrNegative
                );
                return false;
            }
        }
        return true;
    };

    // 1. Peridotite straddling liquidus after 25-day jump (exact #78 reproduction direction).
    {
        planet::PlanetConfiguration config{};
        config.randomSeed = 42ULL;
        config.targetCellSpacingKilometers = 440.0;
        config.lloydRelaxationIterations = 16U;
        config.referenceFluidDepthMeters = 2000.0;
        const auto grid = sphere::buildVoronoiSphereGrid(
            config.targetCellSpacingKilometers, config.planetRadiusMeters, config.lloydRelaxationIterations
        );
        auto state = planet::initializePlanetState(grid, config);
        planet::advancePlanetRadiativeJump(grid, config, state, 25.0 * 86400.0);

        const math::Vector3Double liquidusStraddleDir =
            math::normalizeVector(math::Vector3Double{0.939567207043, -0.178218272954, -0.292321245611});
        if (!checkDomainEnthalpyMatchesAnchor("peridotite-liquidus", grid, config, state, liquidusStraddleDir, -1.0)) {
            return false;
        }
    }

    // 2. Isothermal Water freezing plateau at 273.15 K across multiple distinct melt fractions (0.25, 0.50, 0.75).
    {
        planet::PlanetConfiguration waterConfig{};
        waterConfig.randomSeed = 42ULL;
        waterConfig.targetCellSpacingKilometers = 440.0;
        waterConfig.lloydRelaxationIterations = 16U;
        waterConfig.referenceFluidDepthMeters = 2000.0;
        waterConfig.primaryFluidMaterial = material::MaterialIdentifier::Water;
        waterConfig.initialMeanTemperatureKelvin = 280.0;
        waterConfig.initialTemperatureAnomalyKelvin = 0.0;
        waterConfig.initialWaveAmplitudeMeters = 0.0;
        const auto grid = sphere::buildVoronoiSphereGrid(
            waterConfig.targetCellSpacingKilometers, waterConfig.planetRadiusMeters, waterConfig.lloydRelaxationIterations
        );

        const double testJumpDays[3] = {8600.0, 14966.05754, 21300.0};
        for (double jumpDays : testJumpDays) {
            auto state = planet::initializePlanetState(grid, waterConfig);
            planet::advancePlanetRadiativeJump(grid, waterConfig, state, jumpDays * 86400.0);
            const double expectedSolid = state.solidFraction[0U];
            const math::Vector3Double probeDir = math::normalizeVector(math::Vector3Double{0.5, 0.5, 0.70710678});
            if (!checkDomainEnthalpyMatchesAnchor("water-isothermal-plateau", grid, waterConfig, state, probeDir, expectedSolid)) {
                return false;
            }
        }
    }

    // 3. GPU fresh landing + 100 m shift fallback on half-frozen isothermal Water preserves latent enthalpy.
    {
        engine::world::SimulationWorldState waterWorld = engine::world::createInitialSimulationWorld(42ULL);
        waterWorld.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        waterWorld.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
        waterWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        waterWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        waterWorld.initialPlanetState = planet::initializePlanetState(waterWorld.planetGrid, waterWorld.planetConfiguration);
        planet::advancePlanetRadiativeJump(
            waterWorld.planetGrid, waterWorld.planetConfiguration, waterWorld.initialPlanetState, 14966.05754 * 86400.0
        );
        waterWorld.currentPlanetState = waterWorld.initialPlanetState;
        const double expectedTheta =
            waterWorld.currentPlanetState.depthTemperatureProduct[0U] / waterWorld.currentPlanetState.fluidDepthMeters[0U];
        const double expectedSolid = waterWorld.currentPlanetState.solidFraction[0U];

        render::simulation::GpuSimulationEngine waterEngine;
        if (!waterEngine.initialize(graphicsDevice, waterWorld)) {
            return false;
        }
        waterWorld.isSimulationPaused = true;
        const auto shiftedAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            waterWorld.planetGrid, waterWorld.surfaceAnchor, 128.0, 0.0
        );
        engine::world::switchActiveViewMode(waterWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(waterWorld, shiftedAnchor.anchorDirection);
        waterEngine.preparePendingSurfaceTransition(waterWorld);

        std::vector<engine::gpu::GpuSurfaceCellState> shiftedStates;
        const bool downloaded = waterEngine.downloadActiveSurfaceStates(shiftedStates);
        waterEngine.shutdown();
        if (!downloaded) {
            return false;
        }
        // Inspect the newly exposed east edge of Domain 3 (east == 511) populated from planetFallbackState.
        const auto& exposedEdgeCell = shiftedStates[flatSurfaceIndex(3U, 511U, 256U)];
        const double edgeTheta =
            static_cast<double>(exposedEdgeCell.depthTemperatureProduct) / std::max(static_cast<double>(exposedEdgeCell.fluidDepthMeters), 1.0e-3);
        if (std::abs(edgeTheta - expectedTheta) > 0.05 ||
            std::abs(static_cast<double>(exposedEdgeCell.solidFraction) - expectedSolid) > 0.01) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#78 GPU shift fallback): edgeTheta=%.4f (expected %.4f) edgeSolid=%.4f (expected %.4f)\n",
                edgeTheta, expectedTheta, exposedEdgeCell.solidFraction, expectedSolid
            );
            return false;
        }
    }

    return true;
}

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

        // Batch-advance the detour away from A for detourSteps x 16 ms without per-step CPU sync overhead.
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

        // Time the synchronous return call preparePendingSurfaceTransition (the #74 hotspot).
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

        // Keep running normal frames until catch-up finishes and measure worst individual frame time.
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

    std::printf(
        "[test-gpu] #74 budgeted replay timings: 320-step (transition=%.2f ms, worstFrame=%.2f ms, frames=%d) | 1280-step (transition=%.2f ms, worstFrame=%.2f ms, frames=%d)\n",
        transition320Ms, worstFrame320Ms, frames320,
        transition1280Ms, worstFrame1280Ms, frames1280
    );
    // Both 320-step and 1280-step returns stay O(1) bounded (vs 266 ms / 819 ms synchronous stalls before).
    if (transition320Ms > 80.0 || transition1280Ms > 80.0 ||
        worstFrame320Ms > 80.0 || worstFrame1280Ms > 80.0 ||
        frames320 < 10 || frames1280 < 40) {
        std::fprintf(stderr, "[test-gpu] FAILED (#74): budgeted replay exceeded frame-time bounds!\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test
