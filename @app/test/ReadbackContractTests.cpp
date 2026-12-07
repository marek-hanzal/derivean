// Cohesive GPU planet readback contract suite: #75 async snapshot survival/reset fencing and #121 zero-step mechanical energy datum parity (648 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

namespace {

bool verifyMechanicalEnergyReadbackContract121(const render::device::GraphicsDevice& graphicsDevice) {
    // Case A: Flat resting ocean (no wave, no thermal anomaly, zero steps) -> 0 J before and after GPU readback.
    {
        engine::world::SimulationWorldState flatWorld = engine::world::createInitialSimulationWorld(42ULL);
        flatWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        flatWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        flatWorld.initialPlanetState = simulation::planet::initializePlanetState(
            flatWorld.planetGrid,
            flatWorld.planetConfiguration
        );
        flatWorld.currentPlanetState = flatWorld.initialPlanetState;
        flatWorld.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
            flatWorld.planetGrid,
            flatWorld.planetConfiguration,
            flatWorld.initialPlanetState
        );
        const auto beforeDiag = flatWorld.latestPlanetDiagnostics;

        render::simulation::GpuSimulationEngine flatEngine;
        if (!flatEngine.initialize(graphicsDevice, flatWorld)) {
            return false;
        }
        const bool firstSynced = flatEngine.syncCurrentPlanetStateBlocking(flatWorld);
        const auto afterDiag = flatWorld.latestPlanetDiagnostics;
        const std::vector<double> depthAfterFirstSync = flatWorld.currentPlanetState.fluidDepthMeters;
        const std::vector<double> bedrockAfterFirstSync = flatWorld.currentPlanetState.bedrockElevationMeters;
        const std::vector<double> momentumXAfterFirstSync = flatWorld.currentPlanetState.momentumComponentX;

        // Second readback without stepping must leave state and diagnostics bit-identical (readback is read-only).
        const bool secondSynced = firstSynced && flatEngine.syncCurrentPlanetStateBlocking(flatWorld);
        const auto afterSecondDiag = flatWorld.latestPlanetDiagnostics;
        flatEngine.shutdown();

        const bool readbackPreservedState =
            secondSynced &&
            afterSecondDiag.totalMechanicalEnergyJoules == afterDiag.totalMechanicalEnergyJoules &&
            flatWorld.currentPlanetState.fluidDepthMeters == depthAfterFirstSync &&
            flatWorld.currentPlanetState.bedrockElevationMeters == bedrockAfterFirstSync &&
            flatWorld.currentPlanetState.momentumComponentX == momentumXAfterFirstSync;
        const bool flatOceanMatches =
            firstSynced &&
            beforeDiag.completedStepCount == 0ULL &&
            afterDiag.completedStepCount == 0ULL &&
            beforeDiag.elapsedTimeSeconds == 0.0 &&
            afterDiag.elapsedTimeSeconds == 0.0 &&
            beforeDiag.totalMechanicalEnergyJoules == 0.0 &&
            afterDiag.totalMechanicalEnergyJoules == 0.0 &&
            afterDiag.maximumFlowSpeedMetersPerSecond == 0.0 &&
            std::abs(afterDiag.meanDepthMeters - beforeDiag.meanDepthMeters) <= 1.0e-6 &&
            readbackPreservedState;
        if (!flatOceanMatches) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#121 Case A flat ocean): before=%.6e J, after=%.6e J, second=%.6e J, maxFlow=%.4e, meanDepth=%.4f vs %.4f\n",
                beforeDiag.totalMechanicalEnergyJoules,
                afterDiag.totalMechanicalEnergyJoules,
                afterSecondDiag.totalMechanicalEnergyJoules,
                afterDiag.maximumFlowSpeedMetersPerSecond,
                afterDiag.meanDepthMeters,
                beforeDiag.meanDepthMeters
            );
            return false;
        }
        std::printf(
            "[test-gpu] #121 Case A (flat resting ocean, 0 steps): before=%.6e J, after=%.6e J\n",
            beforeDiag.totalMechanicalEnergyJoules,
            afterDiag.totalMechanicalEnergyJoules
        );
    }

    // Case B: Lake-at-rest over uneven bedrock (b + h == referenceDepth, u == 0, zero steps) -> 0 J before & after.
    {
        engine::world::SimulationWorldState lakeWorld = engine::world::createInitialSimulationWorld(42ULL);
        lakeWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        lakeWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        lakeWorld.initialPlanetState = simulation::planet::initializePlanetState(
            lakeWorld.planetGrid,
            lakeWorld.planetConfiguration
        );
        const std::uint32_t cellCount = lakeWorld.planetGrid.totalCellCount;
        for (std::uint32_t i = 0U; i < cellCount; ++i) {
            // Exact binary fractions keep b + (z_ref - b) == z_ref exact across float32 upload/readback.
            const double bedrockMeters = ((i % 3U) == 0U) ? 187.5 : (((i % 3U) == 1U) ? -125.0 : 62.5);
            const double depthMeters = lakeWorld.planetConfiguration.referenceFluidDepthMeters - bedrockMeters;
            const double specificEnthalpy =
                lakeWorld.initialPlanetState.depthTemperatureProduct[i] /
                std::max(lakeWorld.initialPlanetState.fluidDepthMeters[i], 1.0e-6);
            lakeWorld.initialPlanetState.bedrockElevationMeters[i] = bedrockMeters;
            lakeWorld.initialPlanetState.fluidDepthMeters[i] = depthMeters;
            lakeWorld.initialPlanetState.depthTemperatureProduct[i] = depthMeters * specificEnthalpy;
        }
        lakeWorld.currentPlanetState = lakeWorld.initialPlanetState;
        lakeWorld.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
            lakeWorld.planetGrid,
            lakeWorld.planetConfiguration,
            lakeWorld.initialPlanetState
        );
        const auto beforeDiag = lakeWorld.latestPlanetDiagnostics;

        render::simulation::GpuSimulationEngine lakeEngine;
        if (!lakeEngine.initialize(graphicsDevice, lakeWorld)) {
            return false;
        }
        const bool synced = lakeEngine.syncCurrentPlanetStateBlocking(lakeWorld);
        const auto afterDiag = lakeWorld.latestPlanetDiagnostics;
        lakeEngine.shutdown();

        if (!synced ||
            beforeDiag.totalMechanicalEnergyJoules != 0.0 ||
            afterDiag.totalMechanicalEnergyJoules != 0.0 ||
            std::abs(afterDiag.minimumBedrockElevationMeters - (-125.0)) > 1.0e-3 ||
            std::abs(afterDiag.maximumBedrockElevationMeters - 187.5) > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#121 Case B lake-at-rest uneven bedrock): before=%.6e J, after=%.6e J, bedrock=[%.2f, %.2f]\n",
                beforeDiag.totalMechanicalEnergyJoules,
                afterDiag.totalMechanicalEnergyJoules,
                afterDiag.minimumBedrockElevationMeters,
                afterDiag.maximumBedrockElevationMeters
            );
            return false;
        }
        std::printf(
            "[test-gpu] #121 Case B (lake-at-rest uneven bedrock, 0 steps): before=%.6e J, after=%.6e J\n",
            beforeDiag.totalMechanicalEnergyJoules,
            afterDiag.totalMechanicalEnergyJoules
        );
    }

    // Case C: Non-zero tangent velocity + uneven bedrock + non-zero surface anomaly (zero steps) ->
    // CPU init and GPU readback mechanical energy match within tight float32 readback tolerance.
    {
        engine::world::SimulationWorldState activeWorld = engine::world::createInitialSimulationWorld(42ULL);
        activeWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        activeWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        activeWorld.initialPlanetState = simulation::planet::initializePlanetState(
            activeWorld.planetGrid,
            activeWorld.planetConfiguration
        );
        const std::uint32_t cellCount = activeWorld.planetGrid.totalCellCount;
        const double referenceDepth = activeWorld.planetConfiguration.referenceFluidDepthMeters;
        for (std::uint32_t i = 0U; i < cellCount; ++i) {
            const auto& dir = activeWorld.planetGrid.cellDirections[i];
            const auto& east = activeWorld.planetGrid.cellEastTangents[i];
            const auto& north = activeWorld.planetGrid.cellNorthTangents[i];
            const double bedrockMeters = 320.0 * dir.coordinateZ - 180.0 * dir.coordinateX * dir.coordinateY;
            const double depthMeters = referenceDepth + 45.0 * dir.coordinateX - 0.5 * bedrockMeters;
            const double eastSpeed = 6.0 * (0.5 + 0.5 * dir.coordinateY);
            const double northSpeed = -4.0 * dir.coordinateX;
            const double specificEnthalpy =
                activeWorld.initialPlanetState.depthTemperatureProduct[i] /
                std::max(activeWorld.initialPlanetState.fluidDepthMeters[i], 1.0e-6);

            activeWorld.initialPlanetState.bedrockElevationMeters[i] = bedrockMeters;
            activeWorld.initialPlanetState.fluidDepthMeters[i] = depthMeters;
            activeWorld.initialPlanetState.depthTemperatureProduct[i] = depthMeters * specificEnthalpy;
            activeWorld.initialPlanetState.momentumComponentX[i] =
                depthMeters * (eastSpeed * east.coordinateX + northSpeed * north.coordinateX);
            activeWorld.initialPlanetState.momentumComponentY[i] =
                depthMeters * (eastSpeed * east.coordinateY + northSpeed * north.coordinateY);
            activeWorld.initialPlanetState.momentumComponentZ[i] =
                depthMeters * (eastSpeed * east.coordinateZ + northSpeed * north.coordinateZ);
        }
        activeWorld.currentPlanetState = activeWorld.initialPlanetState;
        activeWorld.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
            activeWorld.planetGrid,
            activeWorld.planetConfiguration,
            activeWorld.initialPlanetState
        );
        const auto beforeDiag = activeWorld.latestPlanetDiagnostics;

        render::simulation::GpuSimulationEngine activeEngine;
        if (!activeEngine.initialize(graphicsDevice, activeWorld)) {
            return false;
        }
        const bool firstSynced = activeEngine.syncCurrentPlanetStateBlocking(activeWorld);
        const auto afterDiag = activeWorld.latestPlanetDiagnostics;
        const std::vector<double> depthSnapshot = activeWorld.currentPlanetState.fluidDepthMeters;
        const std::vector<double> bedrockSnapshot = activeWorld.currentPlanetState.bedrockElevationMeters;
        const std::vector<double> momentumXSnapshot = activeWorld.currentPlanetState.momentumComponentX;
        const bool secondSynced = firstSynced && activeEngine.syncCurrentPlanetStateBlocking(activeWorld);
        const auto afterSecondDiag = activeWorld.latestPlanetDiagnostics;
        activeEngine.shutdown();

        const double relativeEnergyDifference =
            std::abs(afterDiag.totalMechanicalEnergyJoules - beforeDiag.totalMechanicalEnergyJoules) /
            std::max(beforeDiag.totalMechanicalEnergyJoules, 1.0);
        const bool readbackPreservedState =
            secondSynced &&
            afterSecondDiag.totalMechanicalEnergyJoules == afterDiag.totalMechanicalEnergyJoules &&
            activeWorld.currentPlanetState.fluidDepthMeters == depthSnapshot &&
            activeWorld.currentPlanetState.bedrockElevationMeters == bedrockSnapshot &&
            activeWorld.currentPlanetState.momentumComponentX == momentumXSnapshot;
        const bool activeCaseMatches =
            firstSynced &&
            beforeDiag.completedStepCount == 0ULL &&
            afterDiag.completedStepCount == 0ULL &&
            beforeDiag.totalMechanicalEnergyJoules > 1.0e20 &&
            relativeEnergyDifference < 1.0e-5 &&
            std::abs(afterDiag.maximumFlowSpeedMetersPerSecond - beforeDiag.maximumFlowSpeedMetersPerSecond) < 1.0e-4 &&
            std::abs(afterDiag.minimumBedrockElevationMeters - beforeDiag.minimumBedrockElevationMeters) < 1.0e-3 &&
            std::abs(afterDiag.maximumBedrockElevationMeters - beforeDiag.maximumBedrockElevationMeters) < 1.0e-3 &&
            readbackPreservedState;
        if (!activeCaseMatches) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#121 Case C active flow+bedrock): before=%.6e J, after=%.6e J, relDiff=%.3e, maxFlow=%.4f vs %.4f\n",
                beforeDiag.totalMechanicalEnergyJoules,
                afterDiag.totalMechanicalEnergyJoules,
                relativeEnergyDifference,
                afterDiag.maximumFlowSpeedMetersPerSecond,
                beforeDiag.maximumFlowSpeedMetersPerSecond
            );
            return false;
        }
        std::printf(
            "[test-gpu] #121 Case C (flow + uneven bedrock, 0 steps): before=%.6e J, after=%.6e J, relDiff=%.3e\n",
            beforeDiag.totalMechanicalEnergyJoules,
            afterDiag.totalMechanicalEnergyJoules,
            relativeEnergyDifference
        );
    }

    // Case D (#121 review): Shoreline equilibrium with dry uplands above z_ref = 2000 m (half the cells
    // dry bedrock at b = 3000 m, h = 0; remaining cells submerged at rest with b + h = z_ref, plus
    // exact shoreline cells at b = z_ref, h = 0) -> exact 0 J before AND after GPU readback.
    {
        engine::world::SimulationWorldState shorelineWorld = engine::world::createInitialSimulationWorld(42ULL);
        shorelineWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        shorelineWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        shorelineWorld.initialPlanetState = simulation::planet::initializePlanetState(
            shorelineWorld.planetGrid,
            shorelineWorld.planetConfiguration
        );
        const std::uint32_t cellCount = shorelineWorld.planetGrid.totalCellCount;
        const double referenceDatumMeters = shorelineWorld.planetConfiguration.referenceFluidDepthMeters;
        std::uint32_t initialDryCellCount = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            double bedrockMeters = 0.0;
            if ((cellIndex % 2U) == 0U) {
                bedrockMeters = 3000.0;
            } else if ((cellIndex % 101U) == 0U) {
                bedrockMeters = referenceDatumMeters;
            } else {
                bedrockMeters = ((cellIndex % 3U) == 0U) ? 187.5 : -125.0;
            }
            const double depthMeters = std::max(referenceDatumMeters - bedrockMeters, 0.0);
            if (depthMeters == 0.0) {
                initialDryCellCount += 1U;
            }
            const double specificEnthalpy =
                shorelineWorld.initialPlanetState.depthTemperatureProduct[cellIndex] /
                std::max(shorelineWorld.initialPlanetState.fluidDepthMeters[cellIndex], 1.0e-6);
            shorelineWorld.initialPlanetState.bedrockElevationMeters[cellIndex] = bedrockMeters;
            shorelineWorld.initialPlanetState.fluidDepthMeters[cellIndex] = depthMeters;
            shorelineWorld.initialPlanetState.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpy;
        }
        shorelineWorld.currentPlanetState = shorelineWorld.initialPlanetState;
        shorelineWorld.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
            shorelineWorld.planetGrid,
            shorelineWorld.planetConfiguration,
            shorelineWorld.initialPlanetState
        );
        const auto beforeDiagnostics = shorelineWorld.latestPlanetDiagnostics;

        render::simulation::GpuSimulationEngine shorelineEngine;
        if (!shorelineEngine.initialize(graphicsDevice, shorelineWorld)) {
            return false;
        }
        const bool firstSynced = shorelineEngine.syncCurrentPlanetStateBlocking(shorelineWorld);
        const auto afterDiagnostics = shorelineWorld.latestPlanetDiagnostics;
        const bool secondSynced = firstSynced && shorelineEngine.syncCurrentPlanetStateBlocking(shorelineWorld);
        const auto afterSecondDiagnostics = shorelineWorld.latestPlanetDiagnostics;
        shorelineEngine.shutdown();

        std::uint32_t readbackDryCellCount = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (shorelineWorld.currentPlanetState.fluidDepthMeters[cellIndex] == 0.0) {
                readbackDryCellCount += 1U;
            }
        }
        const bool shorelineMatches =
            firstSynced &&
            secondSynced &&
            initialDryCellCount > (cellCount / 2U) &&
            readbackDryCellCount == initialDryCellCount &&
            beforeDiagnostics.completedStepCount == 0ULL &&
            afterDiagnostics.completedStepCount == 0ULL &&
            beforeDiagnostics.elapsedTimeSeconds == 0.0 &&
            afterDiagnostics.elapsedTimeSeconds == 0.0 &&
            beforeDiagnostics.totalMechanicalEnergyJoules == 0.0 &&
            afterDiagnostics.totalMechanicalEnergyJoules == 0.0 &&
            afterSecondDiagnostics.totalMechanicalEnergyJoules == 0.0 &&
            afterDiagnostics.maximumFlowSpeedMetersPerSecond == 0.0 &&
            std::abs(afterDiagnostics.maximumBedrockElevationMeters - 3000.0) <= 1.0e-3;
        if (!shorelineMatches) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#121 Case D shoreline equilibrium): dry=%u/%u, before=%.6e J, after=%.6e J, second=%.6e J, maxFlow=%.4e\n",
                readbackDryCellCount,
                initialDryCellCount,
                beforeDiagnostics.totalMechanicalEnergyJoules,
                afterDiagnostics.totalMechanicalEnergyJoules,
                afterSecondDiagnostics.totalMechanicalEnergyJoules,
                afterDiagnostics.maximumFlowSpeedMetersPerSecond
            );
            return false;
        }
        std::printf(
            "[test-gpu] #121 Case D (shoreline equilibrium, %u dry upland cells, 0 steps): before=%.6e J, after=%.6e J\n",
            readbackDryCellCount,
            beforeDiagnostics.totalMechanicalEnergyJoules,
            afterDiagnostics.totalMechanicalEnergyJoules
        );
    }

    // Case E (#121 review): Perched wet upland fluid (b = 3000 m > z_ref = 2000 m, h = 62.5 m) combined with
    // dry uplands (h = 0) and resting submerged ocean (b = 0, h = z_ref) -> analytical upland APE matches
    // before AND after GPU readback without stepping.
    {
        engine::world::SimulationWorldState uplandWorld = engine::world::createInitialSimulationWorld(42ULL);
        uplandWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        uplandWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        uplandWorld.initialPlanetState = simulation::planet::initializePlanetState(
            uplandWorld.planetGrid,
            uplandWorld.planetConfiguration
        );
        const std::uint32_t cellCount = uplandWorld.planetGrid.totalCellCount;
        const double referenceDatumMeters = uplandWorld.planetConfiguration.referenceFluidDepthMeters;
        const double referenceDensity = simulation::material::getMaterialProperties(
            uplandWorld.initialPlanetState.primaryFluidMaterial
        ).referenceDensityKilogramsPerCubicMeter;
        const double surfaceGravity = uplandWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared;
        double expectedUplandPotentialEnergyJoules = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            double bedrockMeters = 0.0;
            double depthMeters = referenceDatumMeters;
            if ((cellIndex % 4U) == 0U) {
                bedrockMeters = 3000.0;
                depthMeters = 62.5;
                expectedUplandPotentialEnergyJoules +=
                    referenceDensity * surfaceGravity * uplandWorld.planetGrid.cellAreasSquareMeters[cellIndex] *
                    ((bedrockMeters - referenceDatumMeters) * depthMeters + 0.5 * depthMeters * depthMeters);
            } else if ((cellIndex % 4U) == 1U) {
                bedrockMeters = 3000.0;
                depthMeters = 0.0;
            }
            const double specificEnthalpy =
                uplandWorld.initialPlanetState.depthTemperatureProduct[cellIndex] /
                std::max(uplandWorld.initialPlanetState.fluidDepthMeters[cellIndex], 1.0e-6);
            uplandWorld.initialPlanetState.bedrockElevationMeters[cellIndex] = bedrockMeters;
            uplandWorld.initialPlanetState.fluidDepthMeters[cellIndex] = depthMeters;
            uplandWorld.initialPlanetState.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpy;
        }
        uplandWorld.currentPlanetState = uplandWorld.initialPlanetState;
        uplandWorld.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
            uplandWorld.planetGrid,
            uplandWorld.planetConfiguration,
            uplandWorld.initialPlanetState
        );
        const auto beforeDiagnostics = uplandWorld.latestPlanetDiagnostics;

        render::simulation::GpuSimulationEngine uplandEngine;
        if (!uplandEngine.initialize(graphicsDevice, uplandWorld)) {
            return false;
        }
        const bool synced = uplandEngine.syncCurrentPlanetStateBlocking(uplandWorld);
        const auto afterDiagnostics = uplandWorld.latestPlanetDiagnostics;
        uplandEngine.shutdown();

        const double analyticalRelativeError =
            std::abs(beforeDiagnostics.totalMechanicalEnergyJoules - expectedUplandPotentialEnergyJoules) /
            std::max(expectedUplandPotentialEnergyJoules, 1.0);
        const double readbackRelativeDifference =
            std::abs(afterDiagnostics.totalMechanicalEnergyJoules - beforeDiagnostics.totalMechanicalEnergyJoules) /
            std::max(beforeDiagnostics.totalMechanicalEnergyJoules, 1.0);
        if (!synced ||
            expectedUplandPotentialEnergyJoules <= 1.0e22 ||
            analyticalRelativeError >= 1.0e-12 ||
            readbackRelativeDifference >= 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#121 Case E perched wet upland): expected=%.6e J, before=%.6e J (err=%.3e), after=%.6e J (diff=%.3e)\n",
                expectedUplandPotentialEnergyJoules,
                beforeDiagnostics.totalMechanicalEnergyJoules,
                analyticalRelativeError,
                afterDiagnostics.totalMechanicalEnergyJoules,
                readbackRelativeDifference
            );
            return false;
        }
        std::printf(
            "[test-gpu] #121 Case E (perched wet upland + dry upland + resting basin, 0 steps): before=%.6e J, after=%.6e J, relDiff=%.3e\n",
            beforeDiagnostics.totalMechanicalEnergyJoules,
            afterDiagnostics.totalMechanicalEnergyJoules,
            readbackRelativeDifference
        );
    }

    return true;
}

} // namespace

bool verifyAsyncPlanetReadbackSurvival(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyMechanicalEnergyReadbackContract121(graphicsDevice)) {
        return false;
    }
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    auto submitDesktopFrame = [&](bool requestPlanetSnapshot, bool pollAfterSubmit, bool waitAfterSubmit) {
        simulationEngine.preparePendingSurfaceTransition(worldState);
        const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 0.016);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            stepSeconds,
            glm::vec3{0.0f, 2.0f, 0.0f},
            glm::vec3{0.0f, -0.5f, -0.866f},
            requestPlanetSnapshot
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence, requestPlanetSnapshot);
        if (pollAfterSubmit) {
            simulationEngine.pollCompletedReadbacks(worldState, waitAfterSubmit);
        }
    };

    // Frame 0 control: establish a valid CPU planet snapshot at 0.016 s (step 1).
    submitDesktopFrame(true, true, true);
    if (std::abs(worldState.lastSyncedPlanetTimeSeconds - 0.016) > 1.0e-6 ||
        worldState.currentPlanetState.completedStepCount != 1ULL) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#75 control): lastSynced=%.4f s, step=%llu\n",
            worldState.lastSyncedPlanetTimeSeconds,
            static_cast<unsigned long long>(worldState.currentPlanetState.completedStepCount)
        );
        simulationEngine.shutdown();
        return false;
    }
    const double controlRadiatedEnergy = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;

    // Frames 1..29: normal probe-only frames with non-blocking polls.
    for (int frameIndex = 1; frameIndex < 30; ++frameIndex) {
        submitDesktopFrame(false, true, false);
    }

    // Frame 30 (0.496 s, step 31): request planet snapshot, DO NOT block; immediately submit Frame 31
    // (0.512 s, step 32) probe-only BEFORE polling Frame 30 so the planet fence is guaranteed in-flight.
    submitDesktopFrame(true, false, false);
    const double expectedSnapshotTimeSeconds = worldState.elapsedSimulationSeconds; // 0.496 s
    const std::uint64_t expectedSnapshotStepCount = worldState.completedSimulationSteps; // 31

    submitDesktopFrame(false, true, true);

    const bool timeMatchesCapturedFrame =
        std::abs(worldState.lastSyncedPlanetTimeSeconds - expectedSnapshotTimeSeconds) < 1.0e-6 &&
        std::abs(worldState.currentPlanetState.elapsedTimeSeconds - expectedSnapshotTimeSeconds) < 1.0e-6 &&
        worldState.currentPlanetState.completedStepCount == expectedSnapshotStepCount &&
        worldState.latestPlanetDiagnostics.completedStepCount == expectedSnapshotStepCount;
    const bool stateAdvancedPastControl =
        worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules >= controlRadiatedEnergy &&
        worldState.latestPlanetDiagnostics.maximumFlowSpeedMetersPerSecond > 0.0;

    simulationEngine.shutdown();
    if (!timeMatchesCapturedFrame || !stateAdvancedPastControl) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#75): syncedTime=%.4f (expected %.4f), step=%llu (expected %llu), flow=%.4e\n",
            worldState.lastSyncedPlanetTimeSeconds,
            expectedSnapshotTimeSeconds,
            static_cast<unsigned long long>(worldState.currentPlanetState.completedStepCount),
            static_cast<unsigned long long>(expectedSnapshotStepCount),
            worldState.latestPlanetDiagnostics.maximumFlowSpeedMetersPerSecond
        );
        return false;
    }

    // Regression 2 (#75 review): landing-triggered blocking planet sync between async submit and poll must
    // retire the earlier pending async snapshot and NEVER roll CPU metadata backward to step 31 over step 32 bytes.
    engine::world::SimulationWorldState landingWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(landingWorld, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine landingEngine;
    if (!landingEngine.initialize(graphicsDevice, landingWorld)) {
        return false;
    }
    auto submitLandingFrame = [&](bool requestPlanetSnapshot, bool pollAfterSubmit, bool waitAfterSubmit) {
        landingEngine.preparePendingSurfaceTransition(landingWorld);
        const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(landingWorld, 0.016);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        landingEngine.dispatchFrameSimulation(
            commandBuffer,
            landingWorld,
            stepSeconds,
            glm::vec3{0.0f, 2.0f, 0.0f},
            glm::vec3{0.0f, -0.5f, -0.866f},
            requestPlanetSnapshot
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        landingEngine.trackSubmittedFence(fence, requestPlanetSnapshot);
        if (pollAfterSubmit) {
            landingEngine.pollCompletedReadbacks(landingWorld, waitAfterSubmit);
        }
    };

    submitLandingFrame(true, true, true);
    for (int frameIndex = 1; frameIndex < 30; ++frameIndex) {
        submitLandingFrame(false, true, false);
    }
    // Submit async planet copy at step 31 (0.496 s), then probe-only step 32 (0.512 s).
    submitLandingFrame(true, false, false);
    submitLandingFrame(false, false, false);
    const double step32TimeSeconds = landingWorld.elapsedSimulationSeconds;
    const std::uint64_t step32Count = landingWorld.completedSimulationSteps;

    // Pause, request unvisited antipodal landing, run desktop non-blocking poll then blocking transition sync.
    landingWorld.isSimulationPaused = true;
    const auto antipodeDirection = derivean::simulation::math::scaleVector(landingWorld.surfaceAnchor.anchorDirection, -1.0);
    engine::world::switchActiveViewMode(landingWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(landingWorld, antipodeDirection);
    landingEngine.pollCompletedReadbacks(landingWorld, false);
    landingEngine.preparePendingSurfaceTransition(landingWorld);
    const std::vector<double> momentumAfterBlockingSync = landingWorld.currentPlanetState.momentumComponentX;

    // Now run blocking poll: CPU snapshot must remain at step 32 (0.512 s), never rolled back to step 31 (0.496 s).
    landingEngine.pollCompletedReadbacks(landingWorld, true);
    const bool stayedAtStep32 =
        std::abs(landingWorld.lastSyncedPlanetTimeSeconds - step32TimeSeconds) < 1.0e-6 &&
        std::abs(landingWorld.currentPlanetState.elapsedTimeSeconds - step32TimeSeconds) < 1.0e-6 &&
        landingWorld.currentPlanetState.completedStepCount == step32Count &&
        landingWorld.latestPlanetDiagnostics.completedStepCount == step32Count &&
        landingWorld.currentPlanetState.momentumComponentX == momentumAfterBlockingSync;
    landingEngine.shutdown();
    if (!stayedAtStep32) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#75 landing-between-submit-and-poll): syncedTime=%.4f (expected %.4f), step=%llu (expected %llu)\n",
            landingWorld.lastSyncedPlanetTimeSeconds,
            step32TimeSeconds,
            static_cast<unsigned long long>(landingWorld.currentPlanetState.completedStepCount),
            static_cast<unsigned long long>(step32Count)
        );
        return false;
    }

    // Regression 3 (#75 review): completed-but-unpublished pre-reset +10y snapshot must be discarded
    // when R triggers resetSimulationWorld before pollCompletedReadbacks, leaving BOTH planet and surface hot.
    {
        engine::world::SimulationWorldState resetWorld = engine::world::createInitialSimulationWorld(42ULL);
        engine::world::switchActiveViewMode(resetWorld, engine::camera::ViewMode::SurfaceVoxels);
        render::simulation::GpuSimulationEngine resetEngine;
        if (!resetEngine.initialize(graphicsDevice, resetWorld)) {
            return false;
        }
        const double initialMeanTemp = resetWorld.latestPlanetDiagnostics.meanTemperatureKelvin;

        // Pause, queue +10y jump, submit & track forced planet copy, wait for GPU idle WITHOUT polling yet.
        resetWorld.isSimulationPaused = true;
        resetWorld.pendingRadiativeTimeJumpSeconds = 10.0 * 365.25 * 86400.0;
        {
            SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            resetEngine.dispatchFrameSimulation(
                jumpCommandBuffer, resetWorld, 0.0,
                glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false
            );
            SDL_GPUFence* jumpFence = SDL_SubmitGPUCommandBufferAndAcquireFence(jumpCommandBuffer);
            resetEngine.trackSubmittedFence(jumpFence, true);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }

        // Next frame desktop order: 'R' runs resetSimulationWorld BEFORE pollCompletedReadbacks and reset dispatch.
        engine::world::resetSimulationWorld(resetWorld);
        resetEngine.pollCompletedReadbacks(resetWorld, false);
        const bool pollPreservedResetWorld =
            std::abs(resetWorld.latestPlanetDiagnostics.meanTemperatureKelvin - initialMeanTemp) < 0.1 &&
            resetWorld.currentPlanetState.elapsedTimeSeconds == 0.0 &&
            resetWorld.currentPlanetState.completedStepCount == 0ULL;

        {
            SDL_GPUCommandBuffer* resetCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            resetEngine.dispatchFrameSimulation(
                resetCommandBuffer, resetWorld, 0.0,
                glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false
            );
            SDL_GPUFence* resetFence = SDL_SubmitGPUCommandBufferAndAcquireFence(resetCommandBuffer);
            resetEngine.trackSubmittedFence(resetFence, false);
            resetEngine.pollCompletedReadbacks(resetWorld, true);
        }

        std::vector<engine::gpu::GpuSurfaceCellState> resetSurfaceStates;
        const bool syncedAfterReset =
            resetEngine.syncCurrentPlanetStateBlocking(resetWorld) &&
            resetEngine.downloadActiveSurfaceStates(resetSurfaceStates);
        resetEngine.shutdown();
        if (!syncedAfterReset) {
            return false;
        }

        std::uint32_t frozenSurfaceCount = 0U;
        for (const auto& cell : resetSurfaceStates) {
            if (cell.solidFraction >= 0.60f || cell.temperatureKelvin < 1500.0f) {
                frozenSurfaceCount += 1U;
            }
        }
        if (!pollPreservedResetWorld ||
            std::abs(resetWorld.latestPlanetDiagnostics.meanTemperatureKelvin - initialMeanTemp) > 0.1 ||
            frozenSurfaceCount > 0U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#75 pre-reset readback leak): pollPreserved=%s planetMeanT=%.2f K (expected %.2f K) frozenSurfaceCells=%u\n",
                pollPreservedResetWorld ? "true" : "false",
                resetWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
                initialMeanTemp,
                frozenSurfaceCount
            );
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
