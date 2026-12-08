// Cohesive GPU planet readback and reset contract suite: #75 async snapshot survival/reset fencing, #121 zero-step mechanical energy datum parity, #134 atomic GPU reset upload/submission rollback (including Reset + live 1x/3x microsteps), and #142 atomic async & blocking planet+mantle readback fault injection (2702 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "PlanetDepthDiagnosticTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include "planet/fn/TransferPlanetSnapshot.hpp"
#include "planet/fn/ApplyPlanetSnapshot.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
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
            afterDiag.courantFriedrichsLewyNumber == 0.0 &&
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

struct CompleteGpuResetStateSnapshot {
    std::vector<engine::gpu::GpuPlanetCellState> planetCellStates;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> planetMantleLayerStates;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCellStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> surfaceBoundaryLedger{};
    render::simulation::SurfaceAnchorInteriorColumn anchorInteriorColumn{};
};

enum class ResetFaultInjectionKind : std::uint8_t {
    PlanetCellsUploadFailure = 0U,
    MantleLayersUploadFailure = 1U,
    AnchorInteriorUploadFailure = 2U,
    SurfaceBoundaryLedgerUploadFailure = 3U,
    SurfaceSpatialPatchUploadFailure = 4U,
    CommandBufferCancelledBeforeSubmit = 5U,
    ExecutedCommandBufferNullFence = 6U,
};

enum class ResetSubmissionOutcome : std::uint8_t {
    NormalSubmit = 0U,
    CancelBeforeSubmit = 1U,
    ExecuteGpuThenReportNullFence = 2U,
};

const char* resetFaultInjectionLabel(ResetFaultInjectionKind faultKind) noexcept {
    switch (faultKind) {
    case ResetFaultInjectionKind::PlanetCellsUploadFailure:
        return "planet-cells-upload";
    case ResetFaultInjectionKind::MantleLayersUploadFailure:
        return "mantle-layers-upload";
    case ResetFaultInjectionKind::AnchorInteriorUploadFailure:
        return "anchor-interior-upload";
    case ResetFaultInjectionKind::SurfaceBoundaryLedgerUploadFailure:
        return "surface-boundary-ledger-upload";
    case ResetFaultInjectionKind::SurfaceSpatialPatchUploadFailure:
        return "surface-spatial-patch-upload";
    case ResetFaultInjectionKind::CommandBufferCancelledBeforeSubmit:
        return "command-buffer-cancelled-before-submit";
    case ResetFaultInjectionKind::ExecutedCommandBufferNullFence:
        return "executed-command-buffer-null-fence";
    }
    return "unknown";
}

template <typename ElementType>
bool areVectorsBitIdentical(
    const std::vector<ElementType>& firstValues,
    const std::vector<ElementType>& secondValues
) noexcept {
    if (firstValues.size() != secondValues.size()) {
        return false;
    }
    if (firstValues.empty()) {
        return true;
    }
    return std::memcmp(
               firstValues.data(),
               secondValues.data(),
               firstValues.size() * sizeof(ElementType)
           ) == 0;
}

bool areSnapshotsBitIdentical(
    const CompleteGpuResetStateSnapshot& firstSnapshot,
    const CompleteGpuResetStateSnapshot& secondSnapshot
) noexcept {
    return areVectorsBitIdentical(firstSnapshot.planetCellStates, secondSnapshot.planetCellStates) &&
           areVectorsBitIdentical(firstSnapshot.planetMantleLayerStates, secondSnapshot.planetMantleLayerStates) &&
           areVectorsBitIdentical(firstSnapshot.surfaceCellStates, secondSnapshot.surfaceCellStates) &&
           (std::memcmp(
                firstSnapshot.surfaceBoundaryLedger.data(),
                secondSnapshot.surfaceBoundaryLedger.data(),
                sizeof(firstSnapshot.surfaceBoundaryLedger)
            ) == 0) &&
           (std::memcmp(
                &firstSnapshot.anchorInteriorColumn,
                &secondSnapshot.anchorInteriorColumn,
                sizeof(firstSnapshot.anchorInteriorColumn)
            ) == 0);
}

bool downloadCompleteGpuResetStateSnapshot(
    const render::simulation::GpuSimulationResources& resources,
    CompleteGpuResetStateSnapshot& outputSnapshot
) {
    if (resources.planetCellCount == 0U) {
        return false;
    }
    outputSnapshot.planetCellStates.resize(resources.planetCellCount);
    outputSnapshot.planetMantleLayerStates.resize(resources.planetCellCount);
    const std::uint32_t planetCellByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
    return render::simulation::downloadPlanetStateAndMantleBlocking(
               resources,
               resources.activePlanetBufferIndex,
               outputSnapshot.planetCellStates.data(),
               planetCellByteCount,
               outputSnapshot.planetMantleLayerStates.data(),
               mantleLayerByteCount
           ) &&
           render::simulation::downloadActiveSurfaceAndLedger(
               resources,
               outputSnapshot.surfaceCellStates,
               outputSnapshot.surfaceBoundaryLedger,
               outputSnapshot.anchorInteriorColumn
           );
}

bool verifySurfaceWriteRollback(
    const render::device::GraphicsDevice& graphicsDevice,
    bool advanceLiveStep,
    bool resetPlanetOnly,
    bool failWritePreparation = false
) {
    namespace gpu = render::simulation;
    constexpr double coolingJumpSeconds = 86400.0;
    // At the initial epoch this jump occupies four canonical six-hour quanta.
    const std::uint64_t expectedSteps = advanceLiveStep ? 1U : 4U;
    const char* scenario = failWritePreparation ? "live microstep with missing writable ledger" :
        advanceLiveStep ? "live microstep" : resetPlanetOnly ? "planet-only reset and jump" : "radiative jump";
    const auto run = [&](bool injectFailure, CompleteGpuResetStateSnapshot& finalSnapshot) {
        auto worldState = engine::world::createInitialSimulationWorld(42ULL);
        auto& configuration = worldState.planetConfiguration;
        configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
        configuration.initialMeanTemperatureKelvin = 290.0;
        configuration.initialTemperatureAnomalyKelvin = 0.0;
        configuration.initialWaveAmplitudeMeters = 0.0;
        worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.isSimulationPaused = true;
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        gpu::GpuSimulationResources resources{};
        gpu::SurfaceRegionPersistenceState persistence{};
        struct ResourceCleanup {
            gpu::GpuSimulationResources& resources;
            gpu::SurfaceRegionPersistenceState& persistence;
            ~ResourceCleanup() {
                gpu::discardPendingAsyncSurfaceCacheCapture(resources, persistence);
                gpu::releaseGpuSimulationResources(resources);
            }
        } cleanup{resources, persistence};
        if (!gpu::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
            return false;
        }
        worldState.requiresGpuPlanetReset = resetPlanetOnly;
        worldState.requiresGpuSurfaceReset = false;
        gpu::resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
        if (advanceLiveStep) {
            worldState.pendingSingleStepCount = 1U;
        } else {
            worldState.pendingRadiativeTimeJumpSeconds = coolingJumpSeconds;
        }

        const auto dispatch = [&](bool injectSubmissionFailure) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            if (!gpu::beginFrameSubmission(commandBuffer, resources, persistence, worldState)) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                gpu::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
                return false;
            }
            const bool removeWritableLedger = injectSubmissionFailure && failWritePreparation;
            auto& writableLedger = resources.domainBoundaryLedgerBuffers[gpu::selectWritableDomainBoundaryLedgerBufferIndex(resources)];
            SDL_GPUBuffer* savedLedger = writableLedger;
            if (removeWritableLedger) {
                writableLedger = nullptr;
            }
            const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 1.0 / 60.0);
            const bool frameRecorded = gpu::dispatchFrameSimulation(
                commandBuffer, resources, persistence, worldState, stepSeconds, {0.0f, 2.0f, 0.0f},
                {0.0f, -1.0f, 0.0f}, false
            );
            writableLedger = savedLedger;
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (fence == nullptr) {
                gpu::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
                return false;
            }
            if (injectSubmissionFailure && !failWritePreparation) {
                // Execute the writes before reporting the rejected submission, as in the #134 fault injection.
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
                gpu::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
            } else {
                gpu::trackSubmittedFence(resources, persistence, fence, false, &worldState);
                gpu::harvestCompletedProbeSlots(resources, worldState, true);
            }
            return frameRecorded != removeWritableLedger;
        };

        bool preserved = true;
        if (injectFailure) {
            CompleteGpuResetStateSnapshot before{};
            CompleteGpuResetStateSnapshot rolledBack{};
            if (!downloadCompleteGpuResetStateSnapshot(resources, before) || !dispatch(true) ||
                !downloadCompleteGpuResetStateSnapshot(resources, rolledBack)) {
                return false;
            }
            const bool surfacePreserved = areVectorsBitIdentical(before.surfaceCellStates, rolledBack.surfaceCellStates);
            const bool ledgerPreserved = std::memcmp(
                before.surfaceBoundaryLedger.data(), rolledBack.surfaceBoundaryLedger.data(), sizeof(before.surfaceBoundaryLedger)
            ) == 0;
            const bool interiorPreserved = std::memcmp(
                &before.anchorInteriorColumn, &rolledBack.anchorInteriorColumn, sizeof(before.anchorInteriorColumn)
            ) == 0;
            preserved = areSnapshotsBitIdentical(before, rolledBack) && worldState.elapsedSimulationSeconds == 0.0 &&
                worldState.completedSimulationSteps == 0U && worldState.requiresGpuPlanetReset == resetPlanetOnly &&
                (advanceLiveStep ? worldState.pendingSingleStepCount == 1U
                                 : worldState.pendingRadiativeTimeJumpSeconds == coolingJumpSeconds);
            constexpr auto center = engine::gpu::gpuSurfaceDomainHalfDimension;
            const auto centerIndex = flatSurfaceIndex(0U, center, center);
            std::printf(
                "[test-gpu] #299 %s rollback: surface=%d ledger=%d interior=%d temperature %.6f -> %.6f K (%s)\n",
                scenario, surfacePreserved, ledgerPreserved, interiorPreserved,
                before.surfaceCellStates[centerIndex].temperatureKelvin,
                rolledBack.surfaceCellStates[centerIndex].temperatureKelvin, preserved ? "PASS" : "FAIL"
            );
        }

        const bool dispatched = dispatch(false) && downloadCompleteGpuResetStateSnapshot(resources, finalSnapshot);
        if (dispatched) {
            constexpr auto center = engine::gpu::gpuSurfaceDomainHalfDimension;
            const auto centerIndex = flatSurfaceIndex(0U, center, center);
            std::printf(
                "[test-gpu] #299 %s %s: %.6f K at %.6f s (%llu steps)\n", scenario, injectFailure ? "retry" : "clean",
                finalSnapshot.surfaceCellStates[centerIndex].temperatureKelvin, worldState.elapsedSimulationSeconds,
                static_cast<unsigned long long>(worldState.completedSimulationSteps)
            );
        }
        return preserved && dispatched && worldState.completedSimulationSteps == expectedSteps &&
            std::abs(worldState.elapsedSimulationSeconds - (advanceLiveStep ? 1.0 / 60.0 : coolingJumpSeconds)) < 1.0e-9 &&
            !worldState.requiresGpuPlanetReset;
    };

    CompleteGpuResetStateSnapshot clean{};
    CompleteGpuResetStateSnapshot retried{};
    const bool cleanPassed = run(false, clean);
    const bool retryPassed = run(true, retried);
    constexpr auto center = engine::gpu::gpuSurfaceDomainHalfDimension;
    const auto centerIndex = flatSurfaceIndex(0U, center, center);
    const bool surfaceEvolved = cleanPassed && (advanceLiveStep
        ? std::any_of(clean.surfaceBoundaryLedger.begin(), clean.surfaceBoundaryLedger.end(), [](const auto& entry) {
            return entry.accountingEventCount > 0.0f;
        })
        : clean.surfaceCellStates[centerIndex].temperatureKelvin < 290.0f);
    const bool matches = surfaceEvolved && retryPassed && areSnapshotsBitIdentical(clean, retried);
    std::printf("[test-gpu] #299 %s retry matches clean (%s)\n", scenario, matches ? "PASS" : "FAIL");
    return matches;
}

bool verifyAtomicGpuResetUploadAndSubmission134(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double coolingJumpDurationSeconds = 86400.0;
    const glm::vec3 probeRayOriginMeters{0.0f, 2.0f, 0.0f};
    const glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};

    auto initializeEvolvedFixture = [&](
        engine::world::SimulationWorldState& worldState,
        render::simulation::GpuSimulationResources& resources,
        render::simulation::SurfaceRegionPersistenceState& persistence
    ) -> bool {
        worldState = engine::world::createInitialSimulationWorld(42ULL);
        worldState.isSimulationPaused = true;
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
            return false;
        }
        worldState.requiresGpuPlanetReset = false;
        worldState.requiresGpuSurfaceReset = false;
        resources.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
        resources.activeRecordingCommandBuffer = nullptr;
        resources.preRecordPlanetElapsedSeconds = worldState.elapsedSimulationSeconds;
        resources.preRecordPlanetStepCount = worldState.completedSimulationSteps;
        resources.gpuPlanetCommittedElapsedSeconds = worldState.elapsedSimulationSeconds;
        resources.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
        if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(resources, worldState, false)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        render::simulation::resetSurfaceRegionPersistence(persistence, worldState, true, &resources);

        // Evolve planet cells, mantle layers, surface cells, and anchor interior column by +1 day on GPU.
        worldState.pendingRadiativeTimeJumpSeconds = coolingJumpDurationSeconds;
        SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (jumpCommandBuffer == nullptr) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        render::simulation::dispatchFrameSimulation(
            jumpCommandBuffer,
            resources,
            persistence,
            worldState,
            0.0,
            probeRayOriginMeters,
            probeRayDirectionUnit,
            false
        );
        SDL_GPUFence* jumpFence = SDL_SubmitGPUCommandBufferAndAcquireFence(jumpCommandBuffer);
        render::simulation::trackSubmittedFence(resources, persistence, jumpFence, false, &worldState);
        if (jumpFence == nullptr) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        render::simulation::harvestCompletedProbeSlots(resources, worldState, true);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        // Seed a non-zero pre-reset surface boundary ledger so bitwise ledger preservation checks
        // verify real GPU state preservation rather than matching trivial zero buffers (#134).
        const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            preResetBoundaryLedger = {{
                {-12.5f, 3.25f, -0.75f, 4.5f},
                {8.0f, -2.5f, 1.25f, -6.0f},
                {-4.25f, 9.5f, -3.0f, 2.75f},
                {1.5f, -7.25f, 5.5f, -1.0f},
            }};
        if (!render::simulation::uploadSurfaceBoundaryLedgerBlocking(resources, preResetBoundaryLedger)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        return true;
    };

    auto dispatchResetAttempt = [&](
        render::simulation::GpuSimulationResources& resources,
        render::simulation::SurfaceRegionPersistenceState& persistence,
        engine::world::SimulationWorldState& worldState,
        ResetSubmissionOutcome submissionOutcome
    ) -> bool {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        render::simulation::dispatchFrameSimulation(
            commandBuffer,
            resources,
            persistence,
            worldState,
            0.0,
            probeRayOriginMeters,
            probeRayDirectionUnit,
            false
        );
        if (submissionOutcome == ResetSubmissionOutcome::CancelBeforeSubmit) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            render::simulation::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            return true;
        }
        if (submissionOutcome == ResetSubmissionOutcome::ExecuteGpuThenReportNullFence) {
            // Simulate SDL3 D3D12 queueing/executing GPU commands before Present fails and returns nullptr:
            // actually execute the command buffer to completion on GPU, then report nullptr fence (#134).
            SDL_GPUFence* executedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (executedFence == nullptr) {
                return false;
            }
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &executedFence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), executedFence);
            render::simulation::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            return true;
        }
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        render::simulation::trackSubmittedFence(resources, persistence, submittedFence, false, &worldState);
        if (submittedFence == nullptr) {
            return false;
        }
        render::simulation::harvestCompletedProbeSlots(resources, worldState, true);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        return true;
    };

    // Establish clean reference baselines for (a) pure Reset and (b) same-frame Reset + 1 day Jump.
    CompleteGpuResetStateSnapshot postJumpReferenceSnapshot{};
    CompleteGpuResetStateSnapshot cleanResetSnapshot{};
    CompleteGpuResetStateSnapshot cleanResetWithJumpSnapshot{};
    double cleanResetElapsedSeconds = 0.0;
    std::uint64_t cleanResetStepCount = 0ULL;
    double cleanResetMeanTemperatureKelvin = 0.0;
    double cleanResetWithJumpElapsedSeconds = 0.0;
    std::uint64_t cleanResetWithJumpStepCount = 0ULL;
    double cleanResetWithJumpMeanTemperatureKelvin = 0.0;

    {
        engine::world::SimulationWorldState cleanWorld{};
        render::simulation::GpuSimulationResources cleanResources{};
        render::simulation::SurfaceRegionPersistenceState cleanPersistence{};
        if (!initializeEvolvedFixture(cleanWorld, cleanResources, cleanPersistence) ||
            !downloadCompleteGpuResetStateSnapshot(cleanResources, postJumpReferenceSnapshot)) {
            render::simulation::releaseGpuSimulationResources(cleanResources);
            return false;
        }
        engine::world::resetSimulationWorld(cleanWorld);
        const bool cleanResetSucceeded =
            dispatchResetAttempt(
                cleanResources, cleanPersistence, cleanWorld, ResetSubmissionOutcome::NormalSubmit
            ) &&
            downloadCompleteGpuResetStateSnapshot(cleanResources, cleanResetSnapshot) &&
            render::simulation::syncCurrentPlanetStateBlocking(cleanResources, cleanWorld);
        cleanResetElapsedSeconds = cleanWorld.currentPlanetState.elapsedTimeSeconds;
        cleanResetStepCount = cleanWorld.currentPlanetState.completedStepCount;
        cleanResetMeanTemperatureKelvin = cleanWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const bool cleanFlagsCleared =
            !cleanWorld.requiresGpuPlanetReset &&
            !cleanWorld.requiresGpuSurfaceReset;
        render::simulation::releaseGpuSimulationResources(cleanResources);
        if (!cleanResetSucceeded || !cleanFlagsCleared ||
            cleanResetElapsedSeconds != 0.0 || cleanResetStepCount != 0ULL) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#134 clean reset baseline): ok=%d flags=(%d,%d) elapsed=%.4f steps=%llu\n",
                cleanResetSucceeded ? 1 : 0,
                cleanWorld.requiresGpuPlanetReset ? 1 : 0,
                cleanWorld.requiresGpuSurfaceReset ? 1 : 0,
                cleanResetElapsedSeconds,
                static_cast<unsigned long long>(cleanResetStepCount)
            );
            return false;
        }
    }

    {
        engine::world::SimulationWorldState cleanJumpWorld{};
        render::simulation::GpuSimulationResources cleanJumpResources{};
        render::simulation::SurfaceRegionPersistenceState cleanJumpPersistence{};
        if (!initializeEvolvedFixture(cleanJumpWorld, cleanJumpResources, cleanJumpPersistence)) {
            return false;
        }
        engine::world::resetSimulationWorld(cleanJumpWorld);
        cleanJumpWorld.pendingRadiativeTimeJumpSeconds = coolingJumpDurationSeconds;
        const bool cleanResetJumpSucceeded =
            dispatchResetAttempt(
                cleanJumpResources, cleanJumpPersistence, cleanJumpWorld, ResetSubmissionOutcome::NormalSubmit
            ) &&
            downloadCompleteGpuResetStateSnapshot(cleanJumpResources, cleanResetWithJumpSnapshot) &&
            render::simulation::syncCurrentPlanetStateBlocking(cleanJumpResources, cleanJumpWorld);
        cleanResetWithJumpElapsedSeconds = cleanJumpWorld.currentPlanetState.elapsedTimeSeconds;
        cleanResetWithJumpStepCount = cleanJumpWorld.currentPlanetState.completedStepCount;
        cleanResetWithJumpMeanTemperatureKelvin = cleanJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const bool cleanJumpFlagsCleared =
            !cleanJumpWorld.requiresGpuPlanetReset &&
            !cleanJumpWorld.requiresGpuSurfaceReset &&
            cleanJumpWorld.pendingRadiativeTimeJumpSeconds == 0.0;
        render::simulation::releaseGpuSimulationResources(cleanJumpResources);
        if (!cleanResetJumpSucceeded || !cleanJumpFlagsCleared ||
            std::abs(cleanResetWithJumpElapsedSeconds - coolingJumpDurationSeconds) > 1.0e-6 ||
            cleanResetWithJumpStepCount == 0ULL) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#134 clean reset+jump baseline): ok=%d flags=(%d,%d) elapsed=%.4f steps=%llu\n",
                cleanResetJumpSucceeded ? 1 : 0,
                cleanJumpWorld.requiresGpuPlanetReset ? 1 : 0,
                cleanJumpWorld.requiresGpuSurfaceReset ? 1 : 0,
                cleanResetWithJumpElapsedSeconds,
                static_cast<unsigned long long>(cleanResetWithJumpStepCount)
            );
            return false;
        }
    }

    // Confirm +1 day GPU cooling + non-zero pre-reset ledger genuinely mutate all 5 uploaded/reset
    // GPU buffers (planet cells, mantle layers, anchor interior column, surface cells, and surface
    // boundary ledger) so bitwise comparisons cannot pass trivially.
    const bool planetCellsChangedByJump =
        !areVectorsBitIdentical(postJumpReferenceSnapshot.planetCellStates, cleanResetSnapshot.planetCellStates);
    const bool mantleLayersChangedByJump =
        !areVectorsBitIdentical(
            postJumpReferenceSnapshot.planetMantleLayerStates,
            cleanResetSnapshot.planetMantleLayerStates
        );
    const bool anchorInteriorChangedByJump =
        std::memcmp(
            &postJumpReferenceSnapshot.anchorInteriorColumn,
            &cleanResetSnapshot.anchorInteriorColumn,
            sizeof(postJumpReferenceSnapshot.anchorInteriorColumn)
        ) != 0;
    const bool surfaceCellsChangedByJump =
        !areVectorsBitIdentical(postJumpReferenceSnapshot.surfaceCellStates, cleanResetSnapshot.surfaceCellStates);
    const bool boundaryLedgerChangedByReset =
        std::memcmp(
            postJumpReferenceSnapshot.surfaceBoundaryLedger.data(),
            cleanResetSnapshot.surfaceBoundaryLedger.data(),
            sizeof(postJumpReferenceSnapshot.surfaceBoundaryLedger)
        ) != 0;
    if (!planetCellsChangedByJump || !mantleLayersChangedByJump ||
        !anchorInteriorChangedByJump || !surfaceCellsChangedByJump || !boundaryLedgerChangedByReset) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#134 baseline distinctiveness): planet=%d mantle=%d anchor=%d surface=%d ledger=%d\n",
            planetCellsChangedByJump ? 1 : 0,
            mantleLayersChangedByJump ? 1 : 0,
            anchorInteriorChangedByJump ? 1 : 0,
            surfaceCellsChangedByJump ? 1 : 0,
            boundaryLedgerChangedByReset ? 1 : 0
        );
        return false;
    }

    // Exercise every transfer upload failure individually (planet cells, mantle layers, anchor interior,
    // 64 B surface boundary ledger, and surface spatial patch) PLUS both pre-submit command-buffer
    // cancellation AND executed-command-buffer null-fence reporting (D3D12 Present failure mode),
    // for BOTH pure Reset and same-frame Reset + 1 day Jump (#134).
    constexpr std::array<ResetFaultInjectionKind, 7U> faultKinds = {
        ResetFaultInjectionKind::PlanetCellsUploadFailure,
        ResetFaultInjectionKind::MantleLayersUploadFailure,
        ResetFaultInjectionKind::AnchorInteriorUploadFailure,
        ResetFaultInjectionKind::SurfaceBoundaryLedgerUploadFailure,
        ResetFaultInjectionKind::SurfaceSpatialPatchUploadFailure,
        ResetFaultInjectionKind::CommandBufferCancelledBeforeSubmit,
        ResetFaultInjectionKind::ExecutedCommandBufferNullFence,
    };

    for (const bool includeSameFrameJump : {false, true}) {
        const CompleteGpuResetStateSnapshot& expectedCleanSnapshot =
            includeSameFrameJump ? cleanResetWithJumpSnapshot : cleanResetSnapshot;
        const double expectedFinalElapsedSeconds =
            includeSameFrameJump ? cleanResetWithJumpElapsedSeconds : cleanResetElapsedSeconds;
        const std::uint64_t expectedFinalStepCount =
            includeSameFrameJump ? cleanResetWithJumpStepCount : cleanResetStepCount;
        const double expectedFinalMeanTemperatureKelvin =
            includeSameFrameJump ? cleanResetWithJumpMeanTemperatureKelvin : cleanResetMeanTemperatureKelvin;

        for (const ResetFaultInjectionKind faultKind : faultKinds) {
            engine::world::SimulationWorldState faultWorld{};
            render::simulation::GpuSimulationResources faultResources{};
            render::simulation::SurfaceRegionPersistenceState faultPersistence{};
            if (!initializeEvolvedFixture(faultWorld, faultResources, faultPersistence)) {
                return false;
            }

            CompleteGpuResetStateSnapshot preResetGpuSnapshot{};
            if (!downloadCompleteGpuResetStateSnapshot(faultResources, preResetGpuSnapshot)) {
                render::simulation::releaseGpuSimulationResources(faultResources);
                return false;
            }
            const double preResetCommittedElapsedSeconds = faultResources.gpuPlanetCommittedElapsedSeconds;
            const std::uint64_t preResetCommittedStepCount = faultResources.gpuPlanetCommittedStepCount;
            const std::uint64_t preResetPublishedGeneration = faultResources.publishedPlanetReadbackGeneration;
            const std::uint32_t preResetPlanetBufferIndex = faultResources.activePlanetBufferIndex;
            const std::uint32_t preResetSurfaceBufferIndex = faultResources.activeSurfaceBufferIndex;
            const std::uint32_t preResetAnchorInteriorBufferIndex =
                faultResources.activeSurfaceAnchorInteriorBufferIndex;
            const std::uint32_t preResetBoundaryLedgerBufferIndex =
                faultResources.activeDomainBoundaryLedgerBufferIndex;

            engine::world::resetSimulationWorld(faultWorld);
            if (includeSameFrameJump) {
                faultWorld.pendingRadiativeTimeJumpSeconds = coolingJumpDurationSeconds;
            }

            SDL_GPUTransferBuffer* savedPlanetUploadStagingBuffer = faultResources.planetUploadStagingBuffer;
            SDL_GPUTransferBuffer* savedMantleUploadStagingBuffer =
                faultResources.planetMantleLayerUploadStagingBuffer;
            SDL_GPUTransferBuffer* savedAnchorInteriorUploadBuffer =
                faultResources.surfaceAnchorInteriorUploadBuffer;
            SDL_GPUTransferBuffer* savedLedgerUploadStagingBuffer =
                faultResources.ledgerUploadStagingBuffer;
            SDL_GPUTransferBuffer* savedSpatialPatchUploadBuffer =
                faultResources.surfacePlanetPatchUploadBuffer;

            if (faultKind == ResetFaultInjectionKind::PlanetCellsUploadFailure) {
                faultResources.planetUploadStagingBuffer = nullptr;
            } else if (faultKind == ResetFaultInjectionKind::MantleLayersUploadFailure) {
                faultResources.planetMantleLayerUploadStagingBuffer = nullptr;
            } else if (faultKind == ResetFaultInjectionKind::AnchorInteriorUploadFailure) {
                faultResources.surfaceAnchorInteriorUploadBuffer = nullptr;
            } else if (faultKind == ResetFaultInjectionKind::SurfaceBoundaryLedgerUploadFailure) {
                faultResources.ledgerUploadStagingBuffer = nullptr;
            } else if (faultKind == ResetFaultInjectionKind::SurfaceSpatialPatchUploadFailure) {
                faultResources.surfacePlanetPatchUploadBuffer = nullptr;
            }

            ResetSubmissionOutcome faultSubmissionOutcome = ResetSubmissionOutcome::NormalSubmit;
            if (faultKind == ResetFaultInjectionKind::CommandBufferCancelledBeforeSubmit) {
                faultSubmissionOutcome = ResetSubmissionOutcome::CancelBeforeSubmit;
            } else if (faultKind == ResetFaultInjectionKind::ExecutedCommandBufferNullFence) {
                faultSubmissionOutcome = ResetSubmissionOutcome::ExecuteGpuThenReportNullFence;
            }
            const bool faultAttemptDispatched =
                dispatchResetAttempt(faultResources, faultPersistence, faultWorld, faultSubmissionOutcome);

            faultResources.planetUploadStagingBuffer = savedPlanetUploadStagingBuffer;
            faultResources.planetMantleLayerUploadStagingBuffer = savedMantleUploadStagingBuffer;
            faultResources.surfaceAnchorInteriorUploadBuffer = savedAnchorInteriorUploadBuffer;
            faultResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
            faultResources.surfacePlanetPatchUploadBuffer = savedSpatialPatchUploadBuffer;

            CompleteGpuResetStateSnapshot afterFaultGpuSnapshot{};
            const bool afterFaultDownloaded =
                faultAttemptDispatched &&
                downloadCompleteGpuResetStateSnapshot(faultResources, afterFaultGpuSnapshot);

            const bool pendingJumpPreserved = includeSameFrameJump
                ? (std::abs(faultWorld.pendingRadiativeTimeJumpSeconds - coolingJumpDurationSeconds) <= 1.0e-9)
                : (faultWorld.pendingRadiativeTimeJumpSeconds == 0.0);
            const bool faultStateIntact =
                afterFaultDownloaded &&
                faultWorld.requiresGpuPlanetReset &&
                faultWorld.requiresGpuSurfaceReset &&
                pendingJumpPreserved &&
                (std::abs(faultResources.gpuPlanetCommittedElapsedSeconds - preResetCommittedElapsedSeconds) <= 1.0e-9) &&
                (faultResources.gpuPlanetCommittedStepCount == preResetCommittedStepCount) &&
                (faultResources.publishedPlanetReadbackGeneration == preResetPublishedGeneration) &&
                (faultResources.activePlanetBufferIndex == preResetPlanetBufferIndex) &&
                (faultResources.activeSurfaceBufferIndex == preResetSurfaceBufferIndex) &&
                (faultResources.activeSurfaceAnchorInteriorBufferIndex == preResetAnchorInteriorBufferIndex) &&
                (faultResources.activeDomainBoundaryLedgerBufferIndex == preResetBoundaryLedgerBufferIndex) &&
                areSnapshotsBitIdentical(afterFaultGpuSnapshot, preResetGpuSnapshot);

            if (!faultStateIntact) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#134 fault=%s jump=%d after fault): planetReset=%d surfaceReset=%d "
                    "gpuElapsed=%.4f/%.4f gpuSteps=%llu/%llu gen=%llu/%llu buf=(%u/%u,%u/%u,%u/%u,%u/%u) "
                    "pendingJump=%.1f planetBitExact=%d mantleBitExact=%d anchorBitExact=%d surfaceBitExact=%d ledgerBitExact=%d\n",
                    resetFaultInjectionLabel(faultKind),
                    includeSameFrameJump ? 1 : 0,
                    faultWorld.requiresGpuPlanetReset ? 1 : 0,
                    faultWorld.requiresGpuSurfaceReset ? 1 : 0,
                    faultResources.gpuPlanetCommittedElapsedSeconds,
                    preResetCommittedElapsedSeconds,
                    static_cast<unsigned long long>(faultResources.gpuPlanetCommittedStepCount),
                    static_cast<unsigned long long>(preResetCommittedStepCount),
                    static_cast<unsigned long long>(faultResources.publishedPlanetReadbackGeneration),
                    static_cast<unsigned long long>(preResetPublishedGeneration),
                    faultResources.activePlanetBufferIndex,
                    preResetPlanetBufferIndex,
                    faultResources.activeSurfaceBufferIndex,
                    preResetSurfaceBufferIndex,
                    faultResources.activeSurfaceAnchorInteriorBufferIndex,
                    preResetAnchorInteriorBufferIndex,
                    faultResources.activeDomainBoundaryLedgerBufferIndex,
                    preResetBoundaryLedgerBufferIndex,
                    faultWorld.pendingRadiativeTimeJumpSeconds,
                    areVectorsBitIdentical(
                        afterFaultGpuSnapshot.planetCellStates, preResetGpuSnapshot.planetCellStates
                    ) ? 1 : 0,
                    areVectorsBitIdentical(
                        afterFaultGpuSnapshot.planetMantleLayerStates, preResetGpuSnapshot.planetMantleLayerStates
                    ) ? 1 : 0,
                    (std::memcmp(
                         &afterFaultGpuSnapshot.anchorInteriorColumn,
                         &preResetGpuSnapshot.anchorInteriorColumn,
                         sizeof(preResetGpuSnapshot.anchorInteriorColumn)
                     ) == 0) ? 1 : 0,
                    areVectorsBitIdentical(
                        afterFaultGpuSnapshot.surfaceCellStates, preResetGpuSnapshot.surfaceCellStates
                    ) ? 1 : 0,
                    (std::memcmp(
                         afterFaultGpuSnapshot.surfaceBoundaryLedger.data(),
                         preResetGpuSnapshot.surfaceBoundaryLedger.data(),
                         sizeof(preResetGpuSnapshot.surfaceBoundaryLedger)
                     ) == 0) ? 1 : 0
                );
                render::simulation::releaseGpuSimulationResources(faultResources);
                return false;
            }

            // Retry with healthy buffers and normal submission: must converge bit-identically to clean baseline.
            CompleteGpuResetStateSnapshot afterRetryGpuSnapshot{};
            const bool retrySucceeded =
                dispatchResetAttempt(
                    faultResources, faultPersistence, faultWorld, ResetSubmissionOutcome::NormalSubmit
                ) &&
                downloadCompleteGpuResetStateSnapshot(faultResources, afterRetryGpuSnapshot) &&
                render::simulation::syncCurrentPlanetStateBlocking(faultResources, faultWorld);

            const bool retryConverged =
                retrySucceeded &&
                !faultWorld.requiresGpuPlanetReset &&
                !faultWorld.requiresGpuSurfaceReset &&
                (faultWorld.pendingRadiativeTimeJumpSeconds == 0.0) &&
                (faultResources.publishedPlanetReadbackGeneration > preResetPublishedGeneration) &&
                (std::abs(faultResources.gpuPlanetCommittedElapsedSeconds - expectedFinalElapsedSeconds) <= 1.0e-6) &&
                (faultResources.gpuPlanetCommittedStepCount == expectedFinalStepCount) &&
                (std::abs(faultWorld.currentPlanetState.elapsedTimeSeconds - expectedFinalElapsedSeconds) <= 1.0e-6) &&
                (faultWorld.currentPlanetState.completedStepCount == expectedFinalStepCount) &&
                (std::abs(faultWorld.lastSyncedPlanetTimeSeconds - expectedFinalElapsedSeconds) <= 1.0e-6) &&
                (std::abs(
                     faultWorld.latestPlanetDiagnostics.meanTemperatureKelvin - expectedFinalMeanTemperatureKelvin
                 ) <= 1.0e-6) &&
                areSnapshotsBitIdentical(afterRetryGpuSnapshot, expectedCleanSnapshot);

            render::simulation::releaseGpuSimulationResources(faultResources);
            if (!retryConverged) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#134 fault=%s jump=%d after retry): ok=%d flags=(%d,%d) "
                    "elapsed=%.4f/%.4f steps=%llu/%llu gen=%llu>%llu meanT=%.4f/%.4f "
                    "planetBitExact=%d mantleBitExact=%d anchorBitExact=%d surfaceBitExact=%d ledgerBitExact=%d\n",
                    resetFaultInjectionLabel(faultKind),
                    includeSameFrameJump ? 1 : 0,
                    retrySucceeded ? 1 : 0,
                    faultWorld.requiresGpuPlanetReset ? 1 : 0,
                    faultWorld.requiresGpuSurfaceReset ? 1 : 0,
                    faultWorld.currentPlanetState.elapsedTimeSeconds,
                    expectedFinalElapsedSeconds,
                    static_cast<unsigned long long>(faultWorld.currentPlanetState.completedStepCount),
                    static_cast<unsigned long long>(expectedFinalStepCount),
                    static_cast<unsigned long long>(faultResources.publishedPlanetReadbackGeneration),
                    static_cast<unsigned long long>(preResetPublishedGeneration),
                    faultWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
                    expectedFinalMeanTemperatureKelvin,
                    areVectorsBitIdentical(
                        afterRetryGpuSnapshot.planetCellStates, expectedCleanSnapshot.planetCellStates
                    ) ? 1 : 0,
                    areVectorsBitIdentical(
                        afterRetryGpuSnapshot.planetMantleLayerStates, expectedCleanSnapshot.planetMantleLayerStates
                    ) ? 1 : 0,
                    (std::memcmp(
                         &afterRetryGpuSnapshot.anchorInteriorColumn,
                         &expectedCleanSnapshot.anchorInteriorColumn,
                         sizeof(expectedCleanSnapshot.anchorInteriorColumn)
                     ) == 0) ? 1 : 0,
                    areVectorsBitIdentical(
                        afterRetryGpuSnapshot.surfaceCellStates, expectedCleanSnapshot.surfaceCellStates
                    ) ? 1 : 0,
                    (std::memcmp(
                         afterRetryGpuSnapshot.surfaceBoundaryLedger.data(),
                         expectedCleanSnapshot.surfaceBoundaryLedger.data(),
                         sizeof(expectedCleanSnapshot.surfaceBoundaryLedger)
                     ) == 0) ? 1 : 0
                );
                return false;
            }
        }
    }

    // Also verify the public GpuSimulationEngine desktop frame sequence (beginFrameSubmission ->
    // dispatchOrbitalTimeWarpBudget -> dispatchFrameSimulation -> submission failure -> retry)
    // for same-frame Reset + Orbital Warp (+1 day), covering BOTH pre-submit cancellation AND
    // executed-command-buffer null-fence rollback (#134).
    {
        auto runDesktopOrbitalResetPlusWarp = [&](
            ResetSubmissionOutcome injectedFailureOutcome,
            std::vector<engine::gpu::GpuPlanetCellState>& outputPlanetCellStates,
            std::vector<engine::gpu::GpuPlanetMantleLayerState>& outputMantleLayerStates,
            double& outputSynchronizedElapsedSeconds,
            std::uint64_t& outputSynchronizedStepCount
        ) -> bool {
            engine::world::SimulationWorldState orbitalWorld = engine::world::createInitialSimulationWorld(42ULL);
            orbitalWorld.isSimulationPaused = true;
            render::simulation::GpuSimulationEngine simulationEngine;
            if (!simulationEngine.initialize(graphicsDevice, orbitalWorld)) {
                return false;
            }

            // Evolve planet +1 day in orbit before reset.
            engine::world::queueOrbitalTimeWarpDuration(orbitalWorld, coolingJumpDurationSeconds);
            {
                SDL_GPUCommandBuffer* evolveCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.beginFrameSubmission(evolveCommandBuffer, orbitalWorld);
                simulationEngine.dispatchOrbitalTimeWarpBudget(evolveCommandBuffer, orbitalWorld, 32U);
                simulationEngine.dispatchFrameSimulation(
                    evolveCommandBuffer,
                    orbitalWorld,
                    0.0,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    false
                );
                SDL_GPUFence* evolveFence = SDL_SubmitGPUCommandBufferAndAcquireFence(evolveCommandBuffer);
                simulationEngine.trackSubmittedFence(evolveFence, false, &orbitalWorld);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }

            std::vector<engine::gpu::GpuPlanetCellState> preResetPlanetCells;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> preResetMantleLayers;
            if (!simulationEngine.downloadActivePlanetAndMantleStates(preResetPlanetCells, preResetMantleLayers)) {
                simulationEngine.shutdown();
                return false;
            }

            engine::world::resetSimulationWorld(orbitalWorld);
            engine::world::queueOrbitalTimeWarpDuration(orbitalWorld, coolingJumpDurationSeconds);

            if (injectedFailureOutcome != ResetSubmissionOutcome::NormalSubmit) {
                SDL_GPUCommandBuffer* failedCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.beginFrameSubmission(failedCommandBuffer, orbitalWorld);
                simulationEngine.dispatchOrbitalTimeWarpBudget(failedCommandBuffer, orbitalWorld, 32U);
                simulationEngine.dispatchFrameSimulation(
                    failedCommandBuffer,
                    orbitalWorld,
                    0.0,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    false
                );
                if (injectedFailureOutcome == ResetSubmissionOutcome::CancelBeforeSubmit) {
                    SDL_CancelGPUCommandBuffer(failedCommandBuffer);
                } else {
                    SDL_GPUFence* executedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(failedCommandBuffer);
                    if (executedFence == nullptr) {
                        simulationEngine.shutdown();
                        return false;
                    }
                    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &executedFence, 1U);
                    SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), executedFence);
                }
                simulationEngine.trackSubmittedFence(nullptr, false, &orbitalWorld);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

                std::vector<engine::gpu::GpuPlanetCellState> afterFailurePlanetCells;
                std::vector<engine::gpu::GpuPlanetMantleLayerState> afterFailureMantleLayers;
                const bool afterFailureIntact =
                    simulationEngine.downloadActivePlanetAndMantleStates(
                        afterFailurePlanetCells, afterFailureMantleLayers
                    ) &&
                    orbitalWorld.requiresGpuPlanetReset &&
                    orbitalWorld.requiresGpuSurfaceReset &&
                    orbitalWorld.orbitalMacroEpoch == 0ULL &&
                    std::abs(engine::world::remainingOrbitalTimeJumpSeconds(orbitalWorld) - coolingJumpDurationSeconds) <= 1.0e-9 &&
                    areVectorsBitIdentical(afterFailurePlanetCells, preResetPlanetCells) &&
                    areVectorsBitIdentical(afterFailureMantleLayers, preResetMantleLayers);
                if (!afterFailureIntact) {
                    simulationEngine.shutdown();
                    return false;
                }
            }

            {
                SDL_GPUCommandBuffer* submitCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.beginFrameSubmission(submitCommandBuffer, orbitalWorld);
                simulationEngine.dispatchOrbitalTimeWarpBudget(submitCommandBuffer, orbitalWorld, 32U);
                simulationEngine.dispatchFrameSimulation(
                    submitCommandBuffer,
                    orbitalWorld,
                    0.0,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    false
                );
                SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(submitCommandBuffer);
                simulationEngine.trackSubmittedFence(submittedFence, false, &orbitalWorld);
                simulationEngine.pollCompletedReadbacks(orbitalWorld, true);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }

            const bool synchronized =
                !orbitalWorld.requiresGpuPlanetReset &&
                engine::world::remainingOrbitalTimeJumpSeconds(orbitalWorld) == 0.0 &&
                orbitalWorld.orbitalMacroEpoch == 1ULL &&
                simulationEngine.syncCurrentPlanetStateBlocking(orbitalWorld) &&
                simulationEngine.downloadActivePlanetAndMantleStates(outputPlanetCellStates, outputMantleLayerStates);
            outputSynchronizedElapsedSeconds = orbitalWorld.currentPlanetState.elapsedTimeSeconds;
            outputSynchronizedStepCount = orbitalWorld.currentPlanetState.completedStepCount;
            simulationEngine.shutdown();
            return synchronized;
        };

        std::vector<engine::gpu::GpuPlanetCellState> cleanOrbitalPlanetCells;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanOrbitalMantleLayers;
        double cleanOrbitalElapsedSeconds = 0.0;
        std::uint64_t cleanOrbitalStepCount = 0ULL;
        if (!runDesktopOrbitalResetPlusWarp(
                ResetSubmissionOutcome::NormalSubmit,
                cleanOrbitalPlanetCells,
                cleanOrbitalMantleLayers,
                cleanOrbitalElapsedSeconds,
                cleanOrbitalStepCount
            )) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#134 public GpuSimulationEngine orbital reset+warp baseline)\n"
            );
            return false;
        }

        for (const ResetSubmissionOutcome failureOutcome : {
                 ResetSubmissionOutcome::CancelBeforeSubmit,
                 ResetSubmissionOutcome::ExecuteGpuThenReportNullFence,
             }) {
            std::vector<engine::gpu::GpuPlanetCellState> retriedOrbitalPlanetCells;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> retriedOrbitalMantleLayers;
            double retriedOrbitalElapsedSeconds = 0.0;
            std::uint64_t retriedOrbitalStepCount = 0ULL;
            const bool orbitalComparisonSucceeded =
                runDesktopOrbitalResetPlusWarp(
                    failureOutcome,
                    retriedOrbitalPlanetCells,
                    retriedOrbitalMantleLayers,
                    retriedOrbitalElapsedSeconds,
                    retriedOrbitalStepCount
                ) &&
                (std::abs(retriedOrbitalElapsedSeconds - cleanOrbitalElapsedSeconds) <= 1.0e-6) &&
                (retriedOrbitalStepCount == cleanOrbitalStepCount) &&
                areVectorsBitIdentical(retriedOrbitalPlanetCells, cleanOrbitalPlanetCells) &&
                areVectorsBitIdentical(retriedOrbitalMantleLayers, cleanOrbitalMantleLayers);
            if (!orbitalComparisonSucceeded) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#134 public GpuSimulationEngine orbital reset+warp rollback mode=%u)\n",
                    static_cast<unsigned>(failureOutcome)
                );
                return false;
            }
        }
    }

    // Verify Reset + live 1x and 3x microsteps (1/60 s) recorded in the SAME command buffer
    // (seed 42, SurfaceVoxels, control bedrock +17 m in central Domain 0 cell) across BOTH:
    //  (1) public GpuSimulationEngine desktop frame order (resetSimulationWorld -> beginFrameSubmission
    //      -> N x dispatchFrameSimulation(1/60 s)) and
    //  (2) low-level GpuSimulationResources verifying ALL 5 GPU buffers (planet cells, mantle layers,
    //      anchor interior column, 1,048,576 surface cells, and surface boundary ledger).
    // Both pre-submit cancellation and executed-command-buffer null-fence rollback must preserve
    // 0/1,048,576 changed surface cells, central Domain 0 bedrock == +17 m, and bitwise equality across
    // all 5 GPU buffers; retrying with a valid fence must converge bit-identically to clean Reset + N x 1/60 s (#134).
    {
        constexpr std::uint32_t centralDomainZeroCellIndex =
            engine::gpu::gpuSurfaceDomainHalfDimension * engine::gpu::gpuSurfaceDomainDimension +
            engine::gpu::gpuSurfaceDomainHalfDimension;
        constexpr float controlBedrockElevationMeters = 17.0f;
        constexpr double canonicalMicroStepSeconds = engine::world::kCanonicalMicroStepSeconds;
        const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
            preResetBoundaryLedger = {{
                {-12.5f, 3.25f, -0.75f, 4.5f},
                {8.0f, -2.5f, 1.25f, -6.0f},
                {-4.25f, 9.5f, -3.0f, 2.75f},
                {1.5f, -7.25f, 5.5f, -1.0f},
            }};

        auto countDifferingSurfaceCells = [](
            const std::vector<engine::gpu::GpuSurfaceCellState>& firstStates,
            const std::vector<engine::gpu::GpuSurfaceCellState>& secondStates
        ) noexcept -> std::size_t {
            if (firstStates.size() != secondStates.size()) {
                return std::max(firstStates.size(), secondStates.size());
            }
            std::size_t changedCount = 0U;
            for (std::size_t cellIndex = 0U; cellIndex < firstStates.size(); ++cellIndex) {
                if (std::memcmp(
                        &firstStates[cellIndex],
                        &secondStates[cellIndex],
                        sizeof(engine::gpu::GpuSurfaceCellState)
                    ) != 0) {
                    ++changedCount;
                }
            }
            return changedCount;
        };

        auto runDesktopSurfaceResetPlusLiveMicroSteps = [&](
            std::uint32_t microStepCount,
            ResetSubmissionOutcome injectedFailureOutcome,
            std::vector<engine::gpu::GpuPlanetCellState>& outputPlanetCells,
            std::vector<engine::gpu::GpuPlanetMantleLayerState>& outputMantleLayers,
            std::vector<engine::gpu::GpuSurfaceCellState>& outputSurfaceCells,
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outputLedger,
            double& outputElapsedSeconds,
            std::uint64_t& outputCompletedSteps
        ) -> bool {
            engine::world::SimulationWorldState surfaceWorld = engine::world::createInitialSimulationWorld(42ULL);
            surfaceWorld.isSimulationPaused = false;
            engine::world::switchActiveViewMode(surfaceWorld, engine::camera::ViewMode::SurfaceVoxels);
            render::simulation::GpuSimulationEngine simulationEngine;
            if (!simulationEngine.initialize(graphicsDevice, surfaceWorld)) {
                return false;
            }

            // Seed distinctive pre-reset surface (+17 m central D0 bedrock) and non-zero ledger.
            std::vector<engine::gpu::GpuSurfaceCellState> preResetSurfaceCells;
            if (!simulationEngine.downloadActiveSurfaceStates(preResetSurfaceCells) ||
                preResetSurfaceCells.size() != engine::gpu::gpuSurfaceTotalCellCount) {
                simulationEngine.shutdown();
                return false;
            }
            preResetSurfaceCells[centralDomainZeroCellIndex].bedrockElevationMeters = controlBedrockElevationMeters;
            if (!simulationEngine.uploadSurfaceStatesBlocking(preResetSurfaceCells) ||
                !simulationEngine.uploadSurfaceBoundaryLedgerBlocking(preResetBoundaryLedger)) {
                simulationEngine.shutdown();
                return false;
            }

            std::vector<engine::gpu::GpuPlanetCellState> preResetPlanetCells;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> preResetMantleLayers;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                capturedPreResetLedger{};
            if (!simulationEngine.downloadActivePlanetAndMantleStates(preResetPlanetCells, preResetMantleLayers) ||
                !simulationEngine.downloadActiveSurfaceStates(preResetSurfaceCells) ||
                !simulationEngine.downloadSurfaceBoundaryLedger(capturedPreResetLedger)) {
                simulationEngine.shutdown();
                return false;
            }

            engine::world::resetSimulationWorld(surfaceWorld);

            auto recordResetPlusLiveMicroStepsOnCommandBuffer = [&](SDL_GPUCommandBuffer* commandBuffer) {
                simulationEngine.beginFrameSubmission(commandBuffer, surfaceWorld);
                for (std::uint32_t microStepIndex = 0U; microStepIndex < microStepCount; ++microStepIndex) {
                    engine::world::advanceWorldSimulationClock(surfaceWorld, canonicalMicroStepSeconds);
                    surfaceWorld.completedSimulationSteps += 1ULL;
                    simulationEngine.dispatchFrameSimulation(
                        commandBuffer,
                        surfaceWorld,
                        canonicalMicroStepSeconds,
                        probeRayOriginMeters,
                        probeRayDirectionUnit,
                        false
                    );
                }
            };

            if (injectedFailureOutcome != ResetSubmissionOutcome::NormalSubmit) {
                SDL_GPUCommandBuffer* failedCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (failedCommandBuffer == nullptr) {
                    simulationEngine.shutdown();
                    return false;
                }
                recordResetPlusLiveMicroStepsOnCommandBuffer(failedCommandBuffer);
                if (injectedFailureOutcome == ResetSubmissionOutcome::CancelBeforeSubmit) {
                    SDL_CancelGPUCommandBuffer(failedCommandBuffer);
                } else {
                    SDL_GPUFence* executedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(failedCommandBuffer);
                    if (executedFence == nullptr) {
                        simulationEngine.shutdown();
                        return false;
                    }
                    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &executedFence, 1U);
                    SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), executedFence);
                }
                simulationEngine.trackSubmittedFence(nullptr, false, &surfaceWorld);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

                std::vector<engine::gpu::GpuPlanetCellState> afterFailurePlanetCells;
                std::vector<engine::gpu::GpuPlanetMantleLayerState> afterFailureMantleLayers;
                std::vector<engine::gpu::GpuSurfaceCellState> afterFailureSurfaceCells;
                std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                    afterFailureLedger{};
                const bool downloadedAfterFailure =
                    simulationEngine.downloadActivePlanetAndMantleStates(
                        afterFailurePlanetCells, afterFailureMantleLayers
                    ) &&
                    simulationEngine.downloadActiveSurfaceStates(afterFailureSurfaceCells) &&
                    simulationEngine.downloadSurfaceBoundaryLedger(afterFailureLedger);
                const std::size_t changedSurfaceCells =
                    downloadedAfterFailure
                        ? countDifferingSurfaceCells(afterFailureSurfaceCells, preResetSurfaceCells)
                        : engine::gpu::gpuSurfaceTotalCellCount;
                const float observedControlBedrockMeters =
                    (downloadedAfterFailure && afterFailureSurfaceCells.size() > centralDomainZeroCellIndex)
                        ? afterFailureSurfaceCells[centralDomainZeroCellIndex].bedrockElevationMeters
                        : -9999.0f;
                const bool afterFailureIntact =
                    downloadedAfterFailure &&
                    surfaceWorld.requiresGpuPlanetReset &&
                    surfaceWorld.requiresGpuSurfaceReset &&
                    (surfaceWorld.elapsedSimulationSeconds == 0.0) &&
                    (surfaceWorld.completedSimulationSteps == 0ULL) &&
                    (changedSurfaceCells == 0U) &&
                    (observedControlBedrockMeters == controlBedrockElevationMeters) &&
                    areVectorsBitIdentical(afterFailurePlanetCells, preResetPlanetCells) &&
                    areVectorsBitIdentical(afterFailureMantleLayers, preResetMantleLayers) &&
                    areVectorsBitIdentical(afterFailureSurfaceCells, preResetSurfaceCells) &&
                    (std::memcmp(
                         afterFailureLedger.data(),
                         capturedPreResetLedger.data(),
                         sizeof(capturedPreResetLedger)
                     ) == 0);
                if (!afterFailureIntact) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#134 desktop Reset+%ux1/60s mode=%u after rollback): "
                        "flags=(%d,%d) elapsed=%.6f steps=%llu changedSurfaceCells=%zu/%u bedrock=%.2f/%.2f "
                        "planetExact=%d mantleExact=%d ledgerExact=%d\n",
                        microStepCount,
                        static_cast<unsigned>(injectedFailureOutcome),
                        surfaceWorld.requiresGpuPlanetReset ? 1 : 0,
                        surfaceWorld.requiresGpuSurfaceReset ? 1 : 0,
                        surfaceWorld.elapsedSimulationSeconds,
                        static_cast<unsigned long long>(surfaceWorld.completedSimulationSteps),
                        changedSurfaceCells,
                        engine::gpu::gpuSurfaceTotalCellCount,
                        observedControlBedrockMeters,
                        controlBedrockElevationMeters,
                        areVectorsBitIdentical(afterFailurePlanetCells, preResetPlanetCells) ? 1 : 0,
                        areVectorsBitIdentical(afterFailureMantleLayers, preResetMantleLayers) ? 1 : 0,
                        (std::memcmp(
                             afterFailureLedger.data(),
                             capturedPreResetLedger.data(),
                             sizeof(capturedPreResetLedger)
                         ) == 0) ? 1 : 0
                    );
                    simulationEngine.shutdown();
                    return false;
                }
            }

            {
                SDL_GPUCommandBuffer* submitCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (submitCommandBuffer == nullptr) {
                    simulationEngine.shutdown();
                    return false;
                }
                recordResetPlusLiveMicroStepsOnCommandBuffer(submitCommandBuffer);
                SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(submitCommandBuffer);
                simulationEngine.trackSubmittedFence(submittedFence, false, &surfaceWorld);
                if (submittedFence == nullptr) {
                    simulationEngine.shutdown();
                    return false;
                }
                simulationEngine.pollCompletedReadbacks(surfaceWorld, true);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }

            const double expectedElapsedSeconds =
                static_cast<double>(microStepCount) * canonicalMicroStepSeconds;
            const bool finalized =
                !surfaceWorld.requiresGpuPlanetReset &&
                !surfaceWorld.requiresGpuSurfaceReset &&
                (std::abs(surfaceWorld.elapsedSimulationSeconds - expectedElapsedSeconds) <= 1.0e-9) &&
                (surfaceWorld.completedSimulationSteps == static_cast<std::uint64_t>(microStepCount)) &&
                simulationEngine.syncCurrentPlanetStateBlocking(surfaceWorld) &&
                simulationEngine.downloadActivePlanetAndMantleStates(outputPlanetCells, outputMantleLayers) &&
                simulationEngine.downloadActiveSurfaceStates(outputSurfaceCells) &&
                simulationEngine.downloadSurfaceBoundaryLedger(outputLedger) &&
                (outputSurfaceCells.size() == engine::gpu::gpuSurfaceTotalCellCount) &&
                (outputSurfaceCells[centralDomainZeroCellIndex].bedrockElevationMeters != controlBedrockElevationMeters);
            outputElapsedSeconds = surfaceWorld.elapsedSimulationSeconds;
            outputCompletedSteps = surfaceWorld.completedSimulationSteps;
            simulationEngine.shutdown();
            return finalized;
        };

        for (const std::uint32_t microStepCount : {1U, 3U}) {
            std::vector<engine::gpu::GpuPlanetCellState> cleanLivePlanetCells;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> cleanLiveMantleLayers;
            std::vector<engine::gpu::GpuSurfaceCellState> cleanLiveSurfaceCells;
            std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                cleanLiveLedger{};
            double cleanLiveElapsedSeconds = 0.0;
            std::uint64_t cleanLiveCompletedSteps = 0ULL;
            if (!runDesktopSurfaceResetPlusLiveMicroSteps(
                    microStepCount,
                    ResetSubmissionOutcome::NormalSubmit,
                    cleanLivePlanetCells,
                    cleanLiveMantleLayers,
                    cleanLiveSurfaceCells,
                    cleanLiveLedger,
                    cleanLiveElapsedSeconds,
                    cleanLiveCompletedSteps
                )) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#134 public GpuSimulationEngine desktop Reset+%ux1/60s baseline)\n",
                    microStepCount
                );
                return false;
            }

            for (const ResetSubmissionOutcome failureOutcome : {
                     ResetSubmissionOutcome::CancelBeforeSubmit,
                     ResetSubmissionOutcome::ExecuteGpuThenReportNullFence,
                 }) {
                std::vector<engine::gpu::GpuPlanetCellState> retriedLivePlanetCells;
                std::vector<engine::gpu::GpuPlanetMantleLayerState> retriedLiveMantleLayers;
                std::vector<engine::gpu::GpuSurfaceCellState> retriedLiveSurfaceCells;
                std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
                    retriedLiveLedger{};
                double retriedLiveElapsedSeconds = 0.0;
                std::uint64_t retriedLiveCompletedSteps = 0ULL;
                const bool retryConverged =
                    runDesktopSurfaceResetPlusLiveMicroSteps(
                        microStepCount,
                        failureOutcome,
                        retriedLivePlanetCells,
                        retriedLiveMantleLayers,
                        retriedLiveSurfaceCells,
                        retriedLiveLedger,
                        retriedLiveElapsedSeconds,
                        retriedLiveCompletedSteps
                    ) &&
                    (std::abs(retriedLiveElapsedSeconds - cleanLiveElapsedSeconds) <= 1.0e-9) &&
                    (retriedLiveCompletedSteps == cleanLiveCompletedSteps) &&
                    areVectorsBitIdentical(retriedLivePlanetCells, cleanLivePlanetCells) &&
                    areVectorsBitIdentical(retriedLiveMantleLayers, cleanLiveMantleLayers) &&
                    areVectorsBitIdentical(retriedLiveSurfaceCells, cleanLiveSurfaceCells) &&
                    (std::memcmp(
                         retriedLiveLedger.data(),
                         cleanLiveLedger.data(),
                         sizeof(cleanLiveLedger)
                     ) == 0);
                if (!retryConverged) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#134 public GpuSimulationEngine desktop Reset+%ux1/60s retry mode=%u)\n",
                        microStepCount,
                        static_cast<unsigned>(failureOutcome)
                    );
                    return false;
                }
            }

            // Full 5-GPU-buffer verification (planet, mantle, anchor interior column, surface, ledger)
            // for Reset + N x 1/60 s live microsteps in one command buffer against evolved pre-reset state (#134).
            auto runFiveBufferResetPlusLiveMicroSteps = [&](
                ResetSubmissionOutcome injectedFailureOutcome,
                CompleteGpuResetStateSnapshot& outputFinalSnapshot
            ) -> bool {
                engine::world::SimulationWorldState fiveBufferWorld{};
                render::simulation::GpuSimulationResources fiveBufferResources{};
                render::simulation::SurfaceRegionPersistenceState fiveBufferPersistence{};
                if (!initializeEvolvedFixture(fiveBufferWorld, fiveBufferResources, fiveBufferPersistence)) {
                    return false;
                }
                std::vector<engine::gpu::GpuSurfaceCellState> markedSurfaceCells;
                if (!render::simulation::downloadActiveSurfaceStates(fiveBufferResources, markedSurfaceCells) ||
                    markedSurfaceCells.size() != engine::gpu::gpuSurfaceTotalCellCount) {
                    render::simulation::releaseGpuSimulationResources(fiveBufferResources);
                    return false;
                }
                markedSurfaceCells[centralDomainZeroCellIndex].bedrockElevationMeters = controlBedrockElevationMeters;
                if (!render::simulation::uploadActiveSurfaceStatesBlocking(fiveBufferResources, markedSurfaceCells)) {
                    render::simulation::releaseGpuSimulationResources(fiveBufferResources);
                    return false;
                }

                CompleteGpuResetStateSnapshot preResetFiveBufferSnapshot{};
                if (!downloadCompleteGpuResetStateSnapshot(fiveBufferResources, preResetFiveBufferSnapshot)) {
                    render::simulation::releaseGpuSimulationResources(fiveBufferResources);
                    return false;
                }
                const std::uint32_t preResetPlanetSlot = fiveBufferResources.activePlanetBufferIndex;
                const std::uint32_t preResetSurfaceSlot = fiveBufferResources.activeSurfaceBufferIndex;
                const std::uint32_t preResetLedgerSlot = fiveBufferResources.activeDomainBoundaryLedgerBufferIndex;
                const std::uint32_t preResetAnchorSlot = fiveBufferResources.activeSurfaceAnchorInteriorBufferIndex;

                engine::world::resetSimulationWorld(fiveBufferWorld);

                auto executeResetPlusLiveMicroStepsCommandBuffer = [&](ResetSubmissionOutcome outcome) -> bool {
                    SDL_GPUCommandBuffer* commandBuffer =
                        SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    if (commandBuffer == nullptr) {
                        return false;
                    }
                    for (std::uint32_t microStepIndex = 0U; microStepIndex < microStepCount; ++microStepIndex) {
                        engine::world::advanceWorldSimulationClock(fiveBufferWorld, canonicalMicroStepSeconds);
                        fiveBufferWorld.completedSimulationSteps += 1ULL;
                        render::simulation::dispatchFrameSimulation(
                            commandBuffer,
                            fiveBufferResources,
                            fiveBufferPersistence,
                            fiveBufferWorld,
                            canonicalMicroStepSeconds,
                            probeRayOriginMeters,
                            probeRayDirectionUnit,
                            false
                        );
                    }
                    if (outcome == ResetSubmissionOutcome::CancelBeforeSubmit) {
                        SDL_CancelGPUCommandBuffer(commandBuffer);
                        render::simulation::trackSubmittedFence(
                            fiveBufferResources, fiveBufferPersistence, nullptr, false, &fiveBufferWorld
                        );
                        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                        return true;
                    }
                    if (outcome == ResetSubmissionOutcome::ExecuteGpuThenReportNullFence) {
                        SDL_GPUFence* executedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                        if (executedFence == nullptr) {
                            return false;
                        }
                        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &executedFence, 1U);
                        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), executedFence);
                        render::simulation::trackSubmittedFence(
                            fiveBufferResources, fiveBufferPersistence, nullptr, false, &fiveBufferWorld
                        );
                        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                        return true;
                    }
                    SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                    render::simulation::trackSubmittedFence(
                        fiveBufferResources, fiveBufferPersistence, submittedFence, false, &fiveBufferWorld
                    );
                    if (submittedFence == nullptr) {
                        return false;
                    }
                    render::simulation::harvestCompletedProbeSlots(fiveBufferResources, fiveBufferWorld, true);
                    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                    return true;
                };

                if (injectedFailureOutcome != ResetSubmissionOutcome::NormalSubmit) {
                    CompleteGpuResetStateSnapshot afterRollbackSnapshot{};
                    const bool rollbackSucceeded =
                        executeResetPlusLiveMicroStepsCommandBuffer(injectedFailureOutcome) &&
                        downloadCompleteGpuResetStateSnapshot(fiveBufferResources, afterRollbackSnapshot);
                    const bool allFiveBuffersPreserved =
                        rollbackSucceeded &&
                        fiveBufferWorld.requiresGpuPlanetReset &&
                        fiveBufferWorld.requiresGpuSurfaceReset &&
                        (fiveBufferWorld.elapsedSimulationSeconds == 0.0) &&
                        (fiveBufferWorld.completedSimulationSteps == 0ULL) &&
                        (fiveBufferResources.activePlanetBufferIndex == preResetPlanetSlot) &&
                        (fiveBufferResources.activeSurfaceBufferIndex == preResetSurfaceSlot) &&
                        (fiveBufferResources.activeDomainBoundaryLedgerBufferIndex == preResetLedgerSlot) &&
                        (fiveBufferResources.activeSurfaceAnchorInteriorBufferIndex == preResetAnchorSlot) &&
                        (afterRollbackSnapshot.surfaceCellStates[centralDomainZeroCellIndex].bedrockElevationMeters ==
                         controlBedrockElevationMeters) &&
                        areSnapshotsBitIdentical(afterRollbackSnapshot, preResetFiveBufferSnapshot);
                    if (!allFiveBuffersPreserved) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#134 5-buffer Reset+%ux1/60s rollback mode=%u): "
                            "flags=(%d,%d) planetExact=%d mantleExact=%d anchorExact=%d surfaceExact=%d ledgerExact=%d\n",
                            microStepCount,
                            static_cast<unsigned>(injectedFailureOutcome),
                            fiveBufferWorld.requiresGpuPlanetReset ? 1 : 0,
                            fiveBufferWorld.requiresGpuSurfaceReset ? 1 : 0,
                            areVectorsBitIdentical(
                                afterRollbackSnapshot.planetCellStates, preResetFiveBufferSnapshot.planetCellStates
                            ) ? 1 : 0,
                            areVectorsBitIdentical(
                                afterRollbackSnapshot.planetMantleLayerStates,
                                preResetFiveBufferSnapshot.planetMantleLayerStates
                            ) ? 1 : 0,
                            (std::memcmp(
                                 &afterRollbackSnapshot.anchorInteriorColumn,
                                 &preResetFiveBufferSnapshot.anchorInteriorColumn,
                                 sizeof(preResetFiveBufferSnapshot.anchorInteriorColumn)
                             ) == 0) ? 1 : 0,
                            areVectorsBitIdentical(
                                afterRollbackSnapshot.surfaceCellStates, preResetFiveBufferSnapshot.surfaceCellStates
                            ) ? 1 : 0,
                            (std::memcmp(
                                 afterRollbackSnapshot.surfaceBoundaryLedger.data(),
                                 preResetFiveBufferSnapshot.surfaceBoundaryLedger.data(),
                                 sizeof(preResetFiveBufferSnapshot.surfaceBoundaryLedger)
                             ) == 0) ? 1 : 0
                        );
                        render::simulation::releaseGpuSimulationResources(fiveBufferResources);
                        return false;
                    }
                }

                const double expectedElapsedSeconds =
                    static_cast<double>(microStepCount) * canonicalMicroStepSeconds;
                const bool retryCompleted =
                    executeResetPlusLiveMicroStepsCommandBuffer(ResetSubmissionOutcome::NormalSubmit) &&
                    downloadCompleteGpuResetStateSnapshot(fiveBufferResources, outputFinalSnapshot) &&
                    !fiveBufferWorld.requiresGpuPlanetReset &&
                    !fiveBufferWorld.requiresGpuSurfaceReset &&
                    (std::abs(fiveBufferWorld.elapsedSimulationSeconds - expectedElapsedSeconds) <= 1.0e-9) &&
                    (fiveBufferWorld.completedSimulationSteps == static_cast<std::uint64_t>(microStepCount));
                render::simulation::releaseGpuSimulationResources(fiveBufferResources);
                return retryCompleted;
            };

            CompleteGpuResetStateSnapshot cleanFiveBufferLiveSnapshot{};
            if (!runFiveBufferResetPlusLiveMicroSteps(
                    ResetSubmissionOutcome::NormalSubmit, cleanFiveBufferLiveSnapshot
                )) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#134 5-buffer Reset+%ux1/60s clean baseline)\n",
                    microStepCount
                );
                return false;
            }
            for (const ResetSubmissionOutcome failureOutcome : {
                     ResetSubmissionOutcome::CancelBeforeSubmit,
                     ResetSubmissionOutcome::ExecuteGpuThenReportNullFence,
                 }) {
                CompleteGpuResetStateSnapshot retriedFiveBufferLiveSnapshot{};
                const bool fiveBufferRetryConverged =
                    runFiveBufferResetPlusLiveMicroSteps(failureOutcome, retriedFiveBufferLiveSnapshot) &&
                    areSnapshotsBitIdentical(retriedFiveBufferLiveSnapshot, cleanFiveBufferLiveSnapshot);
                if (!fiveBufferRetryConverged) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#134 5-buffer Reset+%ux1/60s retry mode=%u)\n",
                        microStepCount,
                        static_cast<unsigned>(failureOutcome)
                    );
                    return false;
                }
            }
        }
    }

    std::printf(
        "[test-gpu] #134 atomic GPU reset upload & submission rollback (planet/mantle/anchor/ledger/patch/cancel/executed-null-fence x reset, reset+1d, orbital warp, & reset+1x/3x live microsteps): PASS\n"
    );
    return true;
}

enum class PlanetReadbackMapFaultKind : std::uint8_t {
    PlanetCellsDownloadMapFailure = 0U,
    MantleLayersDownloadMapFailure = 1U,
};

const char* planetReadbackMapFaultLabel(PlanetReadbackMapFaultKind faultKind) noexcept {
    switch (faultKind) {
    case PlanetReadbackMapFaultKind::PlanetCellsDownloadMapFailure:
        return "planet-cells-download-map-failure";
    case PlanetReadbackMapFaultKind::MantleLayersDownloadMapFailure:
        return "mantle-layers-download-map-failure";
    }
    return "unknown";
}

bool arePlanetDiagnosticsBitIdentical(
    const simulation::planet::PlanetDiagnostics& firstDiagnostics,
    const simulation::planet::PlanetDiagnostics& secondDiagnostics
) noexcept {
    return simulation::time::areSimulationClocksEqual(
               firstDiagnostics.elapsedSimulationClock,
               secondDiagnostics.elapsedSimulationClock
           ) &&
           (firstDiagnostics.elapsedTimeSeconds == secondDiagnostics.elapsedTimeSeconds) &&
           (firstDiagnostics.completedStepCount == secondDiagnostics.completedStepCount) &&
           (firstDiagnostics.totalFluidMassKilograms == secondDiagnostics.totalFluidMassKilograms) &&
           (firstDiagnostics.relativeMassDrift == secondDiagnostics.relativeMassDrift) &&
           (firstDiagnostics.totalThermalEnergyJoules == secondDiagnostics.totalThermalEnergyJoules) &&
           (firstDiagnostics.totalRadiatedEnergyJoules == secondDiagnostics.totalRadiatedEnergyJoules) &&
           (firstDiagnostics.instantaneousRadiatedPowerWatts == secondDiagnostics.instantaneousRadiatedPowerWatts) &&
           (firstDiagnostics.totalAbsorbedSolarEnergyJoules == secondDiagnostics.totalAbsorbedSolarEnergyJoules) &&
           (firstDiagnostics.instantaneousAbsorbedSolarPowerWatts == secondDiagnostics.instantaneousAbsorbedSolarPowerWatts) &&
           (firstDiagnostics.relativeThermalEnergyDrift == secondDiagnostics.relativeThermalEnergyDrift) &&
           (firstDiagnostics.relativeEnergyBudgetDrift == secondDiagnostics.relativeEnergyBudgetDrift) &&
           (firstDiagnostics.totalMechanicalEnergyJoules == secondDiagnostics.totalMechanicalEnergyJoules) &&
           (firstDiagnostics.minimumTemperatureKelvin == secondDiagnostics.minimumTemperatureKelvin) &&
           (firstDiagnostics.meanTemperatureKelvin == secondDiagnostics.meanTemperatureKelvin) &&
           (firstDiagnostics.maximumTemperatureKelvin == secondDiagnostics.maximumTemperatureKelvin) &&
           (firstDiagnostics.meanSolidFraction == secondDiagnostics.meanSolidFraction) &&
           (firstDiagnostics.totalMantleThermalEnergyJoules == secondDiagnostics.totalMantleThermalEnergyJoules) &&
           (firstDiagnostics.totalMantleEnergyDeltaJoules == secondDiagnostics.totalMantleEnergyDeltaJoules) &&
           (firstDiagnostics.totalRadiogenicEnergyJoules == secondDiagnostics.totalRadiogenicEnergyJoules) &&
           (firstDiagnostics.instantaneousRadiogenicPowerWatts == secondDiagnostics.instantaneousRadiogenicPowerWatts) &&
           (firstDiagnostics.instantaneousGeothermalPowerWatts == secondDiagnostics.instantaneousGeothermalPowerWatts) &&
           (firstDiagnostics.minimumUpperMantleTemperatureKelvin == secondDiagnostics.minimumUpperMantleTemperatureKelvin) &&
           (firstDiagnostics.meanWholeMantleTemperatureKelvin == secondDiagnostics.meanWholeMantleTemperatureKelvin) &&
           (firstDiagnostics.maximumUpperMantleTemperatureKelvin == secondDiagnostics.maximumUpperMantleTemperatureKelvin) &&
           (firstDiagnostics.meanChemicalCrustThicknessMeters == secondDiagnostics.meanChemicalCrustThicknessMeters) &&
           (firstDiagnostics.meanLithosphereThicknessMeters == secondDiagnostics.meanLithosphereThicknessMeters) &&
           (firstDiagnostics.relativeCrustMantleMassDrift == secondDiagnostics.relativeCrustMantleMassDrift);
}

bool arePlanetStatesBitIdentical(
    const simulation::planet::PlanetState& firstState,
    const simulation::planet::PlanetState& secondState
) noexcept {
    return simulation::time::areSimulationClocksEqual(
               firstState.elapsedSimulationClock,
               secondState.elapsedSimulationClock
           ) &&
           (firstState.elapsedTimeSeconds == secondState.elapsedTimeSeconds) &&
           (firstState.completedStepCount == secondState.completedStepCount) &&
           (firstState.cumulativeRadiatedEnergyJoules == secondState.cumulativeRadiatedEnergyJoules) &&
           (firstState.lastInstantaneousRadiatedPowerWatts == secondState.lastInstantaneousRadiatedPowerWatts) &&
           (firstState.cumulativeAbsorbedSolarEnergyJoules == secondState.cumulativeAbsorbedSolarEnergyJoules) &&
           (firstState.lastInstantaneousAbsorbedSolarPowerWatts == secondState.lastInstantaneousAbsorbedSolarPowerWatts) &&
           (firstState.cumulativeRadiogenicEnergyJoules == secondState.cumulativeRadiogenicEnergyJoules) &&
           (firstState.lastInstantaneousRadiogenicPowerWatts == secondState.lastInstantaneousRadiogenicPowerWatts) &&
           (firstState.lastInstantaneousGeothermalPowerWatts == secondState.lastInstantaneousGeothermalPowerWatts) &&
           areVectorsBitIdentical(firstState.fluidDepthMeters, secondState.fluidDepthMeters) &&
           areVectorsBitIdentical(firstState.bedrockElevationMeters, secondState.bedrockElevationMeters) &&
           areVectorsBitIdentical(firstState.momentumComponentX, secondState.momentumComponentX) &&
           areVectorsBitIdentical(firstState.momentumComponentY, secondState.momentumComponentY) &&
           areVectorsBitIdentical(firstState.momentumComponentZ, secondState.momentumComponentZ) &&
           areVectorsBitIdentical(firstState.depthTemperatureProduct, secondState.depthTemperatureProduct) &&
           areVectorsBitIdentical(firstState.temperatureKelvin, secondState.temperatureKelvin) &&
           areVectorsBitIdentical(firstState.solidFraction, secondState.solidFraction) &&
           areVectorsBitIdentical(firstState.cellMaterialIdentifiers, secondState.cellMaterialIdentifiers) &&
           areVectorsBitIdentical(firstState.depthRateMetersPerSecond, secondState.depthRateMetersPerSecond) &&
           areVectorsBitIdentical(firstState.temperatureRateKelvinPerSecond, secondState.temperatureRateKelvinPerSecond) &&
           areVectorsBitIdentical(
               firstState.cumulativeRadiatedDepthTemperature,
               secondState.cumulativeRadiatedDepthTemperature
           ) &&
           areVectorsBitIdentical(
               firstState.outgoingLongwaveFluxWattsPerSquareMeter,
               secondState.outgoingLongwaveFluxWattsPerSquareMeter
           ) &&
           areVectorsBitIdentical(
               firstState.incomingShortwaveFluxWattsPerSquareMeter,
               secondState.incomingShortwaveFluxWattsPerSquareMeter
           ) &&
           areVectorsBitIdentical(
               firstState.cumulativeAbsorbedSolarDepthTemperature,
               secondState.cumulativeAbsorbedSolarDepthTemperature
           ) &&
           areVectorsBitIdentical(
               firstState.mantleTemperatureDeltaKelvin,
               secondState.mantleTemperatureDeltaKelvin
           ) &&
           areVectorsBitIdentical(
               firstState.lowerMantleTemperatureDeltaKelvin,
               secondState.lowerMantleTemperatureDeltaKelvin
           ) &&
           areVectorsBitIdentical(
               firstState.broadUpperMantleDeltaKelvin,
               secondState.broadUpperMantleDeltaKelvin
           ) &&
           areVectorsBitIdentical(firstState.crustThicknessMeters, secondState.crustThicknessMeters) &&
           areVectorsBitIdentical(
               firstState.basalGeothermalFluxWattsPerSquareMeter,
               secondState.basalGeothermalFluxWattsPerSquareMeter
           ) &&
           areVectorsBitIdentical(
               firstState.cumulativeRadiogenicMantleDeltaKelvin,
               secondState.cumulativeRadiogenicMantleDeltaKelvin
           ) &&
           areVectorsBitIdentical(
               firstState.cumulativeGeothermalDepthTemperature,
               secondState.cumulativeGeothermalDepthTemperature
           ) &&
           areVectorsBitIdentical(firstState.chemicalCrustThicknessMeters, secondState.chemicalCrustThicknessMeters) &&
           areVectorsBitIdentical(firstState.crustFelsicFraction, secondState.crustFelsicFraction) &&
           areVectorsBitIdentical(firstState.crustAgeSeconds, secondState.crustAgeSeconds) &&
           areVectorsBitIdentical(firstState.lithosphereThicknessMeters, secondState.lithosphereThicknessMeters) &&
           areVectorsBitIdentical(
               firstState.crustBulkDensityKilogramsPerCubicMeter,
               secondState.crustBulkDensityKilogramsPerCubicMeter
           ) &&
           areVectorsBitIdentical(
               firstState.asthenosphereLog10ViscosityPascalSeconds,
               secondState.asthenosphereLog10ViscosityPascalSeconds
           ) &&
           areVectorsBitIdentical(firstState.dynamicTopographyMeters, secondState.dynamicTopographyMeters) &&
           areVectorsBitIdentical(firstState.isostaticElevationMeters, secondState.isostaticElevationMeters) &&
           areVectorsBitIdentical(
               firstState.upperMantleDepletedMeltMassKilogramsPerSquareMeter,
               secondState.upperMantleDepletedMeltMassKilogramsPerSquareMeter
           ) &&
           areVectorsBitIdentical(
               firstState.upperMantleReplenishedFertileFraction,
               secondState.upperMantleReplenishedFertileFraction
           ) &&
           areVectorsBitIdentical(
               firstState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter,
               secondState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter
           );
}

bool verifyAtomicAsynchronousPlanetReadback142(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double oneHundredYearsSeconds = 100.0 * 365.25 * 86400.0;
    const glm::vec3 probeRayOriginMeters{0.0f, 2.0f, 0.0f};
    const glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};

    auto initializePausedPlanetFixture = [&](
        engine::world::SimulationWorldState& worldState,
        render::simulation::GpuSimulationResources& resources,
        render::simulation::SurfaceRegionPersistenceState& persistence
    ) -> bool {
        worldState = engine::world::createInitialSimulationWorld(42ULL);
        worldState.isSimulationPaused = true;
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
            return false;
        }
        worldState.requiresGpuPlanetReset = false;
        worldState.requiresGpuSurfaceReset = false;
        const auto initialWorldClock = engine::world::resolveWorldSimulationClock(worldState);
        const double initialWorldElapsedSeconds = simulation::time::toTotalSeconds(initialWorldClock);
        resources.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
        resources.activeRecordingCommandBuffer = nullptr;
        resources.protectedPreRecordPlanetBufferIndex =
            render::simulation::GpuSimulationResources::kPlanetBufferSlotCount;
        resources.preRecordPlanetClock = initialWorldClock;
        resources.preRecordPlanetElapsedSeconds = initialWorldElapsedSeconds;
        resources.preRecordPlanetStepCount = worldState.completedSimulationSteps;
        resources.gpuPlanetCommittedClock = initialWorldClock;
        resources.gpuPlanetCommittedElapsedSeconds = initialWorldElapsedSeconds;
        resources.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
        if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(resources, worldState, false)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        render::simulation::resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
        return true;
    };

    auto submitPausedFrame = [&](
        render::simulation::GpuSimulationResources& resources,
        render::simulation::SurfaceRegionPersistenceState& persistence,
        engine::world::SimulationWorldState& worldState,
        bool requestPlanetDiagnosticsReadback
    ) -> bool {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        render::simulation::dispatchFrameSimulation(
            commandBuffer,
            resources,
            persistence,
            worldState,
            0.0,
            probeRayOriginMeters,
            probeRayDirectionUnit,
            requestPlanetDiagnosticsReadback
        );
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        render::simulation::trackSubmittedFence(
            resources, persistence, submittedFence, requestPlanetDiagnosticsReadback, &worldState
        );
        return submittedFence != nullptr;
    };

    constexpr std::array<PlanetReadbackMapFaultKind, 2U> faultKinds = {
        PlanetReadbackMapFaultKind::PlanetCellsDownloadMapFailure,
        PlanetReadbackMapFaultKind::MantleLayersDownloadMapFailure,
    };

    double observedLowerMantleEvolutionKelvin = 0.0;
    double observedRecoveredEnergyBudgetDrift = 0.0;

    // Part A (#142): Reproduce the exact async readback hazard (normal t=0 async readback -> +100 y jump ->
    // inject mapping failure on (1) planet cells download buffer and (2) mantle layers download buffer ->
    // verify zero partial publication or scratch corruption -> clean subsequent async readback converges
    // bit-identically with blocking readback and energy budget drift < 1e-9).
    for (const PlanetReadbackMapFaultKind faultKind : faultKinds) {
        engine::world::SimulationWorldState worldState{};
        render::simulation::GpuSimulationResources resources{};
        render::simulation::SurfaceRegionPersistenceState persistence{};
        if (!initializePausedPlanetFixture(worldState, resources, persistence)) {
            return false;
        }

        // Step 1: Normal successful async readback at t = 0.
        if (!submitPausedFrame(resources, persistence, worldState, true)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        const bool baselinePublished =
            render::simulation::harvestCompletedPlanetReadback(resources, worldState, true);
        render::simulation::harvestCompletedProbeSlots(resources, worldState, true);
        if (!baselinePublished ||
            resources.pendingPlanetReadbackFence != nullptr ||
            resources.publishedPlanetReadbackGeneration == 0ULL ||
            worldState.lastSyncedPlanetTimeSeconds != 0.0 ||
            worldState.currentPlanetState.completedStepCount != 0ULL) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#142 %s baseline t=0): published=%d generation=%llu time=%.4f step=%llu\n",
                planetReadbackMapFaultLabel(faultKind),
                baselinePublished ? 1 : 0,
                static_cast<unsigned long long>(resources.publishedPlanetReadbackGeneration),
                worldState.lastSyncedPlanetTimeSeconds,
                static_cast<unsigned long long>(worldState.currentPlanetState.completedStepCount)
            );
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }

        const std::uint64_t baselinePublishedGeneration = resources.publishedPlanetReadbackGeneration;
        const simulation::planet::PlanetState baselinePlanetState = worldState.currentPlanetState;
        const simulation::time::SimulationClock baselineSynchronizedClock = worldState.lastSynchronizedPlanetClock;
        const double baselineSynchronizedTimeSeconds = worldState.lastSyncedPlanetTimeSeconds;
        const simulation::planet::PlanetDiagnostics baselineDiagnostics = worldState.latestPlanetDiagnostics;
        const std::vector<engine::gpu::GpuPlanetCellState> baselinePlanetScratch = resources.planetReadbackScratch;
        const std::vector<engine::gpu::GpuPlanetMantleLayerState> baselineMantleScratch =
            resources.planetMantleLayerReadbackScratch;

        // Step 2: Execute +100 y jump with async planet+mantle readback and wait for GPU copy completion.
        worldState.pendingRadiativeTimeJumpSeconds = oneHundredYearsSeconds;
        if (!submitPausedFrame(resources, persistence, worldState, true)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        if (resources.pendingPlanetReadbackFence == nullptr ||
            resources.pendingPlanetReadback.generation <= baselinePublishedGeneration) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#142 %s +100y dispatch): pendingFence=%p pendingGeneration=%llu baseline=%llu\n",
                planetReadbackMapFaultLabel(faultKind),
                static_cast<void*>(resources.pendingPlanetReadbackFence),
                static_cast<unsigned long long>(resources.pendingPlanetReadback.generation),
                static_cast<unsigned long long>(baselinePublishedGeneration)
            );
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        // Step 3: Inject failure on either the 1st buffer map (planet cells) or 2nd buffer map (mantle layers).
        SDL_GPUTransferBuffer* savedPlanetDownloadBuffer = resources.planetDownloadBuffer;
        SDL_GPUTransferBuffer* savedMantleDownloadBuffer = resources.planetMantleLayerDownloadBuffer;
        if (faultKind == PlanetReadbackMapFaultKind::PlanetCellsDownloadMapFailure) {
            resources.planetDownloadBuffer = nullptr;
        } else {
            resources.planetMantleLayerDownloadBuffer = nullptr;
        }
        const bool publishedDuringFault =
            render::simulation::harvestCompletedPlanetReadback(resources, worldState, true);
        resources.planetDownloadBuffer = savedPlanetDownloadBuffer;
        resources.planetMantleLayerDownloadBuffer = savedMantleDownloadBuffer;
        render::simulation::harvestCompletedProbeSlots(resources, worldState, true);

        const bool secondPollPublishedAfterRetirement =
            render::simulation::harvestCompletedPlanetReadback(resources, worldState, true);

        const bool stateIntactAfterFault =
            !publishedDuringFault &&
            !secondPollPublishedAfterRetirement &&
            (resources.pendingPlanetReadbackFence == nullptr) &&
            (resources.pendingPlanetReadback.generation == 0ULL) &&
            resources.deferredPlanetReadbackRequested &&
            (resources.publishedPlanetReadbackGeneration == baselinePublishedGeneration) &&
            simulation::time::areSimulationClocksEqual(
                worldState.lastSynchronizedPlanetClock, baselineSynchronizedClock
            ) &&
            (worldState.lastSyncedPlanetTimeSeconds == baselineSynchronizedTimeSeconds) &&
            arePlanetStatesBitIdentical(worldState.currentPlanetState, baselinePlanetState) &&
            arePlanetDiagnosticsBitIdentical(worldState.latestPlanetDiagnostics, baselineDiagnostics) &&
            areVectorsBitIdentical(resources.planetReadbackScratch, baselinePlanetScratch) &&
            areVectorsBitIdentical(resources.planetMantleLayerReadbackScratch, baselineMantleScratch);
        if (!stateIntactAfterFault) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#142 %s after fault): published=%d secondPoll=%d pendingFence=%p deferred=%d "
                "generation=%llu/%llu syncedTime=%.4f/%.4f stateExact=%d diagnosticsExact=%d "
                "planetScratchExact=%d mantleScratchExact=%d drift=%.3e\n",
                planetReadbackMapFaultLabel(faultKind),
                publishedDuringFault ? 1 : 0,
                secondPollPublishedAfterRetirement ? 1 : 0,
                static_cast<void*>(resources.pendingPlanetReadbackFence),
                resources.deferredPlanetReadbackRequested ? 1 : 0,
                static_cast<unsigned long long>(resources.publishedPlanetReadbackGeneration),
                static_cast<unsigned long long>(baselinePublishedGeneration),
                worldState.lastSyncedPlanetTimeSeconds,
                baselineSynchronizedTimeSeconds,
                arePlanetStatesBitIdentical(worldState.currentPlanetState, baselinePlanetState) ? 1 : 0,
                arePlanetDiagnosticsBitIdentical(worldState.latestPlanetDiagnostics, baselineDiagnostics) ? 1 : 0,
                areVectorsBitIdentical(resources.planetReadbackScratch, baselinePlanetScratch) ? 1 : 0,
                areVectorsBitIdentical(resources.planetMantleLayerReadbackScratch, baselineMantleScratch) ? 1 : 0,
                worldState.latestPlanetDiagnostics.relativeEnergyBudgetDrift
            );
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }

        // Step 3b (#142 review): Verify that submitting a frame with requestPlanetDiagnosticsReadback == true
        // and trackSubmittedFence(..., true) while a download buffer handle is unavailable does NOT arm a
        // phantom pendingPlanetReadbackFence with stale generation/clock metadata, retains deferred retry,
        // and publishes nothing if polled after restoring the buffer handle.
        if (faultKind == PlanetReadbackMapFaultKind::PlanetCellsDownloadMapFailure) {
            resources.planetDownloadBuffer = nullptr;
        } else {
            resources.planetMantleLayerDownloadBuffer = nullptr;
        }
        const bool skippedCopySubmitted = submitPausedFrame(resources, persistence, worldState, true);
        const bool phantomFenceAvoided =
            skippedCopySubmitted &&
            (resources.pendingPlanetReadbackFence == nullptr) &&
            (resources.pendingPlanetReadback.generation == 0ULL) &&
            resources.deferredPlanetReadbackRequested;
        resources.planetDownloadBuffer = savedPlanetDownloadBuffer;
        resources.planetMantleLayerDownloadBuffer = savedMantleDownloadBuffer;
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        render::simulation::harvestCompletedProbeSlots(resources, worldState, true);
        const bool skippedCopyPollPublished =
            render::simulation::harvestCompletedPlanetReadback(resources, worldState, true);
        if (!phantomFenceAvoided ||
            skippedCopyPollPublished ||
            (resources.publishedPlanetReadbackGeneration != baselinePublishedGeneration) ||
            !arePlanetStatesBitIdentical(worldState.currentPlanetState, baselinePlanetState) ||
            !arePlanetDiagnosticsBitIdentical(worldState.latestPlanetDiagnostics, baselineDiagnostics) ||
            !areVectorsBitIdentical(resources.planetReadbackScratch, baselinePlanetScratch) ||
            !areVectorsBitIdentical(resources.planetMantleLayerReadbackScratch, baselineMantleScratch)) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#142 %s skipped-copy phantom fence guard): submitted=%d pendingFence=%p "
                "deferred=%d pollPublished=%d generation=%llu/%llu\n",
                planetReadbackMapFaultLabel(faultKind),
                skippedCopySubmitted ? 1 : 0,
                static_cast<void*>(resources.pendingPlanetReadbackFence),
                resources.deferredPlanetReadbackRequested ? 1 : 0,
                skippedCopyPollPublished ? 1 : 0,
                static_cast<unsigned long long>(resources.publishedPlanetReadbackGeneration),
                static_cast<unsigned long long>(baselinePublishedGeneration)
            );
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }

        // Step 4: Clean subsequent async readback recovery (exercise explicit request on Mode A and
        // automatic deferred retry on Mode B) and verify bit-identical convergence with blocking readback.
        const bool explicitRecoveryRequest =
            (faultKind == PlanetReadbackMapFaultKind::PlanetCellsDownloadMapFailure);
        if (!submitPausedFrame(resources, persistence, worldState, explicitRecoveryRequest)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        const bool publishedOnRecovery =
            render::simulation::harvestCompletedPlanetReadback(resources, worldState, true);
        render::simulation::harvestCompletedProbeSlots(resources, worldState, true);

        double maximumLowerMantleEvolutionKelvin = 0.0;
        for (std::size_t cellIndex = 0U;
             cellIndex < worldState.currentPlanetState.lowerMantleTemperatureDeltaKelvin.size();
             ++cellIndex) {
            const double cellDifferenceKelvin = std::abs(
                worldState.currentPlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex] -
                baselinePlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex]
            );
            maximumLowerMantleEvolutionKelvin = std::max(maximumLowerMantleEvolutionKelvin, cellDifferenceKelvin);
        }
        const simulation::planet::PlanetState recoveredAsynchronousPlanetState = worldState.currentPlanetState;
        const simulation::planet::PlanetDiagnostics recoveredAsynchronousDiagnostics =
            worldState.latestPlanetDiagnostics;
        const std::uint64_t recoveredPublishedGeneration = resources.publishedPlanetReadbackGeneration;

        const bool blockingVerificationSucceeded =
            render::simulation::syncCurrentPlanetStateBlocking(resources, worldState);
        const bool recoveryConverged =
            publishedOnRecovery &&
            blockingVerificationSucceeded &&
            (resources.pendingPlanetReadbackFence == nullptr) &&
            !resources.deferredPlanetReadbackRequested &&
            (recoveredPublishedGeneration > baselinePublishedGeneration) &&
            (resources.publishedPlanetReadbackGeneration > recoveredPublishedGeneration) &&
            (std::abs(recoveredAsynchronousPlanetState.elapsedTimeSeconds - oneHundredYearsSeconds) <= 1.0e-3) &&
            (recoveredAsynchronousPlanetState.completedStepCount > 0ULL) &&
            (maximumLowerMantleEvolutionKelvin > 10.0) &&
            (std::abs(recoveredAsynchronousDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9) &&
            arePlanetStatesBitIdentical(worldState.currentPlanetState, recoveredAsynchronousPlanetState) &&
            arePlanetDiagnosticsBitIdentical(worldState.latestPlanetDiagnostics, recoveredAsynchronousDiagnostics);

        observedLowerMantleEvolutionKelvin = maximumLowerMantleEvolutionKelvin;
        observedRecoveredEnergyBudgetDrift = recoveredAsynchronousDiagnostics.relativeEnergyBudgetDrift;
        render::simulation::releaseGpuSimulationResources(resources);
        if (!recoveryConverged) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#142 %s recovery): asynchronous=%d blocking=%d generation=%llu>%llu "
                "elapsed=%.4f lowerMantleDelta=%.2f K drift=%.3e stateMatch=%d diagnosticsMatch=%d\n",
                planetReadbackMapFaultLabel(faultKind),
                publishedOnRecovery ? 1 : 0,
                blockingVerificationSucceeded ? 1 : 0,
                static_cast<unsigned long long>(recoveredPublishedGeneration),
                static_cast<unsigned long long>(baselinePublishedGeneration),
                recoveredAsynchronousPlanetState.elapsedTimeSeconds,
                maximumLowerMantleEvolutionKelvin,
                recoveredAsynchronousDiagnostics.relativeEnergyBudgetDrift,
                arePlanetStatesBitIdentical(worldState.currentPlanetState, recoveredAsynchronousPlanetState) ? 1 : 0,
                arePlanetDiagnosticsBitIdentical(
                    worldState.latestPlanetDiagnostics, recoveredAsynchronousDiagnostics
                ) ? 1 : 0
            );
            return false;
        }
    }

    // Part B (#142): Verify blocking readback (syncCurrentPlanetStateBlocking), low-level atomic mapping
    // (copyDownloadedPlanetStateAndMantle), and applyPlanetSnapshotToWorldState span validation under
    // 1st-buffer and 2nd-buffer failures so neither async nor blocking paths can ever publish mixed state.
    {
        engine::world::SimulationWorldState blockingWorld{};
        render::simulation::GpuSimulationResources blockingResources{};
        render::simulation::SurfaceRegionPersistenceState blockingPersistence{};
        if (!initializePausedPlanetFixture(blockingWorld, blockingResources, blockingPersistence)) {
            return false;
        }
        if (!render::simulation::syncCurrentPlanetStateBlocking(blockingResources, blockingWorld)) {
            render::simulation::releaseGpuSimulationResources(blockingResources);
            return false;
        }

        const std::uint64_t initialGeneration = blockingResources.publishedPlanetReadbackGeneration;
        const simulation::planet::PlanetState initialPlanetState = blockingWorld.currentPlanetState;
        const simulation::planet::PlanetDiagnostics initialDiagnostics = blockingWorld.latestPlanetDiagnostics;
        const std::vector<engine::gpu::GpuPlanetCellState> initialPlanetScratch =
            blockingResources.planetReadbackScratch;
        const std::vector<engine::gpu::GpuPlanetMantleLayerState> initialMantleScratch =
            blockingResources.planetMantleLayerReadbackScratch;

        // Advance GPU by +100 y and copy into GPU download buffers without publishing to CPU yet.
        blockingWorld.pendingRadiativeTimeJumpSeconds = oneHundredYearsSeconds;
        if (!submitPausedFrame(blockingResources, blockingPersistence, blockingWorld, true)) {
            render::simulation::releaseGpuSimulationResources(blockingResources);
            return false;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        render::simulation::harvestCompletedProbeSlots(blockingResources, blockingWorld, true);

        // Low-level copyDownloadedPlanetStateAndMantle fault injection against live +100 y download buffers:
        // sentinel destination vectors must remain bit-identical on both 1st-buffer and 2nd-buffer failures.
        const std::uint32_t planetCellByteCount =
            blockingResources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
        const std::uint32_t mantleLayerByteCount =
            blockingResources.planetCellCount *
            static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
        for (const PlanetReadbackMapFaultKind faultKind : faultKinds) {
            std::vector<engine::gpu::GpuPlanetCellState> sentinelPlanetCells = initialPlanetScratch;
            std::vector<engine::gpu::GpuPlanetMantleLayerState> sentinelMantleLayers = initialMantleScratch;

            SDL_GPUTransferBuffer* savedPlanetDownloadBuffer = blockingResources.planetDownloadBuffer;
            SDL_GPUTransferBuffer* savedMantleDownloadBuffer = blockingResources.planetMantleLayerDownloadBuffer;
            if (faultKind == PlanetReadbackMapFaultKind::PlanetCellsDownloadMapFailure) {
                blockingResources.planetDownloadBuffer = nullptr;
            } else {
                blockingResources.planetMantleLayerDownloadBuffer = nullptr;
            }

            const bool lowLevelCopySucceeded = render::simulation::copyDownloadedPlanetStateAndMantle(
                blockingResources,
                sentinelPlanetCells.data(),
                planetCellByteCount,
                sentinelMantleLayers.data(),
                mantleLayerByteCount
            );
            const bool blockingSynchronizationSucceeded =
                render::simulation::syncCurrentPlanetStateBlocking(blockingResources, blockingWorld);

            blockingResources.planetDownloadBuffer = savedPlanetDownloadBuffer;
            blockingResources.planetMantleLayerDownloadBuffer = savedMantleDownloadBuffer;

            const bool blockingFaultIntact =
                !lowLevelCopySucceeded &&
                !blockingSynchronizationSucceeded &&
                (blockingResources.publishedPlanetReadbackGeneration == initialGeneration) &&
                areVectorsBitIdentical(sentinelPlanetCells, initialPlanetScratch) &&
                areVectorsBitIdentical(sentinelMantleLayers, initialMantleScratch) &&
                arePlanetStatesBitIdentical(blockingWorld.currentPlanetState, initialPlanetState) &&
                arePlanetDiagnosticsBitIdentical(blockingWorld.latestPlanetDiagnostics, initialDiagnostics) &&
                areVectorsBitIdentical(blockingResources.planetReadbackScratch, initialPlanetScratch) &&
                areVectorsBitIdentical(blockingResources.planetMantleLayerReadbackScratch, initialMantleScratch);
            if (!blockingFaultIntact) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#142 blocking %s): copySucceeded=%d synchronizationSucceeded=%d generation=%llu/%llu\n",
                    planetReadbackMapFaultLabel(faultKind),
                    lowLevelCopySucceeded ? 1 : 0,
                    blockingSynchronizationSucceeded ? 1 : 0,
                    static_cast<unsigned long long>(blockingResources.publishedPlanetReadbackGeneration),
                    static_cast<unsigned long long>(initialGeneration)
                );
                render::simulation::releaseGpuSimulationResources(blockingResources);
                return false;
            }
        }

        // Verify applyPlanetSnapshotToWorldState rejects incomplete mantle spans without mutating worldState.
        const std::span<const engine::gpu::GpuPlanetMantleLayerState> truncatedMantleSpan{};
        const bool incompleteSnapshotApplied = render::simulation::applyPlanetSnapshotToWorldState(
            blockingWorld,
            blockingResources.planetReadbackScratch,
            truncatedMantleSpan,
            {simulation::time::makeSimulationClock(oneHundredYearsSeconds), 1ULL}
        );
        if (incompleteSnapshotApplied ||
            !arePlanetStatesBitIdentical(blockingWorld.currentPlanetState, initialPlanetState) ||
            !arePlanetDiagnosticsBitIdentical(blockingWorld.latestPlanetDiagnostics, initialDiagnostics)) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#142 incomplete mantle span guard): applied=%d\n",
                incompleteSnapshotApplied ? 1 : 0
            );
            render::simulation::releaseGpuSimulationResources(blockingResources);
            return false;
        }

        // Clean blocking synchronization control after restoring buffers must retire any pending fence and succeed.
        const bool cleanBlockingSynchronizationSucceeded =
            render::simulation::syncCurrentPlanetStateBlocking(blockingResources, blockingWorld);
        const bool cleanBlockingValid =
            cleanBlockingSynchronizationSucceeded &&
            (blockingResources.pendingPlanetReadbackFence == nullptr) &&
            (blockingResources.publishedPlanetReadbackGeneration > initialGeneration) &&
            (std::abs(blockingWorld.currentPlanetState.elapsedTimeSeconds - oneHundredYearsSeconds) <= 1.0e-3) &&
            (std::abs(blockingWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9);
        render::simulation::releaseGpuSimulationResources(blockingResources);
        if (!cleanBlockingValid) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#142 blocking clean recovery): succeeded=%d elapsed=%.4f drift=%.3e\n",
                cleanBlockingSynchronizationSucceeded ? 1 : 0,
                blockingWorld.currentPlanetState.elapsedTimeSeconds,
                blockingWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    std::printf(
        "[test-gpu] #142 atomic async & blocking planet+mantle readback (1st & 2nd map fault injection + +100y recovery: "
        "lowerMantleDelta=%.2f K, energyDrift=%.3e): PASS\n",
        observedLowerMantleEvolutionKelvin,
        observedRecoveredEnergyBudgetDrift
    );
    return true;
}

} // namespace

bool verifyInPlaceSurfaceRollback(const render::device::GraphicsDevice& graphicsDevice) {
    const bool radiative = verifySurfaceWriteRollback(graphicsDevice, false, false);
    const bool live = verifySurfaceWriteRollback(graphicsDevice, true, false);
    const bool planetOnlyReset = verifySurfaceWriteRollback(graphicsDevice, false, true);
    const bool copyUnavailable = verifySurfaceWriteRollback(graphicsDevice, true, false, true);
    return radiative && live && planetOnlyReset && copyUnavailable;
}

bool verifyAsyncPlanetReadbackSurvival(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyPlanetDepthDiagnostics(graphicsDevice)) {
        return false;
    }
    if (!verifyHudSnapshotClock(graphicsDevice)) {
        return false;
    }
    if (!verifyDeferredPlanetReadbackAcrossFrameSteps(graphicsDevice) || !verifyProbeReadbackAcrossFramePasses(graphicsDevice)) {
        return false;
    }
    if (!verifyPlanetReadbackStepDuration171(graphicsDevice) ||
        !verifyBlockingPlanetInspectionPreservesAsyncSnapshot(graphicsDevice)) {
        return false;
    }
    if (!verifyMechanicalEnergyReadbackContract121(graphicsDevice)) {
        return false;
    }
    if (!verifyAtomicGpuResetUploadAndSubmission134(graphicsDevice)) {
        return false;
    }
    if (!verifyInPlaceSurfaceRollback(graphicsDevice)) {
        return false;
    }
    if (!verifyAtomicAsynchronousPlanetReadback142(graphicsDevice)) {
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
            resetWorld.latestPlanetDiagnostics.courantFriedrichsLewyNumber != 0.0 ||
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
