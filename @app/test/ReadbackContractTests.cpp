// The planet readback suite checks atomic publication of one cell and mantle snapshot, including mechanical energy and injected staging failures (1133 lines).
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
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
#include "planet/fn/TransferPlanetSnapshot.hpp"
#include "planet/fn/ApplyPlanetSnapshot.hpp"
#include "planet/fn/ReadPlanetState.hpp"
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
        render::simulation::GpuSimulationResources& resources
    ) -> bool {
        worldState = engine::world::createInitialSimulationWorld(42ULL);
        worldState.isSimulationPaused = true;
        if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
            return false;
        }
        worldState.requiresGpuPlanetReset = false;
        const auto initialWorldClock = engine::world::resolveWorldSimulationClock(worldState);
        const double initialWorldElapsedSeconds = simulation::time::toTotalSeconds(initialWorldClock);
        resources.activeRecordingCommandBuffer = nullptr;
        resources.protectedPreRecordPlanetBufferIndex =
            render::simulation::GpuSimulationResources::kPlanetBufferSlotCount;
        resources.preRecordPlanetClock = initialWorldClock;
        resources.preRecordPlanetElapsedSeconds = initialWorldElapsedSeconds;
        resources.preRecordPlanetStepCount = worldState.completedSimulationSteps;
        resources.gpuPlanetCommittedClock = initialWorldClock;
        resources.gpuPlanetCommittedElapsedSeconds = initialWorldElapsedSeconds;
        resources.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
        return true;
    };

    auto submitPausedFrame = [&](
        render::simulation::GpuSimulationResources& resources,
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
            worldState,
            0.0,
            requestPlanetDiagnosticsReadback);
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        render::simulation::resolveGpuFrameSubmissionFence(
            resources, submittedFence);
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
        if (!initializePausedPlanetFixture(worldState, resources)) {
            return false;
        }

        // Step 1: Normal successful async readback at t = 0.
        if (!submitPausedFrame(resources, worldState, true)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        const bool baselinePublished =
            render::simulation::harvestCompletedPlanetReadback(resources, worldState, true);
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
        if (!submitPausedFrame(resources, worldState, true)) {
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
        // and trackSubmittedFence(...) while a download buffer handle is unavailable does NOT arm a
        // phantom pendingPlanetReadbackFence with stale generation/clock metadata, retains deferred retry,
        // and publishes nothing if polled after restoring the buffer handle.
        if (faultKind == PlanetReadbackMapFaultKind::PlanetCellsDownloadMapFailure) {
            resources.planetDownloadBuffer = nullptr;
        } else {
            resources.planetMantleLayerDownloadBuffer = nullptr;
        }
        const bool skippedCopySubmitted = submitPausedFrame(resources, worldState, true);
        const bool phantomFenceAvoided =
            skippedCopySubmitted &&
            (resources.pendingPlanetReadbackFence == nullptr) &&
            (resources.pendingPlanetReadback.generation == 0ULL) &&
            resources.deferredPlanetReadbackRequested;
        resources.planetDownloadBuffer = savedPlanetDownloadBuffer;
        resources.planetMantleLayerDownloadBuffer = savedMantleDownloadBuffer;
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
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
        if (!submitPausedFrame(resources, worldState, explicitRecoveryRequest)) {
            render::simulation::releaseGpuSimulationResources(resources);
            return false;
        }
        const bool publishedOnRecovery =
            render::simulation::harvestCompletedPlanetReadback(resources, worldState, true);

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
        if (!initializePausedPlanetFixture(blockingWorld, blockingResources)) {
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
        if (!submitPausedFrame(blockingResources, blockingWorld, true)) {
            render::simulation::releaseGpuSimulationResources(blockingResources);
            return false;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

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

bool verifyAsyncPlanetReadbackSurvival(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyPlanetDepthDiagnostics(graphicsDevice)) {
        return false;
    }
    if (!verifyHudSnapshotClock(graphicsDevice)) {
        return false;
    }
    if (!verifyDeferredPlanetReadbackAcrossFrameSteps(graphicsDevice)) {
        return false;
    }
    if (!verifyPlanetReadbackStepDuration171(graphicsDevice) ||
        !verifyBlockingPlanetInspectionPreservesAsyncSnapshot(graphicsDevice)) {
        return false;
    }
    if (!verifyMechanicalEnergyReadbackContract121(graphicsDevice)) {
        return false;
    }
    if (!verifyAtomicAsynchronousPlanetReadback142(graphicsDevice)) {
        return false;
    }
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    auto submitDesktopFrame = [&](bool requestPlanetSnapshot, bool pollAfterSubmit, bool waitAfterSubmit) {
        const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 0.016);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            stepSeconds,
            requestPlanetSnapshot);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence);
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

    return true;
}

} // namespace derivean::application::test
