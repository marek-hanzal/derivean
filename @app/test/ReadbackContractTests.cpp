// Cohesive GPU planet readback and reset contract suite: #75 async snapshot survival/reset fencing, #121 zero-step mechanical energy datum parity, and #134 atomic GPU reset upload/submission rollback (1306 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"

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
    CommandBufferSubmissionFailure = 3U,
};

const char* resetFaultInjectionLabel(ResetFaultInjectionKind faultKind) noexcept {
    switch (faultKind) {
    case ResetFaultInjectionKind::PlanetCellsUploadFailure:
        return "planet-cells-upload";
    case ResetFaultInjectionKind::MantleLayersUploadFailure:
        return "mantle-layers-upload";
    case ResetFaultInjectionKind::AnchorInteriorUploadFailure:
        return "anchor-interior-upload";
    case ResetFaultInjectionKind::CommandBufferSubmissionFailure:
        return "command-buffer-submission";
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
        return true;
    };

    auto dispatchResetAttempt = [&](
        render::simulation::GpuSimulationResources& resources,
        render::simulation::SurfaceRegionPersistenceState& persistence,
        engine::world::SimulationWorldState& worldState,
        bool cancelCommandBufferSubmission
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
        if (cancelCommandBufferSubmission) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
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
            dispatchResetAttempt(cleanResources, cleanPersistence, cleanWorld, false) &&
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
            dispatchResetAttempt(cleanJumpResources, cleanJumpPersistence, cleanJumpWorld, false) &&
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

    // Confirm +1 day GPU cooling genuinely mutates every uploaded buffer (planet cells, mantle layers,
    // anchor interior column, and surface cells) so bitwise comparisons cannot pass trivially.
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
    if (!planetCellsChangedByJump || !mantleLayersChangedByJump ||
        !anchorInteriorChangedByJump || !surfaceCellsChangedByJump) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#134 baseline distinctiveness): planet=%d mantle=%d anchor=%d surface=%d\n",
            planetCellsChangedByJump ? 1 : 0,
            mantleLayersChangedByJump ? 1 : 0,
            anchorInteriorChangedByJump ? 1 : 0,
            surfaceCellsChangedByJump ? 1 : 0
        );
        return false;
    }

    // Exercise each upload failure individually AND command-buffer submission failure, for BOTH
    // pure Reset and same-frame Reset + 1 day Jump.
    constexpr std::array<ResetFaultInjectionKind, 4U> faultKinds = {
        ResetFaultInjectionKind::PlanetCellsUploadFailure,
        ResetFaultInjectionKind::MantleLayersUploadFailure,
        ResetFaultInjectionKind::AnchorInteriorUploadFailure,
        ResetFaultInjectionKind::CommandBufferSubmissionFailure,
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

            engine::world::resetSimulationWorld(faultWorld);
            if (includeSameFrameJump) {
                faultWorld.pendingRadiativeTimeJumpSeconds = coolingJumpDurationSeconds;
            }

            SDL_GPUTransferBuffer* savedPlanetUploadStagingBuffer = faultResources.planetUploadStagingBuffer;
            SDL_GPUTransferBuffer* savedMantleUploadStagingBuffer =
                faultResources.planetMantleLayerUploadStagingBuffer;
            SDL_GPUTransferBuffer* savedAnchorInteriorUploadBuffer =
                faultResources.surfaceAnchorInteriorUploadBuffer;

            if (faultKind == ResetFaultInjectionKind::PlanetCellsUploadFailure) {
                faultResources.planetUploadStagingBuffer = nullptr;
            } else if (faultKind == ResetFaultInjectionKind::MantleLayersUploadFailure) {
                faultResources.planetMantleLayerUploadStagingBuffer = nullptr;
            } else if (faultKind == ResetFaultInjectionKind::AnchorInteriorUploadFailure) {
                faultResources.surfaceAnchorInteriorUploadBuffer = nullptr;
            }

            const bool cancelSubmission =
                (faultKind == ResetFaultInjectionKind::CommandBufferSubmissionFailure);
            const bool faultAttemptDispatched =
                dispatchResetAttempt(faultResources, faultPersistence, faultWorld, cancelSubmission);

            faultResources.planetUploadStagingBuffer = savedPlanetUploadStagingBuffer;
            faultResources.planetMantleLayerUploadStagingBuffer = savedMantleUploadStagingBuffer;
            faultResources.surfaceAnchorInteriorUploadBuffer = savedAnchorInteriorUploadBuffer;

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
                areSnapshotsBitIdentical(afterFaultGpuSnapshot, preResetGpuSnapshot);

            if (!faultStateIntact) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#134 fault=%s jump=%d after fault): planetReset=%d surfaceReset=%d "
                    "gpuElapsed=%.4f/%.4f gpuSteps=%llu/%llu gen=%llu/%llu buf=(%u/%u,%u/%u) "
                    "pendingJump=%.1f planetBitExact=%d mantleBitExact=%d anchorBitExact=%d surfaceBitExact=%d\n",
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
                    ) ? 1 : 0
                );
                render::simulation::releaseGpuSimulationResources(faultResources);
                return false;
            }

            // Retry with healthy buffers and normal submission: must converge bit-identically to clean baseline.
            CompleteGpuResetStateSnapshot afterRetryGpuSnapshot{};
            const bool retrySucceeded =
                dispatchResetAttempt(faultResources, faultPersistence, faultWorld, false) &&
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
                    "planetBitExact=%d mantleBitExact=%d anchorBitExact=%d surfaceBitExact=%d\n",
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
                    ) ? 1 : 0
                );
                return false;
            }
        }
    }

    // Also verify the public GpuSimulationEngine desktop frame sequence (beginFrameSubmission ->
    // dispatchOrbitalTimeWarpBudget -> dispatchFrameSimulation -> cancelled submission -> retry)
    // for same-frame Reset + Orbital Warp (+1 day).
    {
        auto runDesktopOrbitalResetPlusWarp = [&](
            bool injectSubmissionFailureBeforeRetry,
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
                simulationEngine.dispatchOrbitalTimeWarpBudget(evolveCommandBuffer, orbitalWorld, 1.0 / 60.0, 32U);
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

            if (injectSubmissionFailureBeforeRetry) {
                SDL_GPUCommandBuffer* cancelledCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.beginFrameSubmission(cancelledCommandBuffer, orbitalWorld);
                simulationEngine.dispatchOrbitalTimeWarpBudget(cancelledCommandBuffer, orbitalWorld, 1.0 / 60.0, 32U);
                simulationEngine.dispatchFrameSimulation(
                    cancelledCommandBuffer,
                    orbitalWorld,
                    0.0,
                    probeRayOriginMeters,
                    probeRayDirectionUnit,
                    false
                );
                SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
                simulationEngine.trackSubmittedFence(nullptr, false, &orbitalWorld);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

                std::vector<engine::gpu::GpuPlanetCellState> afterCancelPlanetCells;
                std::vector<engine::gpu::GpuPlanetMantleLayerState> afterCancelMantleLayers;
                const bool afterCancelIntact =
                    simulationEngine.downloadActivePlanetAndMantleStates(
                        afterCancelPlanetCells, afterCancelMantleLayers
                    ) &&
                    orbitalWorld.requiresGpuPlanetReset &&
                    orbitalWorld.requiresGpuSurfaceReset &&
                    orbitalWorld.orbitalMacroEpoch == 0ULL &&
                    std::abs(orbitalWorld.pendingOrbitalWarpSeconds - coolingJumpDurationSeconds) <= 1.0e-9 &&
                    areVectorsBitIdentical(afterCancelPlanetCells, preResetPlanetCells) &&
                    areVectorsBitIdentical(afterCancelMantleLayers, preResetMantleLayers);
                if (!afterCancelIntact) {
                    simulationEngine.shutdown();
                    return false;
                }
            }

            {
                SDL_GPUCommandBuffer* submitCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.beginFrameSubmission(submitCommandBuffer, orbitalWorld);
                simulationEngine.dispatchOrbitalTimeWarpBudget(submitCommandBuffer, orbitalWorld, 1.0 / 60.0, 32U);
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
                orbitalWorld.pendingOrbitalWarpSeconds == 0.0 &&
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
        std::vector<engine::gpu::GpuPlanetCellState> retriedOrbitalPlanetCells;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> retriedOrbitalMantleLayers;
        double retriedOrbitalElapsedSeconds = 0.0;
        std::uint64_t retriedOrbitalStepCount = 0ULL;

        const bool orbitalComparisonSucceeded =
            runDesktopOrbitalResetPlusWarp(
                false,
                cleanOrbitalPlanetCells,
                cleanOrbitalMantleLayers,
                cleanOrbitalElapsedSeconds,
                cleanOrbitalStepCount
            ) &&
            runDesktopOrbitalResetPlusWarp(
                true,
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
                "[test-gpu] FAILED (#134 public GpuSimulationEngine orbital reset+warp submission rollback)\n"
            );
            return false;
        }
    }

    std::printf(
        "[test-gpu] #134 atomic GPU reset upload & submission rollback (planet/mantle/anchor/submit x reset & reset+1d + orbital warp): PASS\n"
    );
    return true;
}

} // namespace

bool verifyAsyncPlanetReadbackSurvival(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyMechanicalEnergyReadbackContract121(graphicsDevice)) {
        return false;
    }
    if (!verifyAtomicGpuResetUploadAndSubmission134(graphicsDevice)) {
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
