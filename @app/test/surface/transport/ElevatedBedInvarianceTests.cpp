// The fixture pairs each initial water column with a vertically translated copy to check the hydrostatic formulation over slopes and workgroup boundaries (751 lines).
#include "surface/transport/ShallowFlowChecks.hpp"

#include "surface/transport/AdvectionMaterialFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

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

namespace derivean::application::test::surface::transport {

bool verifyElevatedBedElevationShiftInvariance131(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
    simulationWorld.planetConfiguration.turbulentBasalDragCoefficient = 0.0;
    simulationWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    simulationWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    simulationWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    simulationWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    simulationWorld.initialPlanetState =
        simulation::planet::initializePlanetState(simulationWorld.planetGrid, simulationWorld.planetConfiguration);
    simulationWorld.currentPlanetState = simulationWorld.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, simulationWorld) ||
        !uploadAdvectionTestMaterialTable(
            graphicsDevice, simulationWorld.planetConfiguration, simulationEngine, {simulation::material::MaterialIdentifier::Water}
        )) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> templateStates;
    if (!simulationEngine.downloadActiveSurfaceStates(templateStates)) {
        simulationEngine.shutdown();
        return false;
    }

    const simulation::material::MaterialIdentifier waterMaterial = simulation::material::MaterialIdentifier::Water;
    const float waterMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    const float waterThermodynamicMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(
            simulation::material::resolveThermodynamicMaterialIdentifier(waterMaterial)
        )
    );
    constexpr double waterTemperatureKelvin = 293.15;
    const double waterSpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(waterTemperatureKelvin, waterMaterial);
    const double gravityMetersPerSecondSquared =
        simulationWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double domainZeroSpacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]);
    constexpr double singleSubstepDeltaSeconds = 1.0 / 240.0;
    constexpr double subMillimeterWaterDepthMeters = 0.000125; // 0.125 mm film
    constexpr double velocityDivisionDepthFloorMeters = 0.001; // 1.0 mm production stencil denominator
    constexpr double donorTotalOutflowFraction = 0.9999;
    constexpr float elevatedBedrockMeters = 2048.0f;

    auto assignWaterColumnAtElevation = [&](engine::gpu::GpuSurfaceCellState& cell,
                                            double fluidDepthMeters,
                                            float bedrockElevationMeters,
                                            double momentumEastMetersSquaredPerSecond,
                                            double momentumNorthMetersSquaredPerSecond) {
        const double totalEnthalpy = fluidDepthMeters * waterSpecificEnthalpy;
        const float enthalpyHigh = static_cast<float>(totalEnthalpy);
        const float enthalpyLow = static_cast<float>(totalEnthalpy - static_cast<double>(enthalpyHigh));
        cell.fluidDepthMeters = static_cast<float>(fluidDepthMeters);
        cell.momentumEastMetersSquaredPerSecond = static_cast<float>(momentumEastMetersSquaredPerSecond);
        cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(momentumNorthMetersSquaredPerSecond);
        cell.temperatureKelvin = static_cast<float>(waterTemperatureKelvin);
        cell.depthTemperatureProduct = enthalpyHigh;
        cell.depthTemperatureProductLow = enthalpyLow;
        cell.depthRateMetersPerSecond = 0.0f;
        cell.temperatureRateKelvinPerSecond = 0.0f;
        cell.solidFraction = 0.0f;
        cell.bedrockElevationMeters = bedrockElevationMeters;
        cell.gpuMaterialIndex = waterMaterialIndex;
        cell.thermodynamicMaterialIndex = waterThermodynamicMaterialIndex;
    };

    auto makeAllDryStatesAtElevation = [&](float bedrockElevationMeters) {
        std::vector<engine::gpu::GpuSurfaceCellState> states = templateStates;
        for (auto& cell : states) {
            assignWaterColumnAtElevation(cell, 0.0, bedrockElevationMeters, 0.0, 0.0);
        }
        return states;
    };

    auto runSurfaceFrame = [&](double frameDeltaSeconds) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            simulationWorld,
            frameDeltaSeconds,
            glm::vec3{0.0f, 20.0f, 0.0f},
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    };

    auto computeAxisMomentumForTargetCourant = [&](double fluidDepthMeters, double targetCourantNumber) {
        const double gravityWaveSpeedMetersPerSecond =
            std::sqrt(gravityMetersPerSecondSquared * fluidDepthMeters);
        const double axisSpeedMetersPerSecond =
            targetCourantNumber * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        return std::max(fluidDepthMeters, velocityDivisionDepthFloorMeters) * axisSpeedMetersPerSecond;
    };

    struct ProbePosition {
        const char* label;
        std::uint32_t eastIndex;
        std::uint32_t northIndex;
    };
    const std::array<ProbePosition, 3> probePositions = {{
        {"interior(135,135)", 135U, 135U},
        {"singleBoundary(15,15)", 15U, 15U},
        {"dualBoundary(11,83)", 11U, 83U},
    }};

    auto sumFiveCellStencil = [](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                 std::uint32_t eastIndex,
                                 std::uint32_t northIndex,
                                 double& depthSumMetersOut,
                                 double& enthalpySumOut,
                                 float& minimumDepthMetersOut,
                                 double& maximumTemperatureErrorOut) {
        const std::array<std::pair<std::uint32_t, std::uint32_t>, 5> coordinates = {{
            {eastIndex, northIndex},
            {eastIndex + 1U, northIndex},
            {eastIndex - 1U, northIndex},
            {eastIndex, northIndex + 1U},
            {eastIndex, northIndex - 1U},
        }};
        depthSumMetersOut = 0.0;
        enthalpySumOut = 0.0;
        minimumDepthMetersOut = 1.0e30f;
        maximumTemperatureErrorOut = 0.0;
        for (const auto& coordinate : coordinates) {
            const auto& cell = states[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
            depthSumMetersOut += static_cast<double>(cell.fluidDepthMeters);
            enthalpySumOut +=
                static_cast<double>(cell.depthTemperatureProduct) +
                static_cast<double>(cell.depthTemperatureProductLow);
            minimumDepthMetersOut = std::min(minimumDepthMetersOut, cell.fluidDepthMeters);
            if (cell.fluidDepthMeters > 1.0e-7f) {
                maximumTemperatureErrorOut = std::max(
                    maximumTemperatureErrorOut,
                    std::abs(static_cast<double>(cell.temperatureKelvin) - waterTemperatureKelvin)
                );
            }
        }
    };

    // Part A: Exact external-review table on a 0.125 mm water cell surrounded by dry neighbors at z = 0 m and
    // z = 2048 m, for CFL = 0.29 and CFL = 0.45 on BOTH axes, placed inside a workgroup and directly on 16x16
    // (x = 15/16) and 12x12 (x = 11/12) workgroup boundaries.
    constexpr double reviewCourantTargets[2] = {0.29, 0.45};
    double elevatedDonorMillimeters[2] = {0.0, 0.0};
    double elevatedVolumeDrift[2] = {0.0, 0.0};
    double elevatedEnthalpyDrift[2] = {0.0, 0.0};

    for (std::size_t caseIndex = 0U; caseIndex < 2U; ++caseIndex) {
        const double targetCourantNumber = reviewCourantTargets[caseIndex];
        const double axisMomentum =
            computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, targetCourantNumber);
        const double expectedRemainingDonorDepthMeters =
            (1.0 - 2.0 * targetCourantNumber) * subMillimeterWaterDepthMeters;
        const double initialCellEnthalpy = subMillimeterWaterDepthMeters * waterSpecificEnthalpy;

        std::vector<engine::gpu::GpuSurfaceCellState> zeroElevationInitialStates = makeAllDryStatesAtElevation(0.0f);
        std::vector<engine::gpu::GpuSurfaceCellState> elevatedInitialStates =
            makeAllDryStatesAtElevation(elevatedBedrockMeters);
        for (const auto& probe : probePositions) {
            assignWaterColumnAtElevation(
                zeroElevationInitialStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)],
                subMillimeterWaterDepthMeters,
                0.0f,
                axisMomentum,
                axisMomentum
            );
            assignWaterColumnAtElevation(
                elevatedInitialStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)],
                subMillimeterWaterDepthMeters,
                elevatedBedrockMeters,
                axisMomentum,
                axisMomentum
            );
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(zeroElevationInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> zeroElevationSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(zeroElevationSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(elevatedInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> elevatedSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(elevatedSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        for (const auto& probe : probePositions) {
            double zeroDepthSum = 0.0;
            double zeroEnthalpySum = 0.0;
            float zeroMinimumDepth = 0.0f;
            double zeroMaximumTemperatureError = 0.0;
            sumFiveCellStencil(
                zeroElevationSteppedStates,
                probe.eastIndex,
                probe.northIndex,
                zeroDepthSum,
                zeroEnthalpySum,
                zeroMinimumDepth,
                zeroMaximumTemperatureError
            );

            double elevatedDepthSum = 0.0;
            double elevatedEnthalpySum = 0.0;
            float elevatedMinimumDepth = 0.0f;
            double elevatedMaximumTemperatureError = 0.0;
            sumFiveCellStencil(
                elevatedSteppedStates,
                probe.eastIndex,
                probe.northIndex,
                elevatedDepthSum,
                elevatedEnthalpySum,
                elevatedMinimumDepth,
                elevatedMaximumTemperatureError
            );

            const auto& zeroDonor = zeroElevationSteppedStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)];
            const auto& elevatedDonor = elevatedSteppedStates[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)];
            const double zeroDonorErrorMeters =
                std::abs(static_cast<double>(zeroDonor.fluidDepthMeters) - expectedRemainingDonorDepthMeters);
            const double elevatedDonorErrorMeters =
                std::abs(static_cast<double>(elevatedDonor.fluidDepthMeters) - expectedRemainingDonorDepthMeters);
            const double relativeVolumeDriftZero =
                std::abs(zeroDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
            const double relativeEnthalpyDriftZero =
                std::abs(zeroEnthalpySum - initialCellEnthalpy) / std::abs(initialCellEnthalpy);
            const double relativeVolumeDriftElevated =
                std::abs(elevatedDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
            const double relativeEnthalpyDriftElevated =
                std::abs(elevatedEnthalpySum - initialCellEnthalpy) / std::abs(initialCellEnthalpy);

            double maximumElevationShiftDepthDifference = 0.0;
            double maximumElevationShiftEnthalpyDifference = 0.0;
            const std::array<std::pair<std::uint32_t, std::uint32_t>, 5> stencilCoordinates = {{
                {probe.eastIndex, probe.northIndex},
                {probe.eastIndex + 1U, probe.northIndex},
                {probe.eastIndex - 1U, probe.northIndex},
                {probe.eastIndex, probe.northIndex + 1U},
                {probe.eastIndex, probe.northIndex - 1U},
            }};
            for (const auto& coordinate : stencilCoordinates) {
                const auto& zeroCell = zeroElevationSteppedStates[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                const auto& elevatedCell = elevatedSteppedStates[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                maximumElevationShiftDepthDifference = std::max(
                    maximumElevationShiftDepthDifference,
                    std::abs(static_cast<double>(elevatedCell.fluidDepthMeters) - static_cast<double>(zeroCell.fluidDepthMeters))
                );
                const double zeroCellEnthalpy =
                    static_cast<double>(zeroCell.depthTemperatureProduct) +
                    static_cast<double>(zeroCell.depthTemperatureProductLow);
                const double elevatedCellEnthalpy =
                    static_cast<double>(elevatedCell.depthTemperatureProduct) +
                    static_cast<double>(elevatedCell.depthTemperatureProductLow);
                maximumElevationShiftEnthalpyDifference = std::max(
                    maximumElevationShiftEnthalpyDifference,
                    std::abs(elevatedCellEnthalpy - zeroCellEnthalpy)
                );
            }

            if (probe.eastIndex == 15U && probe.northIndex == 15U) {
                elevatedDonorMillimeters[caseIndex] = static_cast<double>(elevatedDonor.fluidDepthMeters) * 1000.0;
                elevatedVolumeDrift[caseIndex] = relativeVolumeDriftElevated;
                elevatedEnthalpyDrift[caseIndex] = relativeEnthalpyDriftElevated;
            }

            if (zeroDonorErrorMeters > 1.0e-7 ||
                elevatedDonorErrorMeters > 1.0e-7 ||
                zeroMinimumDepth < 0.0f ||
                elevatedMinimumDepth < 0.0f ||
                relativeVolumeDriftZero > 1.0e-6 ||
                relativeEnthalpyDriftZero > 1.0e-6 ||
                relativeVolumeDriftElevated > 1.0e-6 ||
                relativeEnthalpyDriftElevated > 1.0e-6 ||
                maximumElevationShiftDepthDifference > 1.0e-12 ||
                maximumElevationShiftEnthalpyDifference > 1.0e-9 ||
                zeroMaximumTemperatureError > 0.05 ||
                elevatedMaximumTemperatureError > 0.05) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#131 v3 elevated flat %s CFL=%.2f): donor0=%.6f mm donor2048=%.6f mm "
                    "(exp %.6f mm) | relV0=%.3e relV2048=%.3e relH2048=%.3e | shiftDiff(h=%.3e H=%.3e)\n",
                    probe.label,
                    targetCourantNumber,
                    static_cast<double>(zeroDonor.fluidDepthMeters) * 1000.0,
                    static_cast<double>(elevatedDonor.fluidDepthMeters) * 1000.0,
                    expectedRemainingDonorDepthMeters * 1000.0,
                    relativeVolumeDriftZero,
                    relativeVolumeDriftElevated,
                    relativeEnthalpyDriftElevated,
                    maximumElevationShiftDepthDifference,
                    maximumElevationShiftEnthalpyDifference
                );
                simulationEngine.shutdown();
                return false;
            }
        }
    }

    // Part B1: Elevated sloped lake-at-rest C-property (z = 2048 m + binary-fraction slope, free surface 2048.30 m)
    // spanning both x = 11/12 and x = 15/16 workgroup boundaries over 5 fused substeps.
    double elevatedLakeMaximumDepthDriftMeters = 0.0;
    {
        std::vector<engine::gpu::GpuSurfaceCellState> lakeInitialStates =
            makeAllDryStatesAtElevation(elevatedBedrockMeters + 30.0f);
        constexpr float restingSurfaceElevationMeters = elevatedBedrockMeters + 0.30f;
        double initialLakeDepthSum = 0.0;
        double initialLakeEnthalpySum = 0.0;
        for (std::uint32_t northIndex = 10U; northIndex <= 29U; ++northIndex) {
            for (std::uint32_t eastIndex = 10U; eastIndex <= 29U; ++eastIndex) {
                const float slopeStepMeters =
                    0.015625f * static_cast<float>((eastIndex - 10U) % 8U) +
                    0.0078125f * static_cast<float>((northIndex - 10U) % 4U);
                const float cellBedrockMeters = elevatedBedrockMeters + slopeStepMeters;
                const float cellDepthMeters = restingSurfaceElevationMeters - cellBedrockMeters;
                auto& cell = lakeInitialStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                assignWaterColumnAtElevation(cell, static_cast<double>(cellDepthMeters), cellBedrockMeters, 0.0, 0.0);
                initialLakeDepthSum += static_cast<double>(cell.fluidDepthMeters);
                initialLakeEnthalpySum +=
                    static_cast<double>(cell.depthTemperatureProduct) +
                    static_cast<double>(cell.depthTemperatureProductLow);
            }
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(lakeInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(5.0 * singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> lakeSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(lakeSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        double finalLakeDepthSum = 0.0;
        double finalLakeEnthalpySum = 0.0;
        double maximumSpeedMetersPerSecond = 0.0;
        double maximumTemperatureError = 0.0;
        for (std::uint32_t northIndex = 10U; northIndex <= 29U; ++northIndex) {
            for (std::uint32_t eastIndex = 10U; eastIndex <= 29U; ++eastIndex) {
                const auto& initialCell = lakeInitialStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& steppedCell = lakeSteppedStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                elevatedLakeMaximumDepthDriftMeters = std::max(
                    elevatedLakeMaximumDepthDriftMeters,
                    std::abs(static_cast<double>(steppedCell.fluidDepthMeters) - static_cast<double>(initialCell.fluidDepthMeters))
                );
                const double speedMetersPerSecond = std::hypot(
                    static_cast<double>(steppedCell.momentumEastMetersSquaredPerSecond),
                    static_cast<double>(steppedCell.momentumNorthMetersSquaredPerSecond)
                ) / std::max(static_cast<double>(steppedCell.fluidDepthMeters), velocityDivisionDepthFloorMeters);
                maximumSpeedMetersPerSecond = std::max(maximumSpeedMetersPerSecond, speedMetersPerSecond);
                maximumTemperatureError = std::max(
                    maximumTemperatureError,
                    std::abs(static_cast<double>(steppedCell.temperatureKelvin) - waterTemperatureKelvin)
                );
                finalLakeDepthSum += static_cast<double>(steppedCell.fluidDepthMeters);
                finalLakeEnthalpySum +=
                    static_cast<double>(steppedCell.depthTemperatureProduct) +
                    static_cast<double>(steppedCell.depthTemperatureProductLow);
            }
        }
        const double lakeRelativeVolumeDrift =
            std::abs(finalLakeDepthSum - initialLakeDepthSum) / std::max(initialLakeDepthSum, 1.0e-12);
        const double lakeRelativeEnthalpyDrift =
            std::abs(finalLakeEnthalpySum - initialLakeEnthalpySum) / std::max(std::abs(initialLakeEnthalpySum), 1.0e-12);
        if (elevatedLakeMaximumDepthDriftMeters > 1.0e-6 ||
            maximumSpeedMetersPerSecond > 1.0e-5 ||
            lakeRelativeVolumeDrift > 1.0e-6 ||
            lakeRelativeEnthalpyDrift > 1.0e-6 ||
            maximumTemperatureError > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 v3 elevated sloped lake-at-rest): maxdh=%.3e m maxSpeed=%.3e m/s "
                "relV=%.3e relH=%.3e maxdT=%.4f K\n",
                elevatedLakeMaximumDepthDriftMeters,
                maximumSpeedMetersPerSecond,
                lakeRelativeVolumeDrift,
                lakeRelativeEnthalpyDrift,
                maximumTemperatureError
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part B2: Elevated sloped thin-film (0.125 mm) elevation-shift invariance (z = 0 m + slope vs z = 2048 m + slope)
    // across both 15/16 and 11/12 workgroup boundaries with downhill runoff faces and uphill blocking cliffs.
    auto buildSlopedThinFilmStates = [&](float baseElevationMeters, double targetCourantNumber) {
        std::vector<engine::gpu::GpuSurfaceCellState> states = makeAllDryStatesAtElevation(baseElevationMeters);
        const double axisMomentum =
            computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, targetCourantNumber);
        for (const auto& probe : probePositions) {
            assignWaterColumnAtElevation(
                states[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)],
                subMillimeterWaterDepthMeters,
                baseElevationMeters,
                axisMomentum,
                axisMomentum
            );
            states[flatSurfaceIndex(0U, probe.eastIndex + 1U, probe.northIndex)].bedrockElevationMeters =
                baseElevationMeters - 0.125f;
            states[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex + 1U)].bedrockElevationMeters =
                baseElevationMeters - 0.0625f;
            states[flatSurfaceIndex(0U, probe.eastIndex - 1U, probe.northIndex)].bedrockElevationMeters =
                baseElevationMeters + 0.25f;
            states[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex - 1U)].bedrockElevationMeters =
                baseElevationMeters + 0.25f;
        }
        return states;
    };

    double slopedShiftMaximumDepthDifference = 0.0;
    for (double targetCourantNumber : reviewCourantTargets) {
        const std::vector<engine::gpu::GpuSurfaceCellState> zeroSlopeInitial =
            buildSlopedThinFilmStates(0.0f, targetCourantNumber);
        const std::vector<engine::gpu::GpuSurfaceCellState> elevatedSlopeInitial =
            buildSlopedThinFilmStates(elevatedBedrockMeters, targetCourantNumber);
        const double initialCellEnthalpy = subMillimeterWaterDepthMeters * waterSpecificEnthalpy;

        if (!simulationEngine.uploadSurfaceStatesBlocking(zeroSlopeInitial)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> zeroSlopeStepped;
        if (!simulationEngine.downloadActiveSurfaceStates(zeroSlopeStepped)) {
            simulationEngine.shutdown();
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(elevatedSlopeInitial)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> elevatedSlopeStepped;
        if (!simulationEngine.downloadActiveSurfaceStates(elevatedSlopeStepped)) {
            simulationEngine.shutdown();
            return false;
        }

        for (const auto& probe : probePositions) {
            double elevatedDepthSum = 0.0;
            double elevatedEnthalpySum = 0.0;
            float elevatedMinimumDepth = 0.0f;
            double elevatedMaximumTemperatureError = 0.0;
            sumFiveCellStencil(
                elevatedSlopeStepped,
                probe.eastIndex,
                probe.northIndex,
                elevatedDepthSum,
                elevatedEnthalpySum,
                elevatedMinimumDepth,
                elevatedMaximumTemperatureError
            );
            const auto& donorCell = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex)];
            const auto& eastDownhill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex + 1U, probe.northIndex)];
            const auto& northDownhill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex + 1U)];
            const auto& westUphill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex - 1U, probe.northIndex)];
            const auto& southUphill = elevatedSlopeStepped[flatSurfaceIndex(0U, probe.eastIndex, probe.northIndex - 1U)];

            const std::array<std::pair<std::uint32_t, std::uint32_t>, 5> stencilCoordinates = {{
                {probe.eastIndex, probe.northIndex},
                {probe.eastIndex + 1U, probe.northIndex},
                {probe.eastIndex - 1U, probe.northIndex},
                {probe.eastIndex, probe.northIndex + 1U},
                {probe.eastIndex, probe.northIndex - 1U},
            }};
            for (const auto& coordinate : stencilCoordinates) {
                const auto& zeroCell = zeroSlopeStepped[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                const auto& elevatedCell = elevatedSlopeStepped[flatSurfaceIndex(0U, coordinate.first, coordinate.second)];
                slopedShiftMaximumDepthDifference = std::max(
                    slopedShiftMaximumDepthDifference,
                    std::abs(static_cast<double>(elevatedCell.fluidDepthMeters) - static_cast<double>(zeroCell.fluidDepthMeters))
                );
            }

            const double relativeVolumeDrift =
                std::abs(elevatedDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
            const double relativeEnthalpyDrift =
                std::abs(elevatedEnthalpySum - initialCellEnthalpy) / std::abs(initialCellEnthalpy);

            if (donorCell.fluidDepthMeters <= 0.0f ||
                eastDownhill.fluidDepthMeters <= 0.0f ||
                northDownhill.fluidDepthMeters <= 0.0f ||
                westUphill.fluidDepthMeters != 0.0f ||
                southUphill.fluidDepthMeters != 0.0f ||
                elevatedMinimumDepth < 0.0f ||
                slopedShiftMaximumDepthDifference > 1.0e-12 ||
                relativeVolumeDrift > 1.0e-6 ||
                relativeEnthalpyDrift > 1.0e-6 ||
                elevatedMaximumTemperatureError > 0.05) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#131 v3 elevated sloped film %s CFL=%.2f): donor=%.6f mm east=%.6f mm "
                    "north=%.6f mm west=%.6f mm south=%.6f mm shiftDiff=%.3e relV=%.3e relH=%.3e\n",
                    probe.label,
                    targetCourantNumber,
                    static_cast<double>(donorCell.fluidDepthMeters) * 1000.0,
                    static_cast<double>(eastDownhill.fluidDepthMeters) * 1000.0,
                    static_cast<double>(northDownhill.fluidDepthMeters) * 1000.0,
                    static_cast<double>(westUphill.fluidDepthMeters) * 1000.0,
                    static_cast<double>(southUphill.fluidDepthMeters) * 1000.0,
                    slopedShiftMaximumDepthDifference,
                    relativeVolumeDrift,
                    relativeEnthalpyDrift
                );
                simulationEngine.shutdown();
                return false;
            }
        }
    }

    // Part C: Mixed fast-path / slow-path adjacent workgroups at z = 2048 m AND single-substep vs fused dual-substep
    // bit-exact parity across both x = 15/16 (16x16 tile) and x = 11/12 (12x12 tile) workgroup boundaries.
    auto verifyElevatedSingleVsDualParity = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& initialStates,
                                                const char* label) -> bool {
        if (!simulationEngine.uploadSurfaceStatesBlocking(initialStates)) {
            return false;
        }
        for (int substepIndex = 0; substepIndex < 5; ++substepIndex) {
            runSurfaceFrame(singleSubstepDeltaSeconds);
        }
        std::vector<engine::gpu::GpuSurfaceCellState> singlePathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(singlePathStates)) {
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialStates)) {
            return false;
        }
        runSurfaceFrame(5.0 * singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> dualPathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(dualPathStates)) {
            return false;
        }

        double initialRegionDepthSum = 0.0;
        double initialRegionEnthalpySum = 0.0;
        double finalRegionDepthSum = 0.0;
        double finalRegionEnthalpySum = 0.0;
        std::uint32_t mismatchCount = 0U;
        float maximumDepthDifference = 0.0f;
        for (std::uint32_t northIndex = 0U; northIndex <= 104U; ++northIndex) {
            for (std::uint32_t eastIndex = 0U; eastIndex <= 48U; ++eastIndex) {
                const auto& initialCell = initialStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& singleCell = singlePathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& dualCell = dualPathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                initialRegionDepthSum += static_cast<double>(initialCell.fluidDepthMeters);
                initialRegionEnthalpySum +=
                    static_cast<double>(initialCell.depthTemperatureProduct) +
                    static_cast<double>(initialCell.depthTemperatureProductLow);
                finalRegionDepthSum += static_cast<double>(dualCell.fluidDepthMeters);
                finalRegionEnthalpySum +=
                    static_cast<double>(dualCell.depthTemperatureProduct) +
                    static_cast<double>(dualCell.depthTemperatureProductLow);
                maximumDepthDifference =
                    std::max(maximumDepthDifference, std::abs(singleCell.fluidDepthMeters - dualCell.fluidDepthMeters));
                if (std::memcmp(&singleCell, &dualCell, sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
                    ++mismatchCount;
                }
            }
        }

        const double relativeVolumeDrift =
            std::abs(finalRegionDepthSum - initialRegionDepthSum) / std::max(initialRegionDepthSum, 1.0e-12);
        const double relativeEnthalpyDrift =
            std::abs(finalRegionEnthalpySum - initialRegionEnthalpySum) / std::max(std::abs(initialRegionEnthalpySum), 1.0e-12);
        if (mismatchCount > 0U || relativeVolumeDrift > 1.0e-6 || relativeEnthalpyDrift > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 v3 elevated single vs dual %s): mismatches=%u maxDepthDiff=%.3e m "
                "relV=%.3e relH=%.3e\n",
                label,
                mismatchCount,
                maximumDepthDifference,
                relativeVolumeDrift,
                relativeEnthalpyDrift
            );
            return false;
        }
        return true;
    };

    std::vector<engine::gpu::GpuSurfaceCellState> mixedWorkgroupElevatedStates =
        makeAllDryStatesAtElevation(elevatedBedrockMeters);
    const double momentumCourant029 = computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, 0.29);
    const double momentumCourant045 = computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, 0.45);
    const double momentumCourant060 = computeAxisMomentumForTargetCourant(subMillimeterWaterDepthMeters, 0.60);
    // (15, 15) stays in fast-path WG (0,0) while (25, 15) forces adjacent WG (1,0) onto the slow path.
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 15U, 15U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant029, momentumCourant029
    );
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 25U, 15U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant060, momentumCourant060
    );
    // (11, 83) sits on 12x12 dual-substep boundary (11/12) while (21, 83) forces the east dual tile onto slow path.
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 11U, 83U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant045, momentumCourant045
    );
    assignWaterColumnAtElevation(
        mixedWorkgroupElevatedStates[flatSurfaceIndex(0U, 21U, 83U)],
        subMillimeterWaterDepthMeters, elevatedBedrockMeters, momentumCourant060, momentumCourant060
    );

    // Verify 1-substep fast/slow boundary agreement and slow-path positivity cap at z = 2048 m.
    if (!simulationEngine.uploadSurfaceStatesBlocking(mixedWorkgroupElevatedStates)) {
        simulationEngine.shutdown();
        return false;
    }
    runSurfaceFrame(singleSubstepDeltaSeconds);
    std::vector<engine::gpu::GpuSurfaceCellState> mixedSteppedOneSubstep;
    if (!simulationEngine.downloadActiveSurfaceStates(mixedSteppedOneSubstep)) {
        simulationEngine.shutdown();
        return false;
    }
    const auto& fastSlowBoundaryDonor = mixedSteppedOneSubstep[flatSurfaceIndex(0U, 15U, 15U)];
    const auto& slowPathElevatedDonor = mixedSteppedOneSubstep[flatSurfaceIndex(0U, 25U, 15U)];
    const double expectedSlowPathRemainingMeters =
        (1.0 - donorTotalOutflowFraction) * subMillimeterWaterDepthMeters;
    double fastSlowDepthSum = 0.0;
    double fastSlowEnthalpySum = 0.0;
    float fastSlowMinimumDepth = 0.0f;
    double fastSlowTemperatureError = 0.0;
    sumFiveCellStencil(
        mixedSteppedOneSubstep, 15U, 15U, fastSlowDepthSum, fastSlowEnthalpySum, fastSlowMinimumDepth, fastSlowTemperatureError
    );
    double slowClusterDepthSum = 0.0;
    double slowClusterEnthalpySum = 0.0;
    float slowClusterMinimumDepth = 0.0f;
    double slowClusterTemperatureError = 0.0;
    sumFiveCellStencil(
        mixedSteppedOneSubstep, 25U, 15U, slowClusterDepthSum, slowClusterEnthalpySum, slowClusterMinimumDepth, slowClusterTemperatureError
    );
    const double initialSingleCellEnthalpy = subMillimeterWaterDepthMeters * waterSpecificEnthalpy;
    const double fastSlowRelativeVolumeDrift =
        std::abs(fastSlowDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
    const double fastSlowRelativeEnthalpyDrift =
        std::abs(fastSlowEnthalpySum - initialSingleCellEnthalpy) / std::abs(initialSingleCellEnthalpy);
    const double slowClusterRelativeVolumeDrift =
        std::abs(slowClusterDepthSum - subMillimeterWaterDepthMeters) / subMillimeterWaterDepthMeters;
    const double slowClusterRelativeEnthalpyDrift =
        std::abs(slowClusterEnthalpySum - initialSingleCellEnthalpy) / std::abs(initialSingleCellEnthalpy);

    if (std::abs(static_cast<double>(fastSlowBoundaryDonor.fluidDepthMeters) - 0.0000525) > 1.0e-7 ||
        std::abs(static_cast<double>(slowPathElevatedDonor.fluidDepthMeters) - expectedSlowPathRemainingMeters) > 1.0e-7 ||
        slowPathElevatedDonor.fluidDepthMeters <= 0.0f ||
        fastSlowRelativeVolumeDrift > 1.0e-6 ||
        fastSlowRelativeEnthalpyDrift > 1.0e-6 ||
        slowClusterRelativeVolumeDrift > 1.0e-6 ||
        slowClusterRelativeEnthalpyDrift > 1.0e-6) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#131 v3 fast/slow WG boundary z=2048m): boundaryDonor=%.6f mm (exp 0.052500) "
            "slowDonor=%.6f mm (exp %.6f) | relV=(%.3e, %.3e) relH=(%.3e, %.3e)\n",
            static_cast<double>(fastSlowBoundaryDonor.fluidDepthMeters) * 1000.0,
            static_cast<double>(slowPathElevatedDonor.fluidDepthMeters) * 1000.0,
            expectedSlowPathRemainingMeters * 1000.0,
            fastSlowRelativeVolumeDrift,
            slowClusterRelativeVolumeDrift,
            fastSlowRelativeEnthalpyDrift,
            slowClusterRelativeEnthalpyDrift
        );
        simulationEngine.shutdown();
        return false;
    }

    const std::vector<engine::gpu::GpuSurfaceCellState> elevatedSlopedParityInitial =
        buildSlopedThinFilmStates(elevatedBedrockMeters, 0.45);
    const bool parityPassed =
        verifyElevatedSingleVsDualParity(mixedWorkgroupElevatedStates, "flat-z2048-fast-slow") &&
        verifyElevatedSingleVsDualParity(elevatedSlopedParityInitial, "sloped-z2048-CFL0.45");
    simulationEngine.shutdown();
    if (!parityPassed) {
        return false;
    }

    std::printf(
        "[test-gpu] #131 v3 elevated-bed invariance (z=2048m, 0.125mm): "
        "CFL0.29(donor=%.6f mm relV=%.2e relH=%.2e) | CFL0.45(donor=%.6f mm relV=%.2e relH=%.2e) | "
        "slopedLakeMaxDh=%.2e m | slopedShiftDiff=%.2e m | singleVsDualBitExact=1\n",
        elevatedDonorMillimeters[0], elevatedVolumeDrift[0], elevatedEnthalpyDrift[0],
        elevatedDonorMillimeters[1], elevatedVolumeDrift[1], elevatedEnthalpyDrift[1],
        elevatedLakeMaximumDepthDriftMeters,
        slopedShiftMaximumDepthDifference
    );
    return true;
}

} // namespace derivean::application::test::surface::transport
