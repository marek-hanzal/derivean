// The same donor-cell fixtures measure positivity at different Courant numbers and compare single and fused GPU steps (484 lines).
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

bool verifyDonorSumPositivityLimiterCourant131(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
    const double originalTurbulentDrag = simulationWorld.planetConfiguration.turbulentBasalDragCoefficient;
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
    const double domainZeroCellAreaSquareMeters = domainZeroSpacingMeters * domainZeroSpacingMeters;
    constexpr double singleSubstepDeltaSeconds = 1.0 / 240.0; // 0.004166667 s -> exactly 1 D0 substep
    constexpr double shallowWaterDepthMeters = 0.0012;        // 1.2 mm flat-bed water layer
    constexpr double donorTotalOutflowFraction = 0.9999;

    auto assignFlatWaterColumn = [&](engine::gpu::GpuSurfaceCellState& cell,
                                     double fluidDepthMeters,
                                     double velocityEastMetersPerSecond,
                                     double velocityNorthMetersPerSecond) {
        const double totalEnthalpy = fluidDepthMeters * waterSpecificEnthalpy;
        const float enthalpyHigh = static_cast<float>(totalEnthalpy);
        const float enthalpyLow = static_cast<float>(totalEnthalpy - static_cast<double>(enthalpyHigh));
        cell.fluidDepthMeters = static_cast<float>(fluidDepthMeters);
        cell.momentumEastMetersSquaredPerSecond = static_cast<float>(fluidDepthMeters * velocityEastMetersPerSecond);
        cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(fluidDepthMeters * velocityNorthMetersPerSecond);
        cell.temperatureKelvin = static_cast<float>(waterTemperatureKelvin);
        cell.depthTemperatureProduct = enthalpyHigh;
        cell.depthTemperatureProductLow = enthalpyLow;
        cell.depthRateMetersPerSecond = 0.0f;
        cell.temperatureRateKelvinPerSecond = 0.0f;
        cell.solidFraction = 0.0f;
        cell.bedrockElevationMeters = 0.0f;
        cell.gpuMaterialIndex = waterMaterialIndex;
        cell.thermodynamicMaterialIndex = waterThermodynamicMaterialIndex;
    };

    auto makeAllDryFlatStates = [&]() {
        std::vector<engine::gpu::GpuSurfaceCellState> states = templateStates;
        for (auto& cell : states) {
            assignFlatWaterColumn(cell, 0.0, 0.0, 0.0);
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

    auto buildUnidirectionalSlabStates = [&](double targetCourantNumber) {
        std::vector<engine::gpu::GpuSurfaceCellState> states = makeAllDryFlatStates();
        const double gravityWaveSpeedMetersPerSecond =
            std::sqrt(gravityMetersPerSecondSquared * shallowWaterDepthMeters);
        const double velocityEastMetersPerSecond =
            targetCourantNumber * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        for (std::uint32_t northIndex = 224U; northIndex <= 287U; ++northIndex) {
            for (std::uint32_t eastIndex = 224U; eastIndex <= 255U; ++eastIndex) {
                assignFlatWaterColumn(
                    states[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    shallowWaterDepthMeters,
                    velocityEastMetersPerSecond,
                    0.0
                );
            }
        }
        return states;
    };

    auto measureWindowTotals = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                   std::uint32_t minimumIndex,
                                   std::uint32_t maximumIndex,
                                   double& volumeCubicMetersOut,
                                   double& enthalpyKelvinCubicMetersOut,
                                   float& minimumDepthMetersOut,
                                   double& maximumTemperatureErrorOut) {
        volumeCubicMetersOut = 0.0;
        enthalpyKelvinCubicMetersOut = 0.0;
        minimumDepthMetersOut = 1.0e30f;
        maximumTemperatureErrorOut = 0.0;
        for (std::uint32_t northIndex = minimumIndex; northIndex <= maximumIndex; ++northIndex) {
            for (std::uint32_t eastIndex = minimumIndex; eastIndex <= maximumIndex; ++eastIndex) {
                const auto& cell = states[flatSurfaceIndex(0U, eastIndex, northIndex)];
                minimumDepthMetersOut = std::min(minimumDepthMetersOut, cell.fluidDepthMeters);
                volumeCubicMetersOut += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
                enthalpyKelvinCubicMetersOut +=
                    (static_cast<double>(cell.depthTemperatureProduct) +
                     static_cast<double>(cell.depthTemperatureProductLow)) *
                    domainZeroCellAreaSquareMeters;
                if (cell.fluidDepthMeters > 1.0e-6f) {
                    maximumTemperatureErrorOut = std::max(
                        maximumTemperatureErrorOut,
                        std::abs(static_cast<double>(cell.temperatureKelvin) - waterTemperatureKelvin)
                    );
                }
            }
        }
    };

    // Part A: Exact external-review reproduction at CFL 0.20, 0.29, and 0.40 on interface (255, 256) -> (256, 256),
    // plus CFL 0.60 crossing the 0.499 workgroup fast-path threshold to prove the exact slow-path donor-sum limiter
    // remains strictly unclipped (scale == 1.0) for 1D unidirectional flows up to CFL < 0.9999.
    constexpr double unclippedCourantTargets[4] = {0.20, 0.29, 0.40, 0.60};
    double measuredTransferredMillimeters[4] = {0.0, 0.0, 0.0, 0.0};
    double expectedTransferredMillimeters[4] = {0.0, 0.0, 0.0, 0.0};
    const double gravityWaveSpeedMetersPerSecond =
        std::sqrt(gravityMetersPerSecondSquared * shallowWaterDepthMeters);

    for (std::size_t caseIndex = 0U; caseIndex < 4U; ++caseIndex) {
        const double targetCourantNumber = unclippedCourantTargets[caseIndex];
        const double velocityEastMetersPerSecond =
            targetCourantNumber * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        const double expectedDryReceiverDepthMeters =
            (singleSubstepDeltaSeconds / domainZeroSpacingMeters) * shallowWaterDepthMeters *
            (velocityEastMetersPerSecond + 0.5 * gravityWaveSpeedMetersPerSecond);
        expectedTransferredMillimeters[caseIndex] = expectedDryReceiverDepthMeters * 1000.0;

        const std::vector<engine::gpu::GpuSurfaceCellState> initialCaseStates =
            buildUnidirectionalSlabStates(targetCourantNumber);
        double initialVolume = 0.0;
        double initialEnthalpy = 0.0;
        float initialMinimumDepth = 0.0f;
        double unusedTemperatureError = 0.0;
        measureWindowTotals(
            initialCaseStates, 200U, 300U, initialVolume, initialEnthalpy, initialMinimumDepth, unusedTemperatureError
        );

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialCaseStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);

        std::vector<engine::gpu::GpuSurfaceCellState> steppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(steppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        double finalVolume = 0.0;
        double finalEnthalpy = 0.0;
        float finalMinimumDepth = 0.0f;
        double finalMaximumTemperatureError = 0.0;
        measureWindowTotals(
            steppedStates, 200U, 300U, finalVolume, finalEnthalpy, finalMinimumDepth, finalMaximumTemperatureError
        );

        const auto& receiverCell = steppedStates[flatSurfaceIndex(0U, 256U, 256U)];
        const auto& donorCell = steppedStates[flatSurfaceIndex(0U, 255U, 256U)];
        measuredTransferredMillimeters[caseIndex] = static_cast<double>(receiverCell.fluidDepthMeters) * 1000.0;

        const double depthErrorMeters =
            std::abs(static_cast<double>(receiverCell.fluidDepthMeters) - expectedDryReceiverDepthMeters);
        const double relativeVolumeDrift =
            std::abs(finalVolume - initialVolume) / std::max(initialVolume, 1.0e-12);
        const double relativeEnthalpyDrift =
            std::abs(finalEnthalpy - initialEnthalpy) / std::max(std::abs(initialEnthalpy), 1.0e-12);

        if (depthErrorMeters > 1.0e-7 ||
            donorCell.fluidDepthMeters < 0.0f ||
            finalMinimumDepth < 0.0f ||
            relativeVolumeDrift > 1.0e-6 ||
            relativeEnthalpyDrift > 1.0e-6 ||
            finalMaximumTemperatureError > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 unclipped CFL=%.2f): receiver=%.6f mm (expected %.6f mm, err=%.3e m) | "
                "donor=%.6f mm minH=%.3e relV=%.3e relH=%.3e maxdT=%.4f K\n",
                targetCourantNumber,
                measuredTransferredMillimeters[caseIndex],
                expectedTransferredMillimeters[caseIndex],
                depthErrorMeters,
                static_cast<double>(donorCell.fluidDepthMeters) * 1000.0,
                finalMinimumDepth,
                relativeVolumeDrift,
                relativeEnthalpyDrift,
                finalMaximumTemperatureError
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part B: High-CFL unidirectional case (CFL = 1.25) actively invokes the donor-sum limiter, capping outflow at
    // 0.9999 * 1.2 mm = 1.199880 mm without negative depth or mass/enthalpy loss.
    constexpr double highUnidirectionalCourantNumber = 1.25;
    double highCourantMeasuredReceiverMillimeters = 0.0;
    const double highCourantExpectedCappedMillimeters = donorTotalOutflowFraction * shallowWaterDepthMeters * 1000.0;
    {
        const std::vector<engine::gpu::GpuSurfaceCellState> highCourantInitialStates =
            buildUnidirectionalSlabStates(highUnidirectionalCourantNumber);
        double initialVolume = 0.0;
        double initialEnthalpy = 0.0;
        float initialMinimumDepth = 0.0f;
        double unusedTemperatureError = 0.0;
        measureWindowTotals(
            highCourantInitialStates, 200U, 300U, initialVolume, initialEnthalpy, initialMinimumDepth, unusedTemperatureError
        );

        if (!simulationEngine.uploadSurfaceStatesBlocking(highCourantInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);

        std::vector<engine::gpu::GpuSurfaceCellState> highCourantSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(highCourantSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        double finalVolume = 0.0;
        double finalEnthalpy = 0.0;
        float finalMinimumDepth = 0.0f;
        double finalMaximumTemperatureError = 0.0;
        measureWindowTotals(
            highCourantSteppedStates, 200U, 300U, finalVolume, finalEnthalpy, finalMinimumDepth, finalMaximumTemperatureError
        );

        const auto& receiverCell = highCourantSteppedStates[flatSurfaceIndex(0U, 256U, 256U)];
        const auto& donorCell = highCourantSteppedStates[flatSurfaceIndex(0U, 255U, 256U)];
        highCourantMeasuredReceiverMillimeters = static_cast<double>(receiverCell.fluidDepthMeters) * 1000.0;
        const double capErrorMillimeters =
            std::abs(highCourantMeasuredReceiverMillimeters - highCourantExpectedCappedMillimeters);
        const double relativeVolumeDrift =
            std::abs(finalVolume - initialVolume) / std::max(initialVolume, 1.0e-12);
        const double relativeEnthalpyDrift =
            std::abs(finalEnthalpy - initialEnthalpy) / std::max(std::abs(initialEnthalpy), 1.0e-12);

        if (capErrorMillimeters > 1.0e-3 ||
            donorCell.fluidDepthMeters < 0.0f ||
            finalMinimumDepth < 0.0f ||
            relativeVolumeDrift > 1.0e-6 ||
            relativeEnthalpyDrift > 1.0e-6 ||
            finalMaximumTemperatureError > 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 high-CFL 1D limiter CFL=%.2f): receiver=%.6f mm (expected %.6f mm) | "
                "donor=%.6f mm minH=%.3e relV=%.3e relH=%.3e maxdT=%.4f K\n",
                highUnidirectionalCourantNumber,
                highCourantMeasuredReceiverMillimeters,
                highCourantExpectedCappedMillimeters,
                static_cast<double>(donorCell.fluidDepthMeters) * 1000.0,
                finalMinimumDepth,
                relativeVolumeDrift,
                relativeEnthalpyDrift,
                finalMaximumTemperatureError
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part C: 2D four-face high-CFL burst (CFL_east = 0.70, CFL_north = 0.70 -> sum 1.40 > 0.9999) from a single
    // isolated 1.2 mm water cell surrounded by 4 dry neighbors. All 4 outgoing faces share one donor-sum scale.
    double burstCenterRemainingMillimeters = 0.0;
    double burstRelativeVolumeDrift = 0.0;
    {
        std::vector<engine::gpu::GpuSurfaceCellState> burstInitialStates = makeAllDryFlatStates();
        const double burstAxisVelocityMetersPerSecond =
            0.70 * (domainZeroSpacingMeters / singleSubstepDeltaSeconds) - gravityWaveSpeedMetersPerSecond;
        assignFlatWaterColumn(
            burstInitialStates[flatSurfaceIndex(0U, 256U, 256U)],
            shallowWaterDepthMeters,
            burstAxisVelocityMetersPerSecond,
            burstAxisVelocityMetersPerSecond
        );

        if (!simulationEngine.uploadSurfaceStatesBlocking(burstInitialStates)) {
            simulationEngine.shutdown();
            return false;
        }
        runSurfaceFrame(singleSubstepDeltaSeconds);

        std::vector<engine::gpu::GpuSurfaceCellState> burstSteppedStates;
        if (!simulationEngine.downloadActiveSurfaceStates(burstSteppedStates)) {
            simulationEngine.shutdown();
            return false;
        }

        const auto& centerCell = burstSteppedStates[flatSurfaceIndex(0U, 256U, 256U)];
        const auto& eastCell = burstSteppedStates[flatSurfaceIndex(0U, 257U, 256U)];
        const auto& westCell = burstSteppedStates[flatSurfaceIndex(0U, 255U, 256U)];
        const auto& northCell = burstSteppedStates[flatSurfaceIndex(0U, 256U, 257U)];
        const auto& southCell = burstSteppedStates[flatSurfaceIndex(0U, 256U, 255U)];
        const double fiveCellDepthSumMeters =
            static_cast<double>(centerCell.fluidDepthMeters) +
            static_cast<double>(eastCell.fluidDepthMeters) +
            static_cast<double>(westCell.fluidDepthMeters) +
            static_cast<double>(northCell.fluidDepthMeters) +
            static_cast<double>(southCell.fluidDepthMeters);
        const double expectedRemainingMeters = (1.0 - donorTotalOutflowFraction) * shallowWaterDepthMeters;
        burstCenterRemainingMillimeters = static_cast<double>(centerCell.fluidDepthMeters) * 1000.0;
        burstRelativeVolumeDrift =
            std::abs(fiveCellDepthSumMeters - shallowWaterDepthMeters) / shallowWaterDepthMeters;

        const bool burstPassed =
            (centerCell.fluidDepthMeters > 0.0f) &&
            (std::abs(static_cast<double>(centerCell.fluidDepthMeters) - expectedRemainingMeters) < 1.0e-6) &&
            (eastCell.fluidDepthMeters > 0.0f) &&
            (westCell.fluidDepthMeters > 0.0f) &&
            (northCell.fluidDepthMeters > 0.0f) &&
            (southCell.fluidDepthMeters > 0.0f) &&
            (burstRelativeVolumeDrift < 1.0e-6);
        if (!burstPassed) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 2D 4-face burst): center=%.6f mm (exp %.6f mm) E/W/N/S=(%.5f,%.5f,%.5f,%.5f) mm relV=%.3e\n",
                burstCenterRemainingMillimeters,
                expectedRemainingMeters * 1000.0,
                static_cast<double>(eastCell.fluidDepthMeters) * 1000.0,
                static_cast<double>(westCell.fluidDepthMeters) * 1000.0,
                static_cast<double>(northCell.fluidDepthMeters) * 1000.0,
                static_cast<double>(southCell.fluidDepthMeters) * 1000.0,
                burstRelativeVolumeDrift
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Part D: Bit-exact parity between 5x SurfaceContinuumStep (dt = 1/240 s) and 1x fused 5-substep frame
    // (5/240 s = 1 SurfaceContinuumStep + 2 SurfaceContinuumStepDual) on BOTH CFL 0.29 (unclipped) and CFL 1.25
    // (donor-sum limiter actively engaged across shared tile boundaries).
    auto verifySingleVsDualBitExact = [&](double targetCourantNumber, const char* label) -> bool {
        const std::vector<engine::gpu::GpuSurfaceCellState> initialCaseStates =
            buildUnidirectionalSlabStates(targetCourantNumber);

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialCaseStates)) {
            return false;
        }
        for (int substepIndex = 0; substepIndex < 5; ++substepIndex) {
            runSurfaceFrame(singleSubstepDeltaSeconds);
        }
        std::vector<engine::gpu::GpuSurfaceCellState> singlePathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(singlePathStates)) {
            return false;
        }

        if (!simulationEngine.uploadSurfaceStatesBlocking(initialCaseStates)) {
            return false;
        }
        runSurfaceFrame(5.0 * singleSubstepDeltaSeconds);
        std::vector<engine::gpu::GpuSurfaceCellState> dualPathStates;
        if (!simulationEngine.downloadActiveSurfaceStates(dualPathStates)) {
            return false;
        }

        std::uint32_t mismatchCount = 0U;
        float maximumDepthDifference = 0.0f;
        for (std::uint32_t northIndex = 210U; northIndex <= 290U; ++northIndex) {
            for (std::uint32_t eastIndex = 210U; eastIndex <= 290U; ++eastIndex) {
                const auto& singleCell = singlePathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                const auto& dualCell = dualPathStates[flatSurfaceIndex(0U, eastIndex, northIndex)];
                maximumDepthDifference =
                    std::max(maximumDepthDifference, std::abs(singleCell.fluidDepthMeters - dualCell.fluidDepthMeters));
                if (std::memcmp(&singleCell, &dualCell, sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
                    ++mismatchCount;
                }
            }
        }
        if (mismatchCount > 0U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#131 single vs dual parity %s CFL=%.2f): mismatches=%u maxDepthDiff=%.3e m\n",
                label,
                targetCourantNumber,
                mismatchCount,
                maximumDepthDifference
            );
            return false;
        }
        return true;
    };

    // Restore physical resistance for bit-exact parity, including the thermal contribution.
    simulationWorld.planetConfiguration.turbulentBasalDragCoefficient = originalTurbulentDrag;
    const bool dualParityPassed =
        uploadAdvectionTestMaterialTable(graphicsDevice, simulationWorld.planetConfiguration, simulationEngine, {}) &&
        verifySingleVsDualBitExact(0.29, "unclipped") &&
        verifySingleVsDualBitExact(1.25, "limited");
    simulationEngine.shutdown();
    if (!dualParityPassed) {
        return false;
    }

    std::printf(
        "[test-gpu] #131 donor-sum limiter CFL sweep: "
        "CFL0.20=%.6f mm (exp %.6f) | CFL0.29=%.6f mm (exp %.6f) | CFL0.40=%.6f mm (exp %.6f) | "
        "CFL0.60=%.6f mm (exp %.6f) | CFL1.25=%.6f mm (cap %.6f) | 2Dbust(rem=%.6f mm relV=%.2e) | singleVsDualBitExact=1\n",
        measuredTransferredMillimeters[0], expectedTransferredMillimeters[0],
        measuredTransferredMillimeters[1], expectedTransferredMillimeters[1],
        measuredTransferredMillimeters[2], expectedTransferredMillimeters[2],
        measuredTransferredMillimeters[3], expectedTransferredMillimeters[3],
        highCourantMeasuredReceiverMillimeters, highCourantExpectedCappedMillimeters,
        burstCenterRemainingMillimeters, burstRelativeVolumeDrift
    );
    return true;
}

} // namespace derivean::application::test::surface::transport
