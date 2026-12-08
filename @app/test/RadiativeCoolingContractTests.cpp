// Cohesive GPU contract test suite for Slice 2.1 radiative cooling, #76 48-bit residual precision, #133 unified constant-forcing background/solar/sub-background/zero-background radiative balance, deep-time jump replay, and ledger conservation (1343 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "SurfaceFilmThermalContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test {

namespace {

// Reproduces #76: uniform stationary 2000 m, 2250 K molten peridotite planet across 10 s via
// FP64 CPU reference, GPU single jump, 600 x (1/60 s) live steps, and 300 x (1/30 s) live steps.
bool verifyLiveGpuRadiativeCoolingUnbiased76(const render::device::GraphicsDevice& graphicsDevice) {
    auto buildUniformStationaryWorld = []() {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        world.planetConfiguration.initialMeanTemperatureKelvin = 2250.0;
        world.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        // Isolate pure Stefan-Boltzmann cooling for the #76 radiative-residual benchmark.
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        world.initialPlanetState = derivean::simulation::planet::initializePlanetState(
            world.planetGrid,
            world.planetConfiguration
        );
        world.currentPlanetState = world.initialPlanetState;
        world.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
            world.planetGrid,
            world.planetConfiguration,
            world.initialPlanetState
        );
        return world;
    };

    constexpr double totalDurationSeconds = 10.0;

    // 1. Analytic Stefan-Boltzmann expectation for 10.0 s radiative cooling on uniform 2000 m, 2250 K planet
    //    (over 10 s, dT ~ 0.002 K << 2250 K, so P_0 * dt matches the exact integral to < 1e-5).
    const engine::world::SimulationWorldState analyticRefWorld = buildUniformStationaryWorld();
    const auto primaryProperties = derivean::simulation::material::getMaterialProperties(
        analyticRefWorld.planetConfiguration.primaryFluidMaterial
    );
    const double initialFluxWattsPerSquareMeter =
        derivean::simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
            primaryProperties.thermalEmissivity,
            2250.0,
            analyticRefWorld.planetConfiguration.spaceBackgroundTemperatureKelvin
        );
    const double referenceRadiatedJoules =
        initialFluxWattsPerSquareMeter * analyticRefWorld.planetGrid.totalSurfaceAreaSquareMeters * totalDurationSeconds;
    const double arealHeatCapacity =
        primaryProperties.referenceDensityKilogramsPerCubicMeter *
        primaryProperties.specificHeatCapacityJoulesPerKilogramKelvin *
        analyticRefWorld.planetConfiguration.referenceFluidDepthMeters;
    const double referenceMeanTemperature =
        2250.0 - (initialFluxWattsPerSquareMeter * totalDurationSeconds) / arealHeatCapacity;

    // 2. Single 10.0 s GPU radiative jump.
    engine::world::SimulationWorldState gpuJumpWorld = buildUniformStationaryWorld();
    render::simulation::GpuSimulationEngine gpuJumpEngine;
    if (!gpuJumpEngine.initialize(graphicsDevice, gpuJumpWorld)) {
        return false;
    }
    {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuJumpEngine.dispatchRadiativeTimeJump(commandBuffer, gpuJumpWorld, totalDurationSeconds);
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const bool syncedJump = gpuJumpEngine.syncCurrentPlanetStateBlocking(gpuJumpWorld);
    gpuJumpEngine.shutdown();
    if (!syncedJump) {
        return false;
    }
    const double jumpRelativeError =
        std::abs(gpuJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules - referenceRadiatedJoules) /
        referenceRadiatedJoules;
    const double jumpBudgetDrift = gpuJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;

    // 3. Live GPU steps at two different frame durations: 600 x (1/60 s) and 300 x (1/30 s).
    auto runLiveUniformPath = [&](int stepCount, double stepSeconds, double& outRadiatedJoules, double& outMeanTemp, double& outBudgetDrift) -> bool {
        engine::world::SimulationWorldState liveWorld = buildUniformStationaryWorld();
        render::simulation::GpuSimulationEngine liveEngine;
        if (!liveEngine.initialize(graphicsDevice, liveWorld)) {
            return false;
        }
        constexpr int batchSize = 60;
        for (int batchStart = 0; batchStart < stepCount; batchStart += batchSize) {
            const int batchEnd = std::min(batchStart + batchSize, stepCount);
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepIndex = batchStart; stepIndex < batchEnd; ++stepIndex) {
                const double consumed = engine::world::consumeFrameSimulationDeltaSeconds(liveWorld, stepSeconds);
                liveEngine.dispatchFrameSimulation(
                    commandBuffer,
                    liveWorld,
                    consumed,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -0.5f, -0.866f},
                    false
                );
            }
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced = liveEngine.syncCurrentPlanetStateBlocking(liveWorld);
        outRadiatedJoules = liveWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        outMeanTemp = liveWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        outBudgetDrift = liveWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
        liveEngine.shutdown();
        return synced;
    };

    double live60Radiated = 0.0, live60Temp = 0.0, live60Drift = 0.0;
    double live30Radiated = 0.0, live30Temp = 0.0, live30Drift = 0.0;
    if (!runLiveUniformPath(600, 1.0 / 60.0, live60Radiated, live60Temp, live60Drift) ||
        !runLiveUniformPath(300, 1.0 / 30.0, live30Radiated, live30Temp, live30Drift)) {
        return false;
    }

    const double live60Error = std::abs(live60Radiated - referenceRadiatedJoules) / referenceRadiatedJoules;
    const double live30Error = std::abs(live30Radiated - referenceRadiatedJoules) / referenceRadiatedJoules;
    const double live60TempError = std::abs(live60Temp - referenceMeanTemperature);
    const double live30TempError = std::abs(live30Temp - referenceMeanTemperature);

    // Signed compensated FP32 residual bounds error to < 0.5 ULP (< 2% over 10 s, 0% secular bias; vs +87.34% before).
    // Initial FP32 upload of h * (T + L_f/c_p) has <= 0.5 ULP (~3.2e-8) static quantization; dynamic drift vs jump is < 1e-9.
    if (jumpRelativeError > 0.02 || live60Error > 0.02 || live30Error > 0.02 ||
        live60TempError > 0.005 || live30TempError > 0.005 ||
        std::abs(live60Drift) > 1.0e-7 || std::abs(live30Drift) > 1.0e-7 ||
        std::abs(live60Drift - jumpBudgetDrift) > 1.0e-9 || std::abs(live30Drift - jumpBudgetDrift) > 1.0e-9) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#76 signed residual): FP64=%.6e J | gpuJump=%.6e J (err=%.2f%%, drift=%+.3e) | live60Hz=%.6e J (err=%.2f%%, drift=%+.3e) | live30Hz=%.6e J (err=%.2f%%, drift=%+.3e)\n",
            referenceRadiatedJoules,
            gpuJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules, jumpRelativeError * 100.0, jumpBudgetDrift,
            live60Radiated, live60Error * 100.0, live60Drift,
            live30Radiated, live30Error * 100.0, live30Drift
        );
        return false;
    }
    // Regression 2 (#76 review): after a +10y jump (where cumulativeRadiated >> remainingEnthalpy),
    // live 60 Hz cooling must match the independent FP64 cooling integral at BOTH 180 s and 360 s
    // checkpoints (< 1% vs FP64) with zero delay and exact ledger closure (< 1e-11 budget drift).
    {
        engine::world::SimulationWorldState postJumpWorld = buildUniformStationaryWorld();
        render::simulation::GpuSimulationEngine postJumpEngine;
        if (!postJumpEngine.initialize(graphicsDevice, postJumpWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* jumpBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            postJumpEngine.dispatchRadiativeTimeJump(jumpBuffer, postJumpWorld, 10.0 * 365.25 * 86400.0);
            SDL_SubmitGPUCommandBuffer(jumpBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!postJumpEngine.syncCurrentPlanetStateBlocking(postJumpWorld)) {
            postJumpEngine.shutdown();
            return false;
        }
        const double postJumpThermalJoules = postJumpWorld.latestPlanetDiagnostics.totalThermalEnergyJoules;
        const double postJumpRadiatedJoules = postJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        const double postJumpBudgetDrift = postJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;

        // Analytic Stefan-Boltzmann energy loss expectation from the exact post-jump GPU temperature and optical phase
        // (after +10y the column is solid Peridotite with catalog emissivity 0.94; over 180-360 s at ~400 K,
        // dT ~ 1e-5 K so A * eps_optical * sigma * (T^4 - T_space^4) * dt is exact to < 1e-5).
        const double postJumpMeanTempKelvin = postJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const auto postJumpOpticalProperties = derivean::simulation::material::getMaterialProperties(
            postJumpWorld.currentPlanetState.cellMaterialIdentifiers[0U]
        );
        const double postJumpFluxWattsPerSquareMeter =
            derivean::simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                postJumpOpticalProperties.thermalEmissivity,
                postJumpMeanTempKelvin,
                postJumpWorld.planetConfiguration.spaceBackgroundTemperatureKelvin
            );
        auto computeAnalyticExpectedLoss = [&](double intervalSeconds) -> double {
            return postJumpFluxWattsPerSquareMeter *
                   postJumpWorld.planetGrid.totalSurfaceAreaSquareMeters *
                   intervalSeconds;
        };

        const double expectedLoss180 = computeAnalyticExpectedLoss(180.0);
        const double expectedLoss360 = computeAnalyticExpectedLoss(360.0);

        auto advanceLive60HzInterval = [&](int stepCount) {
            constexpr double stepSeconds = 1.0 / 60.0;
            for (int batchStart = 0; batchStart < stepCount; batchStart += 300) {
                const int batchEnd = std::min(batchStart + 300, stepCount);
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (int stepIndex = batchStart; stepIndex < batchEnd; ++stepIndex) {
                    const double consumed = engine::world::consumeFrameSimulationDeltaSeconds(postJumpWorld, stepSeconds);
                    postJumpEngine.dispatchFrameSimulation(
                        commandBuffer, postJumpWorld, consumed,
                        glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false
                    );
                }
                SDL_SubmitGPUCommandBuffer(commandBuffer);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        };

        auto checkPostJumpCheckpoint = [&](const char* label, double expectedFp64Loss) -> bool {
            if (!postJumpEngine.syncCurrentPlanetStateBlocking(postJumpWorld)) {
                return false;
            }
            const double gpuThermalLoss =
                postJumpThermalJoules - postJumpWorld.latestPlanetDiagnostics.totalThermalEnergyJoules;
            const double gpuRadiatedGain =
                postJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules - postJumpRadiatedJoules;
            const double vsFp64Error =
                std::abs(gpuThermalLoss - expectedFp64Loss) / std::max(expectedFp64Loss, 1.0);
            const double ledgerMismatch =
                std::abs(gpuThermalLoss - gpuRadiatedGain) / std::max(expectedFp64Loss, 1.0);
            const double budgetDriftDelta =
                std::abs(postJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift - postJumpBudgetDrift);
            if (vsFp64Error > 0.005 || ledgerMismatch > 1.0e-3 || budgetDriftDelta > 1.0e-11) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#76 post-10y %s): gpuLoss=%.6e J gpuRad=%.6e J fp64=%.6e J err=%.3f%% ledger=%.3e driftDelta=%.3e\n",
                    label, gpuThermalLoss, gpuRadiatedGain, expectedFp64Loss,
                    vsFp64Error * 100.0, ledgerMismatch, budgetDriftDelta
                );
                return false;
            }
            std::printf(
                "[test-gpu] #76 post-10y %s: gpuLoss=%.6e J gpuRad=%.6e J fp64=%.6e J err=%.4f%% ledger=%.2e driftDelta=%.2e\n",
                label, gpuThermalLoss, gpuRadiatedGain, expectedFp64Loss,
                vsFp64Error * 100.0, ledgerMismatch, budgetDriftDelta
            );
            return true;
        };

        advanceLive60HzInterval(10800); // 180 s at 60 Hz
        const bool ok180 = checkPostJumpCheckpoint("180s-60Hz", expectedLoss180);
        advanceLive60HzInterval(10800); // +180 s = 360 s at 60 Hz
        const bool ok360 = ok180 && checkPostJumpCheckpoint("360s-60Hz", expectedLoss360);
        postJumpEngine.shutdown();
        if (!ok360) {
            return false;
        }
    }
    return true;
}

// Reproduces #133 and verifies the unified constant-forcing Stefan-Boltzmann radiative contract on GPU:
// 1. Exact #133 scenario: solid Peridotite at 1100 K, T_background = 1000 K, 0.1 m layer, solar/geothermal off,
//    1805.211518 s -> 1030.0 K (1 jump vs 2 half-jumps vs 8 sub-jumps, heat, flux, and energy conservation).
// 2. Near-equilibrium pure-background cooling tightly inside & outside both the legacy 1e-5 snap bound and
//    the 1e-3 Bernoulli/nonlinear boundary (verifying zero step-independent snap, linear continuity, flux, and splitting).
// 3. Solar-forced near-equilibrium cooling & warming tightly inside & outside 1e-5 and 1e-3 bounds plus
//    genuine long-time relaxation to equilibrium.
// 4. Exact T_background = 0 K cooling at both high temperature (1100 K) and sub-0.1 K (0.08 K, verifying zero 0.1 K clamp).
bool verifyBackgroundAndNearEquilibriumRadiativeContract133(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double stefanBoltzmannConstant =
        derivean::simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;

    const auto buildUniformSolidPeridotiteWorld = [](
        double initialTemperatureKelvin,
        double backgroundTemperatureKelvin,
        double thermalLayerDepthMeters,
        bool enableSolarInsolation,
        double presentSolarConstantWattsPerSquareMeter,
        double siderealAngularVelocityRadiansPerSecond
    ) {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        world.planetConfiguration.initialMeanTemperatureKelvin = initialTemperatureKelvin;
        world.planetConfiguration.referenceFluidDepthMeters = thermalLayerDepthMeters;
        world.planetConfiguration.spaceBackgroundTemperatureKelvin = backgroundTemperatureKelvin;
        world.planetConfiguration.minimumTemperatureKelvin = 0.0;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = enableSolarInsolation;
        world.planetConfiguration.astronomyConfiguration.enableTidalSpinEvolution = false;
        world.planetConfiguration.astronomyConfiguration.axialObliquityRadians = 0.0;
        world.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter =
            presentSolarConstantWattsPerSquareMeter;
        world.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond =
            siderealAngularVelocityRadiansPerSecond;
        world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        world.initialPlanetState = derivean::simulation::planet::initializePlanetState(
            world.planetGrid,
            world.planetConfiguration
        );
        if (thermalLayerDepthMeters < 1.0) {
            const double depthScale = thermalLayerDepthMeters;
            for (std::size_t cellIndex = 0U; cellIndex < world.initialPlanetState.fluidDepthMeters.size(); ++cellIndex) {
                world.initialPlanetState.fluidDepthMeters[cellIndex] *= depthScale;
                world.initialPlanetState.depthTemperatureProduct[cellIndex] *= depthScale;
            }
            world.initialPlanetState.initialTotalFluidMassKilograms *= depthScale;
            world.initialPlanetState.initialTotalThermalEnergyJoules *= depthScale;
        }
        world.currentPlanetState = world.initialPlanetState;
        world.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
            world.planetGrid,
            world.planetConfiguration,
            world.initialPlanetState
        );
        return world;
    };

    const auto runRadiativeJumpSubdivisions = [&](
        double initialTemperatureKelvin,
        double backgroundTemperatureKelvin,
        double thermalLayerDepthMeters,
        bool enableSolarInsolation,
        double presentSolarConstantWattsPerSquareMeter,
        double siderealAngularVelocityRadiansPerSecond,
        double totalDurationSeconds,
        int subdivisionCount,
        engine::world::SimulationWorldState& outputWorld,
        engine::gpu::GpuSurfaceProbeResult* outputSurfaceProbe = nullptr
    ) -> bool {
        outputWorld = buildUniformSolidPeridotiteWorld(
            initialTemperatureKelvin,
            backgroundTemperatureKelvin,
            thermalLayerDepthMeters,
            enableSolarInsolation,
            presentSolarConstantWattsPerSquareMeter,
            siderealAngularVelocityRadiansPerSecond
        );
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, outputWorld)) {
            return false;
        }
        const double subStepSeconds = totalDurationSeconds / static_cast<double>(subdivisionCount);
        for (int stepIndex = 0; stepIndex < subdivisionCount; ++stepIndex) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, outputWorld, subStepSeconds);
            SDL_SubmitGPUCommandBuffer(commandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = simulationEngine.syncCurrentPlanetStateBlocking(outputWorld);
        if (synced && outputSurfaceProbe != nullptr) {
            engine::world::switchActiveViewMode(outputWorld, engine::camera::ViewMode::SurfaceVoxels);
            outputWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 100.0f, 0.0f};
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            simulationEngine.dispatchFrameSimulation(
                commandBuffer, outputWorld, 0.0, outputWorld.cameraState.surfacePositionMeters,
                glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, false, &outputWorld);
            if (fence == nullptr) {
                return false;
            }
            simulationEngine.pollCompletedReadbacks(outputWorld, true);
            *outputSurfaceProbe = simulationEngine.latestProbeResult();
        }
        simulationEngine.shutdown();
        return synced;
    };

    const auto thermodynamicProperties = derivean::simulation::material::getMaterialProperties(
        derivean::simulation::material::makeMoltenMaterial(derivean::simulation::material::MaterialIdentifier::Peridotite)
    );
    const auto solidOpticalProperties = derivean::simulation::material::getMaterialProperties(
        derivean::simulation::material::MaterialIdentifier::Peridotite
    );
    const double volumetricHeatCapacity =
        thermodynamicProperties.referenceDensityKilogramsPerCubicMeter *
        thermodynamicProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double solidEmissivity = solidOpticalProperties.thermalEmissivity;

    // 1. Exact #133 reproduction: solid Peridotite 1100 K, T_background = 1000 K, 0.1 m layer, 1805.211518 s -> 1030 K.
    {
        constexpr double initialTemperatureKelvin = 1100.0;
        constexpr double backgroundTemperatureKelvin = 1000.0;
        constexpr double targetTemperatureKelvin = 1030.0;
        constexpr double thermalLayerDepthMeters = 0.1;
        const double coolingRateCoefficient =
            (solidEmissivity * stefanBoltzmannConstant) / (volumetricHeatCapacity * thermalLayerDepthMeters);
        const auto evaluateExactCoolingAntiderivative = [](double normalizedTemperature) {
            return 0.25 * std::log((normalizedTemperature + 1.0) / (normalizedTemperature - 1.0)) +
                   0.5 * std::atan(normalizedTemperature);
        };
        const double analyticDurationSeconds =
            (evaluateExactCoolingAntiderivative(targetTemperatureKelvin / backgroundTemperatureKelvin) -
             evaluateExactCoolingAntiderivative(initialTemperatureKelvin / backgroundTemperatureKelvin)) /
            (coolingRateCoefficient * backgroundTemperatureKelvin * backgroundTemperatureKelvin *
             backgroundTemperatureKelvin);
        if (std::abs(analyticDurationSeconds - 1805.211518) > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 analytic setup): duration=%.6f s (expected ~1805.211518 s)\n",
                analyticDurationSeconds
            );
            return false;
        }

        const double expectedOutgoingFlux =
            derivean::simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                solidEmissivity, targetTemperatureKelvin, backgroundTemperatureKelvin
            );

        engine::world::SimulationWorldState singleJumpWorld;
        engine::world::SimulationWorldState twoHalfJumpWorld;
        engine::world::SimulationWorldState eightSubJumpWorld;
        if (!runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, analyticDurationSeconds, 1, singleJumpWorld
            ) ||
            !runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, analyticDurationSeconds, 2, twoHalfJumpWorld
            ) ||
            !runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, analyticDurationSeconds, 8, eightSubJumpWorld
            )) {
            return false;
        }
        const double expectedRadiatedJoules =
            volumetricHeatCapacity * thermalLayerDepthMeters *
            singleJumpWorld.planetGrid.totalSurfaceAreaSquareMeters *
            (initialTemperatureKelvin - targetTemperatureKelvin);

        const double singleJumpTemperature = singleJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double twoHalfJumpTemperature = twoHalfJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double eightSubJumpTemperature = eightSubJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double singleRadiatedRelativeError =
            std::abs(singleJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules - expectedRadiatedJoules) /
            expectedRadiatedJoules;
        const double splitRadiatedRelativeDifference =
            std::abs(
                singleJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules -
                twoHalfJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules
            ) /
            expectedRadiatedJoules;
        const double singleOutgoingFlux = singleJumpWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U];
        const double outgoingFluxRelativeError =
            std::abs(singleOutgoingFlux - expectedOutgoingFlux) / expectedOutgoingFlux;
        const double maximumBudgetDrift = std::max({
            std::abs(singleJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(twoHalfJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(eightSubJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
        });

        std::printf(
            "[test-gpu] #133 background cooling (1100->1030 K @ T_bg=1000 K, dt=%.3f s): 1x=%.4f K | 2x=%.4f K | 8x=%.4f K | heatErr=%.4f%% | fluxErr=%.4f%% | drift=%.2e\n",
            analyticDurationSeconds,
            singleJumpTemperature,
            twoHalfJumpTemperature,
            eightSubJumpTemperature,
            singleRadiatedRelativeError * 100.0,
            outgoingFluxRelativeError * 100.0,
            maximumBudgetDrift
        );
        if (std::abs(singleJumpTemperature - targetTemperatureKelvin) > 0.01 ||
            std::abs(twoHalfJumpTemperature - targetTemperatureKelvin) > 0.01 ||
            std::abs(eightSubJumpTemperature - targetTemperatureKelvin) > 0.01 ||
            std::abs(singleJumpTemperature - twoHalfJumpTemperature) > 0.005 ||
            std::abs(singleJumpTemperature - eightSubJumpTemperature) > 0.005 ||
            singleRadiatedRelativeError > 2.0e-4 ||
            splitRadiatedRelativeDifference > 1.0e-4 ||
            outgoingFluxRelativeError > 5.0e-4 ||
            maximumBudgetDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 background cooling): 1x=%.6f K 2x=%.6f K 8x=%.6f K heatErr=%.3e splitHeat=%.3e fluxErr=%.3e drift=%.3e\n",
                singleJumpTemperature,
                twoHalfJumpTemperature,
                eightSubJumpTemperature,
                singleRadiatedRelativeError,
                splitRadiatedRelativeDifference,
                outgoingFluxRelativeError,
                maximumBudgetDrift
            );
            return false;
        }
    }

    // 1b. Sub-background continuous warming (T < T_background) with zero solar and tiny positive solar (#133 review):
    //     - Zero solar: solid Peridotite 900 K, T_bg = 1000 K, 0.1 m layer, 2149.112448 s -> 970.0 K (1x, 2x, 8x split + signed flux + radiative ledger).
    //     - Tiny solar (0.001 W/m^2, 0.1 s): continuous warming from 900 K without instantaneous pre-snap to 1000 K (1x & 2x split + thermal balance).
    {
        constexpr double initialTemperatureKelvin = 900.0;
        constexpr double backgroundTemperatureKelvin = 1000.0;
        constexpr double targetTemperatureKelvin = 970.0;
        constexpr double thermalLayerDepthMeters = 0.1;
        const double coolingRateCoefficient =
            (solidEmissivity * stefanBoltzmannConstant) / (volumetricHeatCapacity * thermalLayerDepthMeters);
        const auto evaluateExactWarmingAntiderivative = [](double normalizedTemperature) {
            return 0.25 * std::log((1.0 + normalizedTemperature) / (1.0 - normalizedTemperature)) +
                   0.5 * std::atan(normalizedTemperature);
        };
        const double analyticWarmingDurationSeconds =
            (evaluateExactWarmingAntiderivative(targetTemperatureKelvin / backgroundTemperatureKelvin) -
             evaluateExactWarmingAntiderivative(initialTemperatureKelvin / backgroundTemperatureKelvin)) /
            (coolingRateCoefficient * backgroundTemperatureKelvin * backgroundTemperatureKelvin *
             backgroundTemperatureKelvin);
        if (std::abs(analyticWarmingDurationSeconds - 2149.112448) > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 sub-background warming setup): duration=%.6f s (expected ~2149.112448 s)\n",
                analyticWarmingDurationSeconds
            );
            return false;
        }

        const double expectedSignedOutgoingFlux =
            solidEmissivity * stefanBoltzmannConstant *
            (targetTemperatureKelvin - backgroundTemperatureKelvin) *
            (targetTemperatureKelvin + backgroundTemperatureKelvin) *
            (targetTemperatureKelvin * targetTemperatureKelvin +
             backgroundTemperatureKelvin * backgroundTemperatureKelvin);

        engine::world::SimulationWorldState singleWarmWorld;
        engine::world::SimulationWorldState twoHalfWarmWorld;
        engine::world::SimulationWorldState eightSubWarmWorld;
        if (!runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, analyticWarmingDurationSeconds, 1, singleWarmWorld
            ) ||
            !runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, analyticWarmingDurationSeconds, 2, twoHalfWarmWorld
            ) ||
            !runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, analyticWarmingDurationSeconds, 8, eightSubWarmWorld
            )) {
            return false;
        }

        const double expectedThermalGainJoules =
            volumetricHeatCapacity * thermalLayerDepthMeters *
            singleWarmWorld.planetGrid.totalSurfaceAreaSquareMeters *
            (targetTemperatureKelvin - initialTemperatureKelvin);
        const double expectedRadiatedLedgerJoules = -expectedThermalGainJoules;
        const double singleWarmTemperature = singleWarmWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double twoHalfWarmTemperature = twoHalfWarmWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double eightSubWarmTemperature = eightSubWarmWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double singleWarmThermalGain =
            singleWarmWorld.latestPlanetDiagnostics.totalThermalEnergyJoules -
            singleWarmWorld.initialPlanetState.initialTotalThermalEnergyJoules;
        const double singleWarmRadiatedLedger = singleWarmWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        const double twoHalfWarmRadiatedLedger = twoHalfWarmWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        const double singleWarmThermalError =
            std::abs(singleWarmThermalGain - expectedThermalGainJoules) / expectedThermalGainJoules;
        const double singleWarmLedgerError =
            std::abs(singleWarmRadiatedLedger - expectedRadiatedLedgerJoules) / expectedThermalGainJoules;
        const double splitWarmLedgerDifference =
            std::abs(singleWarmRadiatedLedger - twoHalfWarmRadiatedLedger) / expectedThermalGainJoules;
        const double singleWarmOutgoingFlux =
            singleWarmWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U];
        const double warmFluxRelativeError =
            std::abs(singleWarmOutgoingFlux - expectedSignedOutgoingFlux) / std::abs(expectedSignedOutgoingFlux);
        const double maximumWarmBudgetDrift = std::max({
            std::abs(singleWarmWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(twoHalfWarmWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(eightSubWarmWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
        });

        std::printf(
            "[test-gpu] #133 sub-background warming (900->970 K @ T_bg=1000 K, solar=0, dt=%.3f s): 1x=%.4f K | 2x=%.4f K | 8x=%.4f K | heatErr=%.4f%% | fluxErr=%.4f%% | drift=%.2e\n",
            analyticWarmingDurationSeconds,
            singleWarmTemperature,
            twoHalfWarmTemperature,
            eightSubWarmTemperature,
            singleWarmLedgerError * 100.0,
            warmFluxRelativeError * 100.0,
            maximumWarmBudgetDrift
        );
        if (std::abs(singleWarmTemperature - targetTemperatureKelvin) > 0.01 ||
            std::abs(twoHalfWarmTemperature - targetTemperatureKelvin) > 0.01 ||
            std::abs(eightSubWarmTemperature - targetTemperatureKelvin) > 0.01 ||
            std::abs(singleWarmTemperature - twoHalfWarmTemperature) > 0.005 ||
            std::abs(singleWarmTemperature - eightSubWarmTemperature) > 0.005 ||
            singleWarmThermalError > 2.0e-4 ||
            singleWarmLedgerError > 2.0e-4 ||
            splitWarmLedgerDifference > 1.0e-4 ||
            !(singleWarmRadiatedLedger < 0.0) ||
            !(singleWarmOutgoingFlux < 0.0) ||
            warmFluxRelativeError > 5.0e-4 ||
            maximumWarmBudgetDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 sub-background zero-solar warming): 1x=%.6f K 2x=%.6f K 8x=%.6f K thermErr=%.3e ledger=%.3e (err=%.3e split=%.3e) flux=%.3e (err=%.3e) drift=%.3e\n",
                singleWarmTemperature,
                twoHalfWarmTemperature,
                eightSubWarmTemperature,
                singleWarmThermalError,
                singleWarmRadiatedLedger,
                singleWarmLedgerError,
                splitWarmLedgerDifference,
                singleWarmOutgoingFlux,
                warmFluxRelativeError,
                maximumWarmBudgetDrift
            );
            return false;
        }

        // Tiny positive solar (0.001 W/m^2) over 0.1 s from 900 K @ T_bg = 1000 K: must warm continuously (~+0.00526 K),
        // never instantaneously snap sunlit columns to 1000 K.
        constexpr double tinySolarConstantWattsPerSquareMeter = 0.001;
        constexpr double shortDurationSeconds = 0.1;
        engine::world::SimulationWorldState tinySolarSingleWorld;
        engine::world::SimulationWorldState tinySolarSplitWorld;
        engine::gpu::GpuSurfaceProbeResult surfaceProbe{};
        if (!runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                true, tinySolarConstantWattsPerSquareMeter, 7.2921159e-5, shortDurationSeconds, 1,
                tinySolarSingleWorld, &surfaceProbe
            ) ||
            !runRadiativeJumpSubdivisions(
                initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                true, tinySolarConstantWattsPerSquareMeter, 7.2921159e-5, shortDurationSeconds, 2, tinySolarSplitWorld
            )) {
            return false;
        }

        const double initialBackgroundWarmingFlux =
            solidEmissivity * stefanBoltzmannConstant *
            (backgroundTemperatureKelvin - initialTemperatureKelvin) *
            (backgroundTemperatureKelvin + initialTemperatureKelvin) *
            (backgroundTemperatureKelvin * backgroundTemperatureKelvin +
             initialTemperatureKelvin * initialTemperatureKelvin);
        const double initialStiffness =
            4.0 * coolingRateCoefficient *
            initialTemperatureKelvin * initialTemperatureKelvin * initialTemperatureKelvin *
            shortDurationSeconds;
        const double expectedShortBackgroundDeltaKelvin =
            (initialBackgroundWarmingFlux / (volumetricHeatCapacity * thermalLayerDepthMeters)) *
            shortDurationSeconds * (1.0 - 0.5 * initialStiffness);
        const double expectedShortFinalTemperatureKelvin =
            initialTemperatureKelvin + expectedShortBackgroundDeltaKelvin;
        const double expectedShortThermalGainJoules =
            volumetricHeatCapacity * thermalLayerDepthMeters *
            tinySolarSingleWorld.planetGrid.totalSurfaceAreaSquareMeters *
            expectedShortBackgroundDeltaKelvin;

        const double tinySolarSingleMeanTemperature = tinySolarSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double tinySolarSingleMaxTemperature = tinySolarSingleWorld.latestPlanetDiagnostics.maximumTemperatureKelvin;
        const double tinySolarSplitMeanTemperature = tinySolarSplitWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double tinySolarSingleThermalGain =
            tinySolarSingleWorld.latestPlanetDiagnostics.totalThermalEnergyJoules -
            tinySolarSingleWorld.initialPlanetState.initialTotalThermalEnergyJoules;
        const double tinySolarSplitThermalGain =
            tinySolarSplitWorld.latestPlanetDiagnostics.totalThermalEnergyJoules -
            tinySolarSplitWorld.initialPlanetState.initialTotalThermalEnergyJoules;
        const double tinySolarSingleAbsorbedSolar =
            tinySolarSingleWorld.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules;
        const double tinySolarSingleRadiatedLedger =
            tinySolarSingleWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        const double tinySolarGainRelativeError =
            std::abs(tinySolarSingleThermalGain - expectedShortThermalGainJoules) / expectedShortThermalGainJoules;
        const double tinySolarSplitRelativeDifference =
            std::abs(tinySolarSingleThermalGain - tinySolarSplitThermalGain) / expectedShortThermalGainJoules;
        const double tinySolarLedgerConsistencyError =
            std::abs((tinySolarSingleThermalGain + tinySolarSingleRadiatedLedger) - tinySolarSingleAbsorbedSolar) /
            expectedShortThermalGainJoules;
        const double tinySolarMaximumBudgetDrift = std::max(
            std::abs(tinySolarSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(tinySolarSplitWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift)
        );

        std::printf(
            "[test-gpu] #133 sub-background tiny-solar (900 K @ T_bg=1000 K, S=0.001 W/m^2, dt=0.1 s): mean=%.6f K max=%.6f K exp=%.6f K gainErr=%.4f%% split=%.2e drift=%.2e\n",
            tinySolarSingleMeanTemperature,
            tinySolarSingleMaxTemperature,
            expectedShortFinalTemperatureKelvin,
            tinySolarGainRelativeError * 100.0,
            tinySolarSplitRelativeDifference,
            tinySolarMaximumBudgetDrift
        );
        if (std::abs(tinySolarSingleMeanTemperature - expectedShortFinalTemperatureKelvin) > 1.0e-4 ||
            std::abs(tinySolarSingleMaxTemperature - expectedShortFinalTemperatureKelvin) > 1.0e-4 ||
            std::abs(tinySolarSplitMeanTemperature - expectedShortFinalTemperatureKelvin) > 1.0e-4 ||
            tinySolarGainRelativeError > 5.0e-4 ||
            tinySolarSplitRelativeDifference > 2.0e-4 ||
            tinySolarLedgerConsistencyError > 1.0e-5 ||
            !(tinySolarSingleAbsorbedSolar > 0.0) ||
            !(tinySolarSingleRadiatedLedger < 0.0) ||
            tinySolarMaximumBudgetDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 sub-background tiny-solar warming): mean=%.6f K max=%.6f K split=%.6f K exp=%.6f K gainErr=%.3e splitDiff=%.3e ledgerErr=%.3e solar=%.3e drift=%.3e\n",
                tinySolarSingleMeanTemperature,
                tinySolarSingleMaxTemperature,
                tinySolarSplitMeanTemperature,
                expectedShortFinalTemperatureKelvin,
                tinySolarGainRelativeError,
                tinySolarSplitRelativeDifference,
                tinySolarLedgerConsistencyError,
                tinySolarSingleAbsorbedSolar,
                tinySolarMaximumBudgetDrift
            );
            return false;
        }

        constexpr float viewportAspectRatio = 16.0f / 9.0f;
        const auto localSample = engine::world::buildFrameDiagnosticReport(
            tinySolarSingleWorld, surfaceProbe, viewportAspectRatio, 0.5f, 0.5f, 60.0
        ).inspectedVoxelColumn;
        // Above the local domain visibility limit, the crosshair uses the planet readback.
        tinySolarSingleWorld.cameraState.surfacePositionMeters.y = 60000.0f;
        tinySolarSingleWorld.cameraState.surfacePitchRadians = -0.75f;
        const auto horizonSample = engine::world::buildFrameDiagnosticReport(
            tinySolarSingleWorld, {}, viewportAspectRatio, 0.5f, 0.5f, 60.0
        ).inspectedVoxelColumn;
        const auto expectedFlux = [&](double temperatureKelvin) {
            return solidEmissivity * stefanBoltzmannConstant *
                (std::pow(temperatureKelvin, 4) - std::pow(backgroundTemperatureKelvin, 4));
        };
        const double initialFlux = tinySolarSingleWorld.initialPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U];
        const double planetFlux = tinySolarSingleWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U];
        const double initialMeanFlux = tinySolarSingleWorld.initialPlanetState.lastInstantaneousRadiatedPowerWatts /
            tinySolarSingleWorld.planetGrid.totalSurfaceAreaSquareMeters;
        // The planet readback stores the flux and temperature in FP32.
        constexpr double fluxToleranceWattsPerSquareMeter = 0.02;
        const auto matchesExpectedFlux = [&](double fluxWattsPerSquareMeter, double temperatureKelvin) {
            return std::abs(fluxWattsPerSquareMeter - expectedFlux(temperatureKelvin)) <= fluxToleranceWattsPerSquareMeter;
        };
        const bool fluxesAgree = localSample.hasValidHit && horizonSample.hasValidHit &&
            localSample.temperatureKelvin > initialTemperatureKelvin &&
            matchesExpectedFlux(initialFlux, initialTemperatureKelvin) &&
            std::abs(initialMeanFlux - initialFlux) <= fluxToleranceWattsPerSquareMeter &&
            matchesExpectedFlux(planetFlux, tinySolarSingleWorld.currentPlanetState.temperatureKelvin[0U]) &&
            matchesExpectedFlux(localSample.outgoingLongwaveFluxWattsPerSquareMeter, localSample.temperatureKelvin) &&
            matchesExpectedFlux(horizonSample.outgoingLongwaveFluxWattsPerSquareMeter, horizonSample.temperatureKelvin);
        std::printf(
            "[test-gpu] #133 signed longwave flux (W/m^2): initial=%.3f gpu=%.3f local=%.3f horizon=%.3f hits=%d/%d (%s)\n",
            initialFlux, planetFlux, localSample.outgoingLongwaveFluxWattsPerSquareMeter,
            horizonSample.outgoingLongwaveFluxWattsPerSquareMeter, localSample.hasValidHit, horizonSample.hasValidHit,
            fluxesAgree ? "PASS" : "FAIL"
        );
        if (!fluxesAgree) {
            return false;
        }
    }

    // 2. Near-equilibrium pure-background cooling tightly inside & outside legacy 1e-5 snap bound and 1e-3 Bernoulli boundary.
    {
        constexpr double backgroundTemperatureKelvin = 1000.0;
        constexpr double thermalLayerDepthMeters = 0.1;
        constexpr double durationSeconds = 10.0;
        const double coolingRateCoefficient =
            (solidEmissivity * stefanBoltzmannConstant) / (volumetricHeatCapacity * thermalLayerDepthMeters);
        const double dimensionlessTime =
            coolingRateCoefficient * backgroundTemperatureKelvin * backgroundTemperatureKelvin *
            backgroundTemperatureKelvin * durationSeconds;
        const double exponentialComplement = -std::expm1(-4.0 * dimensionlessTime);
        constexpr std::array<double, 5> deviationCases = {5.0e-6, 9.5e-6, 1.05e-5, 9.8e-4, 1.02e-3};
        std::array<double, 5> measuredRadiatedJoules{};

        for (std::size_t caseIndex = 0U; caseIndex < deviationCases.size(); ++caseIndex) {
            const double normalizedDeviation = deviationCases[caseIndex];
            const double initialTemperatureKelvin = backgroundTemperatureKelvin * (1.0 + normalizedDeviation);
            engine::world::SimulationWorldState singleJumpWorld;
            engine::world::SimulationWorldState twoHalfJumpWorld;
            if (!runRadiativeJumpSubdivisions(
                    initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                    false, 0.0, 7.2921159e-5, durationSeconds, 1, singleJumpWorld
                ) ||
                !runRadiativeJumpSubdivisions(
                    initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                    false, 0.0, 7.2921159e-5, durationSeconds, 2, twoHalfJumpWorld
                )) {
                return false;
            }

            // Use the FP32-represented starting temperature for the exact expected delta so FP32 input quantization
            // at 1000.005 K does not mask genuine solver accuracy.
            const double uploadedInitialTemperature = static_cast<double>(static_cast<float>(initialTemperatureKelvin));
            const double uploadedDeviation =
                (uploadedInitialTemperature - backgroundTemperatureKelvin) / backgroundTemperatureKelvin;
            const double expectedTemperatureDropKelvin =
                (uploadedInitialTemperature - backgroundTemperatureKelvin) *
                (exponentialComplement * (1.0 + 1.5 * uploadedDeviation)) /
                (1.0 + 1.5 * uploadedDeviation * exponentialComplement);
            const double expectedRadiatedJoules =
                volumetricHeatCapacity * thermalLayerDepthMeters *
                singleJumpWorld.planetGrid.totalSurfaceAreaSquareMeters *
                expectedTemperatureDropKelvin;
            const double actualRadiatedSingle = singleJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
            const double actualRadiatedSplit = twoHalfJumpWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
            measuredRadiatedJoules[caseIndex] = actualRadiatedSingle;

            const double finalTemperatureKelvin = singleJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
            const double expectedFinalOutgoingFlux =
                derivean::simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                    solidEmissivity, finalTemperatureKelvin, backgroundTemperatureKelvin
                );
            const double actualFinalOutgoingFlux =
                singleJumpWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U];
            const double radiatedRelativeError =
                std::abs(actualRadiatedSingle - expectedRadiatedJoules) / expectedRadiatedJoules;
            const double splitRelativeDifference =
                std::abs(actualRadiatedSingle - actualRadiatedSplit) / expectedRadiatedJoules;
            const double fluxRelativeError =
                std::abs(actualFinalOutgoingFlux - expectedFinalOutgoingFlux) /
                std::max(expectedFinalOutgoingFlux, 1.0e-12);
            const double budgetDrift = std::max(
                std::abs(singleJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
                std::abs(twoHalfJumpWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift)
            );
            const bool snappedPrematurely =
                (finalTemperatureKelvin - backgroundTemperatureKelvin) <
                0.95 * (uploadedInitialTemperature - backgroundTemperatureKelvin);

            if (snappedPrematurely || radiatedRelativeError > 0.015 || splitRelativeDifference > 0.005 ||
                fluxRelativeError > 0.01 || budgetDrift > 1.0e-7) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#133 near-eq background eta=%.2e): T=%.6f K (snapped=%d) radErr=%.3e split=%.3e fluxErr=%.3e drift=%.3e\n",
                    normalizedDeviation,
                    finalTemperatureKelvin,
                    snappedPrematurely ? 1 : 0,
                    radiatedRelativeError,
                    splitRelativeDifference,
                    fluxRelativeError,
                    budgetDrift
                );
                return false;
            }
        }

        const double legacyBoundaryRatio = measuredRadiatedJoules[2] / measuredRadiatedJoules[1];
        const double expectedLegacyRatio = 1.05e-5 / 9.5e-6;
        const double bernoulliBoundaryRatio = measuredRadiatedJoules[4] / measuredRadiatedJoules[3];
        const double expectedBernoulliRatio = 1.02e-3 / 9.8e-4;
        std::printf(
            "[test-gpu] #133 near-eq background boundaries: ratio(1.05e-5/9.5e-6)=%.4f (exp %.4f) | ratio(1.02e-3/9.8e-4)=%.4f (exp %.4f)\n",
            legacyBoundaryRatio, expectedLegacyRatio, bernoulliBoundaryRatio, expectedBernoulliRatio
        );
        if (std::abs(legacyBoundaryRatio - expectedLegacyRatio) / expectedLegacyRatio > 0.03 ||
            std::abs(bernoulliBoundaryRatio - expectedBernoulliRatio) / expectedBernoulliRatio > 0.01) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 near-eq background continuity): legacyRatio=%.4f bernoulliRatio=%.4f\n",
                legacyBoundaryRatio,
                bernoulliBoundaryRatio
            );
            return false;
        }
    }

    // 3. Solar-forced near-equilibrium cooling & warming tightly inside and outside 1e-5 and 1e-3 bounds + asymptotic equilibrium relaxation.
    {
        constexpr double backgroundTemperatureKelvin = derivean::simulation::material::cosmicMicrowaveBackgroundTemperatureKelvin;
        constexpr double thermalLayerDepthMeters = 1.0;
        constexpr double presentSolarConstant = 25000.0;
        constexpr double fastSiderealAngularVelocity = (2.0 * std::numbers::pi) / 3600.0;

        const engine::world::SimulationWorldState probeWorld = buildUniformSolidPeridotiteWorld(
            600.0, backgroundTemperatureKelvin, thermalLayerDepthMeters, true, presentSolarConstant, fastSiderealAngularVelocity
        );
        const auto astronomyState = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
            probeWorld.planetConfiguration.astronomyConfiguration, 0.0
        );
        const double solarDaySeconds = astronomyState.solarDaySeconds;
        const double twoSolarDaysSeconds = 2.0 * solarDaySeconds;

        std::uint32_t equatorialCellIndex = 0U;
        double smallestAbsoluteSineLatitude = 2.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < probeWorld.planetGrid.totalCellCount; ++cellIndex) {
            const double absoluteSineLatitude = std::abs(probeWorld.planetGrid.cellDirections[cellIndex].coordinateY);
            if (absoluteSineLatitude < smallestAbsoluteSineLatitude) {
                smallestAbsoluteSineLatitude = absoluteSineLatitude;
                equatorialCellIndex = cellIndex;
            }
        }
        const double equatorialCosineLatitude =
            std::sqrt(std::max(0.0, 1.0 - smallestAbsoluteSineLatitude * smallestAbsoluteSineLatitude));
        const double solidLinearAlbedo =
            derivean::simulation::material::computeSurfaceSolarAlbedo(solidOpticalProperties);
        const double absorbedDailyMeanSolarFlux =
            (1.0 - solidLinearAlbedo) * astronomyState.solarConstantWattsPerSquareMeter *
            (equatorialCosineLatitude / std::numbers::pi);
        const double backgroundFourth =
            backgroundTemperatureKelvin * backgroundTemperatureKelvin *
            backgroundTemperatureKelvin * backgroundTemperatureKelvin;
        const double solarEquilibriumTemperatureKelvin = std::pow(
            backgroundFourth + absorbedDailyMeanSolarFlux / (solidEmissivity * stefanBoltzmannConstant),
            0.25
        );
        const double coolingRateCoefficient =
            (solidEmissivity * stefanBoltzmannConstant) / (volumetricHeatCapacity * thermalLayerDepthMeters);
        const double dimensionlessTwoDayTime =
            coolingRateCoefficient * solarEquilibriumTemperatureKelvin * solarEquilibriumTemperatureKelvin *
            solarEquilibriumTemperatureKelvin * twoSolarDaysSeconds;
        const double exponentialComplement = -std::expm1(-4.0 * dimensionlessTwoDayTime);

        constexpr std::array<double, 8> signedDeviations = {
            -1.02e-3, -9.8e-4, -1.05e-5, -9.5e-6,
            +9.5e-6, +1.05e-5, +9.8e-4, +1.02e-3
        };
        std::array<double, 8> measuredCellDeltaTemperature{};
        const float equilibriumTemperatureFloat = static_cast<float>(solarEquilibriumTemperatureKelvin);
        const double equilibriumTemperatureUnitInLastPlace =
            static_cast<double>(std::nextafter(equilibriumTemperatureFloat, equilibriumTemperatureFloat + 1.0f)) -
            static_cast<double>(equilibriumTemperatureFloat);
        double maximumDeltaRelativeError = 0.0;
        double maximumSolarFluxRelativeError = 0.0;

        for (std::size_t caseIndex = 0U; caseIndex < signedDeviations.size(); ++caseIndex) {
            const double normalizedDeviation = signedDeviations[caseIndex];
            const double initialTemperatureKelvin = solarEquilibriumTemperatureKelvin * (1.0 + normalizedDeviation);
            engine::world::SimulationWorldState singleTwoDayWorld;
            engine::world::SimulationWorldState splitTwoDayWorld;
            if (!runRadiativeJumpSubdivisions(
                    initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                    true, presentSolarConstant, fastSiderealAngularVelocity, twoSolarDaysSeconds, 1, singleTwoDayWorld
                ) ||
                !runRadiativeJumpSubdivisions(
                    initialTemperatureKelvin, backgroundTemperatureKelvin, thermalLayerDepthMeters,
                    true, presentSolarConstant, fastSiderealAngularVelocity, twoSolarDaysSeconds, 2, splitTwoDayWorld
                )) {
                return false;
            }

            const auto& singleState = singleTwoDayWorld.currentPlanetState;
            const auto& splitState = splitTwoDayWorld.currentPlanetState;
            const double gpuAbsorbedSolarFlux =
                singleState.incomingShortwaveFluxWattsPerSquareMeter[equatorialCellIndex];
            const double solarFluxRelativeError =
                std::abs(gpuAbsorbedSolarFlux - absorbedDailyMeanSolarFlux) / absorbedDailyMeanSolarFlux;
            maximumSolarFluxRelativeError = std::max(maximumSolarFluxRelativeError, solarFluxRelativeError);
            const double singleCellNetDeltaKelvin =
                (singleState.cumulativeAbsorbedSolarDepthTemperature[equatorialCellIndex] -
                 singleState.cumulativeRadiatedDepthTemperature[equatorialCellIndex]) /
                singleState.fluidDepthMeters[equatorialCellIndex];
            const double splitCellNetDeltaKelvin =
                (splitState.cumulativeAbsorbedSolarDepthTemperature[equatorialCellIndex] -
                 splitState.cumulativeRadiatedDepthTemperature[equatorialCellIndex]) /
                splitState.fluidDepthMeters[equatorialCellIndex];
            measuredCellDeltaTemperature[caseIndex] = singleCellNetDeltaKelvin;

            const double uploadedInitialTemperature = static_cast<double>(static_cast<float>(initialTemperatureKelvin));
            const double uploadedDeviation =
                (uploadedInitialTemperature - solarEquilibriumTemperatureKelvin) / solarEquilibriumTemperatureKelvin;
            const double expectedDeltaKelvin =
                -(uploadedInitialTemperature - solarEquilibriumTemperatureKelvin) *
                (exponentialComplement * (1.0 + 1.5 * uploadedDeviation)) /
                (1.0 + 1.5 * uploadedDeviation * exponentialComplement);

            const bool correctDirection =
                (normalizedDeviation > 0.0) ? (singleCellNetDeltaKelvin < 0.0) : (singleCellNetDeltaKelvin > 0.0);
            const double deltaRelativeError =
                std::abs(singleCellNetDeltaKelvin - expectedDeltaKelvin) / std::abs(expectedDeltaKelvin);
            maximumDeltaRelativeError = std::max(maximumDeltaRelativeError, deltaRelativeError);
            // Newton-refined sqrt(sqrt(T_eq^4)) keeps T_eq within <= 1.5 FP32 ULPs across Metal & DXIL
            // (1 ULP at 558.035 K = 6.10e-5 K ~ 1.04% of |T_0 - T_eq| at |eta| = 1.05e-5).
            const double allowedDeltaRelativeError = std::max(
                0.005,
                1.75 * equilibriumTemperatureUnitInLastPlace /
                    std::abs(uploadedInitialTemperature - solarEquilibriumTemperatureKelvin)
            );
            const double splitRelativeDifference =
                std::abs(singleCellNetDeltaKelvin - splitCellNetDeltaKelvin) / std::abs(expectedDeltaKelvin);
            const double maximumBudgetDrift = std::max(
                std::abs(singleTwoDayWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
                std::abs(splitTwoDayWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift)
            );
            const bool snappedPrematurely =
                std::abs(singleCellNetDeltaKelvin) > 0.5 * std::abs(uploadedInitialTemperature - solarEquilibriumTemperatureKelvin);

            if (!correctDirection || snappedPrematurely || solarFluxRelativeError > 1.0e-5 ||
                deltaRelativeError > allowedDeltaRelativeError ||
                splitRelativeDifference > 0.01 || maximumBudgetDrift > 1.0e-7) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#133 solar near-eq eta=%+.2e, Teq=%.3f K): single=%+.6e K split=%+.6e K exp=%+.6e K err=%.3e (tol=%.3e) solarErr=%.3e splitDiff=%.3e drift=%.3e\n",
                    normalizedDeviation,
                    solarEquilibriumTemperatureKelvin,
                    singleCellNetDeltaKelvin,
                    splitCellNetDeltaKelvin,
                    expectedDeltaKelvin,
                    deltaRelativeError,
                    allowedDeltaRelativeError,
                    solarFluxRelativeError,
                    splitRelativeDifference,
                    maximumBudgetDrift
                );
                return false;
            }
        }

        const double warmingLegacyRatio = measuredCellDeltaTemperature[2] / measuredCellDeltaTemperature[3];
        const double coolingLegacyRatio = measuredCellDeltaTemperature[5] / measuredCellDeltaTemperature[4];
        const double warmingBernoulliRatio = measuredCellDeltaTemperature[0] / measuredCellDeltaTemperature[1];
        const double coolingBernoulliRatio = measuredCellDeltaTemperature[7] / measuredCellDeltaTemperature[6];
        const double expectedLegacyRatio = 1.05e-5 / 9.5e-6;
        const double expectedBernoulliRatio = 1.02e-3 / 9.8e-4;
        if (std::abs(warmingLegacyRatio - expectedLegacyRatio) / expectedLegacyRatio > 0.03 ||
            std::abs(coolingLegacyRatio - expectedLegacyRatio) / expectedLegacyRatio > 0.03 ||
            std::abs(warmingBernoulliRatio - expectedBernoulliRatio) / expectedBernoulliRatio > 0.015 ||
            std::abs(coolingBernoulliRatio - expectedBernoulliRatio) / expectedBernoulliRatio > 0.015) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 solar near-eq continuity): warmLegacy=%.4f coolLegacy=%.4f warmBern=%.4f coolBern=%.4f\n",
                warmingLegacyRatio,
                coolingLegacyRatio,
                warmingBernoulliRatio,
                coolingBernoulliRatio
            );
            return false;
        }

        // Verify genuine long-time relaxation to solar equilibrium when 4 * tau >> 24 (0.1 m layer over 60 solar days).
        engine::world::SimulationWorldState hotRelaxedWorld;
        engine::world::SimulationWorldState coldRelaxedWorld;
        if (!runRadiativeJumpSubdivisions(
                solarEquilibriumTemperatureKelvin * 1.10, backgroundTemperatureKelvin, 0.1,
                true, presentSolarConstant, fastSiderealAngularVelocity, 60.0 * solarDaySeconds, 12, hotRelaxedWorld
            ) ||
            !runRadiativeJumpSubdivisions(
                solarEquilibriumTemperatureKelvin * 0.90, backgroundTemperatureKelvin, 0.1,
                true, presentSolarConstant, fastSiderealAngularVelocity, 60.0 * solarDaySeconds, 12, coldRelaxedWorld
            )) {
            return false;
        }
        const double hotRelaxedTemperature = hotRelaxedWorld.currentPlanetState.temperatureKelvin[equatorialCellIndex];
        const double coldRelaxedTemperature = coldRelaxedWorld.currentPlanetState.temperatureKelvin[equatorialCellIndex];
        std::printf(
            "[test-gpu] #133 solar near-eq (Teq=%.3f K): cool/warm +/-9.5e-6..1.02e-3 PASS (maxDeltaErr=%.3f%%, solarFluxErr=%.2e) | longRelax hot=%.4f K cold=%.4f K\n",
            solarEquilibriumTemperatureKelvin,
            maximumDeltaRelativeError * 100.0,
            maximumSolarFluxRelativeError,
            hotRelaxedTemperature,
            coldRelaxedTemperature
        );
        if (std::abs(hotRelaxedTemperature - solarEquilibriumTemperatureKelvin) > 0.01 ||
            std::abs(coldRelaxedTemperature - solarEquilibriumTemperatureKelvin) > 0.01) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 solar long relaxation): Teq=%.4f K hot=%.4f K cold=%.4f K\n",
                solarEquilibriumTemperatureKelvin,
                hotRelaxedTemperature,
                coldRelaxedTemperature
            );
            return false;
        }
    }

    // 4. Exact T_background = 0 K cooling (high temperature 1100 K and sub-0.1 K at 0.08 K verifying zero 0.1 K clamp).
    {
        constexpr double thermalLayerDepthMeters = 0.1;
        const double coolingRateCoefficient =
            (solidEmissivity * stefanBoltzmannConstant) / (volumetricHeatCapacity * thermalLayerDepthMeters);

        // 4a. High-temperature T_background = 0 K (1100 K, 1000 s -> 938.3905 K).
        constexpr double highInitialTemperatureKelvin = 1100.0;
        constexpr double highDurationSeconds = 1000.0;
        const double expectedHighFinalTemperature =
            highInitialTemperatureKelvin *
            std::pow(
                1.0 + 3.0 * coolingRateCoefficient *
                          highInitialTemperatureKelvin * highInitialTemperatureKelvin * highInitialTemperatureKelvin *
                          highDurationSeconds,
                -1.0 / 3.0
            );
        engine::world::SimulationWorldState highSingleWorld;
        engine::world::SimulationWorldState highSplitWorld;
        if (!runRadiativeJumpSubdivisions(
                highInitialTemperatureKelvin, 0.0, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, highDurationSeconds, 1, highSingleWorld
            ) ||
            !runRadiativeJumpSubdivisions(
                highInitialTemperatureKelvin, 0.0, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, highDurationSeconds, 2, highSplitWorld
            )) {
            return false;
        }
        const double expectedHighRadiatedJoules =
            volumetricHeatCapacity * thermalLayerDepthMeters *
            highSingleWorld.planetGrid.totalSurfaceAreaSquareMeters *
            (highInitialTemperatureKelvin - expectedHighFinalTemperature);
        const double expectedHighFlux =
            derivean::simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                solidEmissivity, expectedHighFinalTemperature, 0.0
            );
        const double highSingleTemperature = highSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double highSplitTemperature = highSplitWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double highHeatRelativeError =
            std::abs(highSingleWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules - expectedHighRadiatedJoules) /
            expectedHighRadiatedJoules;
        const double highFluxRelativeError =
            std::abs(highSingleWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U] - expectedHighFlux) /
            expectedHighFlux;

        // 4b. Sub-0.1 K T_background = 0 K (0.08 K, 1000 s): proves true T_background = 0 reaches GPU shaders without 0.1 K clamp.
        constexpr double lowInitialTemperatureKelvin = 0.08;
        constexpr double lowDurationSeconds = 1000.0;
        const double expectedLowFlux =
            derivean::simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                solidEmissivity, lowInitialTemperatureKelvin, 0.0
            );
        const double expectedLowRadiatedJoules =
            expectedLowFlux * highSingleWorld.planetGrid.totalSurfaceAreaSquareMeters * lowDurationSeconds;
        engine::world::SimulationWorldState lowSingleWorld;
        engine::world::SimulationWorldState lowSplitWorld;
        if (!runRadiativeJumpSubdivisions(
                lowInitialTemperatureKelvin, 0.0, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, lowDurationSeconds, 1, lowSingleWorld
            ) ||
            !runRadiativeJumpSubdivisions(
                lowInitialTemperatureKelvin, 0.0, thermalLayerDepthMeters,
                false, 0.0, 7.2921159e-5, lowDurationSeconds, 2, lowSplitWorld
            )) {
            return false;
        }
        const double lowSingleRadiatedJoules = lowSingleWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        const double lowSplitRadiatedJoules = lowSplitWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        const double lowActualFlux = lowSingleWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U];
        const double lowHeatRelativeError =
            std::abs(lowSingleRadiatedJoules - expectedLowRadiatedJoules) / expectedLowRadiatedJoules;
        const double lowSplitRelativeDifference =
            std::abs(lowSingleRadiatedJoules - lowSplitRadiatedJoules) / expectedLowRadiatedJoules;
        const double lowFluxRelativeError = std::abs(lowActualFlux - expectedLowFlux) / expectedLowFlux;
        const double maximumZeroBackgroundDrift = std::max({
            std::abs(highSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(highSplitWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(lowSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
            std::abs(lowSplitWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift),
        });

        std::printf(
            "[test-gpu] #133 T_bg=0 K: high(1x=%.4f K 2x=%.4f K exp=%.4f K fluxErr=%.4f%%) | sub-0.1K(flux=%.3e W/m^2 heatErr=%.4f%% split=%.2e) | drift=%.2e\n",
            highSingleTemperature,
            highSplitTemperature,
            expectedHighFinalTemperature,
            highFluxRelativeError * 100.0,
            lowActualFlux,
            lowHeatRelativeError * 100.0,
            lowSplitRelativeDifference,
            maximumZeroBackgroundDrift
        );
        if (std::abs(highSingleTemperature - expectedHighFinalTemperature) > 0.01 ||
            std::abs(highSplitTemperature - expectedHighFinalTemperature) > 0.01 ||
            std::abs(highSingleTemperature - highSplitTemperature) > 0.005 ||
            highHeatRelativeError > 2.0e-4 ||
            highFluxRelativeError > 5.0e-4 ||
            !(lowSingleRadiatedJoules > 0.0) ||
            lowHeatRelativeError > 5.0e-3 ||
            lowSplitRelativeDifference > 1.0e-3 ||
            lowFluxRelativeError > 5.0e-3 ||
            maximumZeroBackgroundDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#133 T_bg=0 K): high=(%.5f, %.5f vs %.5f) lowRad=%.4e (exp=%.4e) lowFlux=%.4e (exp=%.4e) drift=%.3e\n",
                highSingleTemperature,
                highSplitTemperature,
                expectedHighFinalTemperature,
                lowSingleRadiatedJoules,
                expectedLowRadiatedJoules,
                lowActualFlux,
                expectedLowFlux,
                maximumZeroBackgroundDrift
            );
            return false;
        }
    }

    return true;
}

} // namespace

bool verifyRadiativeCoolingAndDeepTimeJump(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifySurfaceFilmThermalDepth(graphicsDevice)) {
        return false;
    }
    if (!verifyLivePhaseOptics(graphicsDevice) || !verifyIndependentSolarHeating(graphicsDevice)) {
        return false;
    }
    if (!verifyBackgroundAndNearEquilibriumRadiativeContract133(graphicsDevice)) {
        return false;
    }
    if (!verifyLiveGpuRadiativeCoolingUnbiased76(graphicsDevice)) {
        return false;
    }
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

    std::vector<engine::gpu::GpuSurfaceCellState> initialSurfaceStates;
    if (!referenceEngine.downloadActiveSurfaceStates(initialSurfaceStates)) {
        return false;
    }
    const DomainIntegratedBudgets initialBudgets = integrateSurfaceBudgets(initialSurfaceStates);
    const double initialMeanTemperatureKelvin = referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const auto siteADirection = detourWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

    for (int stepIndex = 0; stepIndex < 5; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);

    constexpr double hundredDaysSeconds = 100.0 * 86400.0;
    referenceWorld.pendingRadiativeTimeJumpSeconds += hundredDaysSeconds;
    detourWorld.pendingRadiativeTimeJumpSeconds += hundredDaysSeconds;
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);

    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    int replayDrainGuard = 0;
    while (detourEngine.isSurfaceTransitionInProgress() && replayDrainGuard < 64) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
        ++replayDrainGuard;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> referenceSurfaceAfterJump;
    std::vector<engine::gpu::GpuSurfaceCellState> detourSurfaceAfterJump;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> referenceLedger{};
    if (!referenceEngine.downloadActiveSurfaceStates(referenceSurfaceAfterJump) ||
        !detourEngine.downloadActiveSurfaceStates(detourSurfaceAfterJump) ||
        !referenceEngine.downloadSurfaceBoundaryLedger(referenceLedger) ||
        !referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld)) {
        return false;
    }

    if (std::memcmp(
            referenceSurfaceAfterJump.data(),
            detourSurfaceAfterJump.data(),
            referenceSurfaceAfterJump.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (Slice 1): detour replay across +100d deep-time jump diverged!\n");
        return false;
    }

    const auto& postJumpDiagnostics = referenceWorld.latestPlanetDiagnostics;
    const double temperatureDropKelvin = initialMeanTemperatureKelvin - postJumpDiagnostics.meanTemperatureKelvin;
    // Latent heat of fusion (400 kJ/kg) buffers the 2000..1400 K mush zone, so +100d drops ~576 K while radiating ~2.80e27 J.
    if (temperatureDropKelvin < 500.0 ||
        postJumpDiagnostics.totalRadiatedEnergyJoules <= 1.0e27 ||
        postJumpDiagnostics.instantaneousRadiatedPowerWatts <= 0.0 ||
        std::abs(postJumpDiagnostics.relativeMassDrift) > 1.0e-5 ||
        std::abs(postJumpDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (Slice 1 planet +100d): drop=%.2f K, E_rad=%.3e J, P=%.3e W, massDrift=%+.3e, budgetDrift=%+.3e\n",
            temperatureDropKelvin,
            postJumpDiagnostics.totalRadiatedEnergyJoules,
            postJumpDiagnostics.instantaneousRadiatedPowerWatts,
            postJumpDiagnostics.relativeMassDrift,
            postJumpDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    const DomainIntegratedBudgets postJumpSurfaceBudgets = integrateSurfaceBudgets(referenceSurfaceAfterJump);
    if (!verifyLedgerMatchesIntegratedChange("slice1-after-100d-jump", initialBudgets, postJumpSurfaceBudgets, referenceLedger)) {
        return false;
    }

    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double domainMeanSpecificEnthalpy =
            postJumpSurfaceBudgets.enthalpyKelvinCubicMeters[domainIndex] /
            std::max(postJumpSurfaceBudgets.volumeCubicMeters[domainIndex], 1.0);
        // After +100d in the Peridotite mush zone, conserved specific enthalpy theta = T + phi_m * (L_f / c_p)
        // sits in [1400, 1850] K while radiating substantial latent + sensible heat to space.
        if (domainMeanSpecificEnthalpy >= 1850.0 || domainMeanSpecificEnthalpy <= 1200.0 ||
            postJumpSurfaceBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex] <= 0.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (Slice 1 surface +100d): domain %u meanTheta=%.2f K, radiated=%.3e\n",
                domainIndex,
                domainMeanSpecificEnthalpy,
                postJumpSurfaceBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex]
            );
            return false;
        }
    }

    referenceWorld.pendingRadiativeTimeJumpSeconds += 365.25 * 86400.0;
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    if (!referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld)) {
        return false;
    }
    if (referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin >= 1150.0 ||
        std::abs(referenceWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (Slice 1 planet +1y): meanT=%.2f K, budgetDrift=%+.3e\n",
            referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
            referenceWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    referenceEngine.shutdown();
    detourEngine.shutdown();
    return true;
}

} // namespace derivean::application::test
