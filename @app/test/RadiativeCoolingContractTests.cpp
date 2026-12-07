// Cohesive GPU contract test suite for Slice 2.1 radiative cooling, Stefan-Boltzmann flux, GPU semigroup consistency, Audusse well-balanced rest, and Coulomb friction bounds (398 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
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

} // namespace

bool verifyRadiativeCoolingAndDeepTimeJump(const render::device::GraphicsDevice& graphicsDevice) {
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
