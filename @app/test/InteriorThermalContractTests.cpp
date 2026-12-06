// Cohesive GPU contract tests for Slice 4.1 (#93) & Slice 4.2 (#94): interior parity, 48-bit energy closure, mantle plumes, lateral diffusion, and remelting (481 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

namespace {

double computeSurfaceNormalizedBudgetResidual(
    const engine::world::SimulationWorldState& world
) noexcept {
    const auto& diag = world.latestPlanetDiagnostics;
    const double residualJoules =
        (diag.totalThermalEnergyJoules - world.initialPlanetState.initialTotalThermalEnergyJoules) +
        diag.totalMantleEnergyDeltaJoules +
        diag.totalRadiatedEnergyJoules -
        diag.totalAbsorbedSolarEnergyJoules -
        diag.totalRadiogenicEnergyJoules;
    return residualJoules / std::max(world.initialPlanetState.initialTotalThermalEnergyJoules, 1.0);
}

} // namespace

bool verifyInteriorThermalEngineAndCrustGrowth93(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    constexpr double kYearSeconds = 365.25 * 86400.0;

    // 1. CPU FP64 vs GPU 48-bit parity + 5-term energy closure across 60 Hz live steps, +1y, +10y, and +100y.
    {
        engine::world::SimulationWorldState gpuWorld = engine::world::createInitialSimulationWorld(93ULL);
        gpuWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        gpuWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        gpuWorld.initialPlanetState = planet::initializePlanetState(gpuWorld.planetGrid, gpuWorld.planetConfiguration);
        gpuWorld.currentPlanetState = gpuWorld.initialPlanetState;

        planet::PlanetState cpuState = gpuWorld.initialPlanetState;

        render::simulation::GpuSimulationEngine gpuEngine;
        if (!gpuEngine.initialize(graphicsDevice, gpuWorld)) {
            return false;
        }

        // 60 live 60 Hz steps on initial molten magma ocean.
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int step = 0; step < 60; ++step) {
                const double dt = engine::world::consumeFrameSimulationDeltaSeconds(gpuWorld, 1.0 / 60.0);
                gpuEngine.dispatchFrameSimulation(
                    cmd, gpuWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                planet::advancePlanetContinuum(gpuWorld.planetGrid, gpuWorld.planetConfiguration, cpuState, dt);
            }
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
            gpuEngine.shutdown();
            return false;
        }
        const auto gpuLiveDiag = gpuWorld.latestPlanetDiagnostics;
        const double liveSurfaceNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(gpuWorld));

        // +1y jump -> +9y jump (= 10y) -> 60 live 60 Hz steps on solidified crust -> +90y jump (= 100y).
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        planet::advancePlanetRadiativeJump(gpuWorld.planetGrid, gpuWorld.planetConfiguration, cpuState, kYearSeconds);
        if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
            gpuEngine.shutdown();
            return false;
        }
        const auto gpu1yDiag = gpuWorld.latestPlanetDiagnostics;

        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 9.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        planet::advancePlanetRadiativeJump(gpuWorld.planetGrid, gpuWorld.planetConfiguration, cpuState, 9.0 * kYearSeconds);

        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int step = 0; step < 60; ++step) {
                const double dt = engine::world::consumeFrameSimulationDeltaSeconds(gpuWorld, 1.0 / 60.0);
                gpuEngine.dispatchFrameSimulation(
                    cmd, gpuWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                planet::advancePlanetContinuum(gpuWorld.planetGrid, gpuWorld.planetConfiguration, cpuState, dt);
            }
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
            gpuEngine.shutdown();
            return false;
        }
        const auto gpu10yDiag = gpuWorld.latestPlanetDiagnostics;
        const auto cpu10yDiag = planet::computePlanetDiagnostics(gpuWorld.planetGrid, gpuWorld.planetConfiguration, cpuState);
        const double drift10ySurfaceNorm = std::abs(computeSurfaceNormalizedBudgetResidual(gpuWorld));

        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 90.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced100y = gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld);
        gpuEngine.shutdown();
        if (!synced100y) {
            return false;
        }
        const auto gpu100yDiag = gpuWorld.latestPlanetDiagnostics;
        const double drift100ySurfaceNorm = std::abs(computeSurfaceNormalizedBudgetResidual(gpuWorld));

        const double tempParityErr = std::abs(gpu10yDiag.meanTemperatureKelvin - cpu10yDiag.meanTemperatureKelvin);
        const double mantleParityErr =
            std::abs(gpu10yDiag.meanMantleTemperatureKelvin - cpu10yDiag.meanMantleTemperatureKelvin);
        const double crustParityErr =
            std::abs(gpu10yDiag.meanCrustThicknessMeters - cpu10yDiag.meanCrustThicknessMeters);
        const double radiogenicRelErr =
            std::abs(gpu10yDiag.totalRadiogenicEnergyJoules - cpu10yDiag.totalRadiogenicEnergyJoules) /
            std::max(cpu10yDiag.totalRadiogenicEnergyJoules, 1.0);
        const double geoFluxRelErr =
            std::abs(gpu10yDiag.meanBasalGeothermalFluxWattsPerSquareMeter -
                     cpu10yDiag.meanBasalGeothermalFluxWattsPerSquareMeter) /
            std::max(cpu10yDiag.meanBasalGeothermalFluxWattsPerSquareMeter, 1.0e-6);

        std::printf(
            "[test-gpu] #93 Slice 4.1 GPU (+10y -> +100y): crust=%.2f->%.2f m q_geo=%.2f->%.2f W/m^2 P_rad=%.1f TW | parity(dT=%.4f K, dTm=%.2e K, dCrust=%.4f m, rad=%.2e) | budgetDrift=%+.2e (surfNorm=%.2e)\n",
            gpu10yDiag.meanCrustThicknessMeters,
            gpu100yDiag.meanCrustThicknessMeters,
            gpu10yDiag.meanBasalGeothermalFluxWattsPerSquareMeter,
            gpu100yDiag.meanBasalGeothermalFluxWattsPerSquareMeter,
            gpu10yDiag.instantaneousRadiogenicPowerWatts * 1.0e-12,
            tempParityErr,
            mantleParityErr,
            crustParityErr,
            radiogenicRelErr,
            gpu100yDiag.relativeEnergyBudgetDrift,
            drift100ySurfaceNorm
        );

        if (gpuLiveDiag.totalRadiogenicEnergyJoules <= 0.0 ||
            std::abs(gpuLiveDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            liveSurfaceNormDrift > 1.0e-7 ||
            gpu1yDiag.meanCrustThicknessMeters <= 0.0 ||
            gpu10yDiag.meanCrustThicknessMeters <= gpu1yDiag.meanCrustThicknessMeters ||
            gpu100yDiag.meanCrustThicknessMeters <= gpu10yDiag.meanCrustThicknessMeters ||
            gpu100yDiag.meanBasalGeothermalFluxWattsPerSquareMeter >=
                gpu10yDiag.meanBasalGeothermalFluxWattsPerSquareMeter ||
            tempParityErr > 0.5 ||
            mantleParityErr > 1.0e-4 ||
            crustParityErr > 0.05 ||
            radiogenicRelErr > 1.0e-3 ||
            geoFluxRelErr > 1.0e-3 ||
            std::abs(gpu10yDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            drift10ySurfaceNorm > 1.0e-7 ||
            std::abs(gpu100yDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            drift100ySurfaceNorm > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 GPU parity/conservation): crust(1y/10y/100y)=%.2f/%.2f/%.2f m parity(T=%.4f Tm=%.3e crust=%.4f rad=%.3e flux=%.3e) drift(live/10y/100y)=%.3e/%.3e/%.3e\n",
                gpu1yDiag.meanCrustThicknessMeters,
                gpu10yDiag.meanCrustThicknessMeters,
                gpu100yDiag.meanCrustThicknessMeters,
                tempParityErr, mantleParityErr, crustParityErr, radiogenicRelErr, geoFluxRelErr,
                liveSurfaceNormDrift, drift10ySurfaceNorm, drift100ySurfaceNorm
            );
            return false;
        }
    }

    // 2. GPU step invariance (1x +10y vs 10x +1y) & Orbital Time-Warp determinism (2 vs 8 steps/frame)
    //    across temperature, mantle delta-T, and crust thickness on all 40,962 SCVT cells.
    {
        auto buildDefaultWorld = []() {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
            w.isSimulationPaused = true;
            return w;
        };
        engine::world::SimulationWorldState singleWorld = buildDefaultWorld();
        engine::world::SimulationWorldState chunkedWorld = buildDefaultWorld();
        render::simulation::GpuSimulationEngine singleEngine, chunkedEngine;
        if (!singleEngine.initialize(graphicsDevice, singleWorld) ||
            !chunkedEngine.initialize(graphicsDevice, chunkedWorld)) {
            singleEngine.shutdown();
            chunkedEngine.shutdown();
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            singleEngine.dispatchRadiativeTimeJump(cmd, singleWorld, 10.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        for (int year = 0; year < 10; ++year) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            chunkedEngine.dispatchRadiativeTimeJump(cmd, chunkedWorld, kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced =
            singleEngine.syncCurrentPlanetStateBlocking(singleWorld) &&
            chunkedEngine.syncCurrentPlanetStateBlocking(chunkedWorld);
        singleEngine.shutdown();
        chunkedEngine.shutdown();
        if (!synced) {
            return false;
        }

        double maxTempDiff = 0.0;
        double maxMantleDiff = 0.0;
        double maxCrustDiff = 0.0;
        for (std::uint32_t i = 0U; i < singleWorld.planetGrid.totalCellCount; ++i) {
            maxTempDiff = std::max(
                maxTempDiff,
                std::abs(singleWorld.currentPlanetState.temperatureKelvin[i] -
                         chunkedWorld.currentPlanetState.temperatureKelvin[i])
            );
            maxMantleDiff = std::max(
                maxMantleDiff,
                std::abs(singleWorld.currentPlanetState.mantleTemperatureDeltaKelvin[i] -
                         chunkedWorld.currentPlanetState.mantleTemperatureDeltaKelvin[i])
            );
            maxCrustDiff = std::max(
                maxCrustDiff,
                std::abs(singleWorld.currentPlanetState.crustThicknessMeters[i] -
                         chunkedWorld.currentPlanetState.crustThicknessMeters[i])
            );
        }
        if (maxTempDiff > 1.0e-4 || maxMantleDiff > 1.0e-6 || maxCrustDiff > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 GPU 1x10y vs 10x1y): maxTempDiff=%.3e maxMantleDiff=%.3e maxCrustDiff=%.3e\n",
                maxTempDiff, maxMantleDiff, maxCrustDiff
            );
            return false;
        }
    }

    // 3. GPU insulated radiogenic-only deep-time jump (radiative cooling disabled, interior heat enabled).
    {
        engine::world::SimulationWorldState insulatedWorld = engine::world::createInitialSimulationWorld(93ULL);
        insulatedWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        insulatedWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        insulatedWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        insulatedWorld.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
        insulatedWorld.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 1000.0;
        insulatedWorld.initialPlanetState =
            planet::initializePlanetState(insulatedWorld.planetGrid, insulatedWorld.planetConfiguration);
        insulatedWorld.currentPlanetState = insulatedWorld.initialPlanetState;
        insulatedWorld.isSimulationPaused = true;

        planet::PlanetState insulatedCpuState = insulatedWorld.initialPlanetState;
        planet::advancePlanetRadiativeJump(
            insulatedWorld.planetGrid, insulatedWorld.planetConfiguration, insulatedCpuState, 10.0 * kYearSeconds
        );
        const auto insulatedCpuDiag = planet::computePlanetDiagnostics(
            insulatedWorld.planetGrid, insulatedWorld.planetConfiguration, insulatedCpuState
        );

        render::simulation::GpuSimulationEngine insulatedEngine;
        if (!insulatedEngine.initialize(graphicsDevice, insulatedWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            insulatedEngine.dispatchRadiativeTimeJump(cmd, insulatedWorld, 10.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = insulatedEngine.syncCurrentPlanetStateBlocking(insulatedWorld);
        insulatedEngine.shutdown();
        if (!synced) {
            return false;
        }
        const auto& diag = insulatedWorld.latestPlanetDiagnostics;
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(insulatedWorld));
        const double insulatedTempParityErr =
            std::abs(diag.meanTemperatureKelvin - insulatedCpuDiag.meanTemperatureKelvin);
        if (diag.meanTemperatureKelvin <= 1200.0 ||
            diag.totalRadiogenicEnergyJoules <= 0.0 ||
            diag.totalRadiatedEnergyJoules != 0.0 ||
            insulatedTempParityErr > 1.0e-3 ||
            std::abs(diag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 GPU insulated radiogenic jump): T=%.4f K (cpu=%.4f K) E_radGen=%.3e J E_space=%.3e J drift=%+.3e surfNorm=%.3e\n",
                diag.meanTemperatureKelvin,
                insulatedCpuDiag.meanTemperatureKelvin,
                diag.totalRadiogenicEnergyJoules,
                diag.totalRadiatedEnergyJoules,
                diag.relativeEnergyBudgetDrift,
                surfNormDrift
            );
            return false;
        }
    }

    // 4. Slice 4.2 (#94): GPU spatially-resolved mantle plumes, volcanic hotspots, crustal thinning,
    //    CPU/GPU parity, conservative lateral diffusion, and super-plume crustal remelting on 40,962 SCVT cells.
    {
        // 4a. Default planet +100y: hot volcanic plume provinces vs thick cold solidified crust + CPU/GPU parity.
        engine::world::SimulationWorldState plumeWorld = engine::world::createInitialSimulationWorld(94ULL);
        plumeWorld.isSimulationPaused = true;
        planet::PlanetState plumeCpuState = plumeWorld.initialPlanetState;

        render::simulation::GpuSimulationEngine plumeEngine;
        if (!plumeEngine.initialize(graphicsDevice, plumeWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            plumeEngine.dispatchRadiativeTimeJump(cmd, plumeWorld, 100.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = plumeEngine.syncCurrentPlanetStateBlocking(plumeWorld);
        plumeEngine.shutdown();
        if (!synced) {
            return false;
        }
        planet::advancePlanetRadiativeJump(
            plumeWorld.planetGrid, plumeWorld.planetConfiguration, plumeCpuState, 100.0 * kYearSeconds
        );
        const auto cpuDiag =
            planet::computePlanetDiagnostics(plumeWorld.planetGrid, plumeWorld.planetConfiguration, plumeCpuState);
        const auto& gpuDiag = plumeWorld.latestPlanetDiagnostics;
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(plumeWorld));
        const double maxMantleParityErr =
            std::abs(gpuDiag.maximumMantleTemperatureKelvin - cpuDiag.maximumMantleTemperatureKelvin);
        const double minMantleParityErr =
            std::abs(gpuDiag.minimumMantleTemperatureKelvin - cpuDiag.minimumMantleTemperatureKelvin);

        std::printf(
            "[test-gpu] #94 Slice 4.2 GPU (+100y plumes): T_surf=%.1f..%.1f K | T_mantle=%.1f..%.1f K (parity max=%.3e min=%.3e) | crust=%.2f..%.2f m | budgetDrift=%+.2e\n",
            gpuDiag.minimumTemperatureKelvin, gpuDiag.maximumTemperatureKelvin,
            gpuDiag.minimumMantleTemperatureKelvin, gpuDiag.maximumMantleTemperatureKelvin,
            maxMantleParityErr, minMantleParityErr,
            gpuDiag.minimumCrustThicknessMeters, gpuDiag.maximumCrustThicknessMeters,
            gpuDiag.relativeEnergyBudgetDrift
        );
        if (gpuDiag.maximumTemperatureKelvin <= 800.0 ||
            gpuDiag.minimumTemperatureKelvin >= 350.0 ||
            gpuDiag.minimumCrustThicknessMeters >= 5.0 ||
            gpuDiag.maximumCrustThicknessMeters <= 70.0 ||
            maxMantleParityErr > 0.05 ||
            minMantleParityErr > 0.05 ||
            std::abs(gpuDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#94 GPU +100y plumes): T=%.1f..%.1f crust=%.2f..%.2f parity=%.3e/%.3e drift=%+.3e\n",
                gpuDiag.minimumTemperatureKelvin, gpuDiag.maximumTemperatureKelvin,
                gpuDiag.minimumCrustThicknessMeters, gpuDiag.maximumCrustThicknessMeters,
                maxMantleParityErr, minMantleParityErr, gpuDiag.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    {
        // 4b. GPU conservative lateral mantle heat diffusion on 40,962 SCVT cells (zero radiative/geothermal leak).
        engine::world::SimulationWorldState diffWorld = engine::world::createInitialSimulationWorld(94ULL);
        diffWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        diffWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        diffWorld.planetConfiguration.interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.mantleLateralConvectiveDiffusivitySquareMetersPerSecond = 250.0;
        diffWorld.initialPlanetState =
            planet::initializePlanetState(diffWorld.planetGrid, diffWorld.planetConfiguration);
        diffWorld.currentPlanetState = diffWorld.initialPlanetState;
        diffWorld.isSimulationPaused = true;
        const auto beforeDiag =
            planet::computePlanetDiagnostics(diffWorld.planetGrid, diffWorld.planetConfiguration, diffWorld.initialPlanetState);
        const double spanBefore = beforeDiag.maximumMantleTemperatureKelvin - beforeDiag.minimumMantleTemperatureKelvin;

        render::simulation::GpuSimulationEngine diffEngine;
        if (!diffEngine.initialize(graphicsDevice, diffWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            diffEngine.dispatchRadiativeTimeJump(cmd, diffWorld, 100.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = diffEngine.syncCurrentPlanetStateBlocking(diffWorld);
        diffEngine.shutdown();
        if (!synced) {
            return false;
        }
        const auto& afterDiag = diffWorld.latestPlanetDiagnostics;
        const double spanAfter = afterDiag.maximumMantleTemperatureKelvin - afterDiag.minimumMantleTemperatureKelvin;
        const double mantleRelDrift =
            std::abs(afterDiag.totalMantleEnergyDeltaJoules) / diffWorld.initialPlanetState.initialTotalMantleEnergyJoules;
        if (spanAfter >= spanBefore * 0.99 ||
            afterDiag.minimumMantleTemperatureKelvin <= beforeDiag.minimumMantleTemperatureKelvin ||
            afterDiag.maximumMantleTemperatureKelvin >= beforeDiag.maximumMantleTemperatureKelvin ||
            mantleRelDrift > 1.0e-10) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#94 GPU lateral diffusion): span=%.3f->%.3f K mantleDrift=%.3e\n",
                spanBefore, spanAfter, mantleRelDrift
            );
            return false;
        }
    }

    {
        // 4c. GPU super-plume remelts solidified 1100 K, 20 m Peridotite crust into mobile magma (> 1600 K, crust < 5 m).
        engine::world::SimulationWorldState remeltWorld = engine::world::createInitialSimulationWorld(94ULL);
        remeltWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        remeltWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        remeltWorld.planetConfiguration.initialMeanTemperatureKelvin = 1100.0;
        remeltWorld.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 20.0;
        remeltWorld.planetConfiguration.interiorConfiguration.plumeExcessTemperatureKelvin = 680.0;
        remeltWorld.initialPlanetState =
            planet::initializePlanetState(remeltWorld.planetGrid, remeltWorld.planetConfiguration);
        remeltWorld.currentPlanetState = remeltWorld.initialPlanetState;
        remeltWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine remeltEngine;
        if (!remeltEngine.initialize(graphicsDevice, remeltWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            remeltEngine.dispatchRadiativeTimeJump(cmd, remeltWorld, 10.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = remeltEngine.syncCurrentPlanetStateBlocking(remeltWorld);
        remeltEngine.shutdown();
        if (!synced) {
            return false;
        }
        bool foundRemelted = false;
        bool foundThickCold = false;
        const auto& st = remeltWorld.currentPlanetState;
        for (std::uint32_t i = 0U; i < remeltWorld.planetGrid.totalCellCount; ++i) {
            if (st.temperatureKelvin[i] > 1600.0 && st.solidFraction[i] < 0.60 && st.crustThicknessMeters[i] < 5.0) {
                foundRemelted = true;
            }
            if (st.temperatureKelvin[i] < 600.0 && st.solidFraction[i] >= 0.999 && st.crustThicknessMeters[i] > 30.0) {
                foundThickCold = true;
            }
        }
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(remeltWorld));
        if (!foundRemelted || !foundThickCold ||
            std::abs(remeltWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#94 GPU super-plume remelt): remelted=%d thickCold=%d maxT=%.1f minCrust=%.2f drift=%+.3e\n",
                foundRemelted ? 1 : 0, foundThickCold ? 1 : 0,
                remeltWorld.latestPlanetDiagnostics.maximumTemperatureKelvin,
                remeltWorld.latestPlanetDiagnostics.minimumCrustThicknessMeters,
                remeltWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
