// Cohesive GPU contract tests for Slice 4.1 (#93), Slice 4.2b (#106) & Slice 4.3 (#95): interior parity, 48-bit energy closure, emergent 2-layer Rayleigh-Benard plumes, 3-layer separation, differentiation, crust age, Airy isostatic mountains/basins propagated to D0-D3 voxels, and same-seed A/B toggles (1710 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "interior/fn/CrustalDifferentiationAndIsostasy.hpp"
#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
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

    // 1. Slice 4.1 (#93): Homogeneous conductive CPU FP64 vs GPU 48-bit parity + 5-term energy closure
    //    across 60 Hz live steps, +1y, +10y, and +100y (monotonic conductive flux decay as crust thickens).
    {
        engine::world::SimulationWorldState gpuWorld = engine::world::createInitialSimulationWorld(93ULL);
        gpuWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        gpuWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        gpuWorld.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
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
            mantleParityErr > 5.0e-4 ||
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

    // 4. Slice 4.2b (#106): GPU emergent 2-layer Rayleigh-Benard mantle convection, self-nucleating volcanic
    //    hotspots, CPU/GPU parity, conservative lateral diffusion, and emergent crustal remelting on 40,962 SCVT cells.
    {
        // 4a. Default planet +100y (zero seeded blobs at t=0): emergent volcanic hotspots + CPU/GPU parity.
        engine::world::SimulationWorldState plumeWorld = engine::world::createInitialSimulationWorld(94ULL);
        plumeWorld.isSimulationPaused = true;
        const auto initDiag = planet::computePlanetDiagnostics(
            plumeWorld.planetGrid, plumeWorld.planetConfiguration, plumeWorld.initialPlanetState
        );
        if (plumeWorld.planetConfiguration.interiorConfiguration.enableSeededPlumeFallback ||
            plumeWorld.planetConfiguration.interiorConfiguration.initialMantlePlumeCount != 0U ||
            initDiag.maximumMantleTemperatureKelvin >=
                plumeWorld.planetConfiguration.interiorConfiguration.plumeHeatPipeThresholdTemperatureKelvin ||
            std::abs(initDiag.meanMantleTemperatureKelvin -
                     plumeWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin) > 1.0e-11) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 t=0 zero-blob precondition): maxTm=%.1f meanTm=%.4f\n",
                initDiag.maximumMantleTemperatureKelvin, initDiag.meanMantleTemperatureKelvin
            );
            return false;
        }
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
            "[test-gpu] #106 Slice 4.2b GPU (+100y emergent RB plumes): T_surf=%.1f..%.1f K | T_upper=%.1f..%.1f K (parity max=%.3e min=%.3e) | crust=%.2f..%.2f m | budgetDrift=%+.2e\n",
            gpuDiag.minimumTemperatureKelvin, gpuDiag.maximumTemperatureKelvin,
            gpuDiag.minimumMantleTemperatureKelvin, gpuDiag.maximumMantleTemperatureKelvin,
            maxMantleParityErr, minMantleParityErr,
            gpuDiag.minimumCrustThicknessMeters, gpuDiag.maximumCrustThicknessMeters,
            gpuDiag.relativeEnergyBudgetDrift
        );
        if (gpuDiag.maximumTemperatureKelvin <= 1400.0 ||
            gpuDiag.minimumTemperatureKelvin >= 350.0 ||
            gpuDiag.minimumCrustThicknessMeters >= 5.0 ||
            gpuDiag.maximumCrustThicknessMeters <= 70.0 ||
            maxMantleParityErr > 0.25 ||
            minMantleParityErr > 0.25 ||
            std::abs(gpuDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 GPU +100y emergent plumes): T=%.1f..%.1f crust=%.2f..%.2f parity=%.3e/%.3e drift=%+.3e\n",
                gpuDiag.minimumTemperatureKelvin, gpuDiag.maximumTemperatureKelvin,
                gpuDiag.minimumCrustThicknessMeters, gpuDiag.maximumCrustThicknessMeters,
                maxMantleParityErr, minMantleParityErr, gpuDiag.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    {
        // 4b. GPU pure conservative lateral upper-mantle diffusion on 40,962 SCVT cells (zero radiative/geothermal/RB leak).
        engine::world::SimulationWorldState diffWorld = engine::world::createInitialSimulationWorld(94ULL);
        diffWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        diffWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        diffWorld.planetConfiguration.interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond = 250.0;
        diffWorld.planetConfiguration.interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;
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
                "[test-gpu] FAILED (#106 GPU lateral diffusion): span=%.3f->%.3f K mantleDrift=%.3e\n",
                spanBefore, spanAfter, mantleRelDrift
            );
            return false;
        }
    }

    {
        // 4c. GPU emergent Rayleigh-Benard plumes (zero Gaussian blobs) remelt solidified 1100 K, 20 m Peridotite crust.
        engine::world::SimulationWorldState remeltWorld = engine::world::createInitialSimulationWorld(94ULL);
        remeltWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        remeltWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        remeltWorld.planetConfiguration.initialMeanTemperatureKelvin = 1100.0;
        remeltWorld.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 20.0;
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
            remeltEngine.dispatchRadiativeTimeJump(cmd, remeltWorld, 100.0 * kYearSeconds);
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
            if (st.temperatureKelvin[i] > 1400.0 && st.solidFraction[i] < 0.99 && st.crustThicknessMeters[i] < 5.0) {
                foundRemelted = true;
            }
            if (st.temperatureKelvin[i] < 600.0 && st.solidFraction[i] >= 0.999 && st.crustThicknessMeters[i] > 50.0) {
                foundThickCold = true;
            }
        }
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(remeltWorld));
        if (!foundRemelted || !foundThickCold ||
            std::abs(remeltWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 GPU emergent remelt): remelted=%d thickCold=%d maxT=%.1f minCrust=%.2f drift=%+.3e\n",
                foundRemelted ? 1 : 0, foundThickCold ? 1 : 0,
                remeltWorld.latestPlanetDiagnostics.maximumTemperatureKelvin,
                remeltWorld.latestPlanetDiagnostics.minimumCrustThicknessMeters,
                remeltWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    // 5. Regression (#93 review): Liquid 280 K Water must NEVER melt silicate rock crust on GPU.
    {
        auto runWaterCrustCase = [&](double mantleTempKelvin, double& outCrustMeters, double& outWaterTempKelvin,
                                     double& outGeoFlux, double& outBudgetDrift) -> bool {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
            w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
            w.planetConfiguration.referenceFluidDepthMeters = 50.0;
            w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            w.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
            w.planetConfiguration.enableRadiativeCoolingToSpace = false;
            w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            w.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
            w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = mantleTempKelvin;
            w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 20.0;
            w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
            w.currentPlanetState = w.initialPlanetState;
            w.isSimulationPaused = true;

            render::simulation::GpuSimulationEngine eng;
            if (!eng.initialize(graphicsDevice, w)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchRadiativeTimeJump(cmd, w, 10.0 * kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool synced = eng.syncCurrentPlanetStateBlocking(w);
            eng.shutdown();
            if (!synced) {
                return false;
            }
            outCrustMeters = w.latestPlanetDiagnostics.meanCrustThicknessMeters;
            outWaterTempKelvin = w.latestPlanetDiagnostics.meanTemperatureKelvin;
            outGeoFlux = w.latestPlanetDiagnostics.meanBasalGeothermalFluxWattsPerSquareMeter;
            outBudgetDrift = w.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
            return true;
        };

        double isoCrust = 0.0, isoTemp = 0.0, isoFlux = 0.0, isoDrift = 0.0;
        double hotCrust = 0.0, hotTemp = 0.0, hotFlux = 0.0, hotDrift = 0.0;
        if (!runWaterCrustCase(280.0, isoCrust, isoTemp, isoFlux, isoDrift) ||
            !runWaterCrustCase(2250.0, hotCrust, hotTemp, hotFlux, hotDrift)) {
            return false;
        }
        if (std::abs(isoCrust - 20.0) > 1.0e-4 ||
            std::abs(isoTemp - 280.0) > 1.0e-4 ||
            std::abs(isoFlux) > 1.0e-6 ||
            hotCrust <= 30.0 || hotCrust >= 35.0 ||
            hotTemp <= 280.0 ||
            std::abs(hotDrift) > 1.0e-10) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 review GPU Water crust): iso(crust=%.4f T=%.4f flux=%.3e) hot(crust=%.4f T=%.4f drift=%+.3e)\n",
                isoCrust, isoTemp, isoFlux, hotCrust, hotTemp, hotDrift
            );
            return false;
        }
    }

    // 6. Regression (#93 review): Crossing SCVT cell boundaries (A: 250 m crust -> B: 50 km crust) via nearby
    //    landing, evicted-journal replay, and walking reanchor must adopt cell B's authoritative geothermal flux.
    {
        const auto dirA = sphere::computeDirectionFromGeographicDegrees(0.0, 0.50);
        const auto dirB = sphere::computeDirectionFromGeographicDegrees(0.0, 0.55);

        auto buildTwoCrustWorld = [&](const math::Vector3Double& startDir) {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
            w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            w.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
            w.planetConfiguration.referenceFluidDepthMeters = 2000.0;
            w.planetConfiguration.enableRadiativeCoolingToSpace = false;
            w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            w.planetConfiguration.interiorConfiguration.enableCrustalGrowth = false;
            w.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
            w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = 2250.0;
            w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 250.0;
            w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);

            const std::uint32_t cellA = sphere::locateVoronoiCell(w.planetGrid, dirA);
            const std::uint32_t cellB = sphere::locateVoronoiCell(w.planetGrid, dirB);
            w.initialPlanetState.crustThicknessMeters[cellA] = 250.0;
            w.initialPlanetState.crustThicknessMeters[cellB] = 50000.0;
            w.currentPlanetState = w.initialPlanetState;
            w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, startDir);
            w.isSimulationPaused = true;
            engine::world::switchActiveViewMode(w, engine::camera::ViewMode::SurfaceVoxels);
            return w;
        };

        auto readCenterD0TempDelta = [&](render::simulation::GpuSimulationEngine& eng, double& outDeltaK) -> bool {
            std::vector<engine::gpu::GpuSurfaceCellState> states;
            if (!eng.downloadActiveSurfaceStates(states)) {
                return false;
            }
            const auto& c = states[flatSurfaceIndex(0U, 256U, 256U)];
            const double exactTheta =
                (static_cast<double>(c.depthTemperatureProduct) + static_cast<double>(c.depthTemperatureProductLow)) /
                std::max(static_cast<double>(c.fluidDepthMeters), 1.0e-3);
            outDeltaK = exactTheta - 1200.0;
            return true;
        };

        // Path 1: Direct start in B (50 km crust) + 1y jump.
        double directDeltaK = 0.0;
        {
            engine::world::SimulationWorldState directWorld = buildTwoCrustWorld(dirB);
            render::simulation::GpuSimulationEngine directEngine;
            if (!directEngine.initialize(graphicsDevice, directWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                directEngine.dispatchRadiativeTimeJump(cmd, directWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool ok = readCenterD0TempDelta(directEngine, directDeltaK);
            directEngine.shutdown();
            if (!ok) {
                return false;
            }
        }

        // Path 2: Start in A (250 m crust) -> nearby landing in B (50 km crust) -> +1y jump.
        double nearbyDeltaK = 0.0;
        {
            engine::world::SimulationWorldState nearbyWorld = buildTwoCrustWorld(dirA);
            render::simulation::GpuSimulationEngine nearbyEngine;
            if (!nearbyEngine.initialize(graphicsDevice, nearbyWorld)) {
                return false;
            }
            engine::world::switchActiveViewMode(nearbyWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(nearbyWorld, dirB);
            nearbyEngine.preparePendingSurfaceTransition(nearbyWorld);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                nearbyEngine.dispatchRadiativeTimeJump(cmd, nearbyWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool ok = readCenterD0TempDelta(nearbyEngine, nearbyDeltaK);
            nearbyEngine.shutdown();
            if (!ok) {
                return false;
            }
        }

        // Path 3: Start in A -> nearby landing in B -> visit 5 distant sites (evicting B from 4-slot LRU cache) ->
        //         +1y jump while away -> return to B (reconstructing from origin + RecordedSurfaceShift replay).
        double evictedReplayDeltaK = 0.0;
        {
            engine::world::SimulationWorldState replayWorld = buildTwoCrustWorld(dirA);
            render::simulation::GpuSimulationEngine replayEngine;
            if (!replayEngine.initialize(graphicsDevice, replayWorld)) {
                return false;
            }
            engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(replayWorld, dirB);
            replayEngine.preparePendingSurfaceTransition(replayWorld);

            const double evictionLongitudes[5] = {45.0, 95.0, 145.0, -145.0, -95.0};
            for (double lonDeg : evictionLongitudes) {
                engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
                engine::world::landAtPlanetDirection(
                    replayWorld, sphere::computeDirectionFromGeographicDegrees(0.0, lonDeg)
                );
                replayEngine.preparePendingSurfaceTransition(replayWorld);
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                replayEngine.dispatchRadiativeTimeJump(cmd, replayWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(replayWorld, dirB);
            replayEngine.preparePendingSurfaceTransition(replayWorld);
            int guard = 0;
            while (replayEngine.isSurfaceTransitionInProgress() && guard < 64) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                replayEngine.dispatchFrameSimulation(
                    cmd, replayWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                ++guard;
            }
            const bool ok = !replayEngine.isSurfaceTransitionInProgress() &&
                            readCenterD0TempDelta(replayEngine, evictedReplayDeltaK);
            replayEngine.shutdown();
            if (!ok) {
                std::fprintf(stderr, "[test-gpu] FAILED (#93 review Path 3 evictedReplay): guard=%d\n", guard);
                return false;
            }
        }

        // Path 4: Walking reanchor across the A -> B cell boundary, compared against direct landing at the exact walked anchor.
        double walkDeltaK = 0.0;
        double directAtWalkedAnchorDeltaK = 0.0;
        {
            // Find the exact east-west boundary between cellA and cellB on the equator by binary search.
            engine::world::SimulationWorldState probeWorld = buildTwoCrustWorld(dirA);
            const std::uint32_t cellA = sphere::locateVoronoiCell(probeWorld.planetGrid, dirA);
            const std::uint32_t cellB = sphere::locateVoronoiCell(probeWorld.planetGrid, dirB);
            double lonLow = 0.50;
            double lonHigh = 0.55;
            for (int iter = 0; iter < 30; ++iter) {
                const double lonMid = 0.5 * (lonLow + lonHigh);
                const std::uint32_t cellMid = sphere::locateVoronoiCell(
                    probeWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, lonMid)
                );
                if (cellMid == cellA) {
                    lonLow = lonMid;
                } else {
                    lonHigh = lonMid;
                }
            }
            // Start in cellA right beside the Voronoi boundary and walk 8 m across it into cellB.
            const auto boundaryAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
                probeWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, lonLow)
            );
            const float walkStepEastMeters =
                (engine::voxel::advanceSurfaceAnchorByLocalMeters(
                     probeWorld.planetGrid, boundaryAnchor, 8.0, 0.0
                 ).hostingPlanetCellIndex == cellB)
                    ? 8.0f
                    : -8.0f;
            engine::world::SimulationWorldState walkWorld =
                buildTwoCrustWorld(boundaryAnchor.anchorDirection);
            if (walkWorld.surfaceAnchor.hostingPlanetCellIndex != cellA) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#93 review Path 4 start): got cell %u expected cellA=%u (cellB=%u lonLow=%.8f)\n",
                    walkWorld.surfaceAnchor.hostingPlanetCellIndex, cellA, cellB, lonLow
                );
                return false;
            }
            render::simulation::GpuSimulationEngine walkEngine;
            if (!walkEngine.initialize(graphicsDevice, walkWorld)) {
                return false;
            }
            engine::world::moveSurfaceCameraAndReanchor(walkWorld, walkStepEastMeters, 0.0f, 0.0f);
            if (walkWorld.surfaceAnchor.hostingPlanetCellIndex != cellB) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#93 review Path 4 walk): after 8m east got cell %u expected cellB=%u (cellA=%u lon=%.8f)\n",
                    walkWorld.surfaceAnchor.hostingPlanetCellIndex, cellB, cellA, walkWorld.surfaceAnchor.longitudeDegrees
                );
                walkEngine.shutdown();
                return false;
            }
            const math::Vector3Double walkedDirection = walkWorld.surfaceAnchor.anchorDirection;
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                walkEngine.dispatchFrameSimulation(
                    cmd, walkWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                walkEngine.dispatchRadiativeTimeJump(cmd, walkWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool walkOk = readCenterD0TempDelta(walkEngine, walkDeltaK);
            walkEngine.shutdown();
            if (!walkOk) {
                return false;
            }

            engine::world::SimulationWorldState directWalkedWorld = buildTwoCrustWorld(walkedDirection);
            render::simulation::GpuSimulationEngine directWalkedEngine;
            if (!directWalkedEngine.initialize(graphicsDevice, directWalkedWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                directWalkedEngine.dispatchRadiativeTimeJump(cmd, directWalkedWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool directWalkedOk = readCenterD0TempDelta(directWalkedEngine, directAtWalkedAnchorDeltaK);
            directWalkedEngine.shutdown();
            if (!directWalkedOk) {
                return false;
            }
        }

        std::printf(
            "[test-gpu] #93 review boundary crossing (+1y): B(direct=+%.9f nearby=+%.9f evictedReplay=+%.9f K) | walked(direct=+%.9f walk=+%.9f K)\n",
            directDeltaK, nearbyDeltaK, evictedReplayDeltaK, directAtWalkedAnchorDeltaK, walkDeltaK
        );
        if (directDeltaK <= 1.0e-4 || directDeltaK >= 2.0e-3 ||
            std::abs(nearbyDeltaK - directDeltaK) > 1.0e-6 ||
            std::abs(evictedReplayDeltaK - directDeltaK) > 1.0e-6 ||
            std::abs(walkDeltaK - directAtWalkedAnchorDeltaK) > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 review boundary crossing): direct=%.9f nearby=%.9f replay=%.9f walk=%.9f directWalked=%.9f\n",
                directDeltaK, nearbyDeltaK, evictedReplayDeltaK, walkDeltaK, directAtWalkedAnchorDeltaK
            );
            return false;
        }
    }

    // 7. Regression (#106 / #94): Production orbital warp (seed 42, 40,962 cells, 8 macro-steps/frame, zero blobs)
    //    must organically self-nucleate and sustain localized partially molten (sf < 0.999), glowing (> 1400 K),
    //    thin-crust (< 5 m) volcanic hotspots across +100y / +500y / +2,000y (not a global magma flood: <= 15% molten)
    //    while cold regions thicken (> 300 m) with exact < 1e-9 energy closure.
    {
        engine::world::SimulationWorldState prodWorld = engine::world::createInitialSimulationWorld(42ULL);
        prodWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(prodWorld, engine::camera::ViewMode::OrbitalGlobe);

        render::simulation::GpuSimulationEngine prodEngine;
        if (!prodEngine.initialize(graphicsDevice, prodWorld)) {
            return false;
        }

        const double targetYears[3] = {100.0, 500.0, 2000.0};
        double elapsedYears = 0.0;
        for (double targetYear : targetYears) {
            engine::world::queueOrbitalTimeWarpDuration(prodWorld, (targetYear - elapsedYears) * kYearSeconds);
            elapsedYears = targetYear;
            while (prodWorld.pendingOrbitalWarpSeconds > 1.0e-6) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                prodEngine.dispatchOrbitalTimeWarpBudget(cmd, prodWorld, 1.0 / 60.0, 8U);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            if (!prodEngine.syncCurrentPlanetStateBlocking(prodWorld)) {
                prodEngine.shutdown();
                return false;
            }
            const auto& st = prodWorld.currentPlanetState;
            const auto& diag = prodWorld.latestPlanetDiagnostics;
            const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(prodWorld));
            std::uint32_t moltenCount = 0U;
            std::uint32_t glowingCount = 0U;
            std::uint32_t thinHotspotCount = 0U;
            std::uint32_t coldSolidCount = 0U;
            for (std::uint32_t i = 0U; i < prodWorld.planetGrid.totalCellCount; ++i) {
                if (st.solidFraction[i] < 0.999) {
                    ++moltenCount;
                }
                if (st.temperatureKelvin[i] > 700.0) {
                    ++glowingCount;
                }
                if (st.temperatureKelvin[i] > 1400.0 && st.solidFraction[i] < 0.999 &&
                    st.crustThicknessMeters[i] < 5.0) {
                    ++thinHotspotCount;
                }
                if (st.temperatureKelvin[i] < 500.0 && st.solidFraction[i] >= 0.999 &&
                    st.crustThicknessMeters[i] > (targetYear >= 2000.0 ? 300.0 : 60.0)) {
                    ++coldSolidCount;
                }
            }
            const double moltenFraction =
                static_cast<double>(moltenCount) / static_cast<double>(prodWorld.planetGrid.totalCellCount);
            if (targetYear >= 2000.0) {
                std::printf(
                    "[test-gpu] #106 emergent multi-kyr GPU (seed 42 +%.0fy): T_surf=%.1f..%.1f K | crust=%.2f..%.1f m | hotspots=%u molten=%u(%.1f%%) glowing=%u | drift=%+.2e\n",
                    targetYear,
                    diag.minimumTemperatureKelvin, diag.maximumTemperatureKelvin,
                    diag.minimumCrustThicknessMeters, diag.maximumCrustThicknessMeters,
                    thinHotspotCount, moltenCount, 100.0 * moltenFraction, glowingCount,
                    diag.relativeEnergyBudgetDrift
                );
            }
            if (thinHotspotCount == 0U ||
                moltenCount == 0U ||
                moltenFraction > 0.15 ||
                glowingCount == 0U ||
                coldSolidCount < prodWorld.planetGrid.totalCellCount / 2U ||
                std::abs(diag.relativeEnergyBudgetDrift) > 1.0e-9 ||
                surfNormDrift > 1.0e-6) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#106 emergent multi-kyr GPU y=%.0f): hotspots=%u molten=%u(%.1f%%) coldSolid=%u/%u Ts=%.1f..%.1f crust=%.2f..%.1f drift=%+.3e\n",
                    targetYear,
                    thinHotspotCount, moltenCount, 100.0 * moltenFraction,
                    coldSolidCount, prodWorld.planetGrid.totalCellCount,
                    diag.minimumTemperatureKelvin, diag.maximumTemperatureKelvin,
                    diag.minimumCrustThicknessMeters, diag.maximumCrustThicknessMeters,
                    diag.relativeEnergyBudgetDrift
                );
                prodEngine.shutdown();
                return false;
            }
        }
        prodEngine.shutdown();
    }

    // 8. Regression (#94 review P1 #2): GPU & CPU basal crust erosion must stay continuous, monotonic,
    //    and rate-bounded across both sides of the exact d_eq = 0 boundary on 1 canonical month.
    {
        constexpr double kMonthSeconds = kYearSeconds / 12.0;
        interior::PlanetInteriorConfiguration refCfg{};
        refCfg.upperMantleInitialTemperatureOffsetKelvin = 0.0;
        refCfg.initialMantlePerturbationRmsKelvin = 0.0;
        auto computeActiveEqMeters = [&](double mantleTempK) {
            interior::PlanetInteriorConfiguration evalCfg = refCfg;
            evalCfg.initialMantlePotentialTemperatureKelvin = mantleTempK;
            const double dT = std::max(mantleTempK - 1100.0, 1.0);
            const double bl = interior::computeEffectiveBoundaryLayerThicknessMeters(evalCfg, mantleTempK);
            const double qPipe =
                interior::computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(evalCfg, mantleTempK, 100.0) * dT;
            const double qConv =
                evalCfg.convectiveReferenceHeatFluxWattsPerSquareMeter *
                std::pow(dT / (evalCfg.convectiveReferenceTemperatureKelvin - 300.0), evalCfg.convectiveNusseltExponent);
            return (evalCfg.crustThermalConductivityWattsPerMeterKelvin * dT) / (qConv + qPipe) - bl;
        };
        double tLow = refCfg.plumeHeatPipeThresholdTemperatureKelvin;
        double tHigh = refCfg.plumeHeatPipeThresholdTemperatureKelvin + 80.0;
        for (int iter = 0; iter < 50; ++iter) {
            const double tMid = 0.5 * (tLow + tHigh);
            if (computeActiveEqMeters(tMid) > 0.0) {
                tLow = tMid;
            } else {
                tHigh = tMid;
            }
        }
        const double tBelow = tLow - 1.0e-3;
        const double tAbove = tHigh + 1.0e-3;

        auto runZeroEqBoundaryCase = [&](double mantleTempK, double& outCpuCrust, double& outGpuCrust) -> bool {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(94ULL);
            w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            w.planetConfiguration.initialMeanTemperatureKelvin = 1100.0;
            w.planetConfiguration.enableRadiativeCoolingToSpace = false;
            w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            w.planetConfiguration.interiorConfiguration.upperMantleInitialTemperatureOffsetKelvin = 0.0;
            w.planetConfiguration.interiorConfiguration.initialMantlePerturbationRmsKelvin = 0.0;
            w.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
            w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = mantleTempK;
            w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 100.0;
            w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
            w.currentPlanetState = w.initialPlanetState;
            w.isSimulationPaused = true;

            planet::PlanetState cpuState = w.initialPlanetState;
            planet::advancePlanetRadiativeJump(w.planetGrid, w.planetConfiguration, cpuState, kMonthSeconds);
            outCpuCrust = cpuState.crustThicknessMeters[0];

            render::simulation::GpuSimulationEngine eng;
            if (!eng.initialize(graphicsDevice, w)) {
                return false;
            }
            engine::world::switchActiveViewMode(w, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::queueOrbitalTimeWarpDuration(w, kMonthSeconds);
            while (w.pendingOrbitalWarpSeconds > 1.0e-6) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchOrbitalTimeWarpBudget(cmd, w, 1.0 / 60.0, 8U);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            const bool synced = eng.syncCurrentPlanetStateBlocking(w);
            eng.shutdown();
            if (!synced) {
                return false;
            }
            outGpuCrust = w.currentPlanetState.crustThicknessMeters[0];
            return true;
        };

        double cpuBelow = 0.0, gpuBelow = 0.0;
        double cpuAbove = 0.0, gpuAbove = 0.0;
        if (!runZeroEqBoundaryCase(tBelow, cpuBelow, gpuBelow) ||
            !runZeroEqBoundaryCase(tAbove, cpuAbove, gpuAbove)) {
            return false;
        }
        std::printf(
            "[test-gpu] #94 review d_eq=0 boundary (1mo, 100m): T=%.4f K (CPU=%.5f GPU=%.5f m) | T=%.4f K (CPU=%.5f GPU=%.5f m)\n",
            tBelow, cpuBelow, gpuBelow, tAbove, cpuAbove, gpuAbove
        );
        if (cpuBelow <= 99.0 || cpuBelow >= 100.0 ||
            gpuBelow <= 99.0 || gpuBelow >= 100.0 ||
            cpuAbove <= 99.0 || cpuAbove >= 100.0 ||
            gpuAbove <= 99.0 || gpuAbove >= 100.0 ||
            std::abs(cpuBelow - cpuAbove) > 1.0e-2 ||
            std::abs(gpuBelow - gpuAbove) > 1.0e-2 ||
            std::abs(cpuBelow - gpuBelow) > 1.0e-3 ||
            std::abs(cpuAbove - gpuAbove) > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#94 review d_eq=0 boundary): below(CPU=%.5f GPU=%.5f) above(CPU=%.5f GPU=%.5f)\n",
                cpuBelow, gpuBelow, cpuAbove, gpuAbove
            );
            return false;
        }
    }

    // 9. Regression (#93 follow-up review): Two surface anchors 4 m on opposite sides of a steep SCVT
    //    hotspot Voronoi boundary (seed 42, +100y orbital warp on Metal) must receive continuously
    //    interpolated geothermal heat flux rather than a discontinuous cell-to-cell cliff.
    {
        engine::world::SimulationWorldState evolvedWorld = engine::world::createInitialSimulationWorld(42ULL);
        evolvedWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(evolvedWorld, engine::camera::ViewMode::OrbitalGlobe);
        {
            render::simulation::GpuSimulationEngine evoEngine;
            if (!evoEngine.initialize(graphicsDevice, evolvedWorld)) {
                return false;
            }
            engine::world::queueOrbitalTimeWarpDuration(evolvedWorld, 100.0 * kYearSeconds);
            while (evolvedWorld.pendingOrbitalWarpSeconds > 1.0e-6) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                evoEngine.dispatchOrbitalTimeWarpBudget(cmd, evolvedWorld, 1.0 / 60.0, 8U);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            const bool synced = evoEngine.syncCurrentPlanetStateBlocking(evolvedWorld);
            evoEngine.shutdown();
            if (!synced) {
                return false;
            }
        }

        // Locate the Voronoi edge with the largest cell-to-cell geothermal flux contrast on the +100y globe.
        const auto& grid = evolvedWorld.planetGrid;
        const auto& st = evolvedWorld.currentPlanetState;
        const auto& intCfg = evolvedWorld.planetConfiguration.interiorConfiguration;
        std::uint32_t steepCell0 = 0U;
        std::uint32_t steepCell1 = 0U;
        double maxRawFluxContrast = 0.0;
        for (const auto& edge : grid.edges) {
            const double q0 = st.basalGeothermalFluxWattsPerSquareMeter[edge.firstCellIndex];
            const double q1 = st.basalGeothermalFluxWattsPerSquareMeter[edge.secondCellIndex];
            const double contrast = std::abs(q0 - q1);
            if (contrast > maxRawFluxContrast && q0 > 1.0e3 && q1 > 1.0e3) {
                maxRawFluxContrast = contrast;
                steepCell0 = edge.firstCellIndex;
                steepCell1 = edge.secondCellIndex;
            }
        }

        const math::Vector3Double dir0 = grid.cellDirections[steepCell0];
        const math::Vector3Double dir1 = grid.cellDirections[steepCell1];
        const math::Vector3Double midpointDir = math::normalizeVector(math::addVectors(dir0, dir1));
        const math::Vector3Double axisDir = math::normalizeVector(math::subtractVectors(dir1, dir0));
        const double offsetRadians = 4.0 / evolvedWorld.planetConfiguration.planetRadiusMeters;
        const math::Vector3Double side0Dir =
            math::normalizeVector(math::subtractVectors(midpointDir, math::scaleVector(axisDir, offsetRadians)));
        const math::Vector3Double side1Dir =
            math::normalizeVector(math::addVectors(midpointDir, math::scaleVector(axisDir, offsetRadians)));
        const std::uint32_t loc0 = sphere::locateVoronoiCell(grid, side0Dir);
        const std::uint32_t loc1 = sphere::locateVoronoiCell(grid, side1Dir);

        const auto sample0 = planet::samplePlanetContinuousAtDirection(grid, evolvedWorld.planetConfiguration, st, side0Dir);
        const auto sample1 = planet::samplePlanetContinuousAtDirection(grid, evolvedWorld.planetConfiguration, st, side1Dir);
        const double contFlux0 = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
            intCfg,
            intCfg.initialMantlePotentialTemperatureKelvin + sample0.mantleTemperatureDeltaKelvin,
            sample0.temperatureKelvin,
            sample0.crustThicknessMeters
        );
        const double contFlux1 = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
            intCfg,
            intCfg.initialMantlePotentialTemperatureKelvin + sample1.mantleTemperatureDeltaKelvin,
            sample1.temperatureKelvin,
            sample1.crustThicknessMeters
        );

        auto measureIsolatedLocalGeothermalGain = [&](const math::Vector3Double& anchorDir, double& outGainK) -> bool {
            engine::world::SimulationWorldState localWorld = engine::world::createInitialSimulationWorld(42ULL);
            localWorld.planetConfiguration = evolvedWorld.planetConfiguration;
            localWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
            localWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            localWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            localWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            localWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            localWorld.initialPlanetState = evolvedWorld.currentPlanetState;
            localWorld.currentPlanetState = evolvedWorld.currentPlanetState;
            localWorld.elapsedSimulationSeconds = evolvedWorld.elapsedSimulationSeconds;
            localWorld.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(localWorld.planetGrid, anchorDir);
            localWorld.isSimulationPaused = true;
            engine::world::switchActiveViewMode(localWorld, engine::camera::ViewMode::SurfaceVoxels);

            render::simulation::GpuSimulationEngine localEngine;
            if (!localEngine.initialize(graphicsDevice, localWorld)) {
                return false;
            }
            std::vector<engine::gpu::GpuSurfaceCellState> beforeStates;
            if (!localEngine.downloadActiveSurfaceStates(beforeStates)) {
                localEngine.shutdown();
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                localEngine.dispatchRadiativeTimeJump(cmd, localWorld, 1.0 / 60.0);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
            const bool ok = localEngine.downloadActiveSurfaceStates(afterStates);
            localEngine.shutdown();
            if (!ok) {
                return false;
            }
            const auto& b = beforeStates[flatSurfaceIndex(0U, 256U, 256U)];
            const auto& a = afterStates[flatSurfaceIndex(0U, 256U, 256U)];
            const double beforeTheta =
                (static_cast<double>(b.depthTemperatureProduct) + static_cast<double>(b.depthTemperatureProductLow)) /
                std::max(static_cast<double>(b.fluidDepthMeters), 1.0e-3);
            const double afterTheta =
                (static_cast<double>(a.depthTemperatureProduct) + static_cast<double>(a.depthTemperatureProductLow)) /
                std::max(static_cast<double>(a.fluidDepthMeters), 1.0e-3);
            outGainK = afterTheta - beforeTheta;
            return true;
        };

        double gain0K = 0.0;
        double gain1K = 0.0;
        if (!measureIsolatedLocalGeothermalGain(side0Dir, gain0K) ||
            !measureIsolatedLocalGeothermalGain(side1Dir, gain1K)) {
            return false;
        }
        const double relGainDiff =
            std::abs(gain0K - gain1K) / std::max(std::max(std::abs(gain0K), std::abs(gain1K)), 1.0e-15);

        std::printf(
            "[test-gpu] #93 follow-up ±4m boundary continuity (cells %u/%u, rawDiff=%.1f W/m^2): contFlux=%.1f vs %.1f W/m^2 (diff=%.2f W/m^2) | local 1/60s gain=%.4e vs %.4e K (rel=%.3e)\n",
            steepCell0, steepCell1, maxRawFluxContrast, contFlux0, contFlux1, std::abs(contFlux0 - contFlux1),
            gain0K, gain1K, relGainDiff
        );
        if (loc0 != steepCell0 || loc1 != steepCell1 ||
            maxRawFluxContrast < 5000.0 ||
            std::abs(contFlux0 - contFlux1) > 100.0 ||
            gain0K <= 0.0 || gain1K <= 0.0 ||
            relGainDiff > 5.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 follow-up ±4m continuity): loc=%u/%u exp=%u/%u rawDiff=%.1f contDiff=%.2f gain=%.4e/%.4e rel=%.3e\n",
                loc0, loc1, steepCell0, steepCell1, maxRawFluxContrast, std::abs(contFlux0 - contFlux1),
                gain0K, gain1K, relGainDiff
            );
            return false;
        }
    }

    // 8. Regression (#106 review P1 & P2):
    //    (P1) True Rayleigh-Benard buoyancy vanishes on GPU at g = 0 and amplifies small 3.5 K perturbations
    //         into localized molten thin-crust hotspots on the full 40,962-cell sphere (+100y).
    //    (P2) 48-bit double-single broadUpperMantleDelta accumulates sub-ULP increments across 240 live 60 Hz
    //         steps after +100y (matching CPU >30,000 active cells instead of freezing at 0 on Metal).
    {
        constexpr double kSecondsPerYear = 365.25 * 86400.0;
        // (P1a) Zero-gravity GPU check: Ra_loc == 0 <= Ra_c -> 0 hotspots, maxT < 400 K.
        engine::world::SimulationWorldState zeroGWorld = engine::world::createInitialSimulationWorld(42ULL);
        zeroGWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
        zeroGWorld.initialPlanetState =
            derivean::simulation::planet::initializePlanetState(zeroGWorld.planetGrid, zeroGWorld.planetConfiguration);
        zeroGWorld.currentPlanetState = zeroGWorld.initialPlanetState;
        zeroGWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        render::simulation::GpuSimulationEngine zeroGEngine;
        if (!zeroGEngine.initialize(graphicsDevice, zeroGWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            zeroGEngine.dispatchRadiativeTimeJump(cmd, zeroGWorld, 100.0 * kSecondsPerYear);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!zeroGEngine.syncCurrentPlanetStateBlocking(zeroGWorld)) {
            zeroGEngine.shutdown();
            return false;
        }
        std::size_t zeroGHotspots = 0U;
        double zeroGMaxTemp = 0.0;
        for (std::size_t i = 0U; i < zeroGWorld.planetGrid.totalCellCount; ++i) {
            zeroGMaxTemp = std::max(zeroGMaxTemp, zeroGWorld.currentPlanetState.temperatureKelvin[i]);
            if (zeroGWorld.currentPlanetState.temperatureKelvin[i] > 1400.0) {
                ++zeroGHotspots;
            }
        }
        zeroGEngine.shutdown();

        // (P1b) Small sub-threshold perturbation (RMS = 3.5 K) on full 40,962-cell GPU planet (+100y).
        engine::world::SimulationWorldState smallPertWorld = engine::world::createInitialSimulationWorld(42ULL);
        smallPertWorld.planetConfiguration.interiorConfiguration.initialMantlePerturbationRmsKelvin = 3.5;
        smallPertWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
            smallPertWorld.planetGrid, smallPertWorld.planetConfiguration
        );
        smallPertWorld.currentPlanetState = smallPertWorld.initialPlanetState;
        smallPertWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        render::simulation::GpuSimulationEngine smallPertEngine;
        if (!smallPertEngine.initialize(graphicsDevice, smallPertWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            smallPertEngine.dispatchRadiativeTimeJump(cmd, smallPertWorld, 100.0 * kSecondsPerYear);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!smallPertEngine.syncCurrentPlanetStateBlocking(smallPertWorld)) {
            smallPertEngine.shutdown();
            return false;
        }
        std::size_t smallPertHotspots = 0U;
        double smallPertMaxTemp = 0.0;
        double smallPertMinCrust = 1.0e30;
        double smallPertMaxCrust = 0.0;
        for (std::size_t i = 0U; i < smallPertWorld.planetGrid.totalCellCount; ++i) {
            const double t = smallPertWorld.currentPlanetState.temperatureKelvin[i];
            const double d = smallPertWorld.currentPlanetState.crustThicknessMeters[i];
            smallPertMaxTemp = std::max(smallPertMaxTemp, t);
            smallPertMinCrust = std::min(smallPertMinCrust, d);
            smallPertMaxCrust = std::max(smallPertMaxCrust, d);
            if (t > 1400.0 && smallPertWorld.currentPlanetState.solidFraction[i] < 0.999 && d < 5.0) {
                ++smallPertHotspots;
            }
        }
        smallPertEngine.shutdown();

        // (P2) 240 live 60 Hz steps after +100y on full 40,962-cell GPU planet vs CPU from identical GPU readback.
        engine::world::SimulationWorldState liveWorld = engine::world::createInitialSimulationWorld(42ULL);
        liveWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        render::simulation::GpuSimulationEngine liveEngine;
        if (!liveEngine.initialize(graphicsDevice, liveWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            liveEngine.dispatchRadiativeTimeJump(cmd, liveWorld, 100.0 * kSecondsPerYear);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!liveEngine.syncCurrentPlanetStateBlocking(liveWorld)) {
            liveEngine.shutdown();
            return false;
        }
        const std::vector<double> broadBefore = liveWorld.currentPlanetState.broadUpperMantleDeltaKelvin;
        derivean::simulation::planet::PlanetState cpuLiveState = liveWorld.currentPlanetState;

        constexpr double kLiveStepSeconds = 1.0 / 60.0;
        constexpr int kLiveStepCount = 240;
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int step = 0; step < kLiveStepCount; ++step) {
                liveWorld.elapsedSimulationSeconds += kLiveStepSeconds;
                liveWorld.completedSimulationSteps += 1ULL;
                liveEngine.dispatchFrameSimulation(
                    cmd, liveWorld, kLiveStepSeconds,
                    glm::vec3{0.0f, 10.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
            }
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!liveEngine.syncCurrentPlanetStateBlocking(liveWorld)) {
            liveEngine.shutdown();
            return false;
        }
        liveEngine.shutdown();

        for (int step = 0; step < kLiveStepCount; ++step) {
            derivean::simulation::planet::advancePlanetContinuum(
                liveWorld.planetGrid, liveWorld.planetConfiguration, cpuLiveState, kLiveStepSeconds
            );
        }

        std::size_t gpuChangedBroadCells = 0U;
        std::size_t cpuChangedBroadCells = 0U;
        double gpuMaxBroadDelta = 0.0;
        double cpuMaxBroadDelta = 0.0;
        for (std::size_t i = 0U; i < liveWorld.planetGrid.totalCellCount; ++i) {
            const double gpuDiff =
                std::abs(liveWorld.currentPlanetState.broadUpperMantleDeltaKelvin[i] - broadBefore[i]);
            const double cpuDiff = std::abs(cpuLiveState.broadUpperMantleDeltaKelvin[i] - broadBefore[i]);
            if (gpuDiff > 0.0) {
                ++gpuChangedBroadCells;
            }
            if (cpuDiff > 0.0) {
                ++cpuChangedBroadCells;
            }
            gpuMaxBroadDelta = std::max(gpuMaxBroadDelta, gpuDiff);
            cpuMaxBroadDelta = std::max(cpuMaxBroadDelta, cpuDiff);
        }

        const double maxDeltaRelError =
            std::abs(gpuMaxBroadDelta - cpuMaxBroadDelta) / std::max(cpuMaxBroadDelta, 1.0e-30);
        const bool p1Passed =
            (zeroGHotspots == 0U) &&
            (zeroGMaxTemp < 400.0) &&
            (smallPertHotspots >= 1U) &&
            (smallPertMaxTemp > 1400.0) &&
            (smallPertMinCrust < 5.0) &&
            (smallPertMaxCrust > 70.0);
        const bool p2Passed =
            (gpuChangedBroadCells > 30000U) &&
            (cpuChangedBroadCells > 30000U) &&
            (gpuMaxBroadDelta > 1.0e-10) &&
            (maxDeltaRelError < 0.15);

        std::printf(
            "[test-gpu] #106 review P1&P2: zeroG(hot=%zu maxT=%.1f K) | rms3.5K(hot=%zu maxT=%.1f K crust=%.2f..%.2f m) | 240x60Hz broad(gpu=%zu max=%.2e K vs cpu=%zu max=%.2e K rel=%.2e)\n",
            zeroGHotspots, zeroGMaxTemp,
            smallPertHotspots, smallPertMaxTemp, smallPertMinCrust, smallPertMaxCrust,
            gpuChangedBroadCells, gpuMaxBroadDelta, cpuChangedBroadCells, cpuMaxBroadDelta, maxDeltaRelError
        );
        if (!p1Passed || !p2Passed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#106 review P1=%s P2=%s)\n", p1Passed ? "PASS" : "FAIL", p2Passed ? "PASS" : "FAIL");
            return false;
        }
    }

    // 8. Slice 4.3 (#95): Metal GPU 3-layer separation, Peridotite->Basalt->Granite differentiation,
    //    crust age vs resurfacing, Airy + thermal isostatic topography parity vs CPU FP64 (+100y),
    //    multi-kyr mountains/basins (+2000y) propagating identically into landed D0-D3 surface voxels,
    //    and same-seed A/B physics toggle verification.
    {
        engine::world::SimulationWorldState gpuWorld = engine::world::createInitialSimulationWorld(42ULL);
        planet::PlanetState cpuState = gpuWorld.initialPlanetState;

        render::simulation::GpuSimulationEngine gpuEngine;
        if (!gpuEngine.initialize(graphicsDevice, gpuWorld)) {
            return false;
        }

        // Jump +100y on GPU & CPU FP64 and verify per-cell parity on all Slice 4.3 fields.
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 100.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        planet::advancePlanetRadiativeJump(gpuWorld.planetGrid, gpuWorld.planetConfiguration, cpuState, 100.0 * kYearSeconds);
        if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
            gpuEngine.shutdown();
            return false;
        }
        const auto diag100y = gpuWorld.latestPlanetDiagnostics;
        const double relief100y = diag100y.maximumBedrockElevationMeters - diag100y.minimumBedrockElevationMeters;

        double maxBedrockParityErr = 0.0;
        double maxChemCrustParityErr = 0.0;
        double maxFelsicParityErr = 0.0;
        double maxLithParityErr = 0.0;
        double maxAsthVisParityErr = 0.0;
        for (std::size_t i = 0U; i < gpuWorld.planetGrid.totalCellCount; ++i) {
            maxBedrockParityErr = std::max(
                maxBedrockParityErr,
                std::abs(gpuWorld.currentPlanetState.bedrockElevationMeters[i] - cpuState.bedrockElevationMeters[i])
            );
            maxChemCrustParityErr = std::max(
                maxChemCrustParityErr,
                std::abs(gpuWorld.currentPlanetState.chemicalCrustThicknessMeters[i] - cpuState.chemicalCrustThicknessMeters[i])
            );
            maxFelsicParityErr = std::max(
                maxFelsicParityErr,
                std::abs(gpuWorld.currentPlanetState.crustFelsicFraction[i] - cpuState.crustFelsicFraction[i])
            );
            maxLithParityErr = std::max(
                maxLithParityErr,
                std::abs(gpuWorld.currentPlanetState.lithosphereThicknessMeters[i] - cpuState.lithosphereThicknessMeters[i])
            );
            maxAsthVisParityErr = std::max(
                maxAsthVisParityErr,
                std::abs(
                    gpuWorld.currentPlanetState.asthenosphereLog10ViscosityPascalSeconds[i] -
                    cpuState.asthenosphereLog10ViscosityPascalSeconds[i]
                )
            );
        }

        // Advance to +2000y on GPU to verify emergent Granite proto-highlands, Basalt shields, and km-scale relief.
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 1900.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
            gpuEngine.shutdown();
            return false;
        }
        const auto diag2000y = gpuWorld.latestPlanetDiagnostics;
        const double relief2000y = diag2000y.maximumBedrockElevationMeters - diag2000y.minimumBedrockElevationMeters;

        std::uint32_t highlandCell = 0U;
        std::uint32_t basinCell = 0U;
        std::uint32_t graniteCell = UINT32_MAX;
        std::uint32_t basaltCell = UINT32_MAX;
        double maxBedrockVal = -1.0e30;
        double minBedrockVal = 1.0e30;
        std::size_t basaltCount = 0U;
        std::size_t graniteCount = 0U;
        std::size_t distinctLithCount = 0U;
        double minAsthVis = 1.0e9;
        double maxAsthVis = -1.0e9;
        for (std::uint32_t i = 0U; i < gpuWorld.planetGrid.totalCellCount; ++i) {
            const double b = gpuWorld.currentPlanetState.bedrockElevationMeters[i];
            if (b > maxBedrockVal) {
                maxBedrockVal = b;
                highlandCell = i;
            }
            if (b < minBedrockVal) {
                minBedrockVal = b;
                basinCell = i;
            }
            if (gpuWorld.currentPlanetState.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Basalt) {
                ++basaltCount;
                if (basaltCell == UINT32_MAX && gpuWorld.currentPlanetState.solidFraction[i] >= 0.999) {
                    basaltCell = i;
                }
            } else if (gpuWorld.currentPlanetState.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Granite) {
                ++graniteCount;
                if (graniteCell == UINT32_MAX && gpuWorld.currentPlanetState.solidFraction[i] >= 0.999) {
                    graniteCell = i;
                }
            }
            if (gpuWorld.currentPlanetState.lithosphereThicknessMeters[i] >
                gpuWorld.currentPlanetState.chemicalCrustThicknessMeters[i] + 10.0) {
                ++distinctLithCount;
            }
            minAsthVis = std::min(minAsthVis, gpuWorld.currentPlanetState.asthenosphereLog10ViscosityPascalSeconds[i]);
            maxAsthVis = std::max(maxAsthVis, gpuWorld.currentPlanetState.asthenosphereLog10ViscosityPascalSeconds[i]);
        }

        // Land on the emergent Airy highland/basin AND differentiated Granite/Basalt cells:
        // verify D0-D3 centers, GPU crosshair probe, and post-reanchor shifted/stepped D0 all preserve exact lithology (#95 Finding 1).
        const auto landAndInspectCell = [&](
            std::uint32_t targetCell,
            double& outBedrock,
            std::uint32_t outDomainSlots[4],
            std::uint32_t& outProbeSlot,
            std::uint32_t& outPostShiftSlot
        ) -> bool {
            const auto dir = gpuWorld.planetGrid.cellDirections[targetCell];
            engine::world::switchActiveViewMode(gpuWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(gpuWorld, dir);
            gpuEngine.preparePendingSurfaceTransition(gpuWorld);
            std::vector<engine::gpu::GpuSurfaceCellState> states;
            if (!gpuEngine.downloadActiveSurfaceStates(states)) {
                return false;
            }
            outBedrock = static_cast<double>(states[flatSurfaceIndex(0U, 256U, 256U)].bedrockElevationMeters);
            for (std::uint32_t d = 0U; d < 4U; ++d) {
                outDomainSlots[d] = static_cast<std::uint32_t>(
                    std::lround(states[flatSurfaceIndex(d, 256U, 256U)].gpuMaterialIndex)
                );
            }
            // Run GPU crosshair probe + 8 m walking reanchor shift + live step and confirm lithology stays intact.
            const float probeAlt = static_cast<float>(outBedrock + 200.0);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                gpuEngine.dispatchFrameSimulation(
                    cmd, gpuWorld, 1.0 / 60.0, glm::vec3{0.0f, probeAlt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
                gpuEngine.trackSubmittedFence(fence, false);
                gpuEngine.pollCompletedReadbacks(gpuWorld, true);
            }
            outProbeSlot = static_cast<std::uint32_t>(std::lround(gpuEngine.latestProbeResult().gpuMaterialIndex));

            engine::world::moveSurfaceCameraAndReanchor(gpuWorld, 16.0f, 0.0f, 0.0f);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                gpuEngine.dispatchFrameSimulation(
                    cmd, gpuWorld, 1.0 / 60.0, glm::vec3{0.0f, probeAlt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
                gpuEngine.trackSubmittedFence(fence, false);
                gpuEngine.pollCompletedReadbacks(gpuWorld, true);
            }
            if (!gpuEngine.downloadActiveSurfaceStates(states)) {
                return false;
            }
            outPostShiftSlot = static_cast<std::uint32_t>(
                std::lround(states[flatSurfaceIndex(0U, 256U, 256U)].gpuMaterialIndex)
            );
            return true;
        };
        double highlandD0Bedrock = 0.0;
        double basinD0Bedrock = 0.0;
        double graniteD0Bedrock = 0.0;
        double basaltD0Bedrock = 0.0;
        std::uint32_t tmpSlots[4]{}, graniteSlots[4]{}, basaltSlots[4]{};
        std::uint32_t tmpProbe = 0U, tmpShift = 0U;
        std::uint32_t graniteProbe = 0U, graniteShift = 0U;
        std::uint32_t basaltProbe = 0U, basaltShift = 0U;
        const bool landedOk =
            landAndInspectCell(highlandCell, highlandD0Bedrock, tmpSlots, tmpProbe, tmpShift) &&
            landAndInspectCell(basinCell, basinD0Bedrock, tmpSlots, tmpProbe, tmpShift) &&
            (graniteCell != UINT32_MAX) &&
            landAndInspectCell(graniteCell, graniteD0Bedrock, graniteSlots, graniteProbe, graniteShift) &&
            (basaltCell != UINT32_MAX) &&
            landAndInspectCell(basaltCell, basaltD0Bedrock, basaltSlots, basaltProbe, basaltShift);
        gpuEngine.shutdown();

        const std::uint32_t expectedGraniteSlot =
            material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Granite);
        const std::uint32_t expectedBasaltSlot =
            material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Basalt);
        const bool lithologyPreservedOnLanding =
            landedOk &&
            (graniteSlots[0] == expectedGraniteSlot && graniteSlots[1] == expectedGraniteSlot &&
             graniteSlots[2] == expectedGraniteSlot && graniteSlots[3] == expectedGraniteSlot &&
             graniteProbe == expectedGraniteSlot && graniteShift == expectedGraniteSlot) &&
            (basaltSlots[0] == expectedBasaltSlot && basaltSlots[1] == expectedBasaltSlot &&
             basaltSlots[2] == expectedBasaltSlot && basaltSlots[3] == expectedBasaltSlot &&
             basaltProbe == expectedBasaltSlot && basaltShift == expectedBasaltSlot);

        // Same-seed A/B toggle check on Metal GPU (#95 Finding 3): Exp A+B (isostasy OFF) must remain flat (0 m)
        // in BOTH planetary state AND landed local D0-D3 bedrock!
        engine::world::SimulationWorldState abWorld = engine::world::createInitialSimulationWorld(42ULL);
        planet::applyPlanetPhysicsToggles(abWorld.planetConfiguration, planet::PlanetPhysicsToggles{true, true, false, false});
        abWorld.initialPlanetState = planet::initializePlanetState(abWorld.planetGrid, abWorld.planetConfiguration);
        abWorld.currentPlanetState = abWorld.initialPlanetState;
        render::simulation::GpuSimulationEngine abEngine;
        if (!abEngine.initialize(graphicsDevice, abWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            abEngine.dispatchRadiativeTimeJump(cmd, abWorld, 100.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!abEngine.syncCurrentPlanetStateBlocking(abWorld)) {
            abEngine.shutdown();
            return false;
        }
        const double abRelief =
            abWorld.latestPlanetDiagnostics.maximumBedrockElevationMeters -
            abWorld.latestPlanetDiagnostics.minimumBedrockElevationMeters;
        engine::world::switchActiveViewMode(abWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(abWorld, abWorld.planetGrid.cellDirections[13032U % abWorld.planetGrid.totalCellCount]);
        abEngine.preparePendingSurfaceTransition(abWorld);
        std::vector<engine::gpu::GpuSurfaceCellState> abSurfaceStates;
        const bool abDownloaded = abEngine.downloadActiveSurfaceStates(abSurfaceStates);
        double abSurfaceMaxAbsBedrock = 0.0;
        if (abDownloaded) {
            for (std::uint32_t d = 0U; d < 4U; ++d) {
                for (std::uint32_t n = 0U; n < 512U; n += 16U) {
                    for (std::uint32_t e = 0U; e < 512U; e += 16U) {
                        abSurfaceMaxAbsBedrock = std::max(
                            abSurfaceMaxAbsBedrock,
                            std::abs(static_cast<double>(abSurfaceStates[flatSurfaceIndex(d, e, n)].bedrockElevationMeters))
                        );
                    }
                }
            }
        }
        abEngine.shutdown();

        const bool slice43GpuPassed =
            lithologyPreservedOnLanding &&
            abDownloaded &&
            (relief100y > 900.0) &&
            (relief2000y > 1800.0) &&
            (maxBedrockParityErr < 1.5) &&
            (maxChemCrustParityErr < 5.0) &&
            (maxFelsicParityErr < 1.0e-3) &&
            (maxLithParityErr < 2.0) &&
            (maxAsthVisParityErr < 1.0e-2) &&
            (diag2000y.maximumChemicalCrustThicknessMeters > 4000.0) &&
            (diag2000y.maximumCrustFelsicFraction >= 0.70) &&
            (basaltCount >= 1U && graniteCount >= 1U) &&
            (distinctLithCount > gpuWorld.planetGrid.totalCellCount / 4U) &&
            (minAsthVis >= 18.0 && maxAsthVis <= 25.0 && (maxAsthVis - minAsthVis) > 0.5) &&
            ((highlandD0Bedrock - basinD0Bedrock) > 1500.0) &&
            (abRelief < 1.0e-5) &&
            (abSurfaceMaxAbsBedrock < 1.0e-5) &&
            (std::abs(diag100y.relativeCrustMantleMassDrift) < 1.0e-6) &&
            (std::abs(diag2000y.relativeCrustMantleMassDrift) < 1.0e-6) &&
            (std::abs(diag100y.relativeEnergyBudgetDrift) < 1.0e-9) &&
            (std::abs(diag2000y.relativeEnergyBudgetDrift) < 1.0e-9);

        std::printf(
            "[test-gpu] #95 Slice 4.3 GPU (+100y/+2000y): relief=%.1f/%.1f m | parity(bed=%.3f m chem=%.3f m f=%.2e lith=%.3f m vis=%.2e) | "
            "D0(high=%.1f vs basin=%.1f m) | landLith(G=%u/%u/%u/%u p=%u s=%u B=%u/%u/%u/%u p=%u s=%u) | basalt=%zu granite=%zu | A/B_off=(p=%.4f s=%.4f m) | massDrift=%.2e drift=%.2e\n",
            relief100y, relief2000y, maxBedrockParityErr, maxChemCrustParityErr, maxFelsicParityErr,
            maxLithParityErr, maxAsthVisParityErr, highlandD0Bedrock, basinD0Bedrock,
            graniteSlots[0], graniteSlots[1], graniteSlots[2], graniteSlots[3], graniteProbe, graniteShift,
            basaltSlots[0], basaltSlots[1], basaltSlots[2], basaltSlots[3], basaltProbe, basaltShift,
            basaltCount, graniteCount, abRelief, abSurfaceMaxAbsBedrock,
            diag2000y.relativeCrustMantleMassDrift, diag2000y.relativeEnergyBudgetDrift
        );
        if (!slice43GpuPassed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#95 Slice 4.3 GPU contract)\n");
            return false;
        }
    }

    // 10. Regression (#95 follow-up P1 & P2 CPU/Metal parity):
    //     Cell 0: 34,900 m @ f=0.85 solid column (must cap <= 35,000 m with zero mass loss on CPU & GPU).
    //     Cell 1: pre-existing over-cap 37,361.49 m @ f=0.85 column (must preserve mass & thickness identically on CPU & GPU).
    //     Cell 2: 6,000 m @ f=0.75 hot molten surface column (remelting returns felsic mass to mantle identically on CPU & GPU).
    {
        engine::world::SimulationWorldState parityWorld = engine::world::createInitialSimulationWorld(95ULL);
        parityWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
        parityWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        parityWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
        parityWorld.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
        parityWorld.initialPlanetState = planet::initializePlanetState(parityWorld.planetGrid, parityWorld.planetConfiguration);

        const auto& cfg = parityWorld.planetConfiguration.interiorConfiguration;
        const auto primaryMat = parityWorld.initialPlanetState.primaryFluidMaterial;
        const double upperRefTemp = interior::computeUpperMantleInitialReferenceTemperatureKelvin(cfg);
        const double upperDelta1850 = 1850.0 - cfg.initialMantlePotentialTemperatureKelvin;

        auto configureColumn = [&](std::uint32_t idx, double hM, double f, double surfTempK, double lidM) {
            const double rho = interior::computeCrustBulkDensityKilogramsPerCubicMeter(cfg, f);
            const double mCrust = hM * rho;
            const double mFels = mCrust * f;
            const double hFluid = parityWorld.initialPlanetState.fluidDepthMeters[idx];
            const double theta = material::computeSpecificEnthalpyEquivalentKelvin(surfTempK, primaryMat);
            const auto eq = material::equilibratePhaseFromEnthalpy(theta, primaryMat);
            parityWorld.initialPlanetState.depthTemperatureProduct[idx] = hFluid * theta;
            parityWorld.initialPlanetState.temperatureKelvin[idx] = eq.temperatureKelvin;
            parityWorld.initialPlanetState.solidFraction[idx] = eq.solidFraction;
            parityWorld.initialPlanetState.crustThicknessMeters[idx] = lidM;
            parityWorld.initialPlanetState.mantleTemperatureDeltaKelvin[idx] = upperDelta1850;
            parityWorld.initialPlanetState.chemicalCrustThicknessMeters[idx] = hM;
            parityWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[idx] = mCrust;
            parityWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[idx] = -mCrust;
            parityWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[idx] = -mFels;
            parityWorld.initialPlanetState.crustFelsicFraction[idx] = f;
            parityWorld.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[idx] = rho;
            parityWorld.initialPlanetState.lithosphereThicknessMeters[idx] =
                interior::computeMechanicalLithosphereThicknessMeters(cfg, lidM, hM, eq.temperatureKelvin, upperRefTemp);
        };

        configureColumn(0U, 34900.0, 0.85, 400.0, 70000.0);
        configureColumn(1U, 37361.49, 0.85, 400.0, 70000.0);
        configureColumn(2U, 6000.0, 0.75, 2050.0, 0.0);
        parityWorld.currentPlanetState = parityWorld.initialPlanetState;

        planet::PlanetState cpuState = parityWorld.initialPlanetState;
        planet::advancePlanetRadiativeJump(parityWorld.planetGrid, parityWorld.planetConfiguration, cpuState, 86400.0);

        render::simulation::GpuSimulationEngine parityEngine;
        if (!parityEngine.initialize(graphicsDevice, parityWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            parityEngine.dispatchRadiativeTimeJump(cmd, parityWorld, 86400.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = parityEngine.syncCurrentPlanetStateBlocking(parityWorld);
        parityEngine.shutdown();
        if (!synced) {
            return false;
        }

        const auto& gpuState = parityWorld.currentPlanetState;
        const double h0Diff = std::abs(cpuState.chemicalCrustThicknessMeters[0] - gpuState.chemicalCrustThicknessMeters[0]);
        const double h1Diff = std::abs(cpuState.chemicalCrustThicknessMeters[1] - gpuState.chemicalCrustThicknessMeters[1]);
        const double m1CpuDrift =
            std::abs(cpuState.chemicalCrustMassKilogramsPerSquareMeter[1] + cpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[1]) /
            std::max(cpuState.chemicalCrustMassKilogramsPerSquareMeter[1], 1.0);
        const double m1GpuDrift =
            std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[1] + gpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[1]) /
            std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[1], 1.0);
        const double f2CpuErr =
            std::abs(cpuState.chemicalCrustMassKilogramsPerSquareMeter[2] * cpuState.crustFelsicFraction[2] +
                     cpuState.mantleFelsicMassDeltaKilogramsPerSquareMeter[2]) /
            std::max(parityWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[2] * 0.75, 1.0);
        const double f2GpuErr =
            std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[2] * gpuState.crustFelsicFraction[2] +
                     gpuState.mantleFelsicMassDeltaKilogramsPerSquareMeter[2]) /
            std::max(parityWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[2] * 0.75, 1.0);
        const double f2ReturnedGpu =
            gpuState.mantleFelsicMassDeltaKilogramsPerSquareMeter[2] -
            parityWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[2];

        const bool parityOk =
            (cpuState.chemicalCrustThicknessMeters[0] <= 35000.01) &&
            (gpuState.chemicalCrustThicknessMeters[0] <= 35000.01) &&
            (h0Diff < 0.25) &&
            (h1Diff < 0.25) &&
            (m1CpuDrift < 1.0e-12) &&
            (m1GpuDrift < 1.0e-5) &&
            (f2CpuErr < 1.0e-12) &&
            (f2GpuErr < 1.0e-5) &&
            (f2ReturnedGpu > 1.0);
        std::printf(
            "[test-gpu] #95 follow-up P1/P2 CPU vs Metal 1d jump: c0(cpu=%.2f gpu=%.2f) | c1_overcap(cpu=%.2f gpu=%.2f mDrift=%.1e/%.1e) | c2_remelt(felsRet=%.1f kg/m2 err=%.1e/%.1e)\n",
            cpuState.chemicalCrustThicknessMeters[0], gpuState.chemicalCrustThicknessMeters[0],
            cpuState.chemicalCrustThicknessMeters[1], gpuState.chemicalCrustThicknessMeters[1],
            m1CpuDrift, m1GpuDrift, f2ReturnedGpu, f2CpuErr, f2GpuErr
        );
        if (!parityOk) {
            std::fprintf(stderr, "[test-gpu] FAILED (#95 follow-up P1/P2 CPU/Metal parity)\n");
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
